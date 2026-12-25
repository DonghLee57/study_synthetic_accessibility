"""Compute ligand-redistribution energies dE_redist for all heteroleptic DB precursors.

Every species (heteroleptic + homoleptic analogues) goes through one identical protocol:
  1. 3 RDKit ETKDGv3 conformers (seeds 42/7/2026; coordination-template fallback),
  2. SevenNet-0 LBFGS relaxation (fmax 0.04 eV/A, <=150 steps, FIRE safeguard);
     unconverged species continued from the stored geometry (--mode refine: LBFGS 800 + FIRE 600),
  3. lowest-energy conformer kept; MACE-OMol / ORB-v3-omol single points
     on that SevenNet-0 geometry (same convention as the 3-uMLIP SAPIS ensemble; MACE-MP-0 is
     not evaluated since 2026-12-16, its older values stay in the MACE files, unread).

Modes (run from repo root):
  python scripts/benchmark/run_ligand_redistribution.py --mode sevenn          # main env
  python scripts/benchmark/run_ligand_redistribution.py --mode refine          # main env
  python scripts/benchmark/run_ligand_redistribution.py --mode hapto           # main env, Cp eta5 search
  .venv_mace/Scripts/python scripts/benchmark/run_ligand_redistribution.py --mode eval-mace
  .venv_orb/Scripts/python  scripts/benchmark/run_ligand_redistribution.py --mode eval-orb
  python scripts/benchmark/run_ligand_redistribution.py --mode aggregate
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import mlip  # noqa: E402

EXT = os.path.join(ROOT, "database", "external")
GEOMS_IN = mlip.derived_path("ensemble_geoms_198.json")
# SevenNet species geometries/energies of the active MLIP; MACE/ORB single points were taken on the
# 7net-0 species geometries (database/mlip/7net-0) and are reused as they are.
SPECIES_OUT = mlip.data_path("ligand_redistribution_species.json")
MACE_OUT = mlip.data_path("ligand_redistribution_sp.json", "mace")
ORB_OUT = mlip.data_path("ligand_redistribution_sp.json", "orb-v3-omol")
RESULT_OUT = mlip.derived_path("ligand_redistribution.json")
PERMODEL_STARTS = os.path.join(EXT, "ligand_redistribution_permodel_starts.json")
SEVENN_MODEL = mlip.label()  # display name of the active SevenNet model in per-model results
PERMODEL_OUT = {
    SEVENN_MODEL: mlip.data_path("ligand_redistribution_permodel.json"),
    "MACE-OMol": mlip.data_path("ligand_redistribution_permodel_mace_omol.json", "mace"),
    "ORB-v3-omol": mlip.data_path("ligand_redistribution_permodel.json", "orb-v3-omol"),
}
EV_TO_KCAL = 23.0605
SEEDS = (42, 7, 2026)

_CALC = None


def _reactions() -> List[Dict[str, Any]]:
    from ligand_redistribution import enumerate_redistribution

    with open(GEOMS_IN, "r", encoding="utf-8") as fh:
        recs = json.load(fh)["records"]
    out = []
    for r in recs:
        if str(r["id"]).startswith("NEG"):
            continue
        rx = enumerate_redistribution(r["smiles"])
        out.append({"id": r["id"], "name": r["name"], "source_set": r["source_set"], "smiles": r["smiles"], **rx})
    return out


def _init_worker(workers: int = 1) -> None:
    global _CALC
    import torch

    torch.set_num_threads(2)
    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.6 / workers)  # a full GPU spills to host memory on Windows (CLAUDE.md)
    _CALC = mlip.make_calculator()


def _embed(smi: str, seed: int):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    ok = AllChem.EmbedMolecule(mol, params)
    if ok < 0:
        params.useRandomCoords = True
        params.ignoreSmoothingFailures = True
        params.enforceChirality = False
        ok = AllChem.EmbedMolecule(mol, params)
    if ok < 0:
        from element_physics import find_central_atom_intrinsic
        from tmc_sa_scorer import build_coordination_template_3d

        tpl = build_coordination_template_3d(mol, find_central_atom_intrinsic(mol)[0])
        if tpl is None:
            return None
        mol = tpl[0]
    return [a.GetSymbol() for a in mol.GetAtoms()], mol.GetConformer().GetPositions()


def _relax_species(smi: str) -> Dict[str, Any]:
    from run_phase2_sevenn_features import relax_atoms_sevenn

    best: Optional[Dict[str, Any]] = None
    tried = 0
    for seed in SEEDS:
        emb = _embed(smi, seed)
        if emb is None:
            continue
        syms, pos = emb
        tried += 1
        try:
            e, rel, steps, fmax = relax_atoms_sevenn(syms, pos, _CALC, fmax=0.04, steps=150, cell_len=50.0)
        except Exception as exc:  # noqa: BLE001
            continue
        if not np.isfinite(e):
            continue
        if best is None or e < best["e_sevenn_ev"]:
            best = {"e_sevenn_ev": float(e), "syms": syms, "pos": np.round(rel, 4).tolist(),
                    "fmax": float(fmax), "steps": int(steps), "seed": seed}
    if best is None:
        return {"smiles": smi, "ok": False, "n_conformers": tried}
    return {"smiles": smi, "ok": True, "n_conformers": tried, "converged": best["fmax"] <= 0.04, **best}


def run_sevenn(workers: int) -> None:
    rxs = _reactions()
    species = sorted({r["heteroleptic_smiles"] for r in rxs if r.get("applicable")}
                     | {p["smiles"] for r in rxs if r.get("applicable") for p in r["products"]})
    done: Dict[str, Any] = {}
    if os.path.exists(SPECIES_OUT):
        with open(SPECIES_OUT, "r", encoding="utf-8") as fh:
            done = {s["smiles"]: s for s in json.load(fh)["species"] if s.get("ok")}
    todo = [s for s in species if s not in done]
    print(f"{sum(r.get('applicable', False) for r in rxs)} reactions, {len(species)} species, {len(todo)} to relax")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(workers,)) as ex:
        futs = {ex.submit(_relax_species, s): s for s in todo}
        for k, f in enumerate(as_completed(futs), 1):
            res = f.result()
            done[res["smiles"]] = res
            with open(SPECIES_OUT, "w", encoding="utf-8") as fh:
                json.dump({"reactions": rxs, "species": list(done.values())}, fh, ensure_ascii=False)
            print(f"[7net] {k}/{len(todo)} ok={res['ok']} conv={res.get('converged')} {time.time() - t0:.0f}s {res['smiles'][:60]}", flush=True)
    with open(SPECIES_OUT, "w", encoding="utf-8") as fh:
        json.dump({"reactions": rxs, "species": list(done.values())}, fh, ensure_ascii=False)


def _refine_one(sp: Dict[str, Any]) -> Dict[str, Any]:
    """Continue SevenNet-0 relaxation from the stored best geometry (LBFGS 800 steps, FIRE fallback)."""
    from ase import Atoms
    from ase.optimize import FIRE, LBFGS

    atoms = Atoms(symbols=sp["syms"], positions=np.asarray(sp["pos"], dtype=float),
                  cell=[50.0] * 3, pbc=[False] * 3)
    atoms.calc = _CALC
    LBFGS(atoms, logfile=None).run(fmax=0.04, steps=800)
    fmax = float(np.max(np.linalg.norm(atoms.get_forces(), axis=1)))
    if fmax > 0.04:
        FIRE(atoms, maxstep=0.05, logfile=None).run(fmax=0.04, steps=600)
        fmax = float(np.max(np.linalg.norm(atoms.get_forces(), axis=1)))
    e = float(atoms.get_potential_energy())
    out = dict(sp)
    if np.isfinite(e) and e <= sp["e_sevenn_ev"] + 1e-4:
        pos = atoms.get_positions() - atoms.get_positions().mean(axis=0)
        out.update({"e_sevenn_ev": e, "pos": np.round(pos, 4).tolist(), "fmax": fmax,
                    "converged": fmax <= 0.04, "refined": True})
    return out


def run_refine(workers: int) -> None:
    with open(SPECIES_OUT, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    idx = {s["smiles"]: k for k, s in enumerate(data["species"])}
    todo = [s for s in data["species"] if s.get("ok") and not s.get("converged")]
    print(f"refining {len(todo)} unconverged species", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(workers,)) as ex:
        futs = {ex.submit(_refine_one, s): s["smiles"] for s in todo}
        for k, f in enumerate(as_completed(futs), 1):
            res = f.result()
            old = data["species"][idx[res["smiles"]]]
            print(f"[refine] {k}/{len(todo)} fmax {old['fmax']:.3f}->{res['fmax']:.3f} "
                  f"dE={(res['e_sevenn_ev'] - old['e_sevenn_ev']) * EV_TO_KCAL:+.2f} kcal/mol "
                  f"{time.time() - t0:.0f}s {res['smiles'][:50]}", flush=True)
            data["species"][idx[res["smiles"]]] = res
            with open(SPECIES_OUT, "w", encoding="utf-8") as fh:
                json.dump(data, fh, ensure_ascii=False)


def _relax_variant(job: Tuple[str, Tuple[int, ...]]) -> Dict[str, Any]:
    """Build one eta5/eta1 hapticity variant from the stored geometry and relax it with SevenNet-0."""
    from ase import Atoms
    from ase.optimize import FIRE, LBFGS
    from rdkit import Chem
    from element_physics import find_central_atom_intrinsic
    from hapticity import build_variant, cp_ligands, measure_hapticity

    smi, eta5 = job
    sp = _SPECIES[smi]
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    c = find_central_atom_intrinsic(mol)[0]
    ligs = cp_ligands(mol, c)
    syms, xyz, cn, rings = build_variant(mol, np.asarray(sp["pos"], dtype=float), c, ligs, eta5)
    atoms = Atoms(symbols=syms, positions=xyz - xyz.mean(axis=0), cell=[50.0] * 3, pbc=[False] * 3)
    atoms.calc = _CALC
    LBFGS(atoms, logfile=None).run(fmax=0.04, steps=800)
    fmax = float(np.max(np.linalg.norm(atoms.get_forces(), axis=1)))
    if fmax > 0.04:
        FIRE(atoms, maxstep=0.05, logfile=None).run(fmax=0.04, steps=600)
        fmax = float(np.max(np.linalg.norm(atoms.get_forces(), axis=1)))
    pos = atoms.get_positions() - atoms.get_positions().mean(axis=0)
    return {"smiles": smi, "eta5_ligands": list(eta5), "e_sevenn_ev": float(atoms.get_potential_energy()),
            "fmax": fmax, "converged": fmax <= 0.04, "syms": syms, "pos": np.round(pos, 4).tolist(),
            "hapticity": measure_hapticity(syms, pos, cn, rings)}


_SPECIES: Dict[str, Any] = {}


def _init_hapto(species: Dict[str, Any], workers: int) -> None:
    global _SPECIES
    _SPECIES = species
    _init_worker(workers)


def run_hapto(workers: int) -> None:
    """Hapticity search for Cp-type ligands: relax eta5 variants, keep the lowest SevenNet-0 energy."""
    from rdkit import Chem
    from element_physics import find_central_atom_intrinsic
    from hapticity import cp_ligands, hapticity_variants, measure_hapticity

    with open(SPECIES_OUT, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    by_smi = {s["smiles"]: s for s in data["species"] if s.get("ok")}
    jobs = []
    for smi, sp in by_smi.items():
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        c = find_central_atom_intrinsic(mol)[0]
        ligs = cp_ligands(mol, c)
        if not ligs or sp.get("hapticity_searched"):
            continue
        # pos/syms kept in RDKit atom order: an accepted eta5 variant overwrites sp["pos"] in build_variant order
        sp["eta1_reference"] = {"e_sevenn_ev": sp["e_sevenn_ev"], "fmax": sp["fmax"],
                                "syms": sp["syms"], "pos": sp["pos"],
                                "hapticity": measure_hapticity(sp["syms"], np.asarray(sp["pos"]), c,
                                                               [l["ring"] for l in ligs])}
        sp["hapticity_candidates"] = []
        jobs += [(smi, v) for v in hapticity_variants(len(ligs))]
    print(f"{len(jobs)} hapticity variants", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_hapto, initargs=(by_smi, workers)) as ex:
        futs = {ex.submit(_relax_variant, j): j for j in jobs}
        for k, f in enumerate(as_completed(futs), 1):
            smi, v = futs[f]
            try:
                res = f.result()
            except Exception as exc:  # noqa: BLE001
                print(f"[hapto] {k}/{len(jobs)} FAILED {v} {smi[:50]}: {exc}", flush=True)
                continue
            sp = by_smi[smi]
            sp["hapticity_candidates"].append({x: res[x] for x in ("eta5_ligands", "e_sevenn_ev", "fmax", "converged", "hapticity")})
            if res["converged"] and res["e_sevenn_ev"] < sp["e_sevenn_ev"]:
                sp.update({x: res[x] for x in ("e_sevenn_ev", "fmax", "converged", "syms", "pos")})
                sp["selected_hapticity"] = res["hapticity"]
            de = (res["e_sevenn_ev"] - sp["eta1_reference"]["e_sevenn_ev"]) * EV_TO_KCAL
            print(f"[hapto] {k}/{len(jobs)} eta5={v} hapto={res['hapticity']} conv={res['converged']} "
                  f"dE_vs_eta1={de:+.1f} kcal/mol {time.time() - t0:.0f}s {smi[:45]}", flush=True)
    for smi, sp in by_smi.items():
        if "hapticity_candidates" in sp:
            sp["hapticity_searched"] = True
            sp.setdefault("selected_hapticity", sp["eta1_reference"]["hapticity"])
    with open(SPECIES_OUT, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False)


def _has_cp(smiles: str) -> bool:
    from rdkit import Chem
    from element_physics import find_central_atom_intrinsic
    from hapticity import cp_ligands

    mol = Chem.MolFromSmiles(smiles)
    return bool(cp_ligands(mol, find_central_atom_intrinsic(mol)[0]))


def _pi_reactions() -> List[Dict[str, Any]]:
    """Applicable reactions with a Cp-type ring in any species (DMPD-type acyclic pi ligands excluded)."""
    out = []
    for r in _reactions():
        if not r.get("applicable") or "acyclic_pi_ligand_eta1" in _depiction_flags(r["smiles"]):
            continue
        sp = [r["heteroleptic_smiles"]] + [p["smiles"] for p in r["products"]]
        if any(_has_cp(x) for x in sp):
            out.append(r)
    return out


def _eta1_pos(sp: Dict[str, Any]) -> List[List[float]]:
    """Return the species' eta1 minimum coordinates in RDKit atom order.

    After ``--mode hapto`` an accepted eta5 variant replaces ``sp["pos"]`` with coordinates in
    ``build_variant`` order; the eta1 minimum is then stored in ``sp["eta1_reference"]``.
    """
    ref = sp.get("eta1_reference") or {}
    if "pos" in ref:
        return ref["pos"]
    if not sp.get("hapticity_searched") or sp["e_sevenn_ev"] == ref.get("e_sevenn_ev"):
        return sp["pos"]
    raise ValueError(f"eta1 coordinates of {sp.get('smiles')} were overwritten by --mode hapto; "
                     "re-run --mode sevenn/refine or pass an --eta1-source saved before hapto")


def run_permodel_prep(eta1_source: str) -> None:
    """Write shared starting geometries for per-model relaxation of every species in pi-complex reactions.

    Starts per species: the SevenNet-0 eta1 minimum (RDKit atom order, from `eta1_source`) and, for
    Cp-type species, the first eta5 variant at each count k = n, n-1, n-2 built by hapticity.py.
    A species already in PERMODEL_STARTS keeps its stored starts (its per-model results came from them).
    """
    from rdkit import Chem
    from element_physics import find_central_atom_intrinsic
    from hapticity import build_variant, cp_ligands

    with open(eta1_source, "r", encoding="utf-8") as fh:
        ref = {x["smiles"]: x for x in json.load(fh)["species"] if x.get("ok")}
    rxs = _pi_reactions()
    species = sorted({r["heteroleptic_smiles"] for r in rxs} | {p["smiles"] for r in rxs for p in r["products"]})
    stored: Dict[str, Any] = {}
    if os.path.exists(PERMODEL_STARTS):
        with open(PERMODEL_STARTS, "r", encoding="utf-8") as fh:
            stored = {x["smiles"]: x for x in json.load(fh)["species"]}
    out = []
    for smi in species:
        if smi in stored:
            out.append(stored[smi])
            continue
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        c = find_central_atom_intrinsic(mol)[0]
        ligs = cp_ligands(mol, c)
        pos = np.asarray(_eta1_pos(ref[smi]), dtype=float)
        variants: List[Tuple[int, ...]] = [()]
        n = len(ligs)
        for k in range(n, max(0, n - 3), -1):
            variants.append(tuple(range(k)))
        starts = []
        for v in variants:
            syms, xyz, cn, rings = build_variant(mol, pos, c, ligs, v)
            starts.append({"eta5_ligands": list(v), "syms": syms, "pos": np.round(xyz, 4).tolist(),
                           "center": cn, "rings": rings})
        out.append({"smiles": smi, "starts": starts})
    with open(PERMODEL_STARTS, "w", encoding="utf-8") as fh:
        json.dump({"reactions": [r["id"] for r in rxs], "species": out}, fh, ensure_ascii=False)
    print(f"{len(rxs)} pi reactions, {len(out)} species, {sum(len(x['starts']) for x in out)} starts")


_PM_CALC = None
_PM_OMOL = False


def _pm_make_calc(model: str):
    if model == SEVENN_MODEL:
        return mlip.make_calculator(), False
    if model == "MACE-OMol":
        from mace.calculators import mace_omol
        return mace_omol(model="extra_large", device="cpu", default_dtype="float64"), True
    from orb_models.forcefield import pretrained
    from orb_models.forcefield.calculator import ORBCalculator
    orbff = pretrained.orb_v3_conservative_omol(device="cpu", precision="float32-high", compile=False)
    return ORBCalculator(orbff, device="cpu"), True


def _pm_init(model: str, threads: int, workers: int) -> None:
    global _PM_CALC, _PM_OMOL
    import torch
    torch.set_num_threads(threads)
    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.6 / workers)  # a full GPU spills to host memory on Windows (CLAUDE.md)
    _PM_CALC, _PM_OMOL = _pm_make_calc(model)


def _pm_hapticity(syms: List[str], pos: np.ndarray, c: int, rings: List[List[int]]) -> List[int]:
    from ase.data import atomic_numbers, covalent_radii  # no rdkit in the uMLIP venvs
    rm = float(covalent_radii[atomic_numbers[syms[c]]])
    return [int(sum(np.linalg.norm(pos[i] - pos[c]) <= rm + float(covalent_radii[atomic_numbers[syms[i]]]) + 0.35
                    for i in ring)) for ring in rings]


def _pm_relax(job: Tuple[str, int, Dict[str, Any]]) -> Dict[str, Any]:
    from ase import Atoms
    from ase.optimize import FIRE, LBFGS

    smi, k, st = job
    atoms = Atoms(symbols=st["syms"], positions=np.asarray(st["pos"], dtype=float), cell=[50.0] * 3, pbc=[False] * 3)
    if _PM_OMOL:
        atoms.info["charge"] = 0
        atoms.info["spin"] = 2 if int(np.sum(atoms.get_atomic_numbers())) % 2 == 1 else 1
    atoms.calc = _PM_CALC
    try:
        LBFGS(atoms, logfile=None).run(fmax=0.04, steps=600)
        fmax = float(np.max(np.linalg.norm(atoms.get_forces(), axis=1)))
        if fmax > 0.04:
            FIRE(atoms, maxstep=0.05, logfile=None).run(fmax=0.04, steps=400)
            fmax = float(np.max(np.linalg.norm(atoms.get_forces(), axis=1)))
        e = float(atoms.get_potential_energy())
    except Exception as exc:  # noqa: BLE001
        return {"smiles": smi, "start": k, "ok": False, "error": str(exc)[:200]}
    pos = atoms.get_positions()
    return {"smiles": smi, "start": k, "ok": bool(np.isfinite(e)), "eta5_ligands": st["eta5_ligands"],
            "e_ev": e, "fmax": fmax, "converged": fmax <= 0.04,
            "hapticity": _pm_hapticity(st["syms"], pos, st["center"], st["rings"]),
            "pos": np.round(pos - pos.mean(axis=0), 4).tolist()}


def run_permodel_relax(model: str, workers: int) -> None:
    """Relax every shared start with one model; keep each species' lowest converged minimum."""
    with open(PERMODEL_STARTS, "r", encoding="utf-8") as fh:
        starts = json.load(fh)["species"]
    out_path = PERMODEL_OUT[model]
    done: Dict[str, Any] = {}
    if os.path.exists(out_path):
        with open(out_path, "r", encoding="utf-8") as fh:
            done = json.load(fh)
    jobs = [(x["smiles"], k, st) for x in starts for k, st in enumerate(x["starts"])
            if not any(c["start"] == k for c in done.get(x["smiles"], {}).get("candidates", []))]
    print(f"[{model}] {len(jobs)} relaxations", flush=True)
    t0 = time.time()
    threads = max(1, (os.cpu_count() or 4) // workers)
    with ProcessPoolExecutor(max_workers=workers, initializer=_pm_init, initargs=(model, threads, workers)) as ex:
        futs = [ex.submit(_pm_relax, j) for j in jobs]
        for n, f in enumerate(as_completed(futs), 1):
            res = f.result()
            rec = done.setdefault(res["smiles"], {"candidates": []})
            rec["candidates"].append({x: res.get(x) for x in ("start", "ok", "eta5_ligands", "e_ev", "fmax", "converged", "hapticity", "error")})
            good = [c for c in rec["candidates"] if c.get("ok") and c.get("converged")]
            if res.get("ok") and res.get("converged") and min(c["e_ev"] for c in good) == res["e_ev"]:
                rec.update({"e_ev": res["e_ev"], "hapticity": res["hapticity"], "start": res["start"], "pos": res["pos"]})
            with open(out_path, "w", encoding="utf-8") as fh:
                json.dump(done, fh, ensure_ascii=False)
            print(f"[{model}] {n}/{len(jobs)} start={res['start']} ok={res.get('ok')} conv={res.get('converged')} "
                  f"hapto={res.get('hapticity')} {time.time() - t0:.0f}s {res['smiles'][:45]}", flush=True)


def _depiction_flags(smiles: str) -> List[str]:
    """Flag reactions whose SMILES cannot encode the real bonding (hapticity / neutral olefins)."""
    from rdkit import Chem
    from element_physics import find_central_atom_intrinsic

    mol = Chem.MolFromSmiles(smiles)
    c = find_central_atom_intrinsic(mol)[0]
    flags = set()
    for nb in mol.GetAtomWithIdx(c).GetNeighbors():
        if nb.GetSymbol() != "C":
            continue
        unsat = nb.GetIsAromatic() or any(
            b.GetBondType() != Chem.BondType.SINGLE for b in nb.GetBonds()
        ) or any(
            b.GetBondType() != Chem.BondType.SINGLE
            for x in nb.GetNeighbors() if x.GetIdx() != c for b in x.GetBonds()
        )
        if not unsat:
            continue
        ri = mol.GetRingInfo()
        if any(len(r) >= 7 for r in ri.AtomRings() if nb.GetIdx() in r):
            flags.add("neutral_olefin_drawn_as_X")  # e.g. cod (L2) written as a sigma-dienyl anion
        elif ri.NumAtomRings(nb.GetIdx()) == 0:
            flags.add("acyclic_pi_ligand_eta1")  # allyl / pentadienyl hapticity lost
        else:
            flags.add("cp_eta1_depiction")
    return sorted(flags)


def _single_points(calcs: Dict[str, Any], omol: Dict[str, bool], out_path: str) -> None:
    from ase import Atoms

    with open(SPECIES_OUT, "r", encoding="utf-8") as fh:
        species = [s for s in json.load(fh)["species"] if s.get("ok")]
    res: Dict[str, Dict[str, Optional[float]]] = {}
    for k, s in enumerate(species, 1):
        row: Dict[str, Optional[float]] = {}
        for name, calc in calcs.items():
            atoms = Atoms(symbols=s["syms"], positions=np.asarray(s["pos"], dtype=float))
            if omol[name]:
                atoms.info["charge"] = 0
                atoms.info["spin"] = 2 if int(np.sum(atoms.get_atomic_numbers())) % 2 == 1 else 1
            atoms.calc = calc
            try:
                row[name] = float(atoms.get_potential_energy())
            except Exception:  # noqa: BLE001
                row[name] = None
        res[s["smiles"]] = row
        if k % 10 == 0 or k == len(species):
            with open(out_path, "w", encoding="utf-8") as fh:
                json.dump(res, fh, ensure_ascii=False, indent=1)
            print(f"{k}/{len(species)}", flush=True)


def run_eval_mace() -> None:
    from mace.calculators import mace_omol

    calcs = {"MACE-OMol": mace_omol(model="extra_large", device="cpu", default_dtype="float64")}
    _single_points(calcs, {"MACE-OMol": True}, MACE_OUT)


def run_eval_orb() -> None:
    from orb_models.forcefield import pretrained
    from orb_models.forcefield.calculator import ORBCalculator

    orbff = pretrained.orb_v3_conservative_omol(device="cpu", precision="float32-high", compile=False)
    _single_points({"ORB-v3-omol": ORBCalculator(orbff, device="cpu")}, {"ORB-v3-omol": True}, ORB_OUT)


def run_aggregate() -> None:
    with open(SPECIES_OUT, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    energies: Dict[str, Dict[str, Optional[float]]] = {
        s["smiles"]: {SEVENN_MODEL: s["e_sevenn_ev"]} for s in data["species"] if s.get("ok")
    }
    conv = {s["smiles"]: bool(s.get("converged")) for s in data["species"] if s.get("ok")}
    # species with Cp-type rings: searched=False until --mode hapto has run (non-Cp species default True)
    searched = {s["smiles"]: bool(s.get("hapticity_searched")) for s in data["species"]
                if s.get("ok") and ("hapticity_searched" in s or _has_cp(s["smiles"]))}
    hap = {s["smiles"]: s["selected_hapticity"] for s in data["species"] if s.get("selected_hapticity")}
    for path in (MACE_OUT, ORB_OUT):
        if os.path.exists(path):
            with open(path, "r", encoding="utf-8") as fh:
                for smi, row in json.load(fh).items():
                    energies.setdefault(smi, {}).update(row)
    models = [SEVENN_MODEL, "MACE-OMol", "ORB-v3-omol"]
    out = []
    # re-enumerate so classification fixes (e.g. cod as L-type) apply without re-relaxing
    for r in _reactions():
        if not r.get("applicable"):
            out.append({k: r.get(k) for k in ("id", "name", "source_set", "smiles", "applicable", "reason", "center")})
            continue
        sp = [r["heteroleptic_smiles"]] + [p["smiles"] for p in r["products"]]
        per_model: Dict[str, Optional[float]] = {}
        for m in models:
            vals = [energies.get(s, {}).get(m) for s in sp]
            if any(v is None for v in vals):
                per_model[m] = None
                continue
            de = sum(p["coef"] * energies[p["smiles"]][m] for p in r["products"]) - energies[r["heteroleptic_smiles"]][m]
            per_model[m] = round(de * EV_TO_KCAL, 2)  # units: kcal/mol per mol heteroleptic
        vals = [v for v in per_model.values() if v is not None]
        med = round(float(np.median(vals)), 2) if vals else None
        n_neg = sum(1 for v in vals if v < 0.0)
        out.append({
            "id": r["id"], "name": r["name"], "source_set": r["source_set"], "smiles": r["smiles"],
            "applicable": True, "center": r["center"], "n_total": r["n_total"],
            "reaction": " + ".join(f"{p['n']}/{r['n_total']} {p['smiles']}" for p in r["products"]),
            "de_redist_kcal_mol": per_model, "de_redist_median_kcal_mol": med,
            "de_redist_spread_kcal_mol": round(max(vals) - min(vals), 2) if len(vals) >= 2 else None,
            "n_models": len(vals), "n_models_negative": n_neg,
            "stat_mix_kcal_298": r["stat_mix_kcal_298"],
            "all_species_converged": all(conv.get(s, False) for s in sp),
            "depiction_flags": (flags := [
                f for f in _depiction_flags(r["smiles"])
                if not (f == "cp_eta1_depiction" and all(searched.get(s, True) for s in sp))
            ] + (["pi_ligand_detached"] if any(0 in hap.get(s, []) for s in sp) else [])
              # eta2-4 Cp rings = ring slippage; SevenNet-0 (Ru, Pt) and MACE-OMol (Zr) each fail to hold
              # eta5 for different metals, so the geometry (hence dE) is model-dependent
              + (["pi_ring_slipped"] if any(h in (2, 3, 4) for s in sp for h in hap.get(s, [])) else [])),
            "selected_hapticity": {s: hap[s] for s in sp if s in hap},
            # usable only when SMILES encodes the real bonding; sign trusted only when all models agree
            "usable_for_scoring": not flags and len(vals) == len(models),
            "sign_consensus": len(vals) == len(models) and n_neg in (0, len(vals)),
        })
    _apply_permodel(out, models)
    os.makedirs(os.path.dirname(RESULT_OUT), exist_ok=True)
    with open(RESULT_OUT, "w", encoding="utf-8") as fh:
        json.dump({"protocol": __doc__.split("Modes")[0].strip(), "records": out}, fh, ensure_ascii=False, indent=1)
    print(f"wrote {RESULT_OUT}: {sum(1 for o in out if o['applicable'])} reactions")


OMOL_MODELS = ("MACE-OMol", "ORB-v3-omol")
OMOL_PAIR_MAX_GAP_KCAL = 6.0  # units: kcal/mol; just above the largest observed OMol-pair gap (5.5, CpTi(NMe2)3)


def _apply_permodel(out: List[Dict[str, Any]], models: List[str]) -> None:
    """Pi-complex reactions: replace single points with each model's own relaxed minima.

    A model counts for a reaction only if every Cp-type ring in every species ends eta5 or eta1
    (no eta0 detachment, no eta2-4 slippage) at that model's minimum. Median, spread and sign
    consensus use the valid models. The reaction is usable when >= 3 models (all three) are valid, or
    (OMol-pair rule) when both OMol-trained models are valid and differ by <= OMOL_PAIR_MAX_GAP_KCAL. The
    pair rule exists because the MPtrj-trained models (SevenNet-0, MACE-MP-0) slip Cp rings even at their
    own minima, while both OMol models reproduce known metallocene hapticities (e.g. TiCp4 eta5x2/eta1x2).
    """
    pm: Dict[str, Dict[str, Any]] = {}
    for m in models:
        path = PERMODEL_OUT[m]
        if os.path.exists(path):
            with open(path, "r", encoding="utf-8") as fh:
                pm[m] = json.load(fh)
    if len(pm) < len(models):
        return
    by_id = {r["id"]: r for r in _reactions() if r.get("applicable")}
    for o in out:
        r = by_id.get(o["id"])
        if r is None:
            continue
        sp = [r["heteroleptic_smiles"]] + [p["smiles"] for p in r["products"]]
        if not all(s in pm[m] and pm[m][s].get("e_ev") is not None for m in models for s in sp):
            continue
        per_model, hap_by_model, valid = {}, {}, []
        for m in models:
            e = {s: pm[m][s]["e_ev"] for s in sp}
            de = sum(p["coef"] * e[p["smiles"]] for p in r["products"]) - e[r["heteroleptic_smiles"]]
            per_model[m] = round(de * EV_TO_KCAL, 2)  # units: kcal/mol per mol heteroleptic
            hap_by_model[m] = {s: pm[m][s]["hapticity"] for s in sp if pm[m][s]["hapticity"]}
            if all(h in (1, 5) for hs in hap_by_model[m].values() for h in hs):
                valid.append(m)
        vals = [per_model[m] for m in valid]
        n_neg = sum(1 for v in vals if v < 0.0)
        other_flags = [f for f in o["depiction_flags"] if f not in ("pi_ring_slipped", "pi_ligand_detached")]
        omol_ok = (all(m in valid for m in OMOL_MODELS)
                   and abs(per_model[OMOL_MODELS[0]] - per_model[OMOL_MODELS[1]]) <= OMOL_PAIR_MAX_GAP_KCAL)
        if len(valid) >= 3:
            rule = "valid_models_ge3"
        elif omol_ok:
            rule = "omol_pair"
        else:
            rule = None
        o.update({
            "energy_protocol": "per_model_relaxed",
            "de_redist_kcal_mol": per_model,
            "de_redist_single_point_kcal_mol": o["de_redist_kcal_mol"],
            "hapticity_by_model": hap_by_model,
            "models_valid_hapticity": valid,
            "de_redist_median_kcal_mol": round(float(np.median(vals)), 2) if vals else None,
            "de_redist_spread_kcal_mol": round(max(vals) - min(vals), 2) if len(vals) >= 2 else None,
            "n_models": len(vals), "n_models_negative": n_neg,
            "usability_rule": rule,
            "depiction_flags": other_flags + ([] if rule else ["pi_hapticity_unresolved"]),
            "usable_for_scoring": not other_flags and rule is not None,
            "sign_consensus": rule is not None and n_neg in (0, len(vals)),
        })


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["sevenn", "refine", "hapto", "permodel-prep", "permodel-relax", "eval-mace", "eval-orb", "aggregate"], required=True)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--model", choices=list(PERMODEL_OUT), default=SEVENN_MODEL)
    ap.add_argument("--eta1-source", default=SPECIES_OUT, help="species JSON holding eta1 minima in RDKit atom order")
    a = ap.parse_args()
    {"sevenn": lambda: run_sevenn(a.workers), "refine": lambda: run_refine(a.workers), "hapto": lambda: run_hapto(a.workers),
     "permodel-prep": lambda: run_permodel_prep(a.eta1_source),
     "permodel-relax": lambda: run_permodel_relax(a.model, a.workers), "eval-mace": run_eval_mace,
     "eval-orb": run_eval_orb, "aggregate": run_aggregate}[a.mode]()
