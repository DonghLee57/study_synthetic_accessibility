"""
Re-evaluate Delta E_dimer across all 209 molecules in the 4 SevenNet feature caches
using the Void-Vector-Aligned Tiered Dimerization Protocol:
  - Tier 1 (%V_bur^D2 >= 55.0%): 1-pose void-to-void head-on approach (d_gap = 2.60 A)
  - Tier 2 (%V_bur^D2 <  55.0%): 4-pose void-aligned + mu2-bridge slip search
    Delta E_dimer = min_k [E(M2^(k)) - 2 E(M)]

Physics/Algorithm:
  Avoids redundant BDE fragment dissociations (which are invariant to dimer pose)
  while recomputing monomer equilibrium coordinates, the 200-pt Fibonacci S^2 void
  attack vector v_void, and relaxed SevenNet-0 dimer energies in parallel.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Any, Dict, List, Tuple

import numpy as np
import torch
from ase.data import atomic_numbers, covalent_radii
from rdkit import Chem
from rdkit.Chem import AllChem

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import mlip  # noqa: E402
from hapticity_meta import dative_smiles_by_id  # noqa: E402

CACHE_FILES = [
    mlip.data_path("features_phase2_55.json"),
    mlip.data_path("features_expanded_elements_75.json"),
    mlip.data_path("features_expanded_neg_30.json"),
    mlip.data_path("features_patent_expansion_49.json"),
]
SUMMARY_OUT = mlip.data_path("tiered_dimer_reeval_summary.json")
CKPT_PATH = mlip.data_path("_tiered_dimer_ckpt.jsonl")

_WORKER_CALC = None


def _init_worker(workers: int = 1) -> None:
    """Initialize one MLIP calculator per worker process."""
    global _WORKER_CALC
    torch.set_num_threads(2)
    if torch.cuda.is_available():
        # A full GPU spills to host memory on Windows (CLAUDE.md): cap every worker at 0.6/N
        torch.cuda.set_per_process_memory_fraction(0.6 / workers)

    _WORKER_CALC = mlip.make_calculator()


def _embed_molecule_3d(smi: str) -> Chem.Mol | None:
    """Deterministic 3D embedding matching run_phase2_sevenn_features.py with exception-safe fallback."""
    from element_physics import find_central_atom_intrinsic
    from tmc_sa_scorer import build_coordination_template_3d

    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)

    # Dative pi-ligands (eta3-eta6): face-on placement, as in compute_precursor_physical_features
    from element_physics import hapto_groups
    c_pi = find_central_atom_intrinsic(mol)[0]
    if hapto_groups(mol, c_pi):
        from hapticity import embed_hapto_3d
        hapto_pos = embed_hapto_3d(mol, c_pi)
        if hapto_pos is not None:
            conf0 = Chem.Conformer(mol.GetNumAtoms())
            for i, xyz in enumerate(hapto_pos):
                conf0.SetAtomPosition(i, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
            mol.AddConformer(conf0, assignId=True)
            return mol

    res = -1
    try:
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        res = AllChem.EmbedMolecule(mol, params)
    except Exception:
        res = -1
    if res < 0:
        try:
            res = AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=42)
        except Exception:
            res = -1
    if res < 0:
        try:
            params2 = AllChem.ETKDGv3()
            params2.useRandomCoords = True
            params2.ignoreSmoothingFailures = True
            params2.enforceChirality = False
            params2.randomSeed = 42
            res = AllChem.EmbedMolecule(mol, params2)
        except Exception:
            res = -1
    if res < 0:
        c_idx = find_central_atom_intrinsic(mol)[0]
        tpl = build_coordination_template_3d(mol, c_idx)
        if tpl is not None:
            mol = tpl[0]
        else:
            return None
    return mol


def _eval_one_molecule(task: Tuple[str, str, str, float, str]) -> Dict[str, Any]:
    """Worker routine: relax monomer, compute v_void + %V_bur^D2, run Tier 1/2 dimer."""
    global _WORKER_CALC
    mol_id, name, smi, old_de, coord_smi = task
    t0 = time.time()

    from element_physics import (
        calc_design2_steric_electronic_metrics,
        compute_coordination_state,
        compute_refined_pi_hapticity,
        compute_stat_mech_tdelta_s_dimer,
        find_central_atom_intrinsic,
    )
    from run_phase2_sevenn_features import (
        align_principal_axes,
        compute_dimerization_energy,
        relax_atoms_sevenn,
    )

    mol_no_h = Chem.MolFromSmiles(smi)
    if mol_no_h is None:
        return {
            "id": mol_id,
            "ok": False,
            "error": "invalid_smiles",
            "elapsed_s": round(time.time() - t0, 2),
        }
    # The geometry and the probe radius (and so the tier) need the pi-ligands, which only the dative SMILES carries
    mol_coord = Chem.MolFromSmiles(coord_smi)
    c_idx_nh, _c_sym_nh, _c_z_nh = find_central_atom_intrinsic(mol_coord)
    pi_h = compute_refined_pi_hapticity(mol_coord, c_idx_nh)
    cstate = compute_coordination_state(mol_coord, c_idx_nh, pi_hapticity=pi_h)

    mol = _embed_molecule_3d(coord_smi)
    if mol is None:
        return {
            "id": mol_id,
            "ok": False,
            "error": "embed_failed",
            "elapsed_s": round(time.time() - t0, 2),
        }

    conf = mol.GetConformer()
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    positions = conf.GetPositions()
    if len(symbols) == 2:
        znums = [a.GetAtomicNum() for a in mol.GetAtoms()]
        d_cov = float(covalent_radii[znums[0]] + covalent_radii[znums[1]])
        d_init = float(np.linalg.norm(positions[0] - positions[1]))
        if d_init < 0.5 or d_init > 3.5:
            positions = np.array([[0.0, 0.0, 0.0], [d_cov, 0.0, 0.0]], dtype=float)

    try:
        e_eq, rel_pos, mono_steps, mono_fmax = relax_atoms_sevenn(
            symbols=symbols,
            positions=positions,
            calc=_WORKER_CALC,
            fmax=0.04,
            steps=100,
            cell_len=50.0,
        )
        pos_aligned = align_principal_axes(rel_pos)
    except Exception as exc:
        return {
            "id": mol_id,
            "ok": False,
            "error": f"mono_relax_failed: {exc}",
            "elapsed_s": round(time.time() - t0, 2),
        }

    c_idx, _c_sym, _c_z = find_central_atom_intrinsic(mol)
    d2_geom = calc_design2_steric_electronic_metrics(
        mol,
        pos_aligned,
        symbols,
        c_idx,
        radius_d2_ang=float(cstate["r_probe_d2_ang"]),
        grid_step_ang=0.28,
    )
    vbur_d2 = float(d2_geom["vbur_d2_percent"])  # units: %
    void_vec = np.asarray(d2_geom["void_cone_vec"], dtype=float)
    td_s_373 = float(compute_stat_mech_tdelta_s_dimer(pos_aligned, symbols, temperature_k=373.15))

    try:
        de_new, init_gap, dim_steps, meta = compute_dimerization_energy(
            symbols=symbols,
            positions_aligned=pos_aligned,
            e_mono=e_eq,
            calc=_WORKER_CALC,
            center_idx=c_idx,
            void_vec=void_vec,
            vbur_percent=vbur_d2,
            tier2_vbur_cutoff=55.0,
            return_meta=True,
        )
    except Exception as exc:
        return {
            "id": mol_id,
            "ok": False,
            "error": f"dimer_failed: {exc}",
            "elapsed_s": round(time.time() - t0, 2),
        }

    return {
        "id": mol_id,
        "name": name,
        "ok": True,
        "old_de_dimer": old_de,
        "delta_e_dimer_kcal_mol": float(de_new),  # units: kcal/mol
        "td_s_dimer_373_kcal_mol": round(td_s_373, 2),  # units: kcal/mol
        "delta_g_dimer_373_kcal_mol": round(float(de_new) + td_s_373, 2),  # units: kcal/mol
        "dimer_init_gap_ang": float(init_gap),  # units: A
        "dimer_relax_steps": int(dim_steps),
        "dimer_tier": str(meta["dimer_tier"]),
        "dimer_n_poses": int(meta["dimer_n_poses"]),
        "dimer_best_pose": str(meta["dimer_best_pose"]),
        "vbur_d2_percent": vbur_d2,
        "void_cone_deg": float(d2_geom["void_cone_deg"]),
        "elapsed_s": round(time.time() - t0, 2),
    }


def main(workers: int) -> None:
    t_start = time.time()
    caches: List[Tuple[str, Dict[str, Any]]] = []
    tasks: List[Tuple[str, str, str, float, str]] = []
    dative_smiles = dative_smiles_by_id()

    for path in CACHE_FILES:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        caches.append((path, data))
        for rec in data["features"]:
            tasks.append((
                str(rec["id"]),
                str(rec.get("name", rec["id"])),
                str(rec["smiles"]),
                float(rec.get("delta_e_dimer_kcal_mol", 0.0)),
                dative_smiles.get(str(rec["id"]), str(rec["smiles"])),
            ))

    # Load any existing checkpointed results
    results_by_id: Dict[str, Dict[str, Any]] = {}
    if os.path.exists(CKPT_PATH):
        with open(CKPT_PATH, "r", encoding="utf-8") as cf:
            for line in cf:
                line = line.strip()
                if not line:
                    continue
                try:
                    obj = json.loads(line)
                    if obj.get("ok"):
                        results_by_id[str(obj["id"])] = obj
                except Exception:
                    pass

    pending = [t for t in tasks if t[0] not in results_by_id]
    print(
        f"Re-evaluating {len(pending)}/{len(tasks)} molecules with Void-Vector-Aligned "
        f"Tiered Dimer Protocol ({workers} workers, {len(results_by_id)} cached)...",
        flush=True,
    )
    done_cnt = len(results_by_id)

    if pending:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(workers,)) as pool:
            futs = {pool.submit(_eval_one_molecule, t): t for t in pending}
            with open(CKPT_PATH, "a", encoding="utf-8") as ckpt_fh:
                for fut in as_completed(futs):
                    t_orig = futs[fut]
                    try:
                        res = fut.result()
                    except Exception as exc:
                        res = {"id": t_orig[0], "ok": False, "error": f"worker_exc: {exc}"}
                    results_by_id[res["id"]] = res
                    ckpt_fh.write(json.dumps(res, ensure_ascii=False) + "\n")
                    ckpt_fh.flush()
                    done_cnt += 1
                    if done_cnt % 20 == 0 or done_cnt == len(tasks):
                        print(
                            f"  [{done_cnt:3d}/{len(tasks)}] {res['id']:14s} | "
                            f"ok={res['ok']} | dE={res.get('delta_e_dimer_kcal_mol')} | "
                            f"{res.get('dimer_tier', 'err')} ({res.get('dimer_best_pose', '-')}) | "
                            f"{time.time() - t_start:.1f}s elapsed",
                            flush=True,
                        )

    # Update all 4 caches in place
    tier1_n = 0
    tier2_n = 0
    fail_n = 0
    deltas: List[float] = []

    for path, data in caches:
        for rec in data["features"]:
            res = results_by_id.get(str(rec["id"]))
            if not res or not res.get("ok"):
                fail_n += 1
                continue
            rec["delta_e_dimer_kcal_mol"] = res["delta_e_dimer_kcal_mol"]
            rec["dimer_init_gap_ang"] = res["dimer_init_gap_ang"]
            rec["dimer_relax_steps"] = res["dimer_relax_steps"]
            rec["dimer_tier"] = res["dimer_tier"]
            rec["dimer_n_poses"] = res["dimer_n_poses"]
            rec["dimer_best_pose"] = res["dimer_best_pose"]
            if "delta_g_dimer_373_kcal_mol" in rec:
                rec["td_s_dimer_373_kcal_mol"] = res["td_s_dimer_373_kcal_mol"]
                rec["delta_g_dimer_373_kcal_mol"] = res["delta_g_dimer_373_kcal_mol"]
            # Update legacy algebraic complexation proxy deterministically
            if "delta_e_complex_kcal_mol" in rec:
                vbur = float(rec.get("vbur_percent", 60.0))
                bde_min = float(rec.get("bde_min_kcal_mol", 60.0))
                de_dim = float(res["delta_e_dimer_kcal_mol"])
                steric_pen = max(0.0, (vbur - 82.0) * 3.5) if vbur > 82.0 else 0.0
                dimer_pen = max(0.0, -de_dim * 2.0) if de_dim < 0.0 else 0.0
                rec["delta_e_complex_kcal_mol"] = round(
                    float(-25.0 + steric_pen + dimer_pen + max(0.0, (50.0 - bde_min) * 1.5)), 2
                )
            if "Tier1" in res["dimer_tier"]:
                tier1_n += 1
            else:
                tier2_n += 1
            deltas.append(res["delta_e_dimer_kcal_mol"] - res["old_de_dimer"])

        data["dimer_protocol"] = (
            "Void-Vector-Aligned Tiered Protocol (v_void from 200-pt Fibonacci S^2): "
            "Tier 1 (%V_bur^D2 >= 55.0%, 1 pose, d_gap=2.60 A) vs "
            "Tier 2 (%V_bur^D2 < 55.0%, 4 poses: az 0/90/180 deg + mu2-bridge slip, min energy)"
        )
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(data, fh, indent=2, ensure_ascii=False)

    # Save concise summary
    pose_counts: Dict[str, int] = {}
    for res in results_by_id.values():
        if res.get("ok"):
            bp = res["dimer_best_pose"]
            pose_counts[bp] = pose_counts.get(bp, 0) + 1

    key_ids = [
        "PREC_HK_07", "PREC_HK_01", "PREC_HK_03", "EXT-ALD-002",
        "EXP_39", "EXP_41", "EXP_43", "NEG-010", "NEG-004",
    ]
    key_examples = []
    for kid in key_ids:
        if kid in results_by_id and results_by_id[kid].get("ok"):
            key_examples.append(results_by_id[kid])

    summary = {
        "total_molecules": len(tasks),
        "succeeded": tier1_n + tier2_n,
        "failed": fail_n,
        "tier1_count": tier1_n,
        "tier2_count": tier2_n,
        "tier2_vbur_d2_cutoff_percent": 55.0,
        "best_pose_distribution": pose_counts,
        "mean_delta_change_kcal_mol": round(float(np.mean(deltas)), 2) if deltas else 0.0,
        "total_elapsed_s": round(time.time() - t_start, 1),
        "key_examples": key_examples,
    }
    with open(SUMMARY_OUT, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)

    print("\n=== TIERED DIMER RE-EVALUATION COMPLETE ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    # one calculator per worker: on a small GPU (6 GB) six omni workers overflow into host memory
    ap.add_argument("--workers", type=int, default=6)
    main(ap.parse_args().workers)
