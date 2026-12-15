#!/usr/bin/env python3
"""Delta E_dimer v2 for all ensemble molecules (see ``dimer_search_v2.py`` for the protocol).

The active SevenNet model (mlip.ACTIVE) runs the bridge-aware dimer search; MACE-OMol, MACE-MP-0 and
ORB-v3-omol are then evaluated on the same SevenNet dimer geometry as interaction energy (dimer minus its
two frozen halves) plus the SevenNet deformation energy, so every model sees a bound dimer (the v1
ensemble placed the two monomers ~3 A apart, non-interacting).

Modes (run from repo root):
  python scripts/benchmark/run_dimer_ensemble_v2.py --mode sevenn [--ids ID ...]     # main env
  python scripts/benchmark/run_dimer_ensemble_v2.py --mode sevenn-ref                # monomer-reference pass
  .venv_mace/Scripts/python scripts/benchmark/run_dimer_ensemble_v2.py --mode eval-mace
  .venv_orb/Scripts/python  scripts/benchmark/run_dimer_ensemble_v2.py --mode eval-orb
Output: database/mlip/<tag>/derived/ensemble_dimer_v2.json (read by run_umlip_ensemble_198.py --mode aggregate)
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Any, Dict, List, Optional

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import mlip  # noqa: E402

# dimers of the active SevenNet model on its shared geometries, stored under its label (e.g. "SevenNet-0")
GEOMS_PATH = mlip.derived_path("ensemble_geoms_198.json")
OUT_PATH = mlip.derived_path("ensemble_dimer_v2.json")
CKPT_PATH = mlip.derived_path("_dimer_v2_sevenn_ckpt.jsonl")
SEVENN = mlip.label()
EV_TO_KCAL = 23.060548  # (kcal/mol) / eV

_CALC = None


def _load_out() -> Dict[str, Any]:
    if os.path.exists(OUT_PATH):
        with open(OUT_PATH, encoding="utf-8") as fh:
            return json.load(fh)
    return {"metadata": {}, "records": {}}


def _save_out(data: Dict[str, Any]) -> None:
    data["metadata"] = {
        "protocol": "dimer_search_v2 (void + single-bridge + edge-sharing M2L2 poses; screen 40 / refine 300 LBFGS; monomer reference = lowest of the relaxed monomer and the separately relaxed dimer halves)",
        "geometry_source": f"{SEVENN} relaxed monomer and dimer; other models are single points on them",
        "units": "de_dimer in kcal/mol",
        "n_records": len(data["records"]),
    }
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False)


def _center_index(rec: Dict[str, Any]) -> int:
    from rdkit import Chem
    from element_physics import find_central_atom_intrinsic

    c = int(find_central_atom_intrinsic(Chem.MolFromSmiles(rec["smiles"]))[0])
    assert rec["syms"][c] == rec["center_sym"], (rec["id"], rec["syms"][c], rec["center_sym"])
    return c


def _init_sevenn(workers: int = 1) -> None:
    global _CALC
    import torch

    torch.set_num_threads(2)
    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.6 / workers)  # a full GPU spills to host memory on Windows (CLAUDE.md)
    _CALC = mlip.make_calculator()


def _sevenn_one(rec: Dict[str, Any]) -> Dict[str, Any]:
    from dimer_search_v2 import search_dimer

    t0 = time.time()
    try:
        res = search_dimer(rec["syms"], np.asarray(rec["pos"], dtype=float), _center_index(rec), _CALC)
        res.update({"id": rec["id"], "ok": True})
    except Exception as exc:  # recorded, not fatal
        res = {"id": rec["id"], "ok": False, "error": f"{type(exc).__name__}: {exc}"}
    res["elapsed_s"] = round(time.time() - t0, 1)
    return res


def _ref_one(args: Any) -> Dict[str, Any]:
    from dimer_search_v2 import refine_reference

    syms, r = args
    t0 = time.time()
    try:
        out = refine_reference(syms, r, _CALC)
    except Exception as exc:  # keep the unrefined result
        out = dict(r)
        out["ref_error"] = f"{type(exc).__name__}: {exc}"
    out["ref_elapsed_s"] = round(time.time() - t0, 1)
    return out


def run_sevenn_ref(workers: int) -> None:
    """Post-pass: monomer-reference correction for every SevenNet dimer (see refine_reference)."""
    data = _load_out()
    with open(GEOMS_PATH, encoding="utf-8") as fh:
        syms_by_id = {g["id"]: g["syms"] for g in json.load(fh)["records"]}
    todo = [(syms_by_id[rid], e[SEVENN]) for rid, e in data["records"].items()
            if e.get(SEVENN, {}).get("dimer_pos") is not None and "de_dimer_unref" not in e[SEVENN]]
    todo.sort(key=lambda t: -len(t[0]))
    print(f"[{SEVENN} reference pass] {len(todo)} dimers ({workers} workers)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_sevenn, initargs=(workers,)) as pool:
        futs = [pool.submit(_ref_one, t) for t in todo]
        for k, fut in enumerate(as_completed(futs), start=1):
            r = fut.result()
            data["records"][r["id"]][SEVENN] = r
            print(f"  [{k}/{len(todo)}] {r['id']:14s} {r.get('de_dimer_unref')} -> {r.get('de_dimer')} "
                  f"(ref -{r.get('mono_ref_lowered_kcal')}) {time.time() - t0:.0f}s", flush=True)
            if k % 20 == 0:
                _save_out(data)
    _save_out(data)
    print(f"Saved reference-corrected {SEVENN} dimers to {OUT_PATH}", flush=True)


def run_sevenn(ids: Optional[List[str]], workers: int) -> None:
    with open(GEOMS_PATH, encoding="utf-8") as fh:
        geoms = json.load(fh)["records"]
    if ids:
        geoms = [g for g in geoms if g["id"] in set(ids)]
    done: Dict[str, Dict[str, Any]] = {}
    if os.path.exists(CKPT_PATH) and not ids:
        with open(CKPT_PATH, encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    r = json.loads(line)
                    done[r["id"]] = r
    pending = [g for g in geoms if g["id"] not in done]
    # largest first so the long jobs do not trail at the end
    pending.sort(key=lambda g: -len(g["syms"]))
    print(f"[{SEVENN} dimer v2] {len(pending)} pending / {len(geoms)} ({workers} workers)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_sevenn, initargs=(workers,)) as pool, \
            open(CKPT_PATH, "a", encoding="utf-8") as ck:
        futs = {pool.submit(_sevenn_one, g): g["id"] for g in pending}
        for k, fut in enumerate(as_completed(futs), start=1):
            r = fut.result()
            done[r["id"]] = r
            ck.write(json.dumps(r, ensure_ascii=False) + "\n")
            ck.flush()
            print(f"  [{k}/{len(pending)}] {r['id']:14s} ok={r['ok']} dE={r.get('de_dimer')} pose={r.get('best_pose')} "
                  f"{r['elapsed_s']}s total={time.time() - t0:.0f}s", flush=True)
    data = _load_out()
    for rid, r in done.items():
        entry = data["records"].setdefault(rid, {})
        entry[SEVENN] = r
    _save_out(data)
    print(f"Saved {len(done)} {SEVENN} dimer records to {OUT_PATH}", flush=True)


def _sp(calc: Any, syms: List[str], pos: List[List[float]], set_spin_charge: bool) -> float:
    from ase import Atoms

    at = Atoms(symbols=syms, positions=np.asarray(pos, dtype=float))
    if set_spin_charge:
        at.info["charge"] = 0
        at.info["spin"] = 2 if int(np.sum(at.get_atomic_numbers())) % 2 == 1 else 1
    at.calc = calc
    return float(at.get_potential_energy())


def _eval_models(calcs: Dict[str, Any], spin: Dict[str, bool], ids: Optional[List[str]] = None) -> None:
    data = _load_out()
    with open(GEOMS_PATH, encoding="utf-8") as fh:
        syms_by_id = {g["id"]: g["syms"] for g in json.load(fh)["records"]}
    t0 = time.time()
    for k, (rid, entry) in enumerate(data["records"].items(), start=1):
        if ids and rid not in ids:
            continue
        s7 = entry.get(SEVENN) or {}
        if not s7.get("ok") or s7.get("dimer_pos") is None:
            continue
        syms = syms_by_id[rid]
        for name, calc in calcs.items():
            try:
                # interaction energy at the SevenNet dimer geometry (halves frozen) + the SevenNet
                # deformation energy: a single point on another model's monomer minimum would count
                # the PES mismatch between models as binding (In(thd)3: ORB-v3 -131 vs SevenNet-0 0)
                n = len(syms)
                d_pos = np.asarray(s7["dimer_pos"], dtype=float)
                e_d = _sp(calc, syms + syms, d_pos, spin[name])
                e_a = _sp(calc, syms, d_pos[:n], spin[name])
                e_b = _sp(calc, syms, d_pos[n:], spin[name])
                e_int = (e_d - e_a - e_b) * EV_TO_KCAL
                entry[name] = {"de_dimer": round(e_int + float(s7.get("e_def_kcal") or 0.0), 3),
                               "e_int_kcal": round(e_int, 3)}
            except Exception as exc:
                entry[name] = {"de_dimer": None, "error": str(exc)[:200]}
        if k % 25 == 0:
            print(f"  {k}/{len(data['records'])} {time.time() - t0:.0f}s", flush=True)
    _save_out(data)
    print(f"Saved {list(calcs)} dimer single points to {OUT_PATH}", flush=True)


def run_eval_mace(ids: Optional[List[str]] = None) -> None:
    from mace.calculators import mace_mp, mace_omol

    calcs = {"MACE-OMol": mace_omol(model="extra_large", device="cpu", default_dtype="float32"),
             "MACE-MP-0": mace_mp(model="small", device="cpu", default_dtype="float32")}
    _eval_models(calcs, {"MACE-OMol": True, "MACE-MP-0": False}, ids)


def run_eval_orb(ids: Optional[List[str]] = None) -> None:
    from orb_models.forcefield import pretrained
    from orb_models.forcefield.calculator import ORBCalculator

    # same model as run_umlip_ensemble_198.run_eval_orb (ORB-v3-omol)
    loader = pretrained.orb_v3_conservative_omol if hasattr(pretrained, "orb_v3_conservative_omol") else pretrained.orb_v3_direct_omol
    orbff = loader(device="cpu", precision="float32-high", compile=False)
    _eval_models({"ORB-v3-omol": ORBCalculator(orbff, device="cpu")}, {"ORB-v3-omol": True}, ids)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mode", choices=["sevenn", "sevenn-ref", "eval-mace", "eval-orb"], required=True)
    ap.add_argument("--ids", nargs="*", default=None)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    if args.mode == "sevenn":
        run_sevenn(args.ids, args.workers)
    elif args.mode == "sevenn-ref":
        run_sevenn_ref(args.workers)
    elif args.mode == "eval-mace":
        run_eval_mace(args.ids)
    else:
        run_eval_orb(args.ids)


if __name__ == "__main__":
    main()
