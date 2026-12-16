"""Active-MLIP (mlip.ACTIVE) re-evaluation of every DB record whose SMILES carries dative pi-ligands (eta3-eta6).

The Cp / pyrrolyl / diene / arene / DMPD / TMM / COD / cyclopropenyl complexes moved from the eta1
sigma-bond SMILES to RDKit dative-bond notation (docs/HAPTICITY_MIGRATION.md). Their
values in the older result files (benchmark_unified_latest_160.json, patent_expansion_sevenn_features.json,
db_explorer_backfill_74_sevenn.json) were computed on eta1 geometries, so this script recomputes them
with the same per-molecule evaluator as the 74-record backfill (``_eval_one``: face-on eta-n embedding,
LBFGS relax, whole-ligand BDE, %V_bur^D2, tiered dimer). The output overrides those values in the DB
explorer and in ``run_umlip_ensemble_198.py --mode export-geoms``.

Run from the repo root (main env), then the MACE / ORB single points and the aggregate:
    python scripts/benchmark/run_hapto_dative_sevenn.py
    python scripts/benchmark/run_umlip_ensemble_198.py --mode export-geoms
    .venv_mace/Scripts/python scripts/benchmark/run_umlip_ensemble_198.py --mode eval-mace --only-changed
    .venv_orb/Scripts/python  scripts/benchmark/run_umlip_ensemble_198.py --mode eval-orb --only-changed
    python scripts/benchmark/run_umlip_ensemble_198.py --mode aggregate

``--mode caches`` recomputes the same records in the four feature caches (features_phase2_55,
features_expanded_elements_75, features_expanded_neg_30, features_patent_expansion_49) on the dative
geometry; then rerun run_tiered_dimer_reeval.py for those ids and the analyses built on the caches.

``--ids ID ...`` recomputes only those records (both modes; in caches mode even if already patched) and
keeps the others; ``--workers`` sets the explorer-mode GPU workers (each capped at 0.6/N of the GPU).
"""
from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Any, Dict, List, Optional

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mlip  # noqa: E402

OUT_JSON = mlip.data_path("hapto_dative_sevenn.json")  # computed with the active MLIP (mlip.make_calculator)
CACHE_FILES = ("features_phase2_55.json", "features_expanded_elements_75.json",
               "features_expanded_neg_30.json", "features_patent_expansion_49.json")


def dative_records() -> List[Dict[str, Any]]:
    """DB explorer records (not reactions/reagents) whose coordination center has >= 1 dative pi-ligand."""
    from rdkit import Chem, RDLogger

    from db_explorer_section import build_db_explorer_and_sankey
    from element_physics import hapto_groups, is_coordination_center_atom
    from main_report_sections import build_main_report_sections

    RDLogger.DisableLog("rdApp.*")
    _, ctx = build_main_report_sections()
    build_db_explorer_and_sankey(ctx)
    out = []
    for rec in ctx["db_explorer_records"]:
        smi = (rec.get("smiles") or "").strip()
        if not smi or rec.get("db_type") in ("reaction", "reagent"):
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        if any(is_coordination_center_atom(a.GetSymbol(), a.GetAtomicNum()) and hapto_groups(mol, a.GetIdx())
               for a in mol.GetAtoms()):
            out.append({"id": str(rec["id"]), "name": str(rec.get("name", "")), "element": str(rec.get("element", "")),
                        "smiles": smi, "secondary_ids": list(rec.get("secondary_ids") or [])})
    return out


def _init_capped_worker(workers: int) -> None:
    import torch

    import run_db_explorer_missing_74_sevenn as bf

    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.6 / workers)  # a full GPU spills to host memory on Windows (CLAUDE.md)
    bf._init_worker()


def main(ids: Optional[List[str]] = None, workers: int = 6) -> None:
    import run_db_explorer_missing_74_sevenn as bf

    t0 = time.time()
    recs = dative_records()
    print(f"{len(recs)} dative pi-ligand records", flush=True)
    by_id = {r["id"]: r for r in recs}
    results: Dict[str, Dict[str, Any]] = {}
    elapsed_prev = 0.0
    if ids:
        with open(OUT_JSON, "r", encoding="utf-8") as fh:
            prev = json.load(fh)
        results = {r["id"]: r for r in prev["records"]}
        elapsed_prev = float(prev["metadata"].get("elapsed_s") or 0.0)
        recs_run = [r for r in recs if r["id"] in ids]
    else:
        recs_run = recs
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_capped_worker, initargs=(workers,)) as pool:
        futs = {pool.submit(bf._eval_one, (r["id"], r["name"], r["element"], r["smiles"])): r["id"] for r in recs_run}
        for k, fut in enumerate(as_completed(futs), 1):
            rid = futs[fut]
            try:
                res = fut.result()
            except Exception as exc:  # noqa: BLE001
                res = {"id": rid, "smiles": by_id[rid]["smiles"], "ok": False, "error": str(exc)}
            res["secondary_ids"] = by_id[rid]["secondary_ids"]
            results[rid] = res
            print(f"[{k}/{len(recs_run)}] {rid} ok={res.get('ok')} BDE={res.get('bde_min_kcal_mol')} "
                  f"dEdim={res.get('delta_e_dimer_kcal_mol')} {time.time() - t0:.0f}s", flush=True)
    ordered = [results[r["id"]] for r in recs]
    payload = {
        "metadata": {
            "description": f"{mlip.label()} re-evaluation of dative-bond (eta3-eta6) pi-ligand SMILES; overrides eta1-era values",
            "migration_plan": "docs/HAPTICITY_MIGRATION.md",
            "total": len(ordered),
            "failed": sum(1 for r in ordered if not r.get("ok")),
            "elapsed_s": round(elapsed_prev + time.time() - t0, 1),
        },
        "records": ordered,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=1, ensure_ascii=False)
    print(f"saved {len(ordered)} records to {OUT_JSON}")


def patch_feature_caches(ids: Optional[List[str]] = None) -> None:
    """Recompute the monomer physics of the feature-cache records that have a dative SMILES.

    The caches keep the eta1 ``smiles`` for the Phase-1 scorers; this replaces the eta1-geometry
    E_pot, E_coh, BDE, %V_bur, R_g and V_mol with values on the face-on dative geometry and records
    that SMILES as ``geometry_smiles``. The Delta E_dimer fields come from the same call; rerun
    ``run_tiered_dimer_reeval.py`` for these ids afterwards. Records already patched are skipped
    unless listed in ``ids`` (then only those are recomputed).
    """
    import torch

    from hapticity_meta import dative_smiles_by_id
    from run_patent_expansion_sevenn import design2_formation_fields
    from run_phase2_sevenn_features import compute_precursor_physical_features, relax_is_current, relax_provenance_fields

    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.6)  # a full GPU spills to host memory on Windows (CLAUDE.md)
    dative = dative_smiles_by_id()
    calc = mlip.make_calculator()
    frag_cache: Dict[Any, float] = {}
    t0 = time.time()
    for name in CACHE_FILES:
        path = mlip.data_path(name)
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        for rec in data["features"]:
            smi = dative.get(rec["id"])
            if smi is None or (rec["id"] not in ids if ids else rec.get("geometry_smiles") == smi and relax_is_current(rec)):
                continue
            p = compute_precursor_physical_features(smi, calc, frag_cache=frag_cache, return_coords=True)
            old = (rec["bde_min_kcal_mol"], rec["e_coh_ev_per_atom"], rec["vbur_percent"])
            rec.update({
                "geometry_smiles": smi,
                "is_fallback": bool(p["is_fallback"]),
                "mono_relax_steps": int(p["mono_relax_steps"]),
                "mono_fmax_ev_ang": float(p["mono_fmax_ev_ang"]),  # units: eV/A
                "dimer_init_gap_ang": float(p["dimer_init_gap_ang"]),  # units: A
                "dimer_relax_steps": int(p["dimer_relax_steps"]),
                "dimer_tier": p["dimer_tier"],
                "dimer_n_poses": p["dimer_n_poses"],
                "dimer_best_pose": p["dimer_best_pose"],
                "bde_mode": p["bde_mode"],
                "e_pot_ev": float(p["e_eq"]),  # units: eV
                "e_coh_ev_per_atom": float(p["e_coh"]),  # units: eV/atom
                "bde_min_kcal_mol": float(p["bde_min"]),  # units: kcal/mol
                "vbur_percent": float(p["vbur_percent"]),  # units: %
                "delta_e_dimer_kcal_mol": float(p["delta_e_dimer_kcal_mol"]),  # units: kcal/mol
                "delta_e_complex_kcal_mol": float(p["delta_e_complex_kcal_mol"]),  # units: kcal/mol
                "radius_of_gyration_ang": float(p["rg"]),  # units: A
                "mol_volume_ang3": float(p["vol_mol"]),  # units: A^3
                **relax_provenance_fields(p),
            })
            if "is_monomer_volatile" in rec:
                rec["is_monomer_volatile"] = bool((60.0 <= p["vbur_percent"] <= 82.0) and (p["delta_e_dimer_kcal_mol"] >= -5.0))
                rec["is_thermally_labile"] = bool(p["bde_min"] < 40.0 or p["e_coh"] < 3.0)
            if "vbur_d2_7net" in rec:
                extra = design2_formation_fields(smi, p)
                rec.update({k: v for k, v in extra.items() if k != "center_atom"})
            print(f"{name} {rec['id']}: BDE/E_coh/%Vbur {old} -> {(rec['bde_min_kcal_mol'], rec['e_coh_ev_per_atom'], rec['vbur_percent'])} "
                  f"fb={rec['is_fallback']} {time.time() - t0:.0f}s", flush=True)
            with open(path, "w", encoding="utf-8") as fh:  # after every record, so a rerun resumes
                json.dump(data, fh, indent=2, ensure_ascii=False)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--mode", choices=("explorer", "caches"), default="explorer",
                        help="explorer: DB explorer records -> hapto_dative_sevenn.json; caches: patch the feature caches")
    parser.add_argument("--ids", nargs="*", default=None, help="recompute only these ids (keep the other records)")
    parser.add_argument("--workers", type=int, default=6, help="explorer mode: GPU worker processes")
    args = parser.parse_args()
    if args.mode == "caches":
        patch_feature_caches(args.ids)
    else:
        main(args.ids, args.workers)
