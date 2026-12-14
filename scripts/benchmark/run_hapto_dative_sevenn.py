"""SevenNet-0 re-evaluation of every DB record whose SMILES carries dative pi-ligands (eta3-eta6).

The Cp / pyrrolyl / diene / arene / DMPD / TMM / COD / cyclopropenyl complexes moved from the eta1
sigma-bond SMILES to RDKit dative-bond notation (docs/HAPTICITY_MIGRATION.md). Their SevenNet-0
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
"""
from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Any, Dict, List

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mlip  # noqa: E402

OUT_JSON = mlip.data_path("hapto_dative_sevenn.json")  # computed with the active MLIP (mlip.make_calculator)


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


def main() -> None:
    import run_db_explorer_missing_74_sevenn as bf

    t0 = time.time()
    recs = dative_records()
    print(f"{len(recs)} dative pi-ligand records", flush=True)
    by_id = {r["id"]: r for r in recs}
    results: Dict[str, Dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=6, initializer=bf._init_worker) as pool:
        futs = {pool.submit(bf._eval_one, (r["id"], r["name"], r["element"], r["smiles"])): r["id"] for r in recs}
        for k, fut in enumerate(as_completed(futs), 1):
            rid = futs[fut]
            try:
                res = fut.result()
            except Exception as exc:  # noqa: BLE001
                res = {"id": rid, "smiles": by_id[rid]["smiles"], "ok": False, "error": str(exc)}
            res["secondary_ids"] = by_id[rid]["secondary_ids"]
            results[rid] = res
            print(f"[{k}/{len(recs)}] {rid} ok={res.get('ok')} BDE={res.get('bde_min_kcal_mol')} "
                  f"dEdim={res.get('delta_e_dimer_kcal_mol')} {time.time() - t0:.0f}s", flush=True)
    ordered = [results[r["id"]] for r in recs]
    payload = {
        "metadata": {
            "description": "SevenNet-0 re-evaluation of dative-bond (eta3-eta6) pi-ligand SMILES; overrides eta1-era values",
            "migration_plan": "docs/HAPTICITY_MIGRATION.md",
            "total": len(ordered),
            "failed": sum(1 for r in ordered if not r.get("ok")),
            "elapsed_s": round(time.time() - t0, 1),
        },
        "records": ordered,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=1, ensure_ascii=False)
    print(f"saved {len(ordered)} records to {OUT_JSON}")


if __name__ == "__main__":
    main()
