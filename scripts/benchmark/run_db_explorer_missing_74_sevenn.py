"""
Compute SevenNet-0 3D LBFGS + BDE_min + %V_bur^D2 + Void-Vector-Aligned Tiered
Delta E_dimer for all 74 previously uncomputed SMILES-bearing precursors in
DB Explorer (EXT-ALD-033 .. EXT-ALD-205), achieving 100% (253/253) 3D uMLIP
coverage across all SMILES-bearing precursors and inhibitors in DB Explorer.

Uses 6 parallel CPU workers with per-molecule incremental JSONL checkpointing.
Output: database/external/db_explorer_backfill_74_sevenn.json
"""
from __future__ import annotations

import json
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Any, Dict, List, Tuple

import numpy as np
import torch
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import mlip  # noqa: E402

OUT_JSON = mlip.data_path("features_db_backfill_74.json")
CKPT_PATH = mlip.data_path("_db_backfill_74_ckpt.jsonl")  # per-MLIP: never reuse another model's cache

_WORKER_CALC = None
_WORKER_BR = None


def _init_worker() -> None:
    global _WORKER_CALC, _WORKER_BR
    torch.set_num_threads(2)
    from BRSAScore import SAScorer

    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.3)  # 2 GPU workers, 0.6 / 2 each (CLAUDE.md)
    _WORKER_CALC = mlip.make_calculator()
    _WORKER_BR = SAScorer()


def _eval_one(task: Tuple[str, str, str, str]) -> Dict[str, Any]:
    global _WORKER_CALC, _WORKER_BR
    rid, name, elem, smi = task
    t0 = time.time()

    from element_physics import (
        calc_design2_steric_electronic_metrics,
        compute_coordination_state,
        compute_refined_pi_hapticity,
        compute_stat_mech_tdelta_s_dimer,
        find_central_atom_intrinsic,
    )
    from run_phase2_sevenn_features import compute_precursor_physical_features, relax_provenance_fields
    from tmc_sa_scorer import compute_ligand_sa

    mol_nh = Chem.MolFromSmiles(smi)
    if mol_nh is None:
        return {"id": rid, "name": name, "smiles": smi, "ok": False, "error": "invalid_smiles"}

    fallback_fields: List[str] = []
    try:
        br_val = round(float(_WORKER_BR.calculateScore(smi)[0]), 2)
    except Exception:
        br_val = 6.0
        fallback_fields.append("br_sascore")
    try:
        t1_val = round(float(compute_ligand_sa(smi, sa_val=br_val, br_val=br_val, br_scorer=_WORKER_BR)), 2)
    except Exception:
        t1_val = br_val

    try:
        p_data = compute_precursor_physical_features(smi, _WORKER_CALC, frag_cache={}, return_coords=True)
        if p_data is None:
            return {"id": rid, "name": name, "smiles": smi, "ok": False, "error": "p_data_none"}
    except Exception as exc:
        return {"id": rid, "name": name, "smiles": smi, "ok": False, "error": f"7net_exc: {exc}"}

    c_idx_nh, c_sym, _c_z = find_central_atom_intrinsic(mol_nh)
    pi_h = compute_refined_pi_hapticity(mol_nh, c_idx_nh)
    cstate = compute_coordination_state(mol_nh, c_idx_nh, pi_hapticity=pi_h)
    d2 = calc_design2_steric_electronic_metrics(
        p_data["mol_relaxed"],
        p_data["pos_aligned"],
        p_data["symbols"],
        int(p_data["center_idx"]),
        radius_d2_ang=float(cstate["r_probe_d2_ang"]),
        grid_step_ang=0.28,
    )
    td_s = float(compute_stat_mech_tdelta_s_dimer(p_data["pos_aligned"], p_data["symbols"], temperature_k=373.15))
    de_dim = float(p_data["delta_e_dimer_kcal_mol"])
    dg_dim = round(de_dim + td_s, 2)

    return {
        "id": rid,
        "name": name,
        "element": elem or c_sym,
        "center_atom": c_sym,
        "smiles": smi,
        "formula": rdMolDescriptors.CalcMolFormula(mol_nh),
        "ok": True,
        "is_fallback": bool(p_data.get("is_fallback", False)) or bool(fallback_fields),
        "fallback_fields": fallback_fields + list(p_data.get("fallback_fields", [])),
        "br_sascore": br_val,
        "track1_ligand_sa": t1_val,
        "bde_min_kcal_mol": float(p_data["bde_min"]),
        "e_coh_ev_per_atom": float(p_data["e_coh"]),
        "vbur_percent": float(p_data["vbur_percent"]),
        "vbur_d2_percent": float(d2["vbur_d2_percent"]),
        "void_cone_deg": float(d2["void_cone_deg"]),
        "delta_e_dimer_kcal_mol": de_dim,
        "td_s_dimer_373_kcal_mol": round(td_s, 2),
        "delta_g_dimer_373_kcal_mol": dg_dim,
        "dimer_tier": str(p_data.get("dimer_tier", "")),
        "dimer_best_pose": str(p_data.get("dimer_best_pose", "")),
        "elapsed_s": round(time.time() - t0, 1),
        **relax_provenance_fields(p_data),
    }


def main() -> None:
    t_start = time.time()
    html_path = os.path.join(PROJECT_ROOT, "index.html")
    with open(html_path, "r", encoding="utf-8") as fh:
        html = fh.read()
    m = re.search(r'<script[^>]*id="db-explorer-payload"[^>]*>([\s\S]*?)</script>', html)
    assert m is not None, "db-explorer-payload not found in index.html"
    recs = json.loads(m.group(1).replace("<\\/", "</"))["records"]

    tasks: List[Tuple[str, str, str, str]] = []
    ref_path = mlip.data_path("features_db_backfill_74.json", "7net-0")
    if mlip.ACTIVE != "7net-0" and os.path.exists(ref_path):
        # index.html already carries the 7net-0 backfill, so recompute exactly that molecule set,
        # with the SMILES the DB explorer holds now (corrected SMILES included)
        with open(ref_path, "r", encoding="utf-8") as fh:
            ref = json.load(fh)
        cur_smi = {str(r["id"]): (r.get("smiles") or "").strip() for r in recs}
        for r in ref["records"] + ref.get("failed", []):
            smi = cur_smi.get(str(r["id"])) or str(r["smiles"])
            tasks.append((str(r["id"]), str(r["name"]), str(r.get("element", "")), smi))
        recs = []
    for r in recs:
        if r.get("db_type") in ("reaction", "reagent", "negative"):
            continue
        smi = (r.get("smiles") or "").strip()
        if r.get("bde_min") is None and smi:
            tasks.append((str(r["id"]), str(r["name"]), str(r.get("element", "")), smi))

    from run_phase2_sevenn_features import relax_is_current

    # a checkpoint line is reused only if it was relaxed from the current start geometry and settings of its SMILES
    task_smiles = {t[0]: t[3] for t in tasks}
    results_by_id: Dict[str, Dict[str, Any]] = {}
    if os.path.exists(CKPT_PATH):
        with open(CKPT_PATH, "r", encoding="utf-8") as cf:
            for line in cf:
                line = line.strip()
                if not line:
                    continue
                try:
                    obj = json.loads(line)
                    if (obj.get("ok") and obj.get("relax_smiles") == task_smiles.get(str(obj["id"]))
                            and relax_is_current(obj)):
                        results_by_id[str(obj["id"])] = obj
                except Exception:
                    pass

    pending = [t for t in tasks if t[0] not in results_by_id]
    n_workers = 2 if torch.cuda.is_available() else 6  # each worker holds its own model copy on the GPU
    print(f"Computing {mlip.label()} 3D + Tiered Dimer for {len(pending)}/{len(tasks)} missing DB Explorer precursors ({n_workers} workers, {len(results_by_id)} cached)...", flush=True)

    done_cnt = len(results_by_id)
    if pending:
        with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker) as pool:
            futs = {pool.submit(_eval_one, t): t for t in pending}
            with open(CKPT_PATH, "a", encoding="utf-8") as ckpt_fh:
                for fut in as_completed(futs):
                    t_orig = futs[fut]
                    try:
                        res = fut.result()
                    except Exception as exc:
                        res = {"id": t_orig[0], "name": t_orig[1], "smiles": t_orig[3], "ok": False, "error": str(exc)}
                    results_by_id[res["id"]] = res
                    ckpt_fh.write(json.dumps(res, ensure_ascii=False) + "\n")
                    ckpt_fh.flush()
                    done_cnt += 1
                    if done_cnt % 10 == 0 or done_cnt == len(tasks):
                        print(
                            f"  [{done_cnt:2d}/{len(tasks)}] {res['id']:12s} {res.get('name','')[:18]:18s} | "
                            f"ok={res['ok']} | BDE={res.get('bde_min_kcal_mol')} | dEdim={res.get('delta_e_dimer_kcal_mol')} | "
                            f"{time.time() - t_start:.1f}s",
                            flush=True,
                        )

    ordered = [results_by_id[t[0]] for t in tasks if t[0] in results_by_id and results_by_id[t[0]].get("ok")]
    failed = [results_by_id[t[0]] for t in tasks if t[0] in results_by_id and not results_by_id[t[0]].get("ok")]
    payload = {
        "metadata": {
            "mlip": mlip.ACTIVE,
            "description": f"{mlip.label()} 3D LBFGS + BDE_min + %V_bur^D2 + Void-Aligned Tiered Dimer backfill for all 74 remaining SMILES-bearing precursors in DB Explorer",
            "total_requested": len(tasks),
            "total_succeeded": len(ordered),
            "total_failed": len(failed),
            "total_elapsed_s": round(time.time() - t_start, 1),
        },
        "records": ordered,
        "failed": failed,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False)
    print(f"\nSaved {len(ordered)}/{len(tasks)} backfill SevenNet-0 records to {OUT_JSON} (failed={len(failed)})")


if __name__ == "__main__":
    main()
