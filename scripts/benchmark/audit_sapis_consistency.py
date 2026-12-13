"""Audit whether every DB record's SAPIS score and verdict come from one logic.

Read-only. Compares, for every 4-uMLIP ensemble record (database/mlip/<tag>/derived/umlip_ensemble_198.json):
  * the verdict shown in the built DB Explorer (index.html payload, ``sapis_pass``),
  * the verdict implied by the ensemble median (``sapis_median <= 4.0`` plus coordination gate),
  * the scoring branch used for the 160-molecule benchmark (full SevenNet physics vs. none),
  * inputs that differ by source set (base_sa, V_min, gate application),
and recomputes the 160-set headline metrics under each uniform logic.

Usage (repo root):  python scripts/benchmark/audit_sapis_consistency.py [out.json]
"""

from __future__ import annotations

import collections
import json
import os
import sys
from typing import Any, Callable, Dict, List

BENCH_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(BENCH_DIR))
sys.path.insert(0, BENCH_DIR)

from rdkit import RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")
import mlip  # noqa: E402
from element_physics import compute_intrinsic_topology, universal_vbur_lower_bound  # noqa: E402
from tmc_sa_scorer import (  # noqa: E402
    compute_chemical_coord_descriptors,
    compute_ensemble_sapis_metrics,
    compute_tmc_sa_score,
    evaluate_coord_chem_gate,
)

THRESH = 4.0


def _load(rel: str) -> Any:
    with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as fh:
        return json.load(fh)


def _explorer_records() -> List[Dict[str, Any]]:
    with open(os.path.join(ROOT, "index.html"), "r", encoding="utf-8") as fh:
        html = fh.read()
    i = html.find('{"svgs":')
    j = html.find("</script>", i)
    return json.loads(html[i:j].replace("<\\/", "</"))["records"]


def _gate_ok(reasons: List[str]) -> bool:
    # 'sa_gt_4' duplicates the score threshold; only structural rules count as the gate here.
    return not [g for g in reasons if g != "sa_gt_4"]


def main() -> None:
    ens = _load(mlip.derived_path("umlip_ensemble_198.json"))["records"]
    geo = {g["id"]: g for g in _load(mlip.derived_path("ensemble_geoms_198.json"))["records"]}
    uni = _load(mlip.derived_path("benchmark_unified_latest_160.json"))["records"]
    exp = _explorer_records()
    exp_by_any: Dict[str, Dict[str, Any]] = {}
    for r in exp:
        exp_by_any[r["id"]] = r
        for sid in r.get("secondary_ids") or []:
            exp_by_any.setdefault(sid, r)

    rows = []
    for eid, e in ens.items():
        g = geo[eid]
        smi = g["smiles"]
        rep = compute_ensemble_sapis_metrics(
            base_sa=float(g["base_sa"]), vbur_val=float(g["vbur_val"]), v_min=float(g["v_min"]),
            is_coord_center=bool(g.get("is_coord_center", True)), model_metrics=e["per_model_metrics"],
            is_d_block=bool(g.get("is_d_block")), chi_pauling=float(g.get("chi_pauling", 2.0)),
            center_h=int(g.get("center_h", 0)),
        )["sapis_median"]
        topo = compute_intrinsic_topology(smi)
        gate = evaluate_coord_chem_gate(smi, float(g["base_sa"]), compute_chemical_coord_descriptors(smi), topo, include_design2=True)
        ex = exp_by_any.get(eid)
        rows.append({
            "id": eid, "name": e["name"], "source_set": e["source_set"],
            "explorer_pass": ex.get("sapis_pass") if ex else None,
            "explorer_score": ex.get("sapis_score") if ex else None,
            "explorer_tmc_phys": ex.get("tmc_sa_phys") if ex else None,
            "ens_median": e["sapis_median"], "ens_repro_ok": abs(rep - e["sapis_median"]) < 0.01,
            "ens_pass_with_uniform_gate": e["sapis_median"] <= THRESH and _gate_ok(gate["reasons"]),
            "v_min_used": g["v_min"], "v_min_uniform": universal_vbur_lower_bound(int(topo["pi_hapticity_index"])),
            "gate_stored_in_ensemble_input": g.get("gate_reasons") or [], "gate_uniform": gate["reasons"],
        })

    # 160-set: which scoring branch each record used
    branch = collections.Counter()
    for r in uni:
        full = compute_tmc_sa_score(r["ligand_sa"], r["vbur_percent"], r["v_min_adaptive"], True,
                                    bde_val=r["bde_min_kcal_mol"], ecoh_val=r["e_coh_ev_per_atom"],
                                    ddim_val=r["delta_e_dimer_kcal_mol"])
        nophys = compute_tmc_sa_score(r["ligand_sa"], r["vbur_percent"], r["v_min_adaptive"], True)
        s = r["tmc_sa_v2"]
        tag = "full_sevenn_physics" if abs(full - s) < 0.02 else ("no_physics_penalty" if abs(nophys - s) < 0.02 else "base_sa_swapped")
        branch[f"{r['group']} | {tag}"] += 1

    def metrics(passf: Callable[[Dict[str, Any]], bool]) -> Dict[str, str]:
        prec = [r for r in uni if r["target_type"] == "Precursor"]
        groups = {
            "precursors": prec,
            "audited_27": [r for r in prec if r["group"].startswith("Audited")],
            "expanded_75": [r for r in prec if r["group"].startswith("Expanded")],
            "inhibitors": [r for r in uni if r["target_type"] == "Inhibitor"],
        }
        out = {k: f"{sum(passf(r) for r in v)}/{len(v)}" for k, v in groups.items()}
        neg = [r for r in uni if r["label"] == 0]
        out["negatives_TN"] = f"{len(neg) - sum(passf(r) for r in neg)}/{len(neg)}"
        return out

    headline = {
        "stored_mixed_logic": metrics(lambda r: bool(r["unified_pass"])),
        "uniform_sevenn_full": metrics(lambda r: compute_tmc_sa_score(
            r["ligand_sa"], r["vbur_percent"], r["v_min_adaptive"], True, bde_val=r["bde_min_kcal_mol"],
            ecoh_val=r["e_coh_ev_per_atom"], ddim_val=r["delta_e_dimer_kcal_mol"]) <= THRESH and _gate_ok(r["gate_reasons"])),
        "uniform_ensemble_median": metrics(lambda r: ens[r["id"]]["sapis_median"] <= THRESH and _gate_ok(r["gate_reasons"])),
    }

    matched = [r for r in rows if r["explorer_pass"] is not None]
    disagree = collections.Counter(
        (r["source_set"], "explorer_PASS/ensemble_FAIL" if r["explorer_pass"] else "explorer_FAIL/ensemble_PASS")
        for r in matched if bool(r["explorer_pass"]) != r["ens_pass_with_uniform_gate"]
    )
    ens_ids = set(ens)
    no_ens = [
        (r["id"], r["name"]) for r in exp
        if r.get("smiles") and r["db_type"] not in ("reagent", "reaction")
        and r["id"] not in ens_ids and not (set(r.get("secondary_ids") or []) & ens_ids)
    ]
    summary = {
        "n_explorer": len(exp), "n_ensemble": len(ens),
        "ensemble_reproducible": f"{sum(r['ens_repro_ok'] for r in rows)}/{len(rows)}",
        "explorer_vs_ensemble_disagreements": {f"{a} | {b}": v for (a, b), v in sorted(disagree.items())},
        "n_disagree": sum(disagree.values()), "n_matched": len(matched),
        "v_min_nonuniform": sum(1 for r in rows if r["v_min_used"] != r["v_min_uniform"]),
        "gate_not_applied_but_would_fire": [
            (r["id"], r["name"], r["source_set"], r["gate_uniform"]) for r in rows
            if not r["gate_stored_in_ensemble_input"] and not _gate_ok(r["gate_uniform"]) and r["source_set"] != "unified_160"
        ],
        "explorer_records_without_ensemble": no_ens,
        "unified160_scoring_branch": dict(sorted(branch.items())),
        "unified160_headline_by_logic": headline,
    }
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w", encoding="utf-8") as fh:
            json.dump({"summary": summary, "rows": rows}, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
