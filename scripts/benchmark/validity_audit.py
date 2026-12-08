"""Evaluation-validity audit for the unified 160-molecule SAPIS benchmark.

Derives, directly from ``benchmark_unified_latest_160.json`` records, the
numbers needed to report the headline TPR/TNR honestly:

* how many negative controls are rejected by the continuous SAPIS score alone
  versus by the hand-written SMARTS/topology gate rules;
* duplicate structures inside the evaluation set (same canonical SMILES under
  two IDs) and the TPR/TNR after keeping only the first occurrence;
* the inhibitor TPR, which the precursor-only headline omits.

The gate rules (``carboxylic_acid``, ``inert_alkane``, ``poly_hydroxide``, ...)
were written with all six negative-control failure mechanisms in view, so the
gate's per-mechanism TNR is in-sample, not a leave-one-mechanism-out result.
"""

from __future__ import annotations

from typing import Any, Dict, List

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SAPIS_PASS_THRESHOLD = 4.0


def _canonical(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol is not None else smiles


def _rate(num: int, den: int) -> float:
    return round(100.0 * num / den, 1) if den else 0.0


def compute_validity_audit(records: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Return score-vs-gate, duplicate and inhibitor statistics for the unified records."""
    neg = [r for r in records if r["label"] == 0]
    n_neg = len(neg)
    score_only_tn = sum(1 for r in neg if float(r["tmc_sa_v2"]) > SAPIS_PASS_THRESHOLD)
    gate_rule_tn = sum(1 for r in neg if r.get("gate_reasons"))
    gate_only_tn = sum(
        1 for r in neg if r.get("gate_reasons") and float(r["tmc_sa_v2"]) <= SAPIS_PASS_THRESHOLD
    )

    seen: Dict[str, str] = {}
    duplicates: List[Dict[str, str]] = []
    kept: List[Dict[str, Any]] = []
    for r in records:
        key = _canonical(r["smiles"])
        if key in seen:
            duplicates.append({"id": r["id"], "name": r["name"], "duplicate_of": seen[key]})
            continue
        seen[key] = r["id"]
        kept.append(r)

    def _tp(rows: List[Dict[str, Any]]) -> int:
        return sum(1 for r in rows if r["unified_pass"])

    prec = [r for r in kept if r["target_type"] == "Precursor"]
    pos = [r for r in kept if r["label"] == 1]
    neg_k = [r for r in kept if r["label"] == 0]
    inhib_all = [r for r in records if r["target_type"] == "Inhibitor"]

    return {
        "n_neg": n_neg,
        "score_only_tn": score_only_tn,
        "score_only_tnr_pct": _rate(score_only_tn, n_neg),
        "gate_rule_tn": gate_rule_tn,
        "gate_only_tn": gate_only_tn,
        "duplicates": duplicates,
        "n_total_dedup": len(kept),
        "precursors_dedup_tp": f"{_tp(prec)}/{len(prec)}",
        "precursors_dedup_tpr_pct": _rate(_tp(prec), len(prec)),
        "positive_dedup_tp": f"{_tp(pos)}/{len(pos)}",
        "positive_dedup_tpr_pct": _rate(_tp(pos), len(pos)),
        "negative_dedup_tn": f"{len(neg_k) - _tp(neg_k)}/{len(neg_k)}",
        "inhibitors_tp": f"{_tp(inhib_all)}/{len(inhib_all)}",
        "inhibitors_tpr_pct": _rate(_tp(inhib_all), len(inhib_all)),
    }
