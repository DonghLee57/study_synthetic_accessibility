"""Single source of truth for every dataset size quoted in the report.

The report mixes several populations (raw catalog, canonical DB, 3D ensemble, classification
set, expansion sets). Each one gets a fixed tier code here, its size is computed from the
database files, and the storyline tab renders the table from this module. Text elsewhere in
the report should name the tier (e.g. "U 295종") instead of a bare number.

Run ``python scripts/benchmark/dataset_tiers.py`` from the repo root to print the tiers and
check ``index.html`` for known stale population numbers.
"""

from __future__ import annotations

import json
import os
import re
import sys
from collections import Counter
from typing import Any, Dict, List, Tuple

ENSEMBLE_PATH = os.path.join("database", "external", "umlip_ensemble_198.json")
PATENT_PATH = os.path.join("database", "external", "patent_lit_expansion_candidates.json")
ZENODO_PATH = os.path.join("database", "external", "zenodo_2026_external_validation.json")
TIERED_DIMER_PATH = os.path.join("database", "external", "tiered_dimer_reeval_summary.json")

# Population numbers that no longer describe any current tier, with what replaced them.
# Checked against the rendered report by check_report().
STALE_PATTERNS: List[Tuple[str, str]] = [
    (r"(?<![\d.])38종", "특허·문헌 확장은 P 49종(프리커서 39 + 인히비터 10)"),
    (r"신규 38", "특허·문헌 확장은 P 49종"),
    (r"\+28종", "특허·문헌 확장 프리커서는 39종"),
    (r"221 3D-evaluated", "3D 앙상블은 U 295종"),
    (r"(?<![\d.])286 정준", "정준 DB는 C 334종"),
    (r"정준 DB\(?C? ?304종", "정준 DB는 C 334종 (확장 대조군 30종 편입 후)"),
    (r"4-uMLIP|4종 u?MLIP 앙상블", "용어 사전: uMLIP 앙상블 (docs/TERMINOLOGY_DICTIONARY.md)"),
]


def _load(path: str) -> Any:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def compute_dataset_tiers(shared_ctx: Dict[str, Any]) -> Dict[str, Any]:
    """Compute tier sizes from the DB files plus the builders' shared context.

    ``shared_ctx`` must come from ``build_main_report_sections()`` followed by
    ``build_db_explorer_and_sankey()`` (which adds ``db_explorer_meta``).
    """
    u = shared_ctx["_u_ds"]
    n_prec_cat = len(shared_ctx["expanded_prec_db"])
    n_reag, n_rxn = len(shared_ctx["bb_db"]), len(shared_ctx["rxn_db"])
    n_prec_eval, n_inh, n_neg = int(u["precursors_total"]), int(u["inhibitors_total"]), int(u["negative_controls_total"])
    base = {"prec": n_prec_cat, "inh": n_inh, "neg": n_neg, "reag": n_reag, "rxn": n_rxn}
    base["total"] = sum(base.values())

    pat = _load(PATENT_PATH)["summary"]
    patent = {"total": int(pat["n_total"]), "prec": int(pat["n_precursors"]), "inh": int(pat["n_inhibitors"])}

    zen = _load(ZENODO_PATH)
    hyg = zen["hygiene_audit"]
    ens = _load(ENSEMBLE_PATH)["records"]
    by_set = Counter(v.get("source_set") for v in ens.values())
    zenodo = {"raw": int(hyg["raw_records"]), "clean": int(hyg["strict_clean_single_fragment_neutral"]),
              "oos": int(hyg["unseen_outside_209_db"]), "curated": int(by_set.get("zenodo_2026_12", 0))}

    meta = shared_ctx.get("db_explorer_meta", {})
    canon = {"total": int(meta.get("n_unique_entities", 0)), "by_type": meta.get("by_type", {}),
             "smiles_prec_inhib": int(meta.get("smiles_prec_inhib", 0)),
             "merged_dual": int(meta.get("n_merged_dual_role_reagents", 0)),
             "merged_alias": int(meta.get("n_merged_notation_aliases", 0)),
             "merged_al": int(meta.get("n_backfilled_atomiclimits", 0))}

    n_ens = len(ens)
    ens_inh = n_inh + patent["inh"]
    ensemble = {"total": n_ens, "eval": int(by_set.get("unified_160", 0)), "backfill": int(by_set.get("db_explorer_74", 0)),
                "patent": int(by_set.get("patent_38", 0)), "zenodo": int(by_set.get("zenodo_2026_12", 0)),
                "inh": ens_inh, "neg": n_neg, "prec": n_ens - ens_inh - n_neg}

    evalset = {"total": int(u["total_molecules"]), "pos": int(u["positive_total"]), "prec": n_prec_eval,
               "prec_core": int(u["audited_precursors"]), "prec_exp": int(u["expanded_precursors"]),
               "inh": n_inh, "neg": n_neg}

    td = _load(TIERED_DIMER_PATH)
    snapshots = {"tiered_dimer": int(td["total_molecules"]), "tier1": int(td["tier1_count"]), "tier2": int(td["tier2_count"])}

    return {"base": base, "patent": patent, "zenodo": zenodo,
            "raw_total": base["total"] + patent["total"] + zenodo["curated"],
            "canon": canon, "ensemble": ensemble, "eval": evalset, "snapshots": snapshots}


def build_dataset_tiers_html(t: Dict[str, Any]) -> str:
    """Render the tier table that every other dataset number in the report refers to."""
    b, p, z, c, e, v, s = t["base"], t["patent"], t["zenodo"], t["canon"], t["ensemble"], t["eval"], t["snapshots"]
    bt = c["by_type"]
    canon_mix = (f"프리커서 {bt.get('precursor', 0) + bt.get('expanded', 0)} (핵심 {bt.get('precursor', 0)} + 확장 {bt.get('expanded', 0)}) "
                 f"+ 특허·문헌 {bt.get('patent_expansion', 0)} + 인히비터 {bt.get('inhibitor', 0)} + 시약 {bt.get('reagent', 0)} "
                 f"+ 반응 {bt.get('reaction', 0)} + 대조군 {bt.get('negative', 0)}")
    rows = [
        ("R", "원본 수집", t["raw_total"],
         f"기본 카탈로그 {b['total']}건(프리커서 {b['prec']} + 인히비터 {b['inh']} + 대조군 {b['neg']} + 시약 {b['reag']} + 반응 {b['rxn']}) "
         f"+ 특허·문헌 확장 P {p['total']} + Zenodo 선별 {z['curated']}",
         "수집 단계 합계. 중복이 남아 있어 성능 집계에 쓰지 않습니다."),
        ("C", "정준 DB (중복 제거)", c["total"],
         f"{canon_mix}. 병합: 이중역할 시약 {c['merged_dual']}, 표기 이형 {c['merged_alias']}, AtomicLimits {c['merged_al']}",
         "DB 탐색 탭의 전체 목록. 기본 카탈로그 합계와 숫자가 같지만 다른 집합입니다."),
        ("S", "SMILES 보유 프리커서·인히비터", c["smiles_prec_inhib"],
         "C 중 SMILES가 있는 프리커서·인히비터 전체",
         "3D 계산 대상 모집단. U가 전수 포함합니다."),
        ("U", "3D uMLIP 앙상블", e["total"],
         f"E {e['eval']} + DB 역충전 {e['backfill']} + P {e['patent']} + Zenodo {e['zenodo']} "
         f"(프리커서 {e['prec']} · 인히비터 {e['inh']} · 대조군 {e['neg']})",
         "결정 공간 그림, v2/v3 균형 정확도, 재분배 지표(Module 9)의 모집단"),
        ("E", "통합 분류 평가셋", v["total"],
         f"양성 {v['pos']} = 프리커서 {v['prec']}(핵심 {v['prec_core']} + 확장 {v['prec_exp']}) + 인히비터 {v['inh']}; 대조군 {v['neg']}",
         "TPR·TNR·AUROC, CV-5·LOFMO 등 분류 성능의 기본 모집단"),
        ("P", "특허·문헌 확장", p["total"],
         f"프리커서 {p['prec']} + 인히비터 {p['inh']}",
         "Section 06 확장 스크리닝. U에 포함됩니다."),
        ("Z", "Zenodo 2026 외부 검증", z["oos"],
         f"원본 {z['raw']}건 → 정제 단일 중성 분자 {z['clean']} → 기존 DB 밖 {z['oos']}; 그중 선별 {z['curated']}종은 U에 포함",
         "Module 7 Track 1 외삽 검증 (양성만 있어 판별력 검증이 아님)"),
    ]
    body = "".join(
        f"<tr><td style='text-align:center;'><code style='font-weight:800;'>{code}</code></td><td><strong>{name}</strong></td>"
        f"<td style='text-align:center;'><strong>{n}</strong></td><td>{comp}</td><td>{use}</td></tr>"
        for code, name, n, comp, use in rows)
    snap = (f"<li><strong>{s['tiered_dimer']}종</strong> = E {v['total']} + P {p['total']}: 계층형 이합체 재평가(Tier 1 {s['tier1']} / Tier 2 {s['tier2']})와 "
            f"Vanilla vs SAPIENS 비교 그림. 역충전 {e['backfill']}종과 Zenodo {z['curated']}종 추가 전에 계산했습니다.</li>"
            "<li><strong>218종</strong>: 리간드 분해 통계 그림(2026-12-02 생성). 생성 스크립트가 저장소에 없어 현재 C 기준으로 다시 만들어야 합니다.</li>")
    return f"""
          <div style="overflow-x:auto; margin-top:12px;">
            <table class="report-table" style="font-size:0.81rem;">
              <thead>
                <tr style="background:#f1f5f9;">
                  <th style="width:6%; text-align:center;">코드</th>
                  <th style="width:17%;">데이터셋</th>
                  <th style="width:8%; text-align:center;">규모</th>
                  <th style="width:41%;">구성 (DB 파일에서 자동 집계)</th>
                  <th style="width:28%;">리포트에서 쓰이는 곳</th>
                </tr>
              </thead>
              <tbody>{body}</tbody>
            </table>
          </div>
          <div style="margin-top:10px; background:#fffbeb; border:1px solid #fde68a; border-left:4px solid #d97706; border-radius:8px; padding:10px 14px; font-size:0.8rem; color:#334155; line-height:1.6;">
            <div style="font-weight:800; color:#92400e; margin-bottom:4px;">이전 시점 스냅샷 (현재 계층과 다른 모집단)</div>
            <ul style="margin:0; padding-left:18px;">{snap}</ul>
          </div>"""


def check_report(path: str = "index.html") -> List[str]:
    """Return stale population mentions found in the rendered report."""
    with open(path, "r", encoding="utf-8") as fh:
        text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", fh.read()))
    issues = []
    for pat, fix in STALE_PATTERNS:
        for m in re.finditer(pat, text):
            issues.append(f"'{m.group(0)}' ({fix}): ...{text[max(0, m.start() - 50):m.end() + 20]}...")
    return issues


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, here)
    from db_explorer_section import build_db_explorer_and_sankey
    from main_report_sections import build_main_report_sections

    _, ctx = build_main_report_sections()
    build_db_explorer_and_sankey(ctx)
    print(json.dumps(compute_dataset_tiers(ctx), ensure_ascii=False, indent=1))
    found = check_report()
    print(f"stale population mentions in index.html: {len(found)}")
    for line in found:
        print("  " + line)
    sys.exit(1 if found else 0)
