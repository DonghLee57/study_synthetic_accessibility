"""Report card: which part of the 1st synthetic filter does the work (Track 1 ablation).

Numbers come from ``database/external/track1_ablation.json`` written by
``run_track1_ablation.py``; nothing here is hard-coded.
"""
from __future__ import annotations

import json
import os
from collections import Counter
from typing import Any, Dict

ABLATION_PATH = os.path.join("database", "external", "track1_ablation.json")

_FRAG_LABEL = {"C": "CH<sub>4</sub>", "FP(F)F": "PF<sub>3</sub>", "N": "NH<sub>3</sub>", "C[NH2+]C": "Me<sub>2</sub>NH<sub>2</sub><sup>+</sup>",
               "[NH4+]": "NH<sub>4</sub><sup>+</sup>", "C=C": "C<sub>2</sub>H<sub>4</sub>"}


def build_track1_ablation_html() -> str:
    if not os.path.exists(ABLATION_PATH):
        return ""
    d: Dict[str, Any] = json.load(open(ABLATION_PATH, encoding="utf-8"))
    n_pos, n_neg = d["n"]["pos"], d["n"]["neg"]
    p = d["passes"]
    gate = d["rule_gate_only_rejects"]
    flips = d["br_flips"]
    n_tiny = d["br_flips_tiny_fragment"]
    frag_counts = Counter(f for x in flips for f in set(x["sa_gt4_fragments"]))
    frag_txt = ", ".join(f"<code>{_FRAG_LABEL.get(k, k)}</code> {v}건" for k, v in frag_counts.most_common())

    def row(label: str, key: str, note: str, strong: bool = False) -> str:
        pos, neg = p[key]["pos"], p[key]["neg"]
        w = "font-weight:800;" if strong else ""
        return (f'<tr style="{w}"><td>{label}</td><td style="text-align:center;">{pos}/{n_pos} ({pos / n_pos * 100:.1f}%)</td>'
                f'<td style="text-align:center;">{n_neg - neg}/{n_neg}</td><td>{note}</td></tr>')

    rows = "".join([
        row("원본 분자 <code>SAScore</code>", "whole_sa", "금속 포함 분자를 그대로 평가"),
        row("원본 분자 <code>BR-SAScore</code> (바닐라)", "whole_br", "기존 단독 적용"),
        row("금속 분리 후 <code>SAScore</code>만", "lig_sa", "<strong>금속 분리 효과</strong>"),
        row("금속 분리 후 <code>BR-SAScore</code>만", "lig_br", "BR 단독은 SA 단독보다 낮음"),
        row("금속 분리 후 <code>min(BR, SA)</code> (SAPIENS)", "lig_min", "BR이 SA의 초소형 조각 오류를 보완", strong=True),
        (f'<tr style="font-weight:800;"><td>화학·배위 규칙만 (점수 없이)</td><td style="text-align:center;">{n_pos - gate["pos"]}/{n_pos}</td>'
         f'<td style="text-align:center;">{gate["neg"]}/{n_neg}</td><td><strong>대조군 차단의 실제 주체</strong></td></tr>'),
    ])
    gain_sep = p["lig_sa"]["pos"] - p["whole_sa"]["pos"]
    gain_br = p["lig_min"]["pos"] - p["lig_sa"]["pos"]
    ens_gt4 = d["ensemble_score_gt4"]
    return f"""
        <div class="card" style="margin-bottom:14px; padding:16px 18px; border-top:3px solid #475569;">
          <h3 class="card-title" style="margin-bottom:8px; font-size:1.05rem;">1차 합성 필터 기여 분해: 금속 분리 &middot; BR-SAScore &middot; 화학&middot;배위 규칙</h3>
          <p style="font-size:0.85rem; color:#475569; line-height:1.62; margin:0 0 10px 0;">
            1차 합성 필터는 프로리간드 점수(<code>Score &le; 4.0</code>)와 원본 분자 대상 화학&middot;배위 규칙을 모두 통과해야 하는 직렬(<code>AND</code>) 구조입니다. 각 요소를 하나씩 빼고 프리커서 검증 DB {n_pos + n_neg}건(프리커서 {n_pos} + 대조군 {n_neg})을 다시 판정해, 통과율과 차단율이 어디서 나오는지 분해했습니다.
          </p>
          <table class="data-table" style="font-size:0.82rem; margin-bottom:10px;">
            <thead><tr><th>1차 필터 구성</th><th style="width:20%;">프리커서 통과</th><th style="width:14%;">대조군 차단</th><th>해석</th></tr></thead>
            <tbody>{rows}</tbody>
          </table>
          <ul style="margin:0; padding-left:18px; font-size:0.84rem; color:#334155; line-height:1.62;">
            <li><strong>통과율(실제 프리커서를 놓치지 않는 능력)의 주된 원천은 금속 분리입니다:</strong> 같은 <code>SAScore</code>로도 금속을 떼어 내면 {p["whole_sa"]["pos"]}건 &rarr; {p["lig_sa"]["pos"]}건(+{gain_sep})으로 늘어납니다.</li>
            <li><strong><code>BR-SAScore</code>의 추가 기여(+{gain_br}건)는 {n_tiny}/{len(flips)}건 모두 <code>SAScore</code>의 초소형 조각 오류 보정입니다:</strong> <code>SAScore</code>는 중원자 4개 이하 조각에 비정상적으로 높은 점수를 줍니다(<code>CH<sub>4</sub></code> 7.33, <code>NH<sub>3</sub></code> 6.67, <code>PF<sub>3</sub></code> 5.02). 해당 조각: {frag_txt}. 이 구간에서는 <code>BR-SAScore</code>의 반경-2 시약&middot;반응 사전이 아니라 &ldquo;초소형 조각은 쉬움&rdquo;이라는 단순 규칙만으로도 같은 결과를 낼 수 있습니다.</li>
            <li><strong>대조군 차단은 점수가 아니라 규칙이 담당합니다:</strong> SAPIENS 점수로는 대조군 {n_neg}건이 모두 통과 구간(<code>&le; 4.0</code>)에 있고(uMLIP 앙상블 기준 점수 기각 대조군 {ens_gt4["neg"]}건), 규칙만으로 {gate["neg"]}/{n_neg}건이 차단됩니다. 이 규칙은 대조군의 실패 유형을 보고 작성한 것이므로 100% 차단은 같은 집합에서의 검증(in-sample) 결과이며, 규칙에 없는 새 실패 유형은 2차 물리 필터가 감시합니다.</li>
            <li><strong>현재 데이터에서 점수 임계값(4.0)이 기각한 것은 실제 프리커서 {ens_gt4["pos"]}건뿐이고 대조군은 0건입니다:</strong> 대조군이 &ldquo;합성이 어려운 분자&rdquo;가 아니라 &ldquo;구조적으로 실패하는 분자&rdquo;로 구성되어 있어, 점수 임계값의 판별력은 이 데이터로는 아직 입증되지 않았습니다. 고복잡도 리간드를 포함한 대조군으로 별도 검증이 필요합니다.</li>
          </ul>
          <p style="font-size:0.78rem; color:#64748b; margin:8px 0 0 0;">재현: <code>python scripts/benchmark/run_track1_ablation.py</code> &rarr; <code>database/external/track1_ablation.json</code>. SAPIENS 행의 {p["lig_min"]["pos"]}건은 단일 계산값이며, uMLIP 앙상블 중앙값 기준 통과 수는 {n_pos - ens_gt4["pos"]}건입니다.</p>
        </div>"""
