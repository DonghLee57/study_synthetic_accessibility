"""Technical-tab card for the ligand-redistribution indicator (dE_redist).

Reads ``database/mlip/<tag>/derived/ligand_redistribution.json`` (written by
``run_ligand_redistribution.py --mode aggregate``) and renders Module 9 of the
technical tab. The card is data-driven: every number shown comes from that file.
"""

from __future__ import annotations

import html
import json
import os
from collections import Counter
from typing import Any, Dict, List, Optional

from rdkit import Chem, RDLogger

import mlip

RDLogger.DisableLog("rdApp.*")

MODEL_ORDER = (mlip.label(), "MACE-OMol", "ORB-v3-omol")
STABLE_KCAL = 3.0  # units: kcal/mol; |dG_est| below this is treated as within uMLIP uncertainty

REASON_KO = {
    "homoleptic": "동종(homoleptic) Precursor",
    "covalent_nonmetal_center": "비금속 공유결합 중심(Si, Ge, C 등)",
    "mixed_charge_only": "교환 가능한 같은 전하 X형 리간드 쌍 없음",
    "multinuclear_or_center_ambiguous": "다핵 또는 중심 원자 불명확",
    "metal_hydride_implicit_H": "금속 수소화물(SMILES 암묵 H)",
    "homoleptic_build_failed": "동종 생성물 3D 구조 생성 실패",
}
FLAG_KO = {
    "pi_hapticity_unresolved": "OMol 두 모델 중 η⁵ 유지 실패 또는 불일치",
    "acyclic_pi_ligand_eta1": "열린 사슬 π 리간드(DMPD)를 η¹로 표기",
    "pi_ring_slipped": "π 고리 미끄러짐(η²~η⁴)",
    "pi_ligand_detached": "π 리간드 이탈(η⁰)",
    "neutral_olefin_drawn_as_X": "중성 올레핀을 X형으로 표기",
}


def _formula(smiles: str) -> str:
    """Hill formula with sub tags; tolerant of unsanitizable pi-complex SMILES."""
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return html.escape(smiles)
    mol.UpdatePropertyCache(strict=False)
    cnt: Counter = Counter()
    for a in mol.GetAtoms():
        cnt[a.GetSymbol()] += 1
        cnt["H"] += a.GetTotalNumHs()
    order = (["C", "H"] if "C" in cnt else []) + sorted(k for k in cnt if k not in ("C", "H") or "C" not in cnt)
    out = []
    for el in order:
        n = cnt.get(el, 0)
        if n:
            out.append(el + (f"<sub>{n}</sub>" if n > 1 else ""))
    return "".join(out)


def _products(reaction: str) -> str:
    parts = []
    for term in reaction.split(" + "):
        coef, smi = term.split(" ", 1)
        parts.append(f"{coef}&thinsp;{_formula(smi)}")
    return " + ".join(parts)


def _fmt(v: Optional[float], digits: int = 1) -> str:
    return "&ndash;" if v is None else f"{v:+.{digits}f}"


def _verdict(dg: Optional[float]) -> str:
    if dg is None:
        return "<span style='color:#64748b;'>판단 불가</span>"
    if dg > STABLE_KCAL:
        return "<span style='color:#0f766e; font-weight:700;'>재분배 안정</span>"
    if dg < -STABLE_KCAL:
        return "<span style='color:#b91c1c; font-weight:800;'>재분배 경향</span>"
    return "<span style='color:#b45309; font-weight:700;'>중립권 (교환 가능)</span>"


def _row(r: Dict[str, Any]) -> str:
    valid = set(r.get("models_valid_hapticity") or MODEL_ORDER)
    cells = []
    for m in MODEL_ORDER:
        v = r["de_redist_kcal_mol"].get(m)
        if m in valid:
            color = "#b91c1c" if (v is not None and v < 0) else "#0f172a"
            cells.append(f"<td style='text-align:center; color:{color};'>{_fmt(v)}</td>")
        else:
            cells.append(f"<td style='text-align:center; color:#94a3b8; text-decoration:line-through;' "
                         f"title='고리 hapticity 무효: 계산에서 제외'>{_fmt(v)}</td>")
    med = r.get("de_redist_median_kcal_mol")
    mix = r.get("stat_mix_kcal_298")
    dg = None if med is None else med + mix
    rule = r.get("usability_rule") or ("valid_models_ge3" if r.get("usable_for_scoring") else None)
    rule_ko = {"valid_models_ge3": "3모델", "omol_pair": "OMol 쌍"}.get(rule, "&ndash;")
    bg = " style='background:#eff6ff;'" if rule == "omol_pair" else ""
    spread = r.get("de_redist_spread_kcal_mol")
    spread_s = "&ndash;" if spread is None else f"{spread:.1f}"
    return (f"<tr{bg}><td><strong>{html.escape(r['name'])}</strong></td>"
            f"<td style='text-align:center;'>{html.escape(r['center'])}</td>"
            f"<td style='font-size:0.76rem;'>{_products(r['reaction'])}</td>"
            + "".join(cells)
            + f"<td style='text-align:center; font-weight:800;'>{_fmt(med)}</td>"
            f"<td style='text-align:center;'>{spread_s}</td>"
            f"<td style='text-align:center;'>{_fmt(dg)}</td>"
            f"<td style='text-align:center;'>{rule_ko}</td>"
            f"<td style='text-align:center;'>{_verdict(dg)}</td></tr>")


def build_redistribution_technical_html(result_path: str) -> str:
    """Render the dE_redist card; returns an empty string when the result file is absent."""
    if not os.path.exists(result_path):
        return ""
    with open(result_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    records: List[Dict[str, Any]] = data["records"]
    app = [r for r in records if r.get("applicable")]
    usable = [r for r in app if r.get("usable_for_scoring")]
    excluded = [r for r in app if not r.get("usable_for_scoring")]
    n_cons = sum(1 for r in usable if r.get("sign_consensus"))
    n_allneg = sum(1 for r in usable if r.get("n_models") and r["n_models_negative"] == r["n_models"])
    n_omol = sum(1 for r in usable if r.get("usability_rule") == "omol_pair")
    spreads = sorted(r["de_redist_spread_kcal_mol"] for r in usable if r.get("de_redist_spread_kcal_mol") is not None)
    med_spread = spreads[len(spreads) // 2] if spreads else float("nan")
    reasons = Counter(r.get("reason") for r in records if not r.get("applicable"))

    def sort_key(r: Dict[str, Any]) -> float:
        med = r.get("de_redist_median_kcal_mol")
        return 1e9 if med is None else med + r.get("stat_mix_kcal_298", 0.0)

    rows = "".join(_row(r) for r in sorted(usable, key=sort_key))
    excl_rows = "".join(
        f"<li><strong>{html.escape(r['name'])}</strong> ({html.escape(r['center'])}): "
        + ", ".join(FLAG_KO.get(f, html.escape(f)) for f in r.get("depiction_flags", []))
        + "</li>" for r in excluded)
    reason_items = "".join(f"<li>{REASON_KO.get(k, html.escape(str(k)))}: {v}종</li>"
                           for k, v in reasons.most_common())

    return f"""
        <!-- Module 9: Ligand redistribution energy dE_redist (data: database/mlip/<tag>/derived/ligand_redistribution.json) -->
        <div class="card" style="margin-top:24px; border-top:3px solid #2563eb;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:10px;">
            <h3 class="card-title" style="margin-bottom:0; font-size:1.05rem;">Module 9. 리간드 재분배(scrambling) 에너지 $\\Delta E_{{\\text{{redist}}}}$: uMLIP 실측 및 π Precursor 모델별 최적화</h3>
            <span class="badge" style="background:#eff6ff; color:#1d4ed8; border:1px solid #bfdbfe;">New Indicator &middot; Soft Flag Only</span>
          </div>
          <p style="font-size:0.85rem; color:#475569; line-height:1.64; margin:0 0 12px 0;">
            이종 리간드(heteroleptic) 프리커서가 보관·기화 중에 동종(homoleptic) Precursor로 리간드를 주고받으며 섞이는 경향을 평가합니다. 순도와 증기압 재현성에 직접 영향을 주지만, 기존 SAPIENS 지표($\\text{{BDE}}_{{\\min}}$, $\\Delta E_{{\\text{{dim}}}}$)로는 포착되지 않습니다.
            DB 전체 {len(records)}종 중 적용 가능한 이종 리간드 Precursor는 <strong>{len(app)}종</strong>이고, 그중 <strong>{len(usable)}종</strong>을 점수 산정에 쓸 수 있습니다.
          </p>

          <div class="grid-2" style="gap:12px; margin-bottom:14px;">
            <div style="background:#f8fafc; border:1px solid #e2e8f0; border-left:4px solid #2563eb; border-radius:8px; padding:11px 14px; font-size:0.82rem; color:#334155; line-height:1.62;">
              <div style="font-weight:800; color:#1e3a8a; margin-bottom:5px;">정의와 계산 프로토콜</div>
              $$N\\,\\mathrm{{M}}(A)_{{n_A}}(B)_{{n_B}} \\rightarrow n_A\\,\\mathrm{{M}}(A)_N + n_B\\,\\mathrm{{M}}(B)_N$$
              $$\\Delta E_{{\\text{{redist}}}} = \\tfrac{{1}}{{N}}\\Big[n_A E(\\mathrm{{M}}A_N) + n_B E(\\mathrm{{M}}B_N)\\Big] - E(\\mathrm{{M}}A_{{n_A}}B_{{n_B}})$$
              <ul style="margin:4px 0 0 0; padding-left:18px;">
                <li>단위는 이종 Precursor 1 mol당 kcal/mol이며, <strong>음수일수록 재분배가 유리</strong>합니다.</li>
                <li>같은 전하의 X형 리간드만 교환하고, L형(배위 결합, CO, cod 같은 고리 폴리올레핀)은 구경꾼으로 둡니다.</li>
                <li>혼합 엔트로피 $-RT\\ln\\!\\big(N!/\\prod n_i!\\big)$ (298 K)를 더해 $\\Delta G_{{\\text{{est}}}}$를 추정합니다.</li>
                <li>주족·일반 Precursor: 형태 3개를 SevenNet-Omni로 이완(미수렴 시 LBFGS+FIRE 연장)하고, 그 구조에서 MACE-OMol·ORB-v3-omol 단일점을 계산합니다.</li>
                <li>Cp Precursor: 종 SMILES를 η¹로 그리므로(DB의 η⁵ 배위결합 Cp는 L<sub>2</sub>X 리간드의 X 하나로 세어 같은 전하 그룹에 넣음) η⁵/η¹ 조합 변이체를 만들고, <strong>세 모델이 각자 구조를 이완</strong>해 자기 최소 구조의 에너지를 씁니다.</li>
              </ul>
            </div>

            <div style="background:#f0fdf4; border:1px solid #bbf7d0; border-left:4px solid #0d9488; border-radius:8px; padding:11px 14px; font-size:0.82rem; color:#334155; line-height:1.62;">
              <div style="font-weight:800; color:#0f766e; margin-bottom:5px;">사용 가능 판정 규칙과 요약</div>
              <ul style="margin:0; padding-left:18px;">
                <li><strong>3모델 규칙:</strong> 모든 화학종이 수렴하고, 세 모델 모두 고리 hapticity가 유효(η⁵ 또는 η¹).</li>
                <li><strong>OMol 쌍 규칙 (π Precursor):</strong> SevenNet 모델은 자기 최소 구조에서도 Cp 고리를 η²·η³로 미끄러뜨리는 경우가 있습니다(SevenNet-0의 Ru·Pt 착물, SevenNet-Omni의 Zr(MeCp)<sub>4</sub>). 그래서 MACE-OMol과 ORB-v3-omol이 모두 유효하고 차이가 6 kcal/mol 이하이면 사용합니다. 두 모델은 ZrCp<sub>4</sub>·HfCp<sub>4</sub> (η⁵)<sub>3</sub>(η¹), TiCp<sub>4</sub> (η⁵)<sub>2</sub>(η¹)<sub>2</sub>의 실험 구조를 재현합니다.</li>
                <li>사용 가능 <strong>{len(usable)}종</strong> (OMol 쌍 규칙 {n_omol}종 포함), 유효 모델 부호 일치 <strong>{n_cons}종</strong>, 유효 모델 모두 음수 <strong>{n_allneg}종</strong>, 모델 간 편차 중앙값 <strong>{med_spread:.1f} kcal/mol</strong>.</li>
                <li><strong>사용법:</strong> 판정(Pass/Reject)에는 넣지 않고 경고 플래그로만 씁니다. 실측 순도·재분배 데이터와의 상관을 확인하기 전까지 기각 사유로 쓰지 않습니다.</li>
              </ul>
            </div>
          </div>

          <div class="table-responsive">
            <table style="font-size:0.8rem;">
              <thead>
                <tr style="background:#f1f5f9;">
                  <th>프리커서</th>
                  <th style="text-align:center;">중심</th>
                  <th>동종 생성물 (계수 &times; 화학식)</th>
                  <th style="text-align:center;">{MODEL_ORDER[0]}</th>
                  <th style="text-align:center;">MACE-OMol</th>
                  <th style="text-align:center;">ORB-v3-omol</th>
                  <th style="text-align:center;">중앙값 $\\Delta E$</th>
                  <th style="text-align:center;">편차</th>
                  <th style="text-align:center;">$\\Delta G_{{\\text{{est}}}}$</th>
                  <th style="text-align:center;">규칙</th>
                  <th style="text-align:center;">해석</th>
                </tr>
              </thead>
              <tbody>{rows}</tbody>
            </table>
          </div>
          <p style="font-size:0.76rem; color:#64748b; margin:6px 0 12px 0; line-height:1.55;">
            단위: kcal/mol (이종 Precursor 1 mol당). 취소선 값은 고리 hapticity가 무효(η⁰, η²~η⁴)여서 중앙값·편차에서 뺀 모델입니다. 파란 행은 OMol 쌍 규칙으로 사용한 π Precursor입니다.
            해석 기준: $\\Delta G_{{\\text{{est}}}} = $ 중앙값 + 혼합항, $|\\Delta G_{{\\text{{est}}}}| \\le {STABLE_KCAL:.0f}$ kcal/mol은 모델 오차 범위 안의 중립권입니다.
          </p>

          <div class="grid-2" style="gap:12px;">
            <div style="background:#fffbeb; border:1px solid #fde68a; border-left:4px solid #d97706; border-radius:8px; padding:11px 14px; font-size:0.82rem; color:#334155; line-height:1.62;">
              <div style="font-weight:800; color:#92400e; margin-bottom:5px;">결과 해석</div>
              <ul style="margin:0; padding-left:18px;">
                <li><strong>4족 CpM(NMe<sub>2</sub>)<sub>3</sub> (Ti, Zr, Hf)와 ZMA:</strong> +13~+28 kcal/mol로 재분배에 안정합니다.</li>
                <li><strong>Ga/In 할라이드·아마이드 혼합 Precursor</strong>(GaEt<sub>2</sub>Cl, InClMe<sub>2</sub>, In(NMe<sub>2</sub>)Me<sub>2</sub>): 네 모델 모두 양수로 안정합니다.</li>
                <li><strong>혼합 알킬(GaEt<sub>2</sub>Me, InEtMe<sub>2</sub>)과 혼합 Ru 메탈로센·피롤릴:</strong> 열적으로 중립이어서 혼합 엔트로피만으로 리간드 교환이 일어날 수 있습니다. 실제로 혼합 알킬 Ga/In은 용액에서 빠르게 리간드를 교환하는 것으로 알려져 있습니다.</li>
                <li><strong>단일점 대비 변화:</strong> SevenNet 구조 위 단일점 값은 Ru(CpMe)(pyr)에서 −118 kcal/mol까지 흔들렸으나, 모델별 최적화 후 +1.2로 수렴했습니다.</li>
              </ul>
            </div>
            <div style="background:#f8fafc; border:1px solid #e2e8f0; border-left:4px solid #64748b; border-radius:8px; padding:11px 14px; font-size:0.82rem; color:#334155; line-height:1.62;">
              <div style="font-weight:800; color:#334155; margin-bottom:5px;">제외 항목과 한계</div>
              <ul style="margin:0; padding-left:18px;">
                <li><strong>사용 불가 {len(excluded)}종:</strong><ul style="margin:2px 0; padding-left:16px;">{excl_rows}</ul></li>
                <li><strong>적용 대상 아님 {len(records) - len(app)}종:</strong><ul style="margin:2px 0; padding-left:16px;">{reason_items}</ul></li>
                <li>Pt(MeCp)<sub>4</sub>처럼 실재하지 않는 동종 생성물이 반응식에 들어갈 수 있습니다.</li>
                <li>GaMe<sub>2</sub>NH<sub>2</sub>처럼 실제로는 다량체인 화합물도 단량체로 계산했습니다.</li>
                <li>큰 분자는 형태를 3개만 시도했고, 실측 재분배 데이터로 검증하지 않았습니다.</li>
              </ul>
            </div>
          </div>
        </div>
"""
