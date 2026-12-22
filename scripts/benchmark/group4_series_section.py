#!/usr/bin/env python3
"""Section 18 card 5: Group 4 (Ti, Zr, Hf) ligand-swap series, measured decomposition temperature vs computed values.

Nine Group 4 precursors have a literature decomposition temperature range in
``database/external/thermal_decomposition_db.json``. They form swap series that change one thing at a time:
the metal (Ti -> Zr -> Hf), the amide (NMe2 -> NEtMe), one amide for Cp, and amide for alkoxide. The card puts
each swap's measured temperature change next to the BDE_min change from SevenNet-Omni and SevenNet-0, reports the
Spearman rank correlation, and lists the CI-NEB barriers that exist for these precursors. Temperatures are the
midpoint of each literature range; the methods differ (liquid NMR, TGA/DSC, ALD window, gas-phase FT-IR).
"""

from __future__ import annotations

import html
import json
import os
from typing import Any, Dict, List, Optional, Tuple

from scipy.stats import spearmanr

import mlip

OMNI, SEVEN0 = "7net-omni_matpes_pbe", "7net-0"
_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
THERMAL_DB = os.path.join(_ROOT, "database", "external", "thermal_decomposition_db.json")

# id -> (display name, ligand class, short mechanism, short method of the measured range)
SERIES: Dict[str, Tuple[str, str, str, str]] = {
    "PREC_TI_01": ("Ti(NMe<sub>2</sub>)<sub>4</sub> (TDMAT)", "amide", "메틸 C&ndash;H 활성화, HNMe<sub>2</sub> 탈리", "액상 NMR·DSC"),
    "PREC_HK_05": ("Zr(NMe<sub>2</sub>)<sub>4</sub> (TDMAZ)", "amide", "메틸 C&ndash;H 활성화, HNMe<sub>2</sub> 탈리", "텐시메트리·MS"),
    "PREC_HK_02": ("Hf(NMe<sub>2</sub>)<sub>4</sub> (TDMAH)", "amide", "메틸 C&ndash;H 활성화, HNMe<sub>2</sub> 탈리", "TGA/DSC·ALD"),
    "PREC_HK_04": ("Zr(NEtMe)<sub>4</sub> (TEMAZ)", "amide", "에틸 β-H 제거, 이민 + HNEtMe", "TGA/DSC·ALD 창"),
    "PREC_HK_01": ("Hf(NEtMe)<sub>4</sub> (TEMAH)", "amide", "에틸 β-H 제거, 이민 + HNEtMe", "FT-IR·TGA/DSC"),
    "PREC_TI_03": ("CpTi(NMe<sub>2</sub>)<sub>3</sub>", "cp_amide", "NMe<sub>2</sub>부터 분해, Cp는 남음", "TGA/DSC·ALD 창"),
    "PREC_HK_07": ("CpZr(NMe<sub>2</sub>)<sub>3</sub> (ZAC)", "cp_amide", "리간드 간 β-H 이동, HNMe<sub>2</sub> 탈리", "기상 FT-IR·QMS"),
    "PREC_TI_02": ("Ti(OiPr)<sub>4</sub> (TTIP)", "alkoxide", "프로펜 β-H 제거 / 아세톤 α-H 제거", "TGA/DSC·유동 반응기"),
    "PREC_HK_03": ("Hf(OtBu)<sub>4</sub>", "alkoxide", "아이소뷰텐 β-H 제거", "TGA/DSC·FT-IR"),
}
CLASS_STYLE = {"amide": ("#2563eb", "단일 리간드 아마이드"), "cp_amide": ("#ea580c", "Cp + 아마이드"),
               "alkoxide": ("#16a34a", "알콕사이드")}
AMIDE5 = ["PREC_TI_01", "PREC_HK_05", "PREC_HK_02", "PREC_HK_04", "PREC_HK_01"]

# (axis, from id, to id)
SWAPS: List[Tuple[str, str, str]] = [
    ("금속 Ti &rarr; Zr", "PREC_TI_01", "PREC_HK_05"),
    ("금속 Zr &rarr; Hf", "PREC_HK_05", "PREC_HK_02"),
    ("금속 Zr &rarr; Hf", "PREC_HK_04", "PREC_HK_01"),
    ("아마이드 NMe<sub>2</sub> &rarr; NEtMe", "PREC_HK_05", "PREC_HK_04"),
    ("아마이드 NMe<sub>2</sub> &rarr; NEtMe", "PREC_HK_02", "PREC_HK_01"),
    ("NMe<sub>2</sub> 하나 &rarr; Cp", "PREC_TI_01", "PREC_TI_03"),
    ("NMe<sub>2</sub> 하나 &rarr; Cp", "PREC_HK_05", "PREC_HK_07"),
    ("아마이드 &rarr; 알콕사이드", "PREC_TI_01", "PREC_TI_02"),
    ("아마이드 &rarr; 알콕사이드", "PREC_HK_02", "PREC_HK_03"),
]
# |Delta BDE| below this is "no difference"; |Delta T| below TOL_T likewise.
TOL_BDE, TOL_T = 1.0, 10.0


def _records(tag: str) -> Dict[str, Dict[str, Any]]:
    with open(mlip.derived_path("benchmark_unified_latest_160.json", tag), encoding="utf-8") as fh:
        d = json.load(fh)
    return {r["id"]: r for r in (d["records"] if isinstance(d, dict) else d)}


def _neb(tag: str) -> Dict[str, List[Dict[str, Any]]]:
    path = mlip.data_path("decomp_neb_benchmark.json", tag)
    out: Dict[str, List[Dict[str, Any]]] = {}
    if not os.path.exists(path):
        return out
    with open(path, encoding="utf-8") as fh:
        for r in json.load(fh)["reactions"]:
            s, e = r["spec"], r["energies_kcal_mol"]
            ea = e.get("sevenn_ea_path_kcal_mol", e.get("sevenn_ea_cineb_kcal_mol"))
            out.setdefault(s["precursor_id"], []).append(
                {"mechanism": s["mechanism_class"], "lit": s["lit_ea_kcal_mol"], "calc": ea,
                 "src": f"{s['lit_authors']} {s['lit_year']}", "doi": s.get("lit_doi")})
    return out


def compute_group4_series() -> Dict[str, Any]:
    with open(THERMAL_DB, encoding="utf-8") as fh:
        tdb = json.load(fh)["records"]
    tdb = {x["id"]: x for x in (tdb.values() if isinstance(tdb, dict) else tdb)}
    omni, s0 = _records(OMNI), _records(SEVEN0)
    neb_o = _neb(OMNI)
    rows = []
    for pid, (name, cls, mech, method) in SERIES.items():
        x = tdb[pid]
        lo, hi = float(x["t_dec_c_min"]), float(x["t_dec_c_max"])
        refs = [r for r in x.get("references", []) if r.get("doi")]
        nebs = neb_o.get(pid, [])
        rows.append({"id": pid, "name": name, "cls": cls, "mech": mech, "method": method,
                     "t_lo": lo, "t_hi": hi, "t_mid": (lo + hi) / 2,
                     "bde_omni": float(omni[pid]["bde_min_kcal_mol"]), "bde_7n0": float(s0[pid]["bde_min_kcal_mol"]),
                     "doi": refs[0]["doi"] if refs else None, "neb": nebs})
    by = {r["id"]: r for r in rows}

    def verdict(dt: float, db: float) -> str:
        if abs(dt) < TOL_T:
            return "match" if abs(db) < 3 * TOL_BDE else "over"
        if abs(db) < TOL_BDE:
            return "flat"
        return "match" if (dt > 0) == (db > 0) else "opposite"

    swaps = []
    for axis, a, b in SWAPS:
        dt = by[b]["t_mid"] - by[a]["t_mid"]
        d_o = by[b]["bde_omni"] - by[a]["bde_omni"]
        d_0 = by[b]["bde_7n0"] - by[a]["bde_7n0"]
        swaps.append({"axis": axis, "a": a, "b": b, "dt": dt, "d_omni": d_o, "d_7n0": d_0,
                      "v_omni": verdict(dt, d_o), "v_7n0": verdict(dt, d_0)})

    def rho(ids: List[str], key: str) -> Tuple[float, float]:
        r, p = spearmanr([by[i][key] for i in ids], [by[i]["t_mid"] for i in ids])
        return float(r), float(p)

    corr = {name: {m: rho(ids, k) for m, k in (("omni", "bde_omni"), ("7n0", "bde_7n0"))} | {"n": len(ids)}
            for name, ids in (("amide5", AMIDE5), ("all9", list(SERIES)))}
    return {"rows": rows, "swaps": swaps, "corr": corr}


_VERDICT = {"match": ("#dcfce7", "#166534", "방향 일치"), "opposite": ("#fee2e2", "#991b1b", "반대"),
            "flat": ("#fef9c3", "#854d0e", "차이 못 냄"), "over": ("#fef9c3", "#854d0e", "차이 과대")}


def _neb_label(mechanism: str) -> str:
    m = mechanism.lower()
    for key, txt in (("ketone", "아세톤 (α-H)"), ("propene", "프로펜 (β-H)"), ("dimethylamine", "β-H 이동"),
                     ("transamination", "표면 리간드 교환")):
        if key in m:
            return txt
    return html.escape(mechanism)


def _pill(v: str) -> str:
    bg, fg, txt = _VERDICT[v]
    return f'<span style="display:inline-block; background:{bg}; color:{fg}; border-radius:4px; padding:0 6px; font-weight:700;">{txt}</span>'


# Points whose label goes on the left (TEMAZ sits on TDMAH; Hf(OtBu)4 is at the right edge).
_LABEL_LEFT = {"PREC_HK_04", "PREC_HK_03"}


def _scatter_svg(rows: List[Dict[str, Any]]) -> str:
    W, H, L, R, T, B = 560, 300, 56, 16, 14, 44
    x0, x1, y0, y1 = 50.0, 105.0, 100.0, 320.0
    sx = lambda v: L + (v - x0) / (x1 - x0) * (W - L - R)  # noqa: E731
    sy = lambda v: H - B - (v - y0) / (y1 - y0) * (H - T - B)  # noqa: E731
    g = []
    for v in range(60, 106, 10):
        g.append(f'<line x1="{sx(v):.1f}" y1="{T}" x2="{sx(v):.1f}" y2="{H - B}" stroke="#e2e8f0"/>'
                 f'<text x="{sx(v):.1f}" y="{H - B + 15}" font-size="10" text-anchor="middle" fill="#64748b">{v}</text>')
    for v in range(100, 321, 50):
        g.append(f'<line x1="{L}" y1="{sy(v):.1f}" x2="{W - R}" y2="{sy(v):.1f}" stroke="#e2e8f0"/>'
                 f'<text x="{L - 6}" y="{sy(v) + 3:.1f}" font-size="10" text-anchor="end" fill="#64748b">{v}</text>')
    pts = []
    for r in rows:
        c = CLASS_STYLE[r["cls"]][0]
        x = sx(r["bde_omni"])
        short = r["name"].split("(")[-1].rstrip(")") if "(" in r["name"] and r["name"].endswith(")") else r["name"]
        short = short.replace("<sub>", "").replace("</sub>", "")
        pts.append(f'<line x1="{x:.1f}" y1="{sy(r["t_lo"]):.1f}" x2="{x:.1f}" y2="{sy(r["t_hi"]):.1f}" stroke="{c}" stroke-width="2"/>'
                   f'<circle cx="{x:.1f}" cy="{sy(r["t_mid"]):.1f}" r="4.5" fill="{c}"/>'
                   + (f'<text x="{x - 7:.1f}" y="{sy(r["t_mid"]) + 3:.1f}" font-size="10" text-anchor="end" fill="#334155">{html.escape(short)}</text>'
                      if r["id"] in _LABEL_LEFT else
                      f'<text x="{x + 7:.1f}" y="{sy(r["t_mid"]) + 3:.1f}" font-size="10" fill="#334155">{html.escape(short)}</text>'))
    leg = "".join(f'<circle cx="{L + 12 + i * 150}" cy="{T + 8}" r="4.5" fill="{c}"/>'
                  f'<text x="{L + 20 + i * 150}" y="{T + 11}" font-size="10.5" fill="#334155">{t}</text>'
                  for i, (c, t) in enumerate(CLASS_STYLE.values()))
    return (f'<svg viewBox="0 0 {W} {H}" width="100%" style="max-width:{W}px;" role="img" '
            f'aria-label="4족 9종 실험 분해 온도 대 Omni BDE_min">{"".join(g)}{"".join(pts)}{leg}'
            f'<text x="{(L + W - R) / 2}" y="{H - 8}" font-size="11" text-anchor="middle" fill="#334155">'
            f'BDE_min, SevenNet-Omni (kcal/mol)</text>'
            f'<text x="14" y="{(T + H - B) / 2}" font-size="11" text-anchor="middle" fill="#334155" '
            f'transform="rotate(-90 14 {(T + H - B) / 2})">실험 분해 온도 (°C)</text></svg>')


def build_group4_series_card() -> str:
    """Card 18.5 HTML."""
    st = compute_group4_series()
    rows, swaps, corr = st["rows"], st["swaps"], st["corr"]
    by = {r["id"]: r for r in rows}
    lab_o, lab_0 = html.escape(mlip.label(OMNI)), html.escape(mlip.label(SEVEN0))

    trs = []
    for r in rows:
        c, ct = CLASS_STYLE[r["cls"]]
        neb = "<br>".join(
            f"{_neb_label(n['mechanism'])}: "
            f"<strong>{n['calc']:.1f}</strong> (문헌 {n['lit']:.1f})" for n in r["neb"]) or "&ndash;"
        doi = f'<br><span style="font-size:0.68rem; color:#64748b;">{html.escape(r["doi"])}</span>' if r["doi"] else ""
        trs.append(f"""
            <tr>
              <td><span style="display:inline-block; width:8px; height:8px; border-radius:50%; background:{c};"></span> <strong>{r['name']}</strong><br><span style="font-size:0.7rem; color:#64748b;">{ct}</span></td>
              <td style="text-align:center; font-family:'JetBrains Mono';"><strong>{r['t_lo']:.0f}&ndash;{r['t_hi']:.0f}</strong><br><span style="font-size:0.7rem; color:#64748b; font-family:inherit;">{r['method']}</span>{doi}</td>
              <td style="text-align:center; font-family:'JetBrains Mono';">{r['bde_omni']:.1f}</td>
              <td style="text-align:center; font-family:'JetBrains Mono';">{r['bde_7n0']:.1f}</td>
              <td style="font-size:0.76rem;">{r['mech']}</td>
              <td style="font-size:0.74rem; font-family:'JetBrains Mono';">{neb}</td>
            </tr>""")

    def short(pid: str) -> str:
        n = by[pid]["name"]
        return n.split("(")[-1].rstrip(")") if n.endswith(")") else n

    srs = []
    for s in swaps:
        srs.append(f"""
            <tr>
              <td>{s['axis']}</td>
              <td>{short(s['a'])} &rarr; {short(s['b'])}</td>
              <td style="text-align:center; font-family:'JetBrains Mono';">{s['dt']:+.0f}</td>
              <td style="text-align:center; font-family:'JetBrains Mono';">{s['d_omni']:+.1f} {_pill(s['v_omni'])}</td>
              <td style="text-align:center; font-family:'JetBrains Mono';">{s['d_7n0']:+.1f} {_pill(s['v_7n0'])}</td>
            </tr>""")
    n_match = {m: sum(s[f"v_{m}"] == "match" for s in swaps) for m in ("omni", "7n0")}
    a5, a9 = corr["amide5"], corr["all9"]
    cp = [s for s in swaps if "Cp" in s["axis"]]
    cp_dt = "·".join(f"{s['dt']:+.0f}" for s in cp)
    cp_db = "·".join(f"{s['d_omni']:+.1f}" for s in cp)

    return f"""
        <!-- Card 18.5: Group 4 ligand-swap series, measured T_dec vs BDE_min -->
        <div class="card" id="group4-ligand-series" style="margin-top:20px; border-top:4px solid #2563eb;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:10px;">
            <h3 class="card-title" style="margin-bottom:0;">5. 4족(Ti·Zr·Hf) 리간드 교체 시리즈: 실험 분해 온도 대 계산값</h3>
            <span class="badge" style="background:#dbeafe; color:#1e40af; font-size:0.78rem;">{len(rows)}종 &bull; 교체 {len(swaps)}쌍 &bull; 아마이드 ρ = {a5['omni'][0]:.2f}</span>
          </div>
          <p style="font-size:0.88rem; color:#334155; line-height:1.65; margin-bottom:12px;">
            카드 4의 경로 정리를 실측으로 확인할 수 있는 금속은 4족입니다. 열분해 정리본(<code>thermal_decomposition_db.json</code>)에 측정 범위가 있는 Ti·Zr·Hf 프리커서 {len(rows)}종은 금속, 아마이드 종류, Cp 치환, 알콕사이드 교체를 <strong>한 번에 하나씩</strong> 바꾸는 시리즈를 이룹니다.
            교체마다 실험 분해 온도 변화(범위 중간값)와 BDE<sub>min</sub> 변화를 {lab_o}와 {lab_0}로 나란히 비교했습니다.
            <strong>같은 메커니즘으로 분해되는 단일 리간드 아마이드 {a5['n']}종에서는 {lab_o} BDE<sub>min</sub>이 실험 순위를 따릅니다(Spearman ρ = {a5['omni'][0]:.2f}, p = {a5['omni'][1]:.3f}; {lab_0} ρ = {a5['7n0'][0]:.2f}).</strong>
            메커니즘이 다른 교체까지 넣은 {a9['n']}종 전체에서는 ρ = {a9['omni'][0]:.2f}(p = {a9['omni'][1]:.2f})로 떨어지고, 특히 NMe<sub>2</sub> 하나를 Cp로 바꾸면 실험 온도는 오르는데({cp_dt} &deg;C) BDE<sub>min</sub>은 내려갑니다({cp_db} kcal/mol).
          </p>
          <div style="display:grid; grid-template-columns:minmax(280px,560px) 1fr; gap:16px; align-items:start; margin-bottom:12px;">
            <div>{_scatter_svg(rows)}</div>
            <div style="font-size:0.8rem; color:#334155; line-height:1.6;">
              <strong>그림 읽는 법:</strong> 세로 막대는 문헌 측정 범위, 점은 중간값입니다. 파란 점(아마이드)은 오른쪽 위로 놓여 BDE<sub>min</sub>이 높을수록 분해 온도가 높습니다.
              주황 점(Cp + 아마이드)은 같은 금속의 아마이드보다 왼쪽(BDE<sub>min</sub> 낮음)에 있지만 더 높이 있고, 초록 점(알콕사이드)은 BDE<sub>min</sub>이 가장 높은데도 온도는 아마이드와 같은 띠에 있습니다.
              <br><br><strong>교체 {len(swaps)}쌍 중 방향 일치:</strong> {lab_o} {n_match['omni']}쌍, {lab_0} {n_match['7n0']}쌍.
              {lab_0}은 금속 교체(Zr &rarr; Hf)와 아마이드 교체에서 차이를 거의 내지 못합니다.
            </div>
          </div>
          <div class="table-responsive">
            <table class="data-table collapsible-table" style="font-size:0.79rem;">
              <thead>
                <tr>
                  <th>프리커서</th>
                  <th style="text-align:center;">실험 분해 온도 (&deg;C)<br><span style="font-weight:400;">측정법 &middot; 출처</span></th>
                  <th style="text-align:center; text-transform:none;">BDE<sub>min</sub><br>Omni</th>
                  <th style="text-align:center; text-transform:none;">BDE<sub>min</sub><br>7net-0</th>
                  <th>문헌 분해 메커니즘</th>
                  <th style="text-transform:none;">CI-NEB E<sub>a</sub> (Omni, kcal/mol)</th>
                </tr>
              </thead>
              <tbody>{''.join(trs)}
              </tbody>
            </table>
          </div>
          <div class="table-responsive" style="margin-top:12px;">
            <table class="data-table" style="font-size:0.79rem;">
              <thead>
                <tr>
                  <th>교체 축</th><th>쌍</th>
                  <th style="text-align:center; text-transform:none;">&Delta;T 실험 (&deg;C)</th>
                  <th style="text-align:center; text-transform:none;">&Delta;BDE<sub>min</sub> Omni</th>
                  <th style="text-align:center; text-transform:none;">&Delta;BDE<sub>min</sub> 7net-0</th>
                </tr>
              </thead>
              <tbody>{''.join(srs)}
              </tbody>
            </table>
          </div>
          <div style="background:#eff6ff; border:1px solid #bfdbfe; border-radius:6px; padding:10px 14px; margin-top:12px; font-size:0.8rem; color:#1e3a8a; line-height:1.6;">
            <strong>해석:</strong> BDE<sub>min</sub>은 <strong>같은 경로로 분해되는 계열 안에서</strong> 순위 지표로 쓸 수 있습니다. Cp 치환체가 더 안정한 것은 노출된 아마이드 수가 줄고 금속 주변이 가려져 β-H 이동이 느려지는 속도론적 효과로 설명되며(카드 4 다이알킬아마이드 행), 알콕사이드는 결합 절단이 아니라 올레핀 제거로 분해합니다. 그래서 아마이드 &rarr; 알콕사이드 교체는 방향은 맞아도 BDE<sub>min</sub> 차이가 금속 교체 때보다 몇 배 크게 나와, 온도 차이의 크기를 과장합니다.
            이런 교체를 비교하려면 반응 장벽이 필요합니다. 현재 장벽이 있는 4족 프리커서는 TTIP 두 경로와 CpZr(NMe<sub>2</sub>)<sub>3</sub>뿐이며, TDMAZ·TEMAZ·CpTi(NMe<sub>2</sub>)<sub>3</sub>의 같은 경로 장벽을 계산하면 Cp 효과를 직접 검증할 수 있습니다. (TDMAT 행의 장벽은 표면 리간드 교환 반응이라 단분자 분해와 비교하지 않습니다.)
            <br><strong>한계:</strong> (1) {len(rows)}종뿐입니다. (2) 측정법이 다르고(TDMAT 140&ndash;150 &deg;C는 액상 NMR·DSC 값이며 기상·ALD 기준은 180&ndash;220 &deg;C), 범위 중간값끼리의 비교는 대략적입니다. TDMAT를 200 &deg;C로 바꿔도 순위는 같습니다. (3) 실험 차이가 {TOL_T:.0f} &deg;C 미만이거나 BDE<sub>min</sub> 차이가 {TOL_BDE:.0f} kcal/mol 미만이면 &lsquo;차이 못 냄&rsquo;·&lsquo;차이 과대&rsquo;로 표시했습니다. (4) Zenodo 열안정성 데이터셋(Module 7)의 4족 값은 같은 화합물이 다른 값으로 중복되어 있어(예: TDEAT 300 &deg;C와 140 &deg;C) 쓰지 않았습니다.
          </div>
        </div>"""
