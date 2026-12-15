#!/usr/bin/env python3
"""HTML and SVG section builders for Section 17 / Storyline Step 5 (NEB Kinetics).

Consumes `database/mlip/<tag>/decomp_neb_benchmark.json` (NEB_BENCH_PATH) and
`database/mlip/<tag>/derived/benchmark_unified_latest_160.json` to compute Arrhenius 1% decomposition
temperatures, barrier-to-temperature uncertainty propagation, and Pearson
correlations against experimental ALD/CVD T_decomp ranges without hardcoded drift.
The SevenNet Ea is the highest point of the resolved IS -> FS path (`path_resolution`,
stages 2-3 of run_sevenn_decomp_neb_benchmark.py); the stage-1 CI-NEB top image is
shown alongside, and the 3D explorer steps through the stage-3 landscape (whole resolved path,
`neb_traj/<rxn>_landscape.traj`).
"""

from __future__ import annotations

import json
import math
import os
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

import mlip

NEB_BENCH_PATH = mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG)  # resolved paths exist only for this MLIP

R_KCAL_MOL_K: float = 1.98720425864083e-3  # units: kcal/(mol*K)

# Literature experimental decomposition & ALD window metadata keyed by reaction_id.
LITERATURE_TDECOMP_META: Dict[str, Dict[str, Any]] = {
    "CpZr_NMe2_betaH_elim": {
        "short": "CpZr (ZAC)",
        "regime": "gas_unimol",
        "t_range_c": "305–350 (ALD 상한 ~320)",
        "t_mid_c": 327.5,
        "ald_note": "Cp 구경꾼 리간드가 표면 노출을 억제하여 TDMAZ 대비 고온 ZrO2 ALD 가능 (10.1021/acsami.5c11791, 10.1016/j.mtcomm.2022.104008)",
    },
    "GaEt3_betaH_elim": {
        "short": "GaEt3",
        "regime": "gas_unimol",
        "t_range_c": "270–380 (N2) / 220–330 (H2)",
        "t_mid_c": 325.0,
        "ald_note": "에틸기 beta-H 제거로 >250 C에서 열 ALD 상한 제한 (10.1021/jp5116405, 10.1016/0039-6028(93)90145-K)",
    },
    "DCDS_SiHCl_elim": {
        "short": "DCDS",
        "regime": "gas_unimol",
        "t_range_c": "400–500 (열분해 >450)",
        "t_mid_c": 450.0,
        "ald_note": "Si-H 포함 1,2-H 이동 경로로 HCDS 대비 저온 열분해 개시",
    },
    "HCDS_SiCl2_elim": {
        "short": "HCDS",
        "regime": "gas_unimol",
        "t_range_c": "500–550 (ALD 450–650)",
        "t_mid_c": 525.0,
        "ald_note": "높은 1,2-Cl 이동 장벽으로 고온 열 ALD/LPCVD 운전 가능 (10.1016/j.surfin.2025.106470)",
    },
    "TEOS_C2H4_elim": {
        "short": "TEOS",
        "regime": "gas_unimol",
        "t_range_c": "600–700 (무촉매 기상)",
        "t_mid_c": 650.0,
        "ald_note": "최고 기상 내열성; NH3/H2O 촉매 ALD 시 저온 공정 가능 (10.1149/1.1394331, 10.1149/1.1768548)",
    },
    "TTIP_acetone_elim": {
        "short": "TTIP (ace)",
        "regime": "surface_catalytic",
        "t_range_c": "250–275 (ALD 창 190–240)",
        "t_mid_c": 262.5,
        "ald_note": "순수 기상 장벽(49.0) 대비 성장 중 TiO2/-OH 표면 자가촉매(Ea,app~20-40)로 공정 상한 하강 (10.1116/1.4798587)",
    },
    "TTIP_propene_elim": {
        "short": "TTIP (pro)",
        "regime": "selectivity_alt",
        "t_range_c": "경쟁 채널 (+13.0 kcal/mol)",
        "t_mid_c": None,
        "ald_note": "아세톤 제거 대비 높은 장벽으로 고온 기상 부반응 채널에 해당 (10.1021/acs.jpca.7b09904)",
    },
    "TDMAT_NH3_transam": {
        "short": "TDMAT+NH3",
        "regime": "coreactant_ald",
        "t_range_c": "ALD 창 100–200 (자가분해 200–220)",
        "t_mid_c": None,
        "ald_note": "벤치마크 채널은 NH3 공반응 리간드 교환(목적 ALD 반응); 공정 상한은 단분자 beta-H 제거(39.3 kcal/mol) 지배",
    },
}


def compute_arrhenius_t_threshold_c(
    ea_kcal_mol: float,
    pre_exp_s: float = 1.0e13,
    decomp_frac: float = 0.01,
    residence_time_s: float = 1.0,
) -> float:
    """Compute first-order decomposition threshold temperature (deg C).

    Physics/Algorithm: Solves 1 - exp(-A * exp(-Ea / (R*T)) * t_res) = chi
    for T in Kelvin and converts to Celsius.
    """
    rate_target = -math.log(1.0 - decomp_frac) / residence_time_s  # units: s^-1
    t_kelvin = ea_kcal_mol / (R_KCAL_MOL_K * math.log(pre_exp_s / rate_target))
    return t_kelvin - 273.15


def compute_pearson_r(xs: List[float], ys: List[float]) -> Optional[float]:
    """Compute Pearson correlation coefficient r across paired finite samples."""
    if len(xs) < 2 or len(xs) != len(ys):
        return None
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den_x = sum((x - mx) ** 2 for x in xs)
    den_y = sum((y - my) ** 2 for y in ys)
    if den_x <= 1e-12 or den_y <= 1e-12:
        return None
    return num / math.sqrt(den_x * den_y)


def _load_bde_map(unified_db_path: str) -> Dict[str, float]:
    """Load `bde_min_kcal_mol` keyed by precursor ID from unified benchmark JSON."""
    with open(unified_db_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    rows = data.get("records", data) if isinstance(data, dict) else data
    out: Dict[str, float] = {}
    for rec in rows:
        rid = rec.get("id") or rec.get("molecule_id")
        bde = rec.get("bde_min_kcal_mol")
        if rid and bde is not None:
            out[str(rid)] = float(bde)
    return out


def _join_landscape(segments: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Join the stage-3 landscape segments into one arc-length profile.

    Each segment runs from one path minimum to the next; its arc restarts at 0, so arcs are offset and the
    shared joint frame is kept once. `minima_idx` are the frame indices of the path minima (IS ... FS).
    """
    arc: List[float] = []
    rel: List[float] = []
    minima_idx: List[int] = [0]
    for seg in segments:
        a, e = seg["arc_A"], seg["rel_kcal_mol"]
        off = arc[-1] if arc else 0.0
        start = 1 if arc else 0
        arc.extend(off + float(v) for v in a[start:])
        rel.extend(float(v) for v in e[start:])
        minima_idx.append(len(arc) - 1)
    return {"arc_A": arc, "rel_kcal_mol": rel, "minima_idx": minima_idx}


_POINT_LABEL = {"min": "min", "ts": "TS", "band_max": "band top", "band_max_flat": "band top (flat)"}


def _path_str(r: Dict[str, Any]) -> str:
    """Resolved path as text: IS 0.0 -> TS 26.3 (1113i) -> Int 17.8 -> FS 38.8."""
    pts = r["path_points"]
    out: List[str] = []
    n_int = 0
    for i, p in enumerate(pts):
        if p["type"] == "min":
            if i == 0:
                lab = "IS"
            elif i == len(pts) - 1:
                lab = "FS"
            else:
                n_int += 1
                lab = f"Int{n_int}"
        else:
            lab = _POINT_LABEL.get(p["type"], p["type"])
        txt = f"{lab} {p['rel']:.1f}"
        if p["type"] == "ts" and p["imag"] is not None:
            txt += f" ({abs(p['imag']):.0f}i)"
        out.append(txt)
    return " &rarr; ".join(out)


def compute_neb_kinetics_context(
    neb_bench_path: str,
    unified_db_path: str,
) -> Dict[str, Any]:
    """Assemble benchmark rows, Arrhenius scalings, and correlation metrics."""
    with open(neb_bench_path, "r", encoding="utf-8") as fh:
        bench = json.load(fh)
    bde_by_id = _load_bde_map(unified_db_path)

    summary = bench["summary"]
    reactions = bench["reactions"]
    mae = float(summary["mae_ea_path_kcal_mol"])
    dt_half = (
        compute_arrhenius_t_threshold_c(40.0 + mae)
        - compute_arrhenius_t_threshold_c(40.0 - mae)
    ) / 2.0

    enriched: List[Dict[str, Any]] = []
    for rxn in reactions:
        spec = rxn["spec"]
        en = rxn["energies_kcal_mol"]
        st = rxn["status"]
        vb = rxn["ts_diagnostics"]["core_vibrations"]
        rid = spec["reaction_id"]
        pid = spec["precursor_id"]
        meta = LITERATURE_TDECOMP_META.get(rid, {})
        ea_lit = float(en["lit_ea_kcal_mol"])
        ea_7n = float(en["sevenn_ea_path_kcal_mol"])
        path = rxn["path_resolution"]
        enriched.append(
            {
                "reaction_id": rid,
                "precursor_id": pid,
                "precursor_name": spec["precursor_name"],
                "short": meta.get("short", spec["precursor_name"]),
                "equation": spec["reaction_equation"],
                "mechanism": spec["mechanism_class"],
                "lit_authors": spec["lit_authors"],
                "lit_year": spec["lit_year"],
                "lit_journal": spec["lit_journal"],
                "lit_doi": spec["lit_doi"],
                "lit_method": spec["lit_method"],
                "bde_min": bde_by_id.get(pid),
                "ea_lit": ea_lit,
                "ea_7n": ea_7n,
                "signed_err": float(en["signed_error_ea_path_kcal_mol"]),
                "ea_cineb": float(en["sevenn_ea_cineb_kcal_mol"]),
                "signed_err_cineb": float(en["signed_error_ea_kcal_mol"]),
                "ea_point_type": path["ea_point_type"],
                "path_points": [
                    {"type": p["type"], "rel": float(p["rel_kcal_mol"]), "imag": p.get("imag_cm1")}
                    for p in path["points"]
                ],
                "landscape": _join_landscape(path["landscape"]),
                "path_wall_time_s": float(path["wall_time_s"]),
                "de_adduct": float(en["sevenn_delta_e_adduct_kcal_mol"]),
                "de_sep": float(en["sevenn_delta_e_sep_kcal_mol"]),
                "de_sep_channel_b": en.get("sevenn_delta_e_sep_channel_b_kcal_mol"),  # CpZr only
                "fmax": float(st["final_neb_fmax_ev_A"]),
                "converged": bool(st["converged_cineb"]),
                "ts_image_index": int(st["ts_image_index"]),
                "n_imag": int(vb["n_imag_modes_gt20cm1"]),
                "imag_freqs": vb["imag_freqs_cm1"],
                "wall_time_s": float(st["wall_time_s"]),
                "bond_lengths_A": rxn["ts_diagnostics"]["bond_lengths_A"],
                "band_profile": en["band_profile_rel_kcal_mol"],
                "band_trajectory": rxn.get("band_trajectory"),
                "regime": meta.get("regime", "other"),
                "t_range_c": meta.get("t_range_c", "-"),
                "t_mid_c": meta.get("t_mid_c"),
                "ald_note": meta.get("ald_note", ""),
                "t1_lit_1e13": compute_arrhenius_t_threshold_c(ea_lit, 1.0e13),
                "t1_7n_1e13": compute_arrhenius_t_threshold_c(ea_7n, 1.0e13),
                "t1_7n_1e14": compute_arrhenius_t_threshold_c(ea_7n, 1.0e14),
            }
        )

    gas_rows = [r for r in enriched if r["regime"] == "gas_unimol" and r["t_mid_c"] is not None]
    all_uni_rows = [
        r for r in enriched if r["regime"] in {"gas_unimol", "surface_catalytic"} and r["t_mid_c"] is not None
    ]

    def _corr_pack(sub: List[Dict[str, Any]]) -> Dict[str, Optional[float]]:
        ts = [float(r["t_mid_c"]) for r in sub]
        bde_sub = [r for r in sub if r["bde_min"] is not None]
        return {
            "n": len(sub),
            "r_lit": compute_pearson_r([r["ea_lit"] for r in sub], ts),
            "r_7n": compute_pearson_r([r["ea_7n"] for r in sub], ts),
            "r_bde": compute_pearson_r(
                [float(r["bde_min"]) for r in bde_sub],
                [float(r["t_mid_c"]) for r in bde_sub],
            ),
        }

    return {
        "summary": summary,
        "model": bench["model"],
        "settings": bench["settings"],
        "dt_halfwidth_c": dt_half,
        "rows": enriched,
        "by_id": {r["reaction_id"]: r for r in enriched},
        "corr_gas": _corr_pack(gas_rows),
        "corr_all_uni": _corr_pack(all_uni_rows),
    }


def _build_neb_kinetics_svg(ctx: Dict[str, Any]) -> str:
    """Build dual-panel SVG: (L) Lit vs SevenNet path-Ea parity, (R) Ea vs T_decomp."""
    rows = ctx["rows"]

    # Left Panel: X = Lit Ea (0..75), Y = SevenNet path Ea (0..75)
    lx0, lx1, ly0, ly1 = 58.0, 392.0, 42.0, 294.0

    def _lx(v: float) -> float:
        return lx0 + (max(0.0, min(75.0, v)) / 75.0) * (lx1 - lx0)

    def _ly(v: float) -> float:
        return ly1 - (max(0.0, min(75.0, v)) / 75.0) * (ly1 - ly0)

    # Diagonal +/- 5.5 kcal/mol band polygon
    band_pts = (
        f"{_lx(0):.1f},{_ly(5.5):.1f} {_lx(69.5):.1f},{_ly(75):.1f} "
        f"{_lx(75):.1f},{_ly(75):.1f} {_lx(75):.1f},{_ly(69.5):.1f} "
        f"{_lx(5.5):.1f},{_ly(0):.1f} {_lx(0):.1f},{_ly(0):.1f}"
    )

    label_offsets_left = {
        "TDMAT_NH3_transam": (8, -6),
        "CpZr_NMe2_betaH_elim": (-12, -12),
        "GaEt3_betaH_elim": (-38, -10),
        "DCDS_SiHCl_elim": (8, 12),
        "HCDS_SiCl2_elim": (8, 4),
        "TTIP_acetone_elim": (-14, -12),
        "TEOS_C2H4_elim": (-10, 15),
        "TTIP_propene_elim": (-46, -10),
    }

    left_pts_svg: List[str] = []
    for r in rows:
        px = _lx(r["ea_lit"])
        py = _ly(r["ea_7n"])
        if r["reaction_id"] == "CpZr_NMe2_betaH_elim":
            col, rad = "#7c3aed", 6.2
        elif r["regime"] == "gas_unimol":
            col, rad = "#0284c7", 5.2
        elif r["regime"] == "surface_catalytic":
            col, rad = "#d97706", 5.2
        elif r["regime"] == "coreactant_ald":
            col, rad = "#059669", 5.2
        else:
            col, rad = "#64748b", 4.6
        dx, dy = label_offsets_left.get(r["reaction_id"], (7, -6))
        tip = f"{r['short']}: Lit {r['ea_lit']:.2f} vs SevenNet path {r['ea_7n']:.2f} kcal/mol (err {r['signed_err']:+.2f}; CI-NEB {r['ea_cineb']:.2f})"
        left_pts_svg.append(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{rad}" fill="{col}" stroke="#ffffff" stroke-width="1.3"><title>{tip}</title></circle>'
            f'<text x="{px + dx:.1f}" y="{py + dy:.1f}" font-size="9.2" font-weight="700" fill="{col}">{r["short"]}</text>'
        )

    # Right Panel: X = SevenNet path Ea (30..60), Y = Experimental T_decomp (150..700 C)
    rx0, rx1, ry0, ry1 = 480.0, 825.0, 42.0, 294.0

    def _rx(ea: float) -> float:
        return rx0 + ((max(30.0, min(60.0, ea)) - 30.0) / 30.0) * (rx1 - rx0)

    def _ry(tc: float) -> float:
        return ry1 - ((max(150.0, min(700.0, tc)) - 150.0) / 550.0) * (ry1 - ry0)

    # Arrhenius T1%(A=1e13 s^-1, t=1s) theoretical curve across Ea=30..60
    curve_pts = []
    for ea_v in [30, 33, 36, 39, 42, 45, 48, 51, 54, 57, 60]:
        t_v = compute_arrhenius_t_threshold_c(float(ea_v), 1.0e13)
        if 150.0 <= t_v <= 700.0:
            curve_pts.append(f"{_rx(float(ea_v)):.1f},{_ry(t_v):.1f}")
    arrh_poly = " ".join(curve_pts)

    label_offsets_right = {
        "CpZr_NMe2_betaH_elim": (-16, -11),
        "GaEt3_betaH_elim": (-36, 15),
        "DCDS_SiHCl_elim": (8, 4),
        "HCDS_SiCl2_elim": (8, -6),
        "TEOS_C2H4_elim": (-38, 16),
        "TTIP_acetone_elim": (-12, -12),
    }

    right_pts_svg: List[str] = []
    for r in rows:
        if r["t_mid_c"] is None:
            continue
        px = _rx(r["ea_7n"])
        py = _ry(float(r["t_mid_c"]))
        if r["reaction_id"] == "CpZr_NMe2_betaH_elim":
            col, rad = "#7c3aed", 6.4
        elif r["regime"] == "surface_catalytic":
            col, rad = "#d97706", 5.6
        else:
            col, rad = "#0284c7", 5.2
        dx, dy = label_offsets_right.get(r["reaction_id"], (7, -6))
        tip = f"{r['short']}: Ea_7net={r['ea_7n']:.2f} kcal/mol, T_decomp~{r['t_mid_c']:.1f} C (BDE_min={r['bde_min']})"
        right_pts_svg.append(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{rad}" fill="{col}" stroke="#ffffff" stroke-width="1.3"><title>{tip}</title></circle>'
            f'<text x="{px + dx:.1f}" y="{py + dy:.1f}" font-size="9.2" font-weight="700" fill="{col}">{r["short"]}</text>'
        )

    # TTIP surface catalysis vertical arrow from Arrhenius gas-phase line (~468 C) down to 262.5 C
    ttip_r = ctx["by_id"]["TTIP_acetone_elim"]
    ttip_x = _rx(ttip_r["ea_7n"])
    ttip_y_gas = _ry(ttip_r["t1_7n_1e13"])
    ttip_y_exp = _ry(float(ttip_r["t_mid_c"]))

    cg = ctx["corr_gas"]
    return f"""
          <svg viewBox="0 0 855 348" style="width:100%; height:auto; display:block; background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px;">
            <!-- Panel Backgrounds -->
            <rect x="{lx0:.1f}" y="{ly0:.1f}" width="{lx1-lx0:.1f}" height="{ly1-ly0:.1f}" fill="#ffffff" stroke="#cbd5e1" />
            <rect x="{rx0:.1f}" y="{ry0:.1f}" width="{rx1-rx0:.1f}" height="{ry1-ry0:.1f}" fill="#ffffff" stroke="#cbd5e1" />

            <!-- Left Panel Titles & Parity -->
            <text x="{(lx0+lx1)/2:.1f}" y="22" text-anchor="middle" font-size="11.2" font-weight="800" fill="#0f172a">A. 8대 채널 문헌 vs SevenNet 경로 최고점 활성화 장벽 (MAE {ctx['summary']['mae_ea_path_kcal_mol']:.2f} kcal/mol)</text>
            <polygon points="{band_pts}" fill="#dbeafe" fill-opacity="0.55" />
            <line x1="{_lx(0):.1f}" y1="{_ly(0):.1f}" x2="{_lx(75):.1f}" y2="{_ly(75):.1f}" stroke="#2563eb" stroke-width="1.4" stroke-dasharray="5,4" />
            {''.join(left_pts_svg)}
            <!-- Left Axes Ticks -->
            {''.join(f'<text x="{_lx(v):.1f}" y="{ly1+14:.1f}" text-anchor="middle" font-size="9.5" fill="#475569">{v}</text><text x="{lx0-7:.1f}" y="{_ly(v)+3:.1f}" text-anchor="end" font-size="9.5" fill="#475569">{v}</text>' for v in [0, 15, 30, 45, 60, 75])}
            <text x="{(lx0+lx1)/2:.1f}" y="330" text-anchor="middle" font-size="10" font-weight="700" fill="#334155">Literature DFT / Exp Ea (kcal/mol)</text>
            <text x="16" y="{(ly0+ly1)/2:.1f}" text-anchor="middle" font-size="10" font-weight="700" fill="#334155" transform="rotate(-90 16 {(ly0+ly1)/2:.1f})">SevenNet path Ea (kcal/mol)</text>

            <!-- Right Panel Titles & Arrhenius T1% Curve -->
            <text x="{(rx0+rx1)/2:.1f}" y="22" text-anchor="middle" font-size="11.2" font-weight="800" fill="#0f172a">B. SevenNet Ea vs 실험 T_decomp (기상 5종 r = {cg['r_7n']:.3f} vs BDE r = {cg['r_bde']:.3f})</text>
            <polyline points="{arrh_poly}" fill="none" stroke="#0d9488" stroke-width="1.8" stroke-dasharray="6,4" />
            <text x="{_rx(53.2):.1f}" y="{_ry(530):.1f}" font-size="8.8" font-weight="700" fill="#0f766e">1차 Arrhenius T(1%, 1s, A=10^13)</text>
            <!-- TTIP catalytic offset arrow -->
            <line x1="{ttip_x:.1f}" y1="{ttip_y_gas+5:.1f}" x2="{ttip_x:.1f}" y2="{ttip_y_exp-6:.1f}" stroke="#d97706" stroke-width="1.5" stroke-dasharray="3,2" />
            <text x="{ttip_x-6:.1f}" y="{(ttip_y_gas+ttip_y_exp)/2:.1f}" text-anchor="end" font-size="8.6" font-weight="700" fill="#b45309">TiO2 자가촉매 저하</text>
            {''.join(right_pts_svg)}
            <!-- Right Axes Ticks -->
            {''.join(f'<text x="{_rx(v):.1f}" y="{ry1+14:.1f}" text-anchor="middle" font-size="9.5" fill="#475569">{v}</text>' for v in [30, 35, 40, 45, 50, 55, 60])}
            {''.join(f'<text x="{rx0-7:.1f}" y="{_ry(t)+3:.1f}" text-anchor="end" font-size="9.5" fill="#475569">{t}</text>' for t in [200, 300, 400, 500, 600, 700])}
            <text x="{(rx0+rx1)/2:.1f}" y="330" text-anchor="middle" font-size="10" font-weight="700" fill="#334155">SevenNet path Ea (kcal/mol)</text>
            <text x="438" y="{(ry0+ry1)/2:.1f}" text-anchor="middle" font-size="10" font-weight="700" fill="#334155" transform="rotate(-90 438 {(ry0+ry1)/2:.1f})">Experimental T_decomp (deg C)</text>
          </svg>"""


def _compute_reaction_camera_basis(
    band_traj: Optional[Dict[str, Any]],
) -> Tuple[List[List[float]], float]:
    """Compute SVD reaction-plane viewing basis and bounding radius for 3D projection.

    Physics/Algorithm: Stacks IS, TS, and FS coordinates of reactive core atoms
    and applies SVD so the dominant bond-breaking/forming plane lies parallel to
    the SVG camera plane (+X, +Y), followed by a subtle 14 deg perspective tilt.
    """
    if not band_traj or not band_traj.get("images"):
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], 4.0

    imgs = band_traj["images"]
    n_atoms = len(band_traj.get("symbols", []))
    core_idx = band_traj.get("reactive_indices") or list(range(n_atoms))
    valid_core = [idx for idx in core_idx if 0 <= idx < n_atoms]
    if len(valid_core) < 3:
        valid_core = list(range(n_atoms))

    key_imgs = [imgs[0], imgs[len(imgs) // 2], imgs[-1]]
    pts = np.vstack([np.asarray(im["positions_A"], dtype=float)[valid_core] for im in key_imgs])
    pts_centered = pts - np.mean(pts, axis=0)
    _, _, vt = np.linalg.svd(pts_centered, full_matrices=False)
    basis = vt.copy()
    if np.linalg.det(basis) < 0.0:
        basis[2] *= -1.0

    # Apply gentle 14 deg X-pitch and 10 deg Y-yaw so coplanar atoms keep 3D depth
    ax, ay = math.radians(14.0), math.radians(10.0)
    rx = np.array(
        [[1.0, 0.0, 0.0], [0.0, math.cos(ax), -math.sin(ax)], [0.0, math.sin(ax), math.cos(ax)]]
    )
    ry = np.array(
        [[math.cos(ay), 0.0, math.sin(ay)], [0.0, 1.0, 0.0], [-math.sin(ay), 0.0, math.cos(ay)]]
    )
    basis = (ry @ rx) @ basis

    all_pos = np.vstack([np.asarray(im["positions_A"], dtype=float) for im in imgs])
    center_ts = np.mean(np.asarray(imgs[len(imgs) // 2]["positions_A"], dtype=float), axis=0)
    max_r = float(np.max(np.linalg.norm(all_pos - center_ts, axis=1)))
    return np.round(basis, 5).tolist(), round(max(2.5, max_r), 3)


def _catmull_rom_svg_path(pts: List[Tuple[float, float]], samples_per_seg: int = 12) -> str:
    """Build smooth tensioned Catmull-Rom SVG path constrained cleanly through all nodes."""
    if len(pts) < 2:
        return ""
    if len(pts) == 2:
        return f"M {pts[0][0]:.2f},{pts[0][1]:.2f} L {pts[1][0]:.2f},{pts[1][1]:.2f}"
    y_min = min(p[1] for p in pts) - 6.0
    y_max = max(p[1] for p in pts) + 6.0
    out_pts: List[Tuple[float, float]] = [pts[0]]
    n = len(pts)
    for i in range(n - 1):
        p0 = pts[max(0, i - 1)]
        p1 = pts[i]
        p2 = pts[i + 1]
        p3 = pts[min(n - 1, i + 2)]
        for s in range(1, samples_per_seg + 1):
            t = s / samples_per_seg
            t2, t3 = t * t, t * t * t
            x = 0.5 * (
                (2.0 * p1[0])
                + (-p0[0] + p2[0]) * t
                + (2.0 * p0[0] - 5.0 * p1[0] + 4.0 * p2[0] - p3[0]) * t2
                + (-p0[0] + 3.0 * p1[0] - 3.0 * p2[0] + p3[0]) * t3
            )
            y = 0.5 * (
                (2.0 * p1[1])
                + (-p0[1] + p2[1]) * t
                + (2.0 * p0[1] - 5.0 * p1[1] + 4.0 * p2[1] - p3[1]) * t2
                + (-p0[1] + 3.0 * p1[1] - 3.0 * p2[1] + p3[1]) * t3
            )
            y = max(y_min, min(y_max, y))
            out_pts.append((x, y))
    return "M " + " L ".join(f"{x:.2f},{y:.2f}" for x, y in out_pts)


def _build_multi_neb_mep_overlay_svg(ctx: Dict[str, Any]) -> str:
    """Build 8-channel resolved-path energy landscape overlay SVG (stage 3, normalized arc length)."""
    x0, x1, y0, y1 = 62.0, 675.0, 28.0, 268.0
    e_min, e_max = -8.0, 76.0

    def _px(xi: float) -> float:
        return x0 + max(0.0, min(1.0, xi)) * (x1 - x0)

    def _py(kcal: float) -> float:
        clamped = max(e_min, min(e_max, kcal))
        return y1 - ((clamped - e_min) / (e_max - e_min)) * (y1 - y0)

    palette = {
        "CpZr_NMe2_betaH_elim": ("#7c3aed", "CpZr(NMe2)3 beta-H", "2.8", ""),
        "GaEt3_betaH_elim": ("#0284c7", "GaEt3 beta-H", "2.1", ""),
        "HCDS_SiCl2_elim": ("#0d9488", "HCDS 1,2-Cl", "2.0", ""),
        "DCDS_SiHCl_elim": ("#2563eb", "DCDS 1,2-H", "2.0", "5,3"),
        "TEOS_C2H4_elim": ("#ea580c", "TEOS C2H4", "2.1", ""),
        "TTIP_acetone_elim": ("#d97706", "TTIP Acetone", "2.1", ""),
        "TTIP_propene_elim": ("#dc2626", "TTIP Propene", "2.0", "6,3"),
        "TDMAT_NH3_transam": ("#059669", "TDMAT + NH3", "2.1", ""),
    }

    grid_svg: List[str] = []
    for tick_y in [0, 15, 30, 45, 60, 75]:
        yy = _py(float(tick_y))
        g_stroke = "#94a3b8" if tick_y == 0 else "#e2e8f0"
        g_width = "1.2" if tick_y == 0 else "0.9"
        g_dash = 'stroke-dasharray="4,3"' if tick_y != 0 else ""
        grid_svg.append(
            f'<line x1="{x0:.1f}" y1="{yy:.1f}" x2="{x1:.1f}" y2="{yy:.1f}" '
            f'stroke="{g_stroke}" stroke-width="{g_width}" {g_dash} />'
            f'<text x="{x0 - 8:.1f}" y="{yy + 3.5:.1f}" text-anchor="end" font-size="9.5" fill="#475569">{tick_y}</text>'
        )
    for step_x in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        xx = _px(step_x)
        grid_svg.append(
            f'<line x1="{xx:.1f}" y1="{y0:.1f}" x2="{xx:.1f}" y2="{y1:.1f}" stroke="#f1f5f9" stroke-width="1" />'
            f'<text x="{xx:.1f}" y="{y1 + 15:.1f}" text-anchor="middle" font-size="9.5" fill="#475569">{step_x:.1f}</text>'
        )

    curves_svg: List[str] = []
    legend_svg: List[str] = []
    leg_y = 40.0
    for r in ctx["rows"]:
        rid = r["reaction_id"]
        col, label, sw, dash = palette.get(rid, ("#475569", r["short"], "1.8", ""))
        land = r["landscape"]
        total = land["arc_A"][-1]
        coords = [(_px(a / total), _py(e)) for a, e in zip(land["arc_A"], land["rel_kcal_mol"])]

        path_d = _catmull_rom_svg_path(coords)
        dash_attr = f'stroke-dasharray="{dash}"' if dash else ""
        curves_svg.append(
            f'<path d="{path_d}" fill="none" stroke="{col}" stroke-width="{sw}" {dash_attr} stroke-linecap="round" opacity="0.92" />'
        )
        minima = set(land["minima_idx"])
        for idx, (cx, cy) in enumerate(coords):
            tip = f'{label} frame {idx}: {land["rel_kcal_mol"][idx]:.2f} kcal/mol'
            if idx in minima:
                curves_svg.append(
                    f'<rect x="{cx - 3.4:.1f}" y="{cy - 3.4:.1f}" width="6.8" height="6.8" fill="#0f172a" '
                    f'stroke="#ffffff" stroke-width="1.0"><title>{tip} (minimum)</title></rect>'
                )
            else:
                curves_svg.append(
                    f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="1.9" fill="#ffffff" stroke="{col}" stroke-width="0.8"><title>{tip}</title></circle>'
                )
        top = max(range(len(coords)), key=lambda i: land["rel_kcal_mol"][i])
        tx, ty = coords[top]
        curves_svg.append(
            f'<text x="{tx:.1f}" y="{ty - 7:.1f}" text-anchor="middle" font-size="8.4" font-weight="700" fill="{col}">{r["ea_7n"]:.1f}</text>'
        )
        legend_svg.append(
            f'<line x1="690" y1="{leg_y:.1f}" x2="712" y2="{leg_y:.1f}" stroke="{col}" stroke-width="{sw}" {dash_attr} />'
            f'<circle cx="701" cy="{leg_y:.1f}" r="3.2" fill="{col}" />'
            f'<text x="718" y="{leg_y + 3.5:.1f}" font-size="9.5" font-weight="700" fill="#1e293b">{label}</text>'
            f'<text x="718" y="{leg_y + 14.0:.1f}" font-size="8.3" fill="#64748b">Ea={r["ea_7n"]:.2f} ({"FS" if r["ea_point_type"] == "min" else _POINT_LABEL.get(r["ea_point_type"], r["ea_point_type"])})</text>'
        )
        leg_y += 28.5

    return f"""
          <svg viewBox="0 0 855 298" style="width:100%; height:auto; display:block; background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px;">
            <rect x="{x0:.1f}" y="{y0:.1f}" width="{x1 - x0:.1f}" height="{y1 - y0:.1f}" fill="#ffffff" stroke="#cbd5e1" />
            {''.join(grid_svg)}
            {''.join(curves_svg)}
            {''.join(legend_svg)}
            <text x="{(x0 + x1) / 2:.1f}" y="17" text-anchor="middle" font-size="11.2" font-weight="800" fill="#0f172a">All-8 Resolved-Path Energy Landscapes (EW-CI-NEB between minima, &#9632; = IS / Int / FS) vs &xi; = s / s_total</text>
            <text x="{(x0 + x1) / 2:.1f}" y="290" text-anchor="middle" font-size="10" font-weight="700" fill="#334155">Normalized Cartesian Arc Length &xi; (0 = IS &rarr; 1 = Adduct FS)</text>
            <text x="18" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="10" font-weight="700" fill="#334155" transform="rotate(-90 18 {(y0 + y1) / 2:.1f})">Relative Energy &Delta;E (kcal/mol)</text>
          </svg>"""


def _build_neb_explorer_shell(explorer_id: str, default_rxn: str = "CpZr_NMe2_betaH_elim") -> str:
    """Render mount container hydrated by client-side interactive visualizer of the stage-3 landscape."""
    return f"""
            <div class="neb-explorer-widget" id="neb-explorer-{explorer_id}" data-explorer-id="{explorer_id}" data-default-rxn="{default_rxn}" style="background:#ffffff; border:1px solid #cbd5e1; border-radius:10px; padding:16px; margin-bottom:20px;">
              <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:10px; margin-bottom:12px;">
                <div>
                  <div style="font-weight:800; font-size:1.02rem; color:#0f172a;">
                    [경로 인터랙티브 탐색기] 해결된 전체 경로(3단계 landscape)의 반응좌표(&xi;) 에너지 프로파일 &amp; 단계별 3D 구조
                  </div>
                  <div style="font-size:0.8rem; color:#64748b;">
                    반응 채널을 선택한 뒤 에너지 곡선 노드, 슬라이더 또는 자동 재생 버튼을 통해 IS &rarr; (TS, 중간체 Int) &rarr; FS 기하 변화를 탐색합니다. 이웃한 극소점 사이의 EW-CI-NEB 밴드를 이어 붙인 것으로, 극소점 frame은 정지점 그대로이고 TS frame은 성긴 밴드의 최고 이미지라 IRC로 확인한 saddle보다 최대 수 kcal/mol 낮을 수 있습니다(곡선 위 숫자는 정지점 값인 경로 E<sub>a</sub>).
                  </div>
                </div>
                <span class="badge badge-3g" id="neb-badge-{explorer_id}" style="font-size:0.75rem;">SevenNet stage-3 landscape</span>
              </div>
              <div class="neb-rxn-tabs" id="neb-tabs-{explorer_id}" style="display:flex; flex-wrap:wrap; gap:6px; margin-bottom:14px;"></div>
              <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 360px), 1fr)); gap:16px; align-items:start;">
                <div style="background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px; padding:12px;">
                  <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:6px;">
                    <span style="font-weight:700; font-size:0.86rem; color:#1e293b;">반응좌표 에너지 프로파일 (&Delta;E vs &xi; / s)</span>
                    <span id="neb-curve-meta-{explorer_id}" style="font-size:0.74rem; font-family:'JetBrains Mono'; color:#475569;"></span>
                  </div>
                  <div id="neb-energy-svg-host-{explorer_id}"></div>
                  <div id="neb-bond-table-host-{explorer_id}" style="margin-top:10px;"></div>
                </div>
                <div style="background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px; padding:12px;">
                  <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:6px; margin-bottom:6px;">
                    <span style="font-weight:700; font-size:0.86rem; color:#1e293b;">단계별 3D 분자 구조 (드래그 회전 가능)</span>
                    <div style="display:flex; gap:4px; flex-wrap:wrap;">
                      <button type="button" class="neb-ctrl-btn" data-act="zoom-in" style="padding:2px 8px; font-size:0.74rem; border:1px solid #cbd5e1; background:#fff; border-radius:4px; cursor:pointer;">+</button>
                      <button type="button" class="neb-ctrl-btn" data-act="zoom-out" style="padding:2px 8px; font-size:0.74rem; border:1px solid #cbd5e1; background:#fff; border-radius:4px; cursor:pointer;">-</button>
                      <button type="button" class="neb-ctrl-btn" data-act="reset-view" style="padding:2px 8px; font-size:0.74rem; border:1px solid #cbd5e1; background:#fff; border-radius:4px; cursor:pointer;">반응면 정렬</button>
                      <button type="button" class="neb-ctrl-btn" data-act="toggle-labels" style="padding:2px 8px; font-size:0.74rem; border:1px solid #cbd5e1; background:#eef2ff; color:#3730a3; border-radius:4px; cursor:pointer;">원자 라벨</button>
                    </div>
                  </div>
                  <div id="neb-struct-svg-host-{explorer_id}" style="touch-action:none; cursor:grab; user-select:none;"></div>
                  <div style="margin-top:10px; display:flex; align-items:center; gap:8px; flex-wrap:wrap;">
                    <button type="button" class="neb-ctrl-btn" data-act="prev" style="padding:4px 10px; font-size:0.78rem; font-weight:700; border:1px solid #cbd5e1; background:#fff; border-radius:5px; cursor:pointer;">&lsaquo; 이전</button>
                    <button type="button" class="neb-ctrl-btn" data-act="play" id="neb-play-btn-{explorer_id}" style="padding:4px 12px; font-size:0.78rem; font-weight:700; border:1px solid #0284c7; background:#0284c7; color:#fff; border-radius:5px; cursor:pointer;">자동 재생</button>
                    <button type="button" class="neb-ctrl-btn" data-act="next" style="padding:4px 10px; font-size:0.78rem; font-weight:700; border:1px solid #cbd5e1; background:#fff; border-radius:5px; cursor:pointer;">다음 &rsaquo;</button>
                    <input type="range" min="0" max="1" value="0" id="neb-slider-{explorer_id}" style="flex:1; min-width:110px; accent-color:#7c3aed; cursor:pointer;" />
                    <button type="button" class="neb-ctrl-btn" data-act="jump-ts" style="padding:4px 9px; font-size:0.75rem; font-weight:700; border:1px solid #7c3aed; background:#f5f3ff; color:#6d28d9; border-radius:5px; cursor:pointer;">TS 이동</button>
                  </div>
                  <div id="neb-step-strip-{explorer_id}" style="display:grid; grid-template-columns:repeat(auto-fill, minmax(52px, 1fr)); gap:4px; margin-top:10px;"></div>
                </div>
              </div>
            </div>"""


def _landscape_explorer_images(
    r: Dict[str, Any], traj_dir: str
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], int]:
    """Explorer frames of the stage-3 landscape: (images, point_frames, frame of the path Ea point).

    `<rxn>_landscape.traj` can number equivalent atoms differently from the stage-1 band (segments are
    matched end to end, HCDS swaps its Cl/Si atoms), so every frame is renumbered onto the stage-1 FS and
    the band's bond-probe indices then read the right atoms. The stationary FS is not used: it is renumbered
    onto the path's TS, which can move a different equivalent atom (HCDS: Cl7 instead of the band's Cl5).
    Positions are kept to 0.01 A and the explorer computes the bond-probe lengths from them (keeps the
    payload small).
    """
    from ase import Atoms
    from ase.io import read
    from run_sevenn_decomp_neb_benchmark import match_atoms

    rid = r["reaction_id"]
    frames = read(os.path.join(traj_dir, f"{rid}_landscape.traj"), ":")
    fs = Atoms(frames[-1].get_chemical_symbols(), positions=r["band_trajectory"]["images"][-1]["positions_A"])
    _, perm = match_atoms(frames[-1], fs)
    land = r["landscape"]
    arc, rel = land["arc_A"], land["rel_kcal_mol"]
    images: List[Dict[str, Any]] = []
    for k, at in enumerate(frames):
        images.append(
            {
                "index": k,
                "reaction_coord_A": round(arc[k], 3),
                "reaction_coord_norm": round(arc[k] / arc[-1], 4),
                "energy_rel_kcal_mol": round(rel[k], 2),
                "positions_A": np.round(at.get_positions()[perm], 2).tolist(),
            }
        )
    # Path points -> frames: minima are the segment joints, a TS / band top is its segment's highest frame.
    mins = land["minima_idx"]
    pts = r["path_points"]
    point_frames: List[Dict[str, Any]] = []
    n_min = 0
    for i, p in enumerate(pts):
        if p["type"].startswith("min"):
            frame = mins[n_min]
            label = "IS" if i == 0 else ("FS" if i == len(pts) - 1 else "Int")
            n_min += 1
        else:
            lo, hi = mins[n_min - 1], mins[n_min]
            frame = lo + int(np.argmax(rel[lo:hi + 1]))
            label = "TS" if p["type"] == "ts" else "top"
        point_frames.append({"frame": frame, "label": label, "rel": p["rel"]})
    ea_frame = point_frames[int(np.argmax([p["rel"] for p in pts]))]["frame"]
    return images, point_frames, ea_frame


def build_neb_trajectory_payload_json(
    neb_bench_path: str,
    unified_db_path: str,
) -> str:
    """Serialize the 8 stage-3 landscapes (whole resolved paths) & 3D coordinates for the HTML explorer."""
    ctx = compute_neb_kinetics_context(neb_bench_path, unified_db_path)
    ordered_ids = [
        "CpZr_NMe2_betaH_elim",
        "GaEt3_betaH_elim",
        "HCDS_SiCl2_elim",
        "DCDS_SiHCl_elim",
        "TEOS_C2H4_elim",
        "TTIP_acetone_elim",
        "TTIP_propene_elim",
        "TDMAT_NH3_transam",
    ]
    traj_dir = os.path.join(os.path.dirname(neb_bench_path), "neb_traj")
    rows_out: List[Dict[str, Any]] = []
    for rid in ordered_ids:
        r = ctx["by_id"].get(rid)
        if not r:
            continue
        traj = r["band_trajectory"]
        images_payload, point_frames, ea_frame = _landscape_explorer_images(r, traj_dir)
        symbols = traj["symbols"]
        reactive_indices = traj["reactive_indices"]
        bond_pairs = traj["bond_probe_pairs"]
        total_arc = images_payload[-1]["reaction_coord_A"]
        basis, view_radius = _compute_reaction_camera_basis(
            {"images": images_payload, "symbols": symbols, "reactive_indices": reactive_indices}
        )

        rows_out.append(
            {
                "reaction_id": rid,
                "short": r["short"],
                "precursor_id": r["precursor_id"],
                "precursor_name": r["precursor_name"],
                "equation": r["equation"],
                "mechanism": r["mechanism"],
                "lit_doi": r["lit_doi"],
                "ea_lit": r["ea_lit"],
                "ea_cineb": r["ea_cineb"],
                "ea_path": r["ea_7n"],
                "de_adduct": r["de_adduct"],
                "de_sep": r["de_sep"],
                "ts_image_index": ea_frame,
                "point_frames": point_frames,
                "ea_point_type": r["ea_point_type"],
                "t_range_c": r["t_range_c"],
                "t1_7n_1e13": round(r["t1_7n_1e13"], 1),
                "symbols": symbols,
                "reactive_indices": reactive_indices,
                "bond_probe_pairs": bond_pairs,
                "best_basis": basis,
                "view_radius_A": view_radius,
                "total_arc_length_A": total_arc,
                "images": images_payload,
            }
        )
    # Frames travel as columns (arc length, energy) and positions as integers in 0.01 A, frame 0 absolute and
    # later frames as deltas to the previous frame (about 60% smaller than per-frame float objects);
    # report_neb.js and decode_trajectory_payload rebuild ``images``.
    for row in rows_out:
        imgs = row.pop("images")
        row["frame_arc_A"] = [im["reaction_coord_A"] for im in imgs]
        row["frame_e_rel"] = [im["energy_rel_kcal_mol"] for im in imgs]
        q = np.rint(np.array([im["positions_A"] for im in imgs]) * 100.0).astype(int)
        row["pos_q"] = np.concatenate([q[:1], np.diff(q, axis=0)]).reshape(len(q), -1).tolist()
    raw = json.dumps({"reactions": rows_out}, separators=(",", ":"))
    return raw.replace("</", "<\\/")


def decode_trajectory_payload(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Rebuild ``images`` (as ``_landscape_explorer_images`` makes them) in a parsed trajectory payload, in place."""
    for row in payload["reactions"]:
        arc, e_rel = row.pop("frame_arc_A"), row.pop("frame_e_rel")
        q = np.cumsum(np.asarray(row.pop("pos_q"), dtype=int), axis=0)
        row["images"] = [
            {
                "index": k,
                "reaction_coord_A": arc[k],
                "reaction_coord_norm": round(arc[k] / arc[-1], 4),
                "energy_rel_kcal_mol": e_rel[k],
                "positions_A": (q[k].reshape(-1, 3) / 100.0).tolist(),
            }
            for k in range(len(arc))
        ]
    return payload


def build_neb_storyline_html(
    neb_bench_path: str,
    unified_db_path: str,
) -> str:
    """Build concise Storyline Step 5 summary cards, interactive MEP/3D explorer, and plot."""
    ctx = compute_neb_kinetics_context(neb_bench_path, unified_db_path)
    s = ctx["summary"]
    cg = ctx["corr_gas"]
    cpzr = ctx["by_id"]["CpZr_NMe2_betaH_elim"]
    hcds = ctx["by_id"]["HCDS_SiCl2_elim"]
    sel = s["ttip_selectivity"]
    ex_prop = [abs(r["signed_err"]) for r in ctx["rows"] if r["reaction_id"] != "TTIP_propene_elim"]
    mae_ex_propene = sum(ex_prop) / len(ex_prop)
    svg_html = _build_neb_kinetics_svg(ctx)
    explorer_html = _build_neb_explorer_shell("storyline", "CpZr_NMe2_betaH_elim")

    return rf"""
            <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap:16px; margin-bottom:20px;">
              <div style="background:#f8fafc; border:1px solid #e2e8f0; border-left:4px solid #0284c7; border-radius:6px; padding:16px;">
                <div style="font-size:0.8rem; font-weight:700; color:#64748b;">8대 반응경로 장벽 정합성 (경로 최고점 E<sub>a</sub>)</div>
                <div style="font-size:1.75rem; font-weight:800; color:#0369a1; margin:4px 0;">MAE {s['mae_ea_path_kcal_mol']:.2f} kcal/mol</div>
                <div style="font-size:0.8rem; color:#475569;">RMSE <strong>{s['rmse_ea_path_kcal_mol']:.2f}</strong>, Bias <strong>{s['bias_ea_path_kcal_mol']:+.2f}</strong> kcal/mol; <code>TTIP(pro)</code> 제외 7종 MAE <strong>{mae_ex_propene:.2f}</strong>; CI-NEB 최고 이미지 기준 MAE {s['mae_ea_kcal_mol']:.2f}</div>
              </div>

              <div style="background:#f8fafc; border:1px solid #e2e8f0; border-left:4px solid #7c3aed; border-radius:6px; padding:16px;">
                <div style="font-size:0.8rem; font-weight:700; color:#64748b;">CpZr(NMe<sub>2</sub>)<sub>3</sub> 신규 검증 (ZAC)</div>
                <div style="font-size:1.75rem; font-weight:800; color:#6d28d9; margin:4px 0;">{cpzr['ea_7n']:.2f} vs {cpzr['ea_lit']:.2f} kcal/mol</div>
                <div style="font-size:0.8rem; color:#475569;">해결된 경로 {_path_str(cpzr)}: 최고점은 흡열 FS(HNMe<sub>2</sub> 부가체), 예측 $T_{{1\%}}$ = <strong>{cpzr['t1_7n_1e13']:.1f}&deg;C</strong> (실험 305&ndash;350&deg;C)</div>
              </div>

              <div style="background:#f8fafc; border:1px solid #e2e8f0; border-left:4px solid #059669; border-radius:6px; padding:16px;">
                <div style="font-size:0.8rem; font-weight:700; color:#64748b;">기상 단분자 T<sub>decomp</sub> 상관성 (N={cg['n']})</div>
                <div style="font-size:1.75rem; font-weight:800; color:#047857; margin:4px 0;">r = {cg['r_7n']:.3f} (BDE {cg['r_bde']:.3f})</div>
                <div style="font-size:0.8rem; color:#475569;">문헌 장벽 $r={cg['r_lit']:.3f}$; SevenNet 경로 E<sub>a</sub> vs 기상 5종 실험 T<sub>decomp</sub> 중간값 (표본 5개)</div>
              </div>

              <div style="background:#f8fafc; border:1px solid #e2e8f0; border-left:4px solid #d97706; border-radius:6px; padding:16px;">
                <div style="font-size:0.8rem; font-weight:700; color:#64748b;">NEB 자동화 판정 &amp; 온도 불확도</div>
                <div style="font-size:1.75rem; font-weight:800; color:#b45309; margin:4px 0;">&plusmn;{ctx['dt_halfwidth_c']:.1f}&deg;C</div>
                <div style="font-size:0.8rem; color:#475569;">경로 분할(Sella saddle + IRC): IRC로 확인한 saddle <strong>{s['n_path_saddles_irc_checked']}</strong>개, 쓸 수 있는 saddle이 없어 band 최고점을 쓴 구간 <strong>{s['n_path_band_tops_without_saddle']}</strong>개, E<sub>a</sub> = FS인 반응 {s['n_ea_path_at_fs']}개</div>
              </div>
            </div>

            {explorer_html}

            <div style="background:#ffffff; border:1px solid #cbd5e1; border-radius:8px; padding:16px; margin-bottom:18px;">
              <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:8px;">
                <div style="font-weight:700; font-size:1.0rem; color:#0f172a;">
                  [NEB Kinetics Plot] 8대 반응 장벽 정합성 및 E<sub>a</sub><sup>path</sup> 대 실험 T<sub>decomp</sub> 연계 분포
                </div>
                <span class="badge badge-3g" style="font-size:0.74rem;">8 Channels &bull; FS Topology {s['n_valid_fs_topology']}/{s['n_reactions']} &bull; IRC-checked saddles {s['n_path_saddles_irc_checked']}</span>
              </div>
              {svg_html}
              <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:12px; margin-top:12px; padding:12px 14px; background:#f0f9ff; border:1px solid #bae6fd; border-left:4px solid #0284c7; border-radius:6px;">
                <div style="font-size:0.83rem; color:#1e3a8a; line-height:1.55; max-width:740px;">
                  <strong>핵심 결론:</strong> 정적 균일 해리 지표(<code>BDE_min</code>)는 <code>CpZr(NMe2)3</code>({cpzr['bde_min']:.2f} kcal/mol) &gt; <code>HCDS</code>({hcds['bde_min']:.2f} kcal/mol)로 내열성을 오판하지만, SevenNet 경로 E<sub>a</sub>는 리간드 간 협동 &beta;-H 제거 경로(CpZr {cpzr['ea_7n']:.2f} &lt; HCDS {hcds['ea_7n']:.2f} kcal/mol)로 실험 $T_{{\text{{decomp}}}}$ 순서를 따릅니다. 두 값의 차이({hcds['ea_7n'] - cpzr['ea_7n']:.1f} kcal/mol, 문헌 {hcds['ea_lit'] - cpzr['ea_lit']:.1f})는 MAE({s['mae_ea_path_kcal_mol']:.2f})보다 {'작습니다' if hcds['ea_7n'] - cpzr['ea_7n'] < s['mae_ea_path_kcal_mol'] else '큽니다'}. 단, <code>TTIP</code>의 산화물 표면 자가촉매 하강과 <code>TDMAT</code>/<code>CpZr</code>의 공반응 교환 대비 자가분해 차이로 인해, ALD 공정창 판정은 이중 장벽($E_a^{{\text{{self-decomp}}}} - E_a^{{\text{{surface/ALD}}}}$) 체계로 해석해야 합니다.
                </div>
                <button type="button" onclick="jumpToTechnicalSection('neb-decomp-kinetics')" class="btn-pdf" style="background:#0369a1; color:#fff; border-color:#0369a1; cursor:pointer;">
                  Section 17 상세 분석 보기 &rarr;
                </button>
              </div>
            </div>"""


def build_neb_technical_html(
    neb_bench_path: str,
    unified_db_path: str,
) -> str:
    """Build full Section 17 technical cards (tables, CpZr analysis, Arrhenius, Mermaid)."""
    ctx = compute_neb_kinetics_context(neb_bench_path, unified_db_path)
    s = ctx["summary"]
    cg = ctx["corr_gas"]
    ca = ctx["corr_all_uni"]
    cpzr = ctx["by_id"]["CpZr_NMe2_betaH_elim"]
    cpzr_bonds = cpzr["bond_lengths_A"]
    by_id = ctx["by_id"]
    st1 = ctx["settings"]
    psett = st1["path_resolution"]
    cpzr_ts = next(p for p in cpzr["path_points"] if p["type"] == "ts")
    svg_html = _build_neb_kinetics_svg(ctx)
    mep_overlay_svg = _build_multi_neb_mep_overlay_svg(ctx)
    explorer_tech_html = _build_neb_explorer_shell("technical", "CpZr_NMe2_betaH_elim")

    # Build Table 17-1 rows (all 8 benchmarked reactions)
    bench_rows_html: List[str] = []
    for r in ctx["rows"]:
        bde_str = f"{r['bde_min']:.2f}" if r["bde_min"] is not None else "-"
        conv_badge = (
            '<span style="color:#059669; font-weight:700;">Yes</span>'
            if r["converged"]
            else '<span style="color:#b45309; font-weight:600;">No</span>'
        )
        bond_summary = ", ".join(
            f"{k.split('_', 1)[1]}: {v['IS_A']}→<strong>{v['TS_A']}</strong>→{v['FS_A']}"
            for k, v in list(r["bond_lengths_A"].items())[:2]
        )
        row_bg = "background:#f5f3ff;" if r["reaction_id"] == "CpZr_NMe2_betaH_elim" else ""
        doi_url = f"https://doi.org/{r['lit_doi']}"
        bench_rows_html.append(
            f"""
              <tr style="{row_bg}">
                <td><strong>{r['short']}</strong><br><span style="font-size:0.73rem; color:#64748b;"><code>{r['precursor_id']}</code></span></td>
                <td><code style="font-size:0.75rem;">{r['equation']}</code><br><span style="font-size:0.74rem; color:#475569;">{r['mechanism']}</span></td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{bde_str}</td>
                <td style="text-align:center; font-family:'JetBrains Mono';"><strong>{r['ea_lit']:.2f}</strong><br><a href="{doi_url}" target="_blank" style="font-size:0.7rem;">{r['lit_doi']}</a></td>
                <td style="text-align:center; font-family:'JetBrains Mono'; color:#0369a1;"><strong>{r['ea_7n']:.2f}</strong></td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{r['signed_err']:+.2f}</td>
                <td style="font-size:0.74rem; font-family:'JetBrains Mono';">{_path_str(r)}</td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{r['ea_cineb']:.2f}<br>{r['fmax']:.3f} ({conv_badge})</td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{r['de_sep']:.2f}</td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{r['wall_time_s']:.0f} + {r['path_wall_time_s']:.0f} s</td>
                <td style="font-size:0.74rem; font-family:'JetBrains Mono';">{bond_summary}</td>
              </tr>"""
        )

    # Build Table 17-2 rows (Kinetic T_1% & Experimental T_decomp comparison)
    kin_order = [
        "CpZr_NMe2_betaH_elim",
        "GaEt3_betaH_elim",
        "DCDS_SiHCl_elim",
        "HCDS_SiCl2_elim",
        "TEOS_C2H4_elim",
        "TTIP_acetone_elim",
        "TDMAT_NH3_transam",
    ]
    kin_rows_html: List[str] = []
    for rid in kin_order:
        r = ctx["by_id"][rid]
        bde_str = f"{r['bde_min']:.2f}" if r["bde_min"] is not None else "-"
        t13_str = f"{r['t1_7n_1e13']:.1f}&deg;C" if r["t1_7n_1e13"] > 0 else f"{r['t1_7n_1e13']:.1f}&deg;C (공반응)"
        t14_str = f"{r['t1_7n_1e14']:.1f}&deg;C" if r["t1_7n_1e14"] > 0 else "-"
        regime_tag = {
            "gas_unimol": '<span class="badge badge-2g">기상 단분자</span>',
            "surface_catalytic": '<span class="badge" style="background:#fef3c7; color:#92400e;">표면 자가촉매</span>',
            "coreactant_ald": '<span class="badge" style="background:#dcfce7; color:#166534;">공반응 ALD 교환</span>',
        }.get(r["regime"], "-")
        kin_rows_html.append(
            f"""
              <tr>
                <td><strong>{r['short']}</strong> (<code>{r['precursor_id']}</code>)</td>
                <td style="text-align:center;">{regime_tag}</td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{bde_str}</td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{r['ea_lit']:.2f} / <strong style="color:#0369a1;">{r['ea_7n']:.2f}</strong></td>
                <td style="text-align:center; font-family:'JetBrains Mono';">{r['t1_lit_1e13']:.1f}&deg;C</td>
                <td style="text-align:center; font-family:'JetBrains Mono';"><strong>{t13_str}</strong><br><span style="font-size:0.72rem; color:#64748b;">(A=10<sup>14</sup>: {t14_str})</span></td>
                <td style="text-align:center; font-weight:700;">{r['t_range_c']}</td>
                <td style="font-size:0.79rem; color:#334155;">{r['ald_note']}</td>
              </tr>"""
        )

    return rf"""
        <!-- Card 1: 8-Channel SevenNet NEB Benchmark (resolved-path Ea) -->
        <div class="card" style="margin-bottom:24px; border-top:3px solid #0284c7;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:12px;">
            <h3 class="card-title" style="margin-bottom:0;">1. [8대 반응경로 NEB 벤치마크] 문헌 DFT·실험 장벽 대비 {ctx['model']} 정량 검증</h3>
            <span class="badge badge-2g">경로 E<sub>a</sub> MAE {s['mae_ea_path_kcal_mol']:.2f} &middot; RMSE {s['rmse_ea_path_kcal_mol']:.2f} kcal/mol &bull; FS {s['n_valid_fs_topology']}/{s['n_reactions']} &bull; IRC-checked saddles {s['n_path_saddles_irc_checked']}</span>
          </div>
          <p style="color:var(--text-secondary); font-size:0.9rem; line-height:1.65; margin-bottom:14px;">
            <code>database/mlip/{mlip.ACTIVE}/derived/benchmark_unified_latest_160.json</code> 내 실존 반도체 프리커서 및 대조군 7종(총 8개 반응 채널)을 <code>{mlip.label(mlip.NEB_TAG)}</code>로 3단계 계산했습니다{'' if mlip.NEB_TAG == mlip.ACTIVE else f'(경로 해석 결과가 이 모델에만 있어 NEB 절만 이 모델을 쓰고, 나머지 본문은 <code>{mlip.label()}</code> 기준입니다)'}. (1) ASE <code>improvedtangent</code> NEB + CI-NEB: 총 {st1['n_intermediate_images'] + 2}개 이미지, 에너지 가중 스프링 <code>k={st1['k_spring']:.2f}&ndash;{st1['k_spring_max']:.2f} eV/&Aring;&sup2;</code>, <code>FIRE maxstep={st1['maxstep_A']} &Aring;</code>, NEB f<sub>max</sub> {st1['neb_fmax_ev_A']} &rarr; CI f<sub>max</sub> {st1['cineb_fmax_ev_A']} eV/&Aring;. (2) 경로 분할: 밴드를 중간체에서 나누고 구간마다 Sella saddle 탐색, 허수 진동수 1개(&gt; {psett['imag_min_cm1']:.0f} cm<sup>-1</sup>) 확인, Sella IRC로 양 끝을 연결합니다. (3) 이웃한 극소점 사이를 성긴 EW-CI-NEB({psett['landscape_spacing_A']} &Aring; 간격, f<sub>max</sub> {psett['landscape_fmax_ev_A']})로 이어 전체 landscape를 얻습니다. SevenNet E<sub>a</sub>는 해결된 IS &rarr; FS 경로의 최고점이며(흡열 FS 포함), 1차 saddle 하나는 자신과 IRC 양 끝만 보증하므로 CI-NEB 최고 이미지 대신 이 값을 씁니다. FS 위상 검증 <strong>{s['n_valid_fs_topology']}/{s['n_reactions']}</strong>, 경로 E<sub>a</sub> 오차 <strong>MAE {s['mae_ea_path_kcal_mol']:.2f} kcal/mol</strong>(<code>TTIP propene</code> 제외 7종 참고값 {sum(abs(r['signed_err']) for r in ctx['rows'] if r['reaction_id'] != 'TTIP_propene_elim') / 7.0:.2f}), 평균 부호 편향 <strong>{s['bias_ea_path_kcal_mol']:+.2f} kcal/mol</strong>입니다(CI-NEB 최고 이미지 기준 MAE {s['mae_ea_kcal_mol']:.2f}, CI-NEB 수렴 {s['n_converged_cineb']}/{s['n_reactions']}). IRC로 확인한 saddle은 {s['n_path_saddles_irc_checked']}개이고, 쓸 수 있는 saddle이 없어 band 최고점을 쓴 구간이 {s['n_path_band_tops_without_saddle']}개입니다. 판정 기준값({psett['same_state_kcal_mol']} kcal/mol, {psett['imag_min_cm1']:.0f} cm<sup>-1</sup>, {psett['flat_kcal_mol']} kcal/mol, {psett['max_atom_jump_A']} &Aring;)은 이 8개 반응에서 정했고, 표본 8개로 산출한 MAE는 통계적 정밀도가 낮습니다.
          </p>

          <div style="margin-bottom:16px;">
            {svg_html}
          </div>

          <div style="overflow-x:auto;">
            <table class="report-table" style="font-size:0.79rem;">
              <thead>
                <tr style="background:#f1f5f9;">
                  <th>프리커서 (ID)</th>
                  <th>반응식 &amp; 메커니즘</th>
                  <th style="text-align:center;">DB BDE<sub>min</sub><br>(kcal/mol)</th>
                  <th style="text-align:center;">문헌 E<sub>a</sub> &amp; DOI<br>(kcal/mol)</th>
                  <th style="text-align:center;">SevenNet 경로 E<sub>a</sub><br>(kcal/mol)</th>
                  <th style="text-align:center;">Signed Error<br>(kcal/mol)</th>
                  <th>해결된 경로 정지점 (kcal/mol)</th>
                  <th style="text-align:center;">CI-NEB 최고 이미지<br>f<sub>max</sub> (eV/&Aring;, 수렴)</th>
                  <th style="text-align:center;">&Delta;E<sub>sep</sub><sup>&infin;</sup><br>(kcal/mol)</th>
                  <th style="text-align:center;">계산 시간<br>(CI-NEB + 경로)</th>
                  <th>CI-NEB 밴드 결합 길이 (IS&rarr;최고 이미지&rarr;FS, &Aring;)</th>
                </tr>
              </thead>
              <tbody>
                {''.join(bench_rows_html)}
              </tbody>
            </table>
          </div>
        </div>

        <!-- Card 1-B: Resolved-Path Landscapes & Step-by-Step 3D Explorer of the Stage-1 CI-NEB Band -->
        <div class="card" id="neb-mep-explorer-card" style="margin-bottom:24px; border-top:3px solid #6366f1;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:12px;">
            <h3 class="card-title" style="margin-bottom:0;">1-B. [해결된 경로 에너지 landscape 및 단계별 3D 구조 시각화] 8대 반응 경로 탐색기</h3>
            <span class="badge" style="background:#e0e7ff; color:#3730a3; border:1px solid #c7d2fe;">Arc Length &xi; = s / s_total &bull; {st1['n_intermediate_images'] + 2}-Image CI-NEB Stepping</span>
          </div>
          <p style="color:var(--text-secondary); font-size:0.9rem; line-height:1.65; margin-bottom:14px;">
            상단 그림은 3단계 landscape입니다: 해결된 경로의 이웃한 극소점(&#9632;: IS, 중간체, FS) 사이를 EW-CI-NEB로 이어 붙인 전체 경로의 상대 에너지를 누적 데카르트 경로 길이(&Delta;s<sub>k</sub> = &#8214;<b>R</b><sub>k</sub> &minus; <b>R</b><sub>k&minus;1</sub>&#8214;<sub>F</sub>)로 정규화한 &xi; &isin; [0, 1]에 대해 그렸고, 숫자는 경로 E<sub>a</sub>입니다. 같은 경로는 <code>neb_traj/&lt;반응&gt;_landscape.traj</code>(전체 밴드)와 <code>&lt;반응&gt;_stationary.traj</code>(정지점)에 에너지와 함께 저장되어 <code>ase gui</code>로 열 수 있습니다. 하단 인터랙티브 탐색기는 같은 landscape의 모든 frame에 대해 &Delta;E(&xi;) 곡선, 3D 배위 구조, 활성 결합 길이 변화를 보여줍니다.
          </p>
          <div style="margin-bottom:18px;">
            {mep_overlay_svg}
          </div>
          {explorer_tech_html}
        </div>

        <!-- Card 2: Deep Dive on CpZr(NMe2)3 (ZAC, PREC_HK_07) -->
        <div class="card" style="margin-bottom:24px; border-top:3px solid #7c3aed;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:12px;">
            <h3 class="card-title" style="margin-bottom:0;">2. [CpZr 프리커서 심층 검증] CpZr(NMe<sub>2</sub>)<sub>3</sub>(ZAC, <code>PREC_HK_07</code>) 열분해 메커니즘 계산</h3>
            <span class="badge" style="background:#ede9fe; color:#5b21b6; border:1px solid #c4b5fd;">J. Phys. Chem. C 2022 &bull; DOI: 10.1021/acs.jpcc.2c04425</span>
          </div>
          <p style="color:var(--text-secondary); font-size:0.9rem; line-height:1.65; margin-bottom:14px;">
            고유전율 ZrO<sub>2</sub>/HZO ALD의 대표 이종 리간드 프리커서인 <code>Cp(NMe2)3Zr</code>(ZAC, <code>PREC_HK_07</code>)는 2D SMILES(<code>CN(C)[Zr](N(C)C)(N(C)C)C1=CC=CC1</code>)를 RDKit ETKDGv3/UFF로 임베딩할 경우 $\eta^1$-시클로펜타다이에닐 붕괴(<code>UFF Zr3</code> 미인식)가 발생합니다. 이를 해결하기 위해 $\eta^5$-piano-stool 초기 배위(<code>Zr&ndash;C(Cp) 2.60&ndash;2.62 &Aring;</code>, <code>Zr&ndash;N 2.07 &Aring;</code>)를 해석적으로 구축하고, Van 등(2022, <a href="https://doi.org/10.1021/acs.jpcc.2c04425" target="_blank">10.1021/acs.jpcc.2c04425</a>)이 보고한 두 가지 경쟁 열분해 경로를 범용 MLIAP인 SevenNet으로 검증하였습니다.
          </p>

          <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(290px, 1fr)); gap:16px; margin-bottom:14px;">
            <div style="background:#f5f3ff; border:1px solid #ddd6fe; border-left:4px solid #7c3aed; border-radius:6px; padding:14px;">
              <div style="font-weight:700; color:#5b21b6; font-size:0.92rem; margin-bottom:6px;">주 경로(Channel A): 리간드 간 &beta;-H 제거 및 HNMe<sub>2</sub> 이탈</div>
              <div style="font-size:0.83rem; color:#334155; line-height:1.6;">
                $$\text{{CpZr(NMe}}_2)_3 \longrightarrow \text{{CpZr(NMe}}_2)(\eta^2\text{{-N(Me)CH}}_2) + \text{{HNMe}}_2$$
                <ul style="margin:6px 0 0 18px; padding:0;">
                  <li><strong>활성화 장벽:</strong> SevenNet 경로 최고점 <strong>{cpzr['ea_7n']:.2f} kcal/mol</strong>(흡열 FS, CI-NEB 최고 이미지 {cpzr['ea_cineb']:.2f}) vs 문헌 M06L DFT <strong>{cpzr['ea_lit']:.2f} kcal/mol</strong> (144.9 kJ/mol, Signed Error {cpzr['signed_err']:+.2f} kcal/mol).</li>
                  <li><strong>해결된 경로:</strong> {_path_str(cpzr)}. 내부 TS({cpzr_ts['rel']:.2f} kcal/mol, 허수 진동수 1개 {abs(cpzr_ts['imag']):.0f}i)는 C<sub>&alpha;</sub>&ndash;H &rarr; N<sub>leave</sub>&ndash;H 양성자 이동이고, IRC 끝은 H가 옮겨간 HNMe<sub>2</sub> 배위 중간체입니다. 이후 HNMe<sub>2</sub> 이탈은 장벽 없이 FS까지 오르므로(Zr&ndash;N 이완 scan으로 확인) 최고점은 FS입니다. FS는 agostic Zr&middot;&middot;&middot;H 접촉이 있는 배좌이며, 이 접촉이 없는 배좌가 3.7 kcal/mol 낮습니다(배좌 탐색은 보류).</li>
                  <li><strong>CI-NEB 밴드 결합 길이 (IS &rarr; 최고 이미지 &rarr; FS):</strong> (<code>C<sub>&alpha;</sub>&ndash;H</code>: {cpzr_bonds['breaking_Ca_H']['IS_A']}&rarr;<strong>{cpzr_bonds['breaking_Ca_H']['TS_A']}</strong>&rarr;{cpzr_bonds['breaking_Ca_H']['FS_A']} &Aring;; <code>N<sub>leave</sub>&ndash;H</code>: {cpzr_bonds['forming_Nleave_H']['IS_A']}&rarr;<strong>{cpzr_bonds['forming_Nleave_H']['TS_A']}</strong>&rarr;{cpzr_bonds['forming_Nleave_H']['FS_A']} &Aring;; 메탈라사이클 <code>Zr&ndash;C<sub>&alpha;</sub></code>: {cpzr_bonds['forming_Zr_Ca']['IS_A']}&rarr;<strong>{cpzr_bonds['forming_Zr_Ca']['TS_A']}</strong>&rarr;{cpzr_bonds['forming_Zr_Ca']['FS_A']} &Aring;).</li>
                  <li><strong>결합 열역학:</strong> 반응 부가체(&Delta;E<sub>adduct</sub> = +{cpzr['de_adduct']:.2f} kcal/mol)를 거쳐 기상 완전 분리 시 &Delta;E<sub>sep</sub> = +{cpzr['de_sep']:.2f} kcal/mol (문헌 ~20.8 kcal/mol).</li>
                </ul>
              </div>
            </div>

            <div style="background:#f8fafc; border:1px solid #cbd5e1; border-left:4px solid #0d9488; border-radius:6px; padding:14px;">
              <div style="font-weight:700; color:#0f766e; font-size:0.92rem; margin-bottom:6px;">경쟁 경로(Channel B) 대비 Cp 구경꾼 리간드 내열 효과</div>
              <div style="font-size:0.83rem; color:#334155; line-height:1.6;">
                $$\text{{CpZr(NMe}}_2)_3 \longrightarrow \text{{Zr(NMe}}_2)_2(\eta^2\text{{-N(Me)CH}}_2) + \text{{C}}_5\text{{H}}_6$$
                <ul style="margin:6px 0 0 18px; padding:0;">
                  <li><strong>Cp 이탈 열역학 장벽:</strong> 분리 생성물 에너지차 &Delta;E<sub>sep</sub> = <strong>+{cpzr['de_sep_channel_b']:.2f} kcal/mol</strong>로 Channel A 경로 E<sub>a</sub>({cpzr['ea_7n']:.2f})보다 {cpzr['de_sep_channel_b'] - cpzr['ea_7n']:+.2f} kcal/mol {'높아, 초기 열분해에서 Cp 탈리가 억제된다는 문헌 결론과 일치합니다' if cpzr['de_sep_channel_b'] > cpzr['ea_7n'] else '낮아, Cp 탈리가 억제된다는 문헌 결론과 어긋납니다'}(열역학 하한이며 Channel B 장벽은 계산하지 않음).</li>
                  <li><strong>TDMAZ 대비 ALD 창 확장 원리:</strong> <code>Zr(NMe2)4</code>(TDMAZ)은 &minus;NMe<sub>2</sub> 4개가 순차 탈리되며 반응성 높은 Zr 표면을 노출하는 반면, <code>CpZr(NMe2)3</code>는 처음 2개의 &minus;NMe<sub>2</sub>만 표면 &minus;OH와 저에너지(0.22/0.16 eV) 교환 후 난분해성 <code>O<sub>2</sub>ZrCp(NMe<sub>2</sub>)<sup>*</sup></code> 표면을 유지(Cp 탈리 장벽 1.66&ndash;2.26 eV)하여 305&ndash;350&deg;C 영역까지 자기제한적 성장을 보존합니다.</li>
                </ul>
              </div>
            </div>
          </div>
        </div>

        <!-- Card 3: ALD T_decomp Kinetic Linkage -->
        <div class="card" style="margin-bottom:24px; border-top:3px solid #059669;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:12px;">
            <h3 class="card-title" style="margin-bottom:0;">3. [ALD 열분해 온도(T<sub>decomp</sub>) 연계 분석] E<sub>a</sub><sup>path</sup> &middot; BDE<sub>min</sub> 및 이중 장벽 공정창</h3>
            <span class="badge" style="background:#dcfce7; color:#166534; border:1px solid #86efac;">Gas-Phase r = {cg['r_7n']:.3f} vs BDE r = {cg['r_bde']:.3f}</span>
          </div>

          <div class="math-callout" style="margin-bottom:14px;">
            <strong>1차 단분자 열분해 속도론 및 ALD 이중 장벽 공정창 정식화:</strong><br>
            $$k(T) = A \exp\!\left(-\frac{{E_a}}{{R T}}\right), \qquad T_{{\text{{decomp}}}}(\chi, t_{{\text{{res}}}}) = \frac{{E_a}}{{R \ln\!\left(\dfrac{{A \, t_{{\text{{res}}}}}}{{-\ln(1 - \chi)}}\right)}}, \qquad \Delta T_{{\text{{decomp}}}} \approx \frac{{\Delta E_a}}{{R \ln\!\left(\dfrac{{A \, t_{{\text{{res}}}}}}{{-\ln(1 - \chi)}}\right)}}$$
            $$\Delta E_{{\text{{window}}}} \equiv E_a^{{\text{{self-decomp}}}} - E_a^{{\text{{co-reactant / surface}}}} \gg 0 \quad \Longrightarrow \quad T_{{\text{{onset}}}}^{{\text{{ALD}}}}\big(E_a^{{\text{{co-reactant}}}}\big) &lt; T_{{\text{{process}}}} &lt; T_{{\text{{decomp}}}}^{{\text{{eff}}}}\big(E_a^{{\text{{self-decomp, surf}}}}\big)$$
          </div>

          <div style="overflow-x:auto; margin-bottom:14px;">
            <table class="report-table" style="font-size:0.8rem;">
              <thead>
                <tr style="background:#f1f5f9;">
                  <th>프리커서</th>
                  <th style="text-align:center;">지배 메커니즘 구분</th>
                  <th style="text-align:center;">DB BDE<sub>min</sub><br>(kcal/mol)</th>
                  <th style="text-align:center;">문헌 / SevenNet E<sub>a</sub><br>(kcal/mol)</th>
                  <th style="text-align:center;">이론 $T_{{1\%}}$ (문헌)<br>(A=10<sup>13</sup> s<sup>-1</sup>)</th>
                  <th style="text-align:center;">이론 $T_{{1\%}}$ (SevenNet)<br>(A=10<sup>13</sup> / 10<sup>14</sup>)</th>
                  <th style="text-align:center;">실험 기상/공정<br>T<sub>decomp</sub> (&deg;C)</th>
                  <th>공정창 및 촉매 편차 해석</th>
                </tr>
              </thead>
              <tbody>
                {''.join(kin_rows_html)}
              </tbody>
            </table>
          </div>

          <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(290px, 1fr)); gap:14px;">
            <div style="background:#f0fdf4; border:1px solid #bbf7d0; border-left:4px solid #059669; border-radius:6px; padding:12px;">
              <div style="font-weight:700; color:#166534; font-size:0.88rem; margin-bottom:4px;">(1) 무촉매 기상 5종에서의 BDE<sub>min</sub> 한계 극복</div>
              <p style="font-size:0.81rem; color:#14532d; line-height:1.55; margin:0;">
                무촉매 기상 분해 5종(<code>CpZr</code>, <code>GaEt3</code>, <code>DCDS</code>, <code>HCDS</code>, <code>TEOS</code>)에서 실험 $T_{{\text{{decomp}}}}$ 중간값과의 Pearson Correlation은 <strong>문헌 E<sub>a</sub> $r={cg['r_lit']:.3f}$</strong>, <strong>SevenNet 경로 E<sub>a</sub> $r={cg['r_7n']:.3f}$</strong>인 반면 정적 <code>BDE_min</code>은 <strong>$r={cg['r_bde']:.3f}$</strong>에 그칩니다. 특히 <code>CpZr(NMe2)3</code>(BDE {by_id['CpZr_NMe2_betaH_elim']['bde_min']:.2f})와 <code>GaEt3</code>(BDE {by_id['GaEt3_betaH_elim']['bde_min']:.2f})는 BDE로는 <code>HCDS</code>(BDE {by_id['HCDS_SiCl2_elim']['bde_min']:.2f})와 비슷하거나 높지만, 저에너지 협동 &beta;-H 제거 경로를 통해 <code>HCDS</code>보다 약 200&deg;C 낮은 온도에서 열분해됩니다. SevenNet 경로 E<sub>a</sub>(CpZr {by_id['CpZr_NMe2_betaH_elim']['ea_7n']:.2f}, GaEt3 {by_id['GaEt3_betaH_elim']['ea_7n']:.2f}, HCDS {by_id['HCDS_SiCl2_elim']['ea_7n']:.2f} kcal/mol)도 같은 순서를 주지만, HCDS와의 차이는 문헌(CpZr {by_id['CpZr_NMe2_betaH_elim']['ea_lit']:.2f}, GaEt3 {by_id['GaEt3_betaH_elim']['ea_lit']:.2f}, HCDS {by_id['HCDS_SiCl2_elim']['ea_lit']:.2f})보다 작습니다.
              </p>
            </div>
            <div style="background:#fffbeb; border:1px solid #fde68a; border-left:4px solid #d97706; border-radius:6px; padding:12px;">
              <div style="font-weight:700; color:#92400e; font-size:0.88rem; margin-bottom:4px;">(2) 표면 자가촉매(TTIP) 및 공반응 교환(TDMAT) 구분</div>
              <p style="font-size:0.81rem; color:#78350f; line-height:1.55; margin:0;">
                표면 촉매 효과가 강한 <code>TTIP</code>를 포함하면 6종 Pearson Correlation은 $r_{{\text{{lit}}}}={ca['r_lit']:.3f}$, $r_{{\text{{7net}}}}={ca['r_7n']:.3f}$로 하락합니다. 이는 <code>TTIP</code> 기상 장벽({ctx['by_id']['TTIP_acetone_elim']['ea_7n']:.2f} kcal/mol &rarr; $T_{{1\%}}$ {ctx['by_id']['TTIP_acetone_elim']['t1_7n_1e13']:.1f}&deg;C)이 성장 중인 TiO<sub>2</sub> 표면에서 $E_{{a,\text{{app}}}}\sim 20\text{{--}}40\text{{ kcal/mol}}$로 낮아지기 때문입니다(<a href="https://doi.org/10.1021/acs.jpca.7b09904" target="_blank">10.1021/acs.jpca.7b09904</a>). 또한 <code>TDMAT+NH3</code>({ctx['by_id']['TDMAT_NH3_transam']['ea_7n']:.2f} kcal/mol)는 목적 ALD 교환 장벽이므로, 실제 열분해 상한(200&ndash;220&deg;C)은 단분자 &beta;-H 자가분해 장벽(39.3 kcal/mol)과의 이중 장벽 차이로 판정해야 합니다.
              </p>
            </div>
          </div>
        </div>

        <!-- Card 4: Automation Feasibility & Stage-3 Architecture -->
        <div class="card" style="margin-bottom:24px; border-top:3px solid #d97706;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:12px;">
            <h3 class="card-title" style="margin-bottom:0;">4. [NEB 자동화 타당성 평가] 연산 비용 &middot; 실패 모드 진단 및 Stage-3 계층형 파이프라인 설계</h3>
            <span class="badge" style="background:#fef3c7; color:#92400e; border:1px solid #fcd34d;">Stage-3 Selective Pipeline &bull; CI-NEB + 경로 분할</span>
          </div>

          <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap:14px; margin-bottom:16px;">
            <div style="background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px; padding:13px;">
              <div style="font-weight:700; color:#0f172a; font-size:0.86rem; margin-bottom:4px;">정밀도 대 속도론적 온도 민감도</div>
              <div style="font-size:0.8rem; color:#475569; line-height:1.5;">
                1차 속도론($A=10^{{13}}\text{{ s}}^{{-1}}, t_{{\text{{res}}}}=1\text{{ s}}, \chi=1\%$)에서 <code>MAE = {s['mae_ea_kcal_mol']:.2f} kcal/mol</code>은 <strong>&plusmn;{ctx['dt_halfwidth_c']:.1f}&deg;C</strong>의 $T_{{\text{{decomp}}}}$ 불확도에 해당합니다. 따라서 정밀 공정 온도 예측기보다는 <strong>저내열(&le;350&deg;C) vs 고내열(&ge;500&deg;C) 프리커서 계층 선별 필터</strong>로 운용하는 것이 적합합니다.
              </div>
            </div>
            <div style="background:#f8fafc; border:1px solid #e2e8f0; border-radius:6px; padding:13px;">
              <div style="font-weight:700; color:#0f172a; font-size:0.86rem; margin-bottom:4px;">연산 비용 (GPU, flash)</div>
              <div style="font-size:0.8rem; color:#475569; line-height:1.5;">
                반응당 1단계 CI-NEB <code>{min(r['wall_time_s'] for r in ctx['rows']):.0f}&ndash;{max(r['wall_time_s'] for r in ctx['rows']):.0f} s</code>, 경로 분할 + landscape <code>{min(r['path_wall_time_s'] for r in ctx['rows']):.0f}&ndash;{max(r['path_wall_time_s'] for r in ctx['rows']):.0f} s</code>가 소요됩니다. 연한 진동 모드 영역에서 saddle 후보가 많은 반응(<code>TTIP</code> acetone)이 가장 오래 걸립니다. 대량 자동화에는 <strong>Stage 1&ndash;2 통과 후보 한정 실행</strong>이 필요합니다.
              </div>
            </div>
            <div style="background:#fef2f2; border:1px solid #fecaca; border-radius:6px; padding:13px;">
              <div style="font-weight:700; color:#991b1b; font-size:0.86rem; margin-bottom:4px;">TS seed 없는 시작 밴드의 3대 실패 유형 (SevenNet-0 초기 시도)</div>
              <div style="font-size:0.8rem; color:#7f1d1d; line-height:1.5;">
                TS seed 없이 IS&ndash;FS만으로 만든 시작 밴드는 (1) <code>GaEt3</code> C&ndash;H 균일 해리 이탈(102.70 kcal/mol), (2) <code>TTIP</code> 선행 Ti&ndash;O 절단 우회(71.23 kcal/mol), (3) <code>TEOS</code> 늦은 CI 점화로 인한 좁은 능선 미끄러짐(21.46 kcal/mol)으로 이어졌고, 별도로 <code>CpZr</code>는 RDKit 임베딩에서 &eta;<sup>1</sup>로 붕괴했습니다. 그래서 8개 반응 모두 반응 규칙으로 만든 TS seed를 거쳐 시작 밴드를 만듭니다(IS &rarr; seed, seed &rarr; FS 각각 선형 보간 후 IDPP). (3)과 같은 유형은 현재 모델에서도 균일 스프링으로 재현되어(TEOS 13&ndash;21 kcal/mol) 에너지 가중 스프링으로 해결했습니다.
              </div>
            </div>
          </div>

          <div class="mermaid">
flowchart LR
  S1["Stage 1-2: 정적 물리 스크리닝<br>(SAPIENS, V_bur, BDE_min)"] --> S2["반응 클래스 SMARTS 매칭<br>(beta-H, 4/6-원 고리, 1,2-이동)"]
  S2 --> S3["배위 보정 초기구조 생성<br>(eta^5 Piano-Stool / Kabsch 정렬)"]
  S3 --> S4["EW-CI-NEB 밴드<br>+ 경로 분할 (Sella saddle + IRC)"]
  S4 --> G{{"자동 품질 판정 기준<br>valid_fs &amp; IRC 연결 &amp; n_imag=1"}}
  G -- "Pass" --> K["Arrhenius T_1pct &amp; 이중 장벽<br>ALD 공정창(Delta E_window) 판정"]
  G -- "Fail / Flat" --> R["시딩/스텝 보정 재시도<br>또는 VASP DFT 이관"]
          </div>
        </div>
"""
