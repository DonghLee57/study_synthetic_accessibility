"""Top-level HTML report orchestrator for Synthetic Accessibility & Precursor DB.

Assembles the four modular view tabs:
  1. ``#tab-content-storyline``: Executive Summary (Steps 1-5)
  2. ``#tab-content-technical``: Deep Technical Report (Sections 1-22)
  3. ``#tab-content-database``: Unified 304-Entity 2D Structure DB Explorer
  4. ``#tab-content-brtheory``: Foundational Theory (2009 SAScore & 2024 BR-SAScore)

Applies lossless SVG/HTML compression via ``scripts/benchmark/html_common.py``
and writes ``index.html`` and ``synthetic_accessibility_report.html``.
"""

from __future__ import annotations

import base64, io, os, re, sys
from typing import Dict
from PIL import Image

BENCH_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scripts", "benchmark")
if BENCH_DIR not in sys.path:
    sys.path.insert(0, BENCH_DIR)

from br_sascore_theory_section import build_br_sascore_theory_html
from glossary_section import build_glossary_html
from intro_section import build_intro_html
from verification_section import build_verification_html
from db_explorer_section import build_db_explorer_and_sankey
from history_and_expansion_html_section import (
    build_patent_expansion_technical_html,
)
from html_common import COMPACT_REPORT_CSS, compress_html_report
from inverse_design_model import (
    build_inverse_design_technical_html,
    compute_inverse_design_analysis,
)
from ligand_coord_html_section import (
    analyze_precursor_coordination_and_ligands,
    build_ligand_coord_technical_html,
)
from main_report_sections import build_main_report_sections
from mechanistic_ml_model import (
    build_mechanistic_technical_html,
    evaluate_mechanistic_ml_models,
)
from redistribution_html_section import build_redistribution_technical_html
from neb_html_section import (
    build_neb_storyline_html,
    build_neb_technical_html,
    build_neb_trajectory_payload_json,
)


def _encode_schematic_data_uri(image_path: str, quality: int = 58, max_width: int = 980) -> str:
    """Encode a static schematic (SVG vector or raster WebP) as an inline data URI."""
    if image_path.lower().endswith(".svg"):
        with open(image_path, "r", encoding="utf-8") as fh:
            svg = re.sub(r"<!--.*?-->|<\?xml[^>]*\?>|<!DOCTYPE[^>]*>|<metadata>.*?</metadata>", "", fh.read(), flags=re.S).strip()
        svg = re.sub(r"(\d+\.\d)\d+", r"\1", re.sub(r">\s+<", "><", re.sub(r"\s{2,}", " ", svg))).replace("xlink:href=", "href=")
        return "data:image/svg+xml;base64," + base64.b64encode(svg.encode("utf-8")).decode("ascii")
    with Image.open(image_path) as img:
        rgb = img.convert("RGB")
        if rgb.width > max_width:
            rgb = rgb.resize((max_width, int(round(rgb.height * (max_width / rgb.width)))), Image.Resampling.LANCZOS)
        buf = io.BytesIO()
        rgb.save(buf, format="WEBP", quality=quality, method=6)
    return f"data:image/webp;base64,{base64.b64encode(buf.getvalue()).decode('ascii')}"

def _read_template_asset(filename: str) -> str:
    """Read a modular template asset from ``scripts/benchmark/templates``."""
    asset_path = os.path.join(BENCH_DIR, "templates", filename)
    with open(asset_path, "r", encoding="utf-8") as fh:
        return fh.read()


def build_full_report_html() -> str:
    """Assemble and compress the complete standalone HTML report.

    Physics/Algorithm:
        Executes each domain section builder, injects the modular tab templates
        into ``template.html``, replaces all dynamic data placeholders, and runs
        :func:`compress_html_report` for lossless SVG/table minification.

    Returns:
        Final compressed HTML document string.
    """
    main_placeholders, shared_ctx = build_main_report_sections()
    db_placeholders = build_db_explorer_and_sankey(shared_ctx)

    neb_bench_path = os.path.join("database", "external", "sevenn_decomp_neb_benchmark.json")
    unified_bench_path = os.path.join("database", "benchmark_unified_latest_160.json")
    expansion_cand_path = os.path.join("database", "external", "patent_lit_expansion_candidates.json")

    neb_decomp_storyline_html = build_neb_storyline_html(neb_bench_path, unified_bench_path)
    neb_decomp_technical_html = build_neb_technical_html(neb_bench_path, unified_bench_path)
    neb_trajectory_json = build_neb_trajectory_payload_json(neb_bench_path, unified_bench_path)

    ligand_coord_stats = analyze_precursor_coordination_and_ligands(unified_bench_path)
    ligand_coord_technical_html = build_ligand_coord_technical_html(
        unified_bench_path, stats=ligand_coord_stats
    )

    inverse_design_stats = compute_inverse_design_analysis(unified_bench_path)
    inverse_design_technical_html = build_inverse_design_technical_html(
        unified_bench_path, inv_stats=inverse_design_stats
    )

    mech_ml_stats = evaluate_mechanistic_ml_models(unified_bench_path, neb_bench_path)
    mechanistic_ml_technical_html = build_mechanistic_technical_html(
        unified_bench_path, neb_bench_path, mech_stats=mech_ml_stats
    )

    patent_expansion_technical_html = build_patent_expansion_technical_html(
        expansion_cand_path, unified_bench_path
    )
    redistribution_technical_html = build_redistribution_technical_html(
        os.path.join("database", "external", "ligand_redistribution.json")
    )
    br_sascore_theory_html = build_br_sascore_theory_html()
    glossary_html = build_glossary_html()
    intro_html = build_intro_html()
    verification_html = build_verification_html()

    with open("template.html", "r", encoding="utf-8") as fh:
        html_doc = fh.read()

    shell_replacements: Dict[str, str] = {
        "<!-- REPORT_STYLES_PLACEHOLDER -->": _read_template_asset("report_styles.css") + COMPACT_REPORT_CSS,
        "<!-- TAB_PRESENTATION_SHELL_PLACEHOLDER -->": _read_template_asset("tab_presentation.html"),
        "<!-- TAB_STORYLINE_SHELL_PLACEHOLDER -->": _read_template_asset("tab_storyline.html"),
        "<!-- TAB_SA_STUDY_SHELL_PLACEHOLDER -->": _read_template_asset("tab_sa_study.html"),
        "<!-- TAB_TECHNICAL_SHELL_PLACEHOLDER -->": _read_template_asset("tab_technical.html"),
        "<!-- TAB_DATABASE_SHELL_PLACEHOLDER -->": _read_template_asset("tab_database.html"),
        "<!-- REPORT_MAIN_JS_PLACEHOLDER -->": _read_template_asset("report_main.js"),
        "<!-- REPORT_NEB_JS_PLACEHOLDER -->": _read_template_asset("report_neb.js"),
    }
    for token, content in shell_replacements.items():
        html_doc = html_doc.replace(token, content)

    section_replacements: Dict[str, str] = {
        "<!-- BR_SASCORE_THEORY_PLACEHOLDER -->": br_sascore_theory_html,
        "<!-- VERIFICATION_PLACEHOLDER -->": verification_html,
        **main_placeholders,
        **db_placeholders,
        "<!-- NEB_DECOMP_STORYLINE_PLACEHOLDER -->": neb_decomp_storyline_html,
        "<!-- NEB_DECOMP_TECHNICAL_PLACEHOLDER -->": neb_decomp_technical_html,
        "<!-- LIGAND_COORD_TECHNICAL_PLACEHOLDER -->": ligand_coord_technical_html,
        "<!-- INVERSE_DESIGN_TECHNICAL_PLACEHOLDER -->": inverse_design_technical_html,
        "<!-- MECHANISTIC_ML_TECHNICAL_PLACEHOLDER -->": mechanistic_ml_technical_html,
        "<!-- PATENT_EXPANSION_TECHNICAL_PLACEHOLDER -->": patent_expansion_technical_html,
        "<!-- LIGAND_REDISTRIBUTION_TECHNICAL_PLACEHOLDER -->": redistribution_technical_html,
        "<!-- GLOSSARY_PLACEHOLDER -->": glossary_html,
        "<!-- INTRO_PLACEHOLDER -->": intro_html,
        "<!-- SEMICONDUCTOR_DOMAIN_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec01_fig01_semiconductor_domain.svg")
        ),
        "<!-- SA_MODELS_LINEAGE_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec02_fig01_sa_lineage_dropout.svg")
        ),
        "<!-- LIGAND_STATS_136_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec03_fig01_ligand_stats_all.svg")
        ),
        "<!-- BR_SASCORE_TRACK1_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec03_fig02_br_sascore_selection.svg")
        ),
        "<!-- BR_SASCORE_SCHEMATIC_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec03_fig03_br_sascore_workflow.svg")
        ),
        "<!-- SAPIS_VANILLA_VS_2TRACK_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec04_fig01_vanilla_vs_sapis_209.svg")
        ),
        "<!-- SAPIS_TRACK2_PHYSICS_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec04_fig02_track2_physics.svg")
        ),
        "<!-- SAPIS_CPZR_QA_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec04_fig02b_cpzr_qa_walkthrough.svg")
        ),
        "<!-- SAPIS_SCORE_DIST_160_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec04_fig03_decision_space_209.svg")
        ),
        "<!-- SAPIS_DECISION_SPACE_OPT_B_DATA_URI -->": _encode_schematic_data_uri(
            os.path.join("docs", "architecture", "pres_sec04_fig04_decision_space_option_b.svg")
        ),
        "__NEB_TRAJECTORY_JSON_PLACEHOLDER__": neb_trajectory_json,
    }
    for token, content in section_replacements.items():
        html_doc = html_doc.replace(token, content)

    return re.sub(r"\n{2,}", "\n", re.sub(r"\n[ \t]+", "\n", re.sub(r"<!--[\s\S]*?-->", "", compress_html_report(html_doc))))


def main() -> None:
    """Entry point for generating ``index.html`` and ``synthetic_accessibility_report.html``."""
    final_html = build_full_report_html()
    for out_name in ("index.html", "synthetic_accessibility_report.html"):
        with open(out_name, "w", encoding="utf-8") as fh:
            fh.write(final_html)
    print("Generated clean light-theme index.html & synthetic_accessibility_report.html successfully!")

if __name__ == "__main__":
    main()
