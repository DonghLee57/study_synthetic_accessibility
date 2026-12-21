"""Section 18 card 4: ligand-family classification and the decomposition-pathway card."""

import json
import os
import sys

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "scripts", "benchmark"))

import mlip  # noqa: E402
from ligand_decomposition_section import (  # noqa: E402
    _FAMILY_NOTES,
    _FAMILY_RULES,
    build_ligand_decomposition_card,
    classify_ligand_fragment,
    compute_ligand_family_stats,
)


def _precursors():
    with open(mlip.derived_path("benchmark_unified_latest_160.json"), encoding="utf-8") as fh:
        recs = json.load(fh)["records"]
    return [r for r in recs if r.get("group") in {"Audited Precursor (27)", "Expanded Precursor (75)"}]


def test_classify_proligand_fragments():
    cases = {
        "C": "methyl", "CC": "alkyl", "CNC": "dialkylamide", "C[N+]C": "dialkylamide",
        "CC(C)O": "alkoxide", "CN(C)CC(C)(C)O": "alkoxide", "CC(=O)C=C(C)O": "diketonate",
        "CC(O)=CC(=O)C(C)C": "diketonate", "CC(=NC(C)C)NC(C)C": "amidinate", "CC(C)N=NNC(C)C": "amidinate",
        "C1=CCC=C1": "cp", "c1ccnc1": "cp", "C1=CCCC=C1": "neutral_pi", "[C-]#[O+]": "carbonyl",
        "Cl": "halide", "C[Si](C)(C)N[Si](C)(C)C": "silylamide", "CC(C)(C)N": "imido",
        "C1CC[O+]C1": "adduct", "COCC[NH+]C(C)(C)C": "adduct", "O": "other",
    }
    assert {s: classify_ligand_fragment(s) for s in cases} == cases
    assert set(_FAMILY_NOTES) == {k for k, _, _ in _FAMILY_RULES} | {"other"}


def test_family_stats_cover_every_ligand_instance():
    precs = _precursors()
    st = compute_ligand_family_stats(precs)
    assert st["n_precursors"] == 102
    assert sum(r["n_instances"] for r in st["rows"]) == st["n_instances"] == 316
    assert st["n_other"] <= 15  # rules leave only oxo / NH2 / single atoms and rare fragments
    rows = {r["key"]: r for r in st["rows"]}
    assert rows["methyl"]["n_precursors"] >= 20 and rows["dialkylamide"]["n_precursors"] >= 20
    assert st["rows"][-1]["key"] == "other"


def test_card_in_report():
    card = build_ligand_decomposition_card(_precursors(), mlip.label())
    assert 'id="ligand-decomposition-pathways"' in card
    for word in ("전구체", "코호트", "{{", "\t"):
        assert word not in card
    for fname in ("index.html", "synthetic_accessibility_report.html"):
        with open(os.path.join(PROJECT_ROOT, fname), encoding="utf-8") as fh:
            page = fh.read()
        assert 'id="ligand-decomposition-pathways"' in page
        assert "카보다이이미드 탈삽입" in page
