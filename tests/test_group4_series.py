"""Section 18 card 5: Group 4 ligand-swap series, measured decomposition temperature vs BDE_min."""

import os
import sys

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "scripts", "benchmark"))

from group4_series_section import (  # noqa: E402
    AMIDE5,
    SERIES,
    SWAPS,
    build_group4_series_card,
    compute_group4_series,
)


def test_series_data_complete():
    st = compute_group4_series()
    assert [r["id"] for r in st["rows"]] == list(SERIES)
    for r in st["rows"]:
        assert 100 <= r["t_lo"] <= r["t_hi"] <= 350
        assert 40 < r["bde_omni"] < 120 and 40 < r["bde_7n0"] < 120
    assert len(st["swaps"]) == len(SWAPS)
    assert all(a in SERIES and b in SERIES for _, a, b in SWAPS) and set(AMIDE5) <= set(SERIES)


def test_amide_ranking_follows_measured_order():
    # The card's headline: within one decomposition pathway, Omni BDE_min ranks the measured temperatures.
    st = compute_group4_series()
    assert st["corr"]["amide5"]["omni"][0] >= 0.9
    assert st["corr"]["amide5"]["omni"][0] > st["corr"]["all9"]["omni"][0]
    cp = [s for s in st["swaps"] if "Cp" in s["axis"]]
    assert cp and all(s["dt"] > 0 and s["d_omni"] < 0 for s in cp)  # Cp: hotter, but lower BDE_min


def test_card_in_report():
    card = build_group4_series_card()
    assert 'id="group4-ligand-series"' in card
    for word in ("전구체", "코호트", "{{", "\t"):
        assert word not in card
    for fname in ("index.html", "synthetic_accessibility_report.html"):
        with open(os.path.join(PROJECT_ROOT, fname), encoding="utf-8") as fh:
            page = fh.read()
        assert 'id="group4-ligand-series"' in page
        assert page.index('id="ligand-decomposition-pathways"') < page.index('id="group4-ligand-series"')
