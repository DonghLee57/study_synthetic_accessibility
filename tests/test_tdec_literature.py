"""Literature T_dec collection (database/external/tdec_literature_2026): schema and structure checks."""

import os

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "database", "external", "tdec_literature_2026")
COLS = ["family", "compound", "smiles", "metal", "role", "value_c", "value_kind", "method", "atmosphere",
        "heating_rate", "source_id", "source_url", "read", "evidence"]
KINDS = {"onset", "extrapolated_onset", "peak", "tga_decomp", "nmr_onset", "isothermal_decomp",
         "ald_window_max", "stable_to"}


def _records():
    return pd.read_csv(os.path.join(DATA, "records.csv"), dtype=str, keep_default_na=False)


def test_schema_and_values():
    d = _records()
    assert list(d.columns) == COLS
    assert len(d) == 260
    assert set(d.value_kind) <= KINDS
    assert set(d.read) <= {"verbatim", "summary"}
    v = pd.to_numeric(d.value_c, errors="coerce")
    assert v.notna().all() and v.between(-100, 800).all()
    assert (d.source_id != "").all() and (d.source_url != "").all()


def test_smiles_parse_and_contain_the_metal():
    d = _records()
    drawn = d[d.smiles != ""]
    for s, m in zip(drawn.smiles, drawn.metal):
        mol = Chem.MolFromSmiles(s)
        assert mol is not None, s
        assert m and any(a.GetSymbol() == m for a in mol.GetAtoms()), (s, m)
    unresolved = pd.read_csv(os.path.join(DATA, "smiles_unresolved.csv"), dtype=str, keep_default_na=False)
    assert len(unresolved) == (d.smiles == "").sum()


def test_drawn_alkyls_match_the_compound_name():
    ipr_n = Chem.MolFromSmarts("[CH3][CH]([CH3])N")
    d = _records()
    rows = d[d.compound.str.contains("(iPr-DAD)", regex=False) & (d.smiles != "")]
    assert len(rows) == 6
    for s in rows.smiles:
        assert len(Chem.MolFromSmiles(s).GetSubstructMatches(ipr_n)) == 2, s


def test_no_compound_entered_twice():
    d = _records()
    d = d[d.smiles != ""].copy()
    d["csmi"] = [Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in d.smiles]
    dup = d[d.duplicated(["source_id", "csmi", "value_kind"], keep=False)]
    # US10253408B2 lists the two addition orders of the same ligands as separate compounds (No. 2/5 and 3/6)
    assert set(dup.source_id) <= {"US10253408B2"}, dup[["source_id", "compound"]].to_string()
