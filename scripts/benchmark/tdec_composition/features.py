"""Composition-only features (metal + ligand families, no MLIP) and the Zenodo/curated/master T_dec records.

Sources
  Z  Zenodo Kwak & Kang 2026 raw table (literature + SDS rows with t_decomp_c / t_onset_c)
  C  database/external/thermal_decomposition_db.json (32 curated, method-annotated; range midpoint)
  M  expanded_semiconductor_precursors_master.json thermal_decomposition_temp_c (29, per-value source unrecorded)
Output (derived/): zenodo_records.csv (one row per source record) and zenodo_feats.csv keyed by canonical SMILES.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
OUT = os.path.join(REPO, "database", "external", "tdec_literature_2026", "derived")
sys.path.insert(0, os.path.join(REPO, "scripts", "benchmark"))
from ligand_decomposition_section import _FAMILY_RULES, classify_ligand_fragment  # noqa: E402
from pymatgen.core import Element  # noqa: E402

FAMILIES = [k for k, _, _ in _FAMILY_RULES] + ["carboxylate", "oxo_hydroxo", "phosphine", "other"]
_EXTRA = [("diketonate", Chem.MolFromSmarts("[OX1]=[#6]-[#6;H1,H2]-[#6]=[OX1]")),
          ("carboxylate", Chem.MolFromSmarts("[#6,#1;!$([#6]=O)]C(=O)[OX2H1,OX1-]")),
          ("carboxylate", Chem.MolFromSmarts("[OX1]=[CX3][OX2H1]")),
          ("phosphine", Chem.MolFromSmarts("[PX3]"))]
NONMETAL = {"H", "C", "N", "O", "F", "P", "S", "Cl", "Se", "Br", "I", "B", "Si"}
# Si and B are kept as "centers" only when the record says so (metal_identity).


def canon(smi):
    m = Chem.MolFromSmiles(str(smi)) if isinstance(smi, str) else None
    return Chem.MolToSmiles(m) if m is not None else None


def load_records():
    rows = []
    z = pd.read_csv(os.path.join(REPO, "database/external/zenodo_ald_thermal_2026/ALD_precursor_raw_.csv"),
                    encoding_errors="replace")
    for _, r in z.iterrows():
        if pd.isna(r.t_decomp_c) and pd.isna(r.t_onset_c):
            continue
        rows.append({"src": "Z", "src_type": r.source_type, "id": f"Z{r.record_id}", "smiles": r.canonical_smiles,
                     "metal": r.metal_identity, "t_dec": r.t_decomp_c, "t_on": r.t_onset_c,
                     "z_class": r.ligand_class, "cas": r.source_reference, "flag": bool(r.outlier_flag or r.conflict_flag)})
    t = json.load(open(os.path.join(REPO, "database/external/thermal_decomposition_db.json"), encoding="utf-8"))["records"]
    t = list(t.values()) if isinstance(t, dict) else t
    smi = {}
    for f in ("database/mlip/7net-0/derived/benchmark_unified_latest_160.json",):  # SMILES only, no MLIP values
        d = json.load(open(os.path.join(REPO, f), encoding="utf-8"))
        for r in (d["records"] if isinstance(d, dict) else d):
            smi[r["id"]] = (r["smiles"], r["center_atom"])
    for x in t:
        if x["id"] not in smi or x.get("t_dec_c_min") is None:
            continue
        s, m = smi[x["id"]]
        rows.append({"src": "C", "src_type": "curated", "id": x["id"], "smiles": s, "metal": m,
                     "t_dec": (float(x["t_dec_c_min"]) + float(x["t_dec_c_max"])) / 2, "t_on": np.nan,
                     "z_class": None, "cas": None, "flag": False, "name": x["name"]})
    m = json.load(open(os.path.join(REPO, "database/external/expanded_semiconductor_precursors_master.json"), encoding="utf-8"))
    for x in m:
        v = x.get("thermal_decomposition_temp_c")
        if v in (None, ""):
            continue
        rows.append({"src": "M", "src_type": "master", "id": x["id"], "smiles": x["smiles"], "metal": x["center_element"],
                     "t_dec": float(v), "t_on": np.nan, "z_class": None, "cas": x.get("cas_number"), "flag": False,
                     "name": x["name"]})
    df = pd.DataFrame(rows)
    df["csmi"] = df.smiles.map(canon)
    return df


def _classify(raw, unch):
    """Ligand family of one charged fragment SMILES (metal removed)."""
    if "[C-]#[O+]" in raw or "[O+]#[C-]" in raw or raw in ("C#O", "[C]#[O]", "O=C", "C=O", "O=[C]", "[C]=O"):
        return "carbonyl"
    m = Chem.MolFromSmiles(raw)
    if m is None:
        m = Chem.MolFromSmiles(raw, sanitize=False)
        if m is not None:
            m.UpdatePropertyCache(strict=False)
            Chem.FastFindRings(m)
            if any(len(r) == 5 and all(m.GetAtomWithIdx(i).GetSymbol() == "C" for i in r) for r in m.GetRingInfo().AtomRings()):
                return "cp"
        return "other"
    if any(len(r) == 5 and all(m.GetAtomWithIdx(i).GetSymbol() == "C" for i in r)
           and any(m.GetAtomWithIdx(i).GetFormalCharge() < 0 or m.GetAtomWithIdx(i).GetNumRadicalElectrons() for i in r)
           for r in m.GetRingInfo().AtomRings()):
        return "cp"
    if m.GetNumAtoms() == 1 and m.GetAtomWithIdx(0).GetSymbol() == "O":
        return "oxo_hydroxo"
    for a in m.GetAtoms():
        r = a.GetNumRadicalElectrons()
        if r:
            a.SetNumRadicalElectrons(0)
            a.SetNumExplicitHs(a.GetNumExplicitHs() + r)
    try:
        m = unch.uncharge(m)
        for a in m.GetAtoms():
            if a.GetFormalCharge() < 0:
                a.SetNumExplicitHs(a.GetTotalNumHs() - a.GetFormalCharge()); a.SetFormalCharge(0)
        Chem.SanitizeMol(m)
        fam = classify_ligand_fragment(Chem.MolToSmiles(m))
        if fam in ("other", "alkoxide", "adduct", "neutral_pi"):
            for key, patt in _EXTRA:
                if m.HasSubstructMatch(patt):
                    return key
        return fam
    except Exception:
        return "other"


def featurize(csmi, metal):
    mol = Chem.MolFromSmiles(csmi)
    if mol is None or not isinstance(metal, str):
        return None
    midx = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == metal]
    if not midx:
        return None
    try:
        el = Element(metal)
    except Exception:
        return None
    f = {
        "m_Z": el.Z, "m_group": el.group, "m_period": el.row, "m_chi": el.X if el.X == el.X else np.nan,
        "m_rcov": Chem.GetPeriodicTable().GetRcovalent(el.Z), "m_mass": float(el.atomic_mass),
        "m_is_tm": int(el.is_transition_metal), "m_is_ln": int(el.is_lanthanoid or el.is_actinoid),
        "m_is_alkali": int(el.is_alkali or el.is_alkaline), "m_is_main": int(not (el.is_transition_metal or el.is_lanthanoid)),
        "n_metal": len(midx),
    }
    # donor atoms: bonded to the metal, or negatively charged (disconnected salt SMILES)
    mset = set(midx)
    donors = set()
    for i in midx:
        donors |= {n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in mset}
    donors |= {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() < 0 and a.GetIdx() not in mset}
    # ligand fragments = connected components after deleting metal atoms
    comp, seen = [], set()
    for a in mol.GetAtoms():
        if a.GetIdx() in mset or a.GetIdx() in seen:
            continue
        stack, cur = [a.GetIdx()], []
        while stack:
            i = stack.pop()
            if i in seen or i in mset:
                continue
            seen.add(i); cur.append(i)
            stack += [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()]
        comp.append(cur)
    unch = rdMolStandardize.Uncharger()
    fam = {k: 0 for k in FAMILIES}
    donor_el = {"N": 0, "O": 0, "C": 0, "X": 0, "S": 0, "other": 0}
    n_lig = n_chel = beta_h = 0
    for atoms in comp:
        d_here = [i for i in atoms if i in donors]
        if len(atoms) == 1 and mol.GetAtomWithIdx(atoms[0]).GetSymbol() == "O" and not d_here:
            continue  # lattice water
        n_lig += 1
        raw = Chem.MolFragmentToSmiles(mol, atoms, canonical=True)
        fam[_classify(raw, unch)] += 1
        if len(d_here) >= 2:
            n_chel += 1
        for i in d_here:
            at = mol.GetAtomWithIdx(i)
            s_ = at.GetSymbol()
            donor_el[s_ if s_ in donor_el else ("X" if s_ in ("F", "Cl", "Br", "I") else "other")] += 1
            beta_h += sum(nb.GetTotalNumHs() for nb in at.GetNeighbors() if nb.GetSymbol() == "C" and nb.GetIdx() not in mset)
    for k, v in fam.items():
        f["fam_" + k] = v
    for k, v in donor_el.items():
        f["don_" + k] = v
    f.update({
        "n_lig": n_lig, "n_fam": sum(v > 0 for v in fam.values()), "heteroleptic": int(sum(v > 0 for v in fam.values()) > 1),
        "n_chelate": n_chel, "beta_h": beta_h, "beta_h_per_lig": beta_h / max(n_lig, 1),
        "mw": Descriptors.MolWt(mol), "heavy": mol.GetNumHeavyAtoms(),
        "metal_mass_frac": el.atomic_mass * len(midx) / max(Descriptors.MolWt(mol), 1),
        "n_F": sum(a.GetSymbol() == "F" for a in mol.GetAtoms()), "n_Si": sum(a.GetSymbol() == "Si" for a in mol.GetAtoms()),
        "n_arom": Chem.rdMolDescriptors.CalcNumAromaticRings(mol), "n_rot": Chem.rdMolDescriptors.CalcNumRotatableBonds(mol),
        "salt_smiles": int("." in csmi),
    })
    return f


if __name__ == "__main__":
    df = load_records()
    feats = {}
    for (s, m) in df[["csmi", "metal"]].dropna().drop_duplicates().itertuples(index=False):
        f = featurize(s, m)
        if f is not None:
            feats[(s, m)] = f
    df["featurized"] = [((s, m) in feats) for s, m in zip(df.csmi, df.metal)]
    df.to_csv(os.path.join(OUT, "zenodo_records.csv"), index=False)
    F = pd.DataFrame([{"csmi": s, "metal": m, **f} for (s, m), f in feats.items()])
    F.to_csv(os.path.join(OUT, "zenodo_feats.csv"), index=False)
    print("records", len(df), df.groupby("src").size().to_dict())
    print("featurized", int(df.featurized.sum()), "unique structures", len(F))
    print("with t_dec:", df[df.featurized & df.t_dec.notna()].groupby("src").size().to_dict(),
          " with t_on:", int((df.featurized & df.t_on.notna()).sum()))
    print("other-family share of ligands", round(F.fam_other.sum() / max(F.n_lig.sum(), 1), 3))
