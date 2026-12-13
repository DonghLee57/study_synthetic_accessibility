"""Ablation of the 1st synthetic filter (Track 1) on the 267-entry precursor validation cohort.

Question answered: which part of the 1st filter does the work?
  * whole-molecule SAScore / BR-SAScore (vanilla, no metal separation)
  * detached pro-ligand SAScore only / BR-SAScore only / min(BR-SAScore, SAScore) (current SAPIENS)
  * chemical/coordination rule gates alone (no score threshold)

Cohort: 4-uMLIP ensemble (U 295) minus the 28 inhibitors = 227 precursors + 40 negative controls.
Pass criterion for scores: <= 4.0 (same as SAPIENS). A precursor whose pass/fail flips between
"pro-ligand SAScore only" and "min(BR, SA)" is classed as a tiny-fragment artifact when every
pro-ligand fragment with SAScore > 4.0 has <= 4 heavy atoms (e.g. CH4 7.33, NH3 6.67, PF3 5.02).

Writes ``database/external/track1_ablation.json``. Run from the repo root:
    python scripts/benchmark/run_track1_ablation.py
"""
from __future__ import annotations

import json
import os
import sys
from typing import Any, Dict, List

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for _p in (HERE, os.path.join(ROOT, "external", "br_sascore")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from rdkit import Chem, RDLogger  # noqa: E402

import tmc_sa_scorer as T  # noqa: E402
from element_physics import compute_intrinsic_topology, is_coordination_center_atom  # noqa: E402

RDLogger.DisableLog("rdApp.*")
OUT_PATH = os.path.join(ROOT, "database", "external", "track1_ablation.json")
PASS_MAX = 4.0
TINY_HEAVY_ATOMS = 4


def _ligand_fragments(smi: str) -> List[str]:
    """Pro-ligand SMILES left after deleting coordination centres (same cut as ``compute_ligand_sa``)."""
    mol = Chem.MolFromSmiles(smi)
    idxs = sorted([a.GetIdx() for a in mol.GetAtoms() if is_coordination_center_atom(a.GetSymbol(), a.GetAtomicNum())], reverse=True)
    if not idxs:
        return []
    rw = Chem.RWMol(mol)
    for i in idxs:
        rw.RemoveAtom(i)
    out = []
    for frag in Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=False):
        try:
            for a in frag.GetAtoms():
                a.SetNumRadicalElectrons(0)
                a.SetNoImplicit(False)
                a.SetNumExplicitHs(0)
            Chem.SanitizeMol(frag)
            s = Chem.MolToSmiles(frag)
            if s and s not in T._SIMPLE_INORGANIC_LIGANDS:
                out.append(s)
        except Exception:
            pass
    return out


def _cohort_smiles() -> Dict[str, Dict[str, Any]]:
    from db_explorer_section import build_db_explorer_and_sankey
    from main_report_sections import build_main_report_sections

    _, ctx = build_main_report_sections()
    build_db_explorer_and_sankey(ctx)
    smi = {}
    for rec in ctx["db_explorer_records"]:
        if rec.get("smiles"):
            for key in [rec.get("id")] + list(rec.get("secondary_ids") or []):
                smi[key] = rec["smiles"]
    zen = json.load(open(os.path.join(ROOT, "database", "external", "zenodo_2026_external_validation.json"), encoding="utf-8"))
    zen12 = zen.get("curated_12_sevenn_expansion") or []
    if isinstance(zen12, dict):
        zen12 = zen12.get("records") or []
    for z in zen12:
        if isinstance(z, dict) and z.get("smiles"):
            smi.setdefault(z["id"], z["smiles"])
    ens = json.load(open(os.path.join(ROOT, "database", "external", "umlip_ensemble_198.json"), encoding="utf-8"))["records"]
    pat = json.load(open(os.path.join(ROOT, "database", "external", "patent_lit_expansion_candidates.json"), encoding="utf-8"))["records"]
    inh = {r["id"] for r in pat if r.get("target_type") == "inhibitor"}
    cohort = {}
    for key, rec in ens.items():
        if key.startswith("INH") or key in inh:
            continue
        cohort[key] = {"smiles": smi[key], "name": rec.get("name"), "group": "neg" if key.startswith("NEG-") else "pos",
                       "sapis_median": rec.get("sapis_median")}
    return cohort


def main() -> None:
    from BRSAScore import SAScorer as BRSAScorer  # type: ignore

    br = BRSAScorer()
    sa_fn = T.sascorer.calculateScore

    def br_of(s: str) -> float:
        try:
            return float(br.calculateScore(s)[0])
        except Exception:
            return 9.99

    cohort = _cohort_smiles()
    modes = ["whole_sa", "whole_br", "lig_sa", "lig_br", "lig_min"]
    passes = {m: {"pos": 0, "neg": 0} for m in modes}
    n = {"pos": 0, "neg": 0}
    gate_rejects = {"pos": 0, "neg": 0}
    flips = []
    for key, rec in cohort.items():
        s, g = rec["smiles"], rec["group"]
        n[g] += 1
        mol = Chem.MolFromSmiles(s)
        sa, b = float(sa_fn(mol)), br_of(s)
        vals = {"whole_sa": sa, "whole_br": b, "lig_sa": T.compute_ligand_sa(s, sa, 9.99, br_scorer=None),
                "lig_min": T.compute_ligand_sa(s, sa, b, br_scorer=br)}
        T.sascorer.calculateScore = lambda _m: 99.0  # BR-only pro-ligand score
        try:
            vals["lig_br"] = T.compute_ligand_sa(s, 99.0, b, br_scorer=br)
        finally:
            T.sascorer.calculateScore = sa_fn
        for m in modes:
            passes[m][g] += int(vals[m] <= PASS_MAX)
        gate = T.evaluate_coord_chem_gate(s, 0.0, T.compute_chemical_coord_descriptors(s), compute_intrinsic_topology(s), include_design2=True)
        gate_rejects[g] += int(gate["rejected"])
        if g == "pos" and (vals["lig_sa"] <= PASS_MAX) != (vals["lig_min"] <= PASS_MAX):
            bad = [f for f in _ligand_fragments(s) if float(sa_fn(Chem.MolFromSmiles(f))) > PASS_MAX]
            tiny = bool(bad) and all(Chem.MolFromSmiles(f).GetNumHeavyAtoms() <= TINY_HEAVY_ATOMS for f in bad)
            flips.append({"id": key, "name": rec["name"], "lig_sa": round(vals["lig_sa"], 2), "lig_br": round(vals["lig_br"], 2),
                          "lig_min": round(vals["lig_min"], 2), "sa_gt4_fragments": bad, "tiny_fragment_artifact": tiny})
    payload = {
        "description": __doc__.strip().splitlines()[0],
        "pass_threshold": PASS_MAX,
        "n": n,
        "passes": passes,
        "rule_gate_only_rejects": gate_rejects,
        "ensemble_score_gt4": {g: sum(1 for r in cohort.values() if r["group"] == g and float(r["sapis_median"] or 0) > PASS_MAX) for g in ("pos", "neg")},
        "br_flips": flips,
        "br_flips_tiny_fragment": sum(1 for f in flips if f["tiny_fragment_artifact"]),
    }
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in payload.items() if k != "br_flips"}, ensure_ascii=False))


if __name__ == "__main__":
    main()
