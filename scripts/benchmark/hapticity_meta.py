"""Pi-ligand hapticity: computed from dative-bond SMILES, checked against a curated reference set.

Pi-ligand complexes (Cp, pyrrolyl, diene, arene, DMPD, TMM, COD, cyclopropenyl) are written with
RDKit dative bonds from every coordinated atom to the metal (eta5-Cp = 5 ``->`` bonds), so eta is
read off the SMILES (``element_physics.hapto_groups``). ``database/external/hapticity_annotations.json``
is the curated reference those computed values are checked against (``check_hapticity_reference``,
test_29); a few records keep a non-dative form on purpose (``smiles_form``: sigma-bound main-group
Cp hydrides, the Co2C2 alkyne cluster of CCTBA, the LiCp building block).

``attach_hapticity()`` puts the display label on DB explorer records. ``find_pi_ligand_candidates()``
lists records with a dative pi-ligand or a metal sigma-bonded to an unsaturated ring/chain, so a new
Cp/diene/arene record cannot be added without a reference entry. History: docs/HAPTICITY_MIGRATION.md.
"""

from __future__ import annotations

import json
import os
from typing import Any, Dict, Iterable, List, Optional, Tuple

from rdkit import Chem

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
ANNOTATION_PATH = os.path.join(ROOT, "database", "external", "hapticity_annotations.json")
_SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def load_hapticity_annotations(path: str = ANNOTATION_PATH) -> Dict[str, Dict[str, Any]]:
    """Return ``{record_id: annotation}``; empty when the file is absent."""
    if not os.path.exists(path):
        return {}
    with open(path, encoding="utf-8") as fh:
        return json.load(fh).get("records", {})


def dative_smiles_by_id() -> Dict[str, str]:
    """``{id: dative SMILES}`` (secondary ids included) of the records run_hapto_dative_sevenn.py evaluated.

    The feature caches and Phase-1 inputs keep the eta1 SMILES; pipelines that derive coordination
    descriptors from SMILES look the dative form up here so pi-ligands are counted.
    """
    import mlip

    path = mlip.data_path("hapto_dative_sevenn.json")
    if not os.path.exists(path):
        return {}
    with open(path, encoding="utf-8") as fh:
        recs = [r for r in json.load(fh).get("records", []) if r.get("ok")]
    out = {s: r["smiles"] for r in recs for s in r.get("secondary_ids") or []}
    out.update({r["id"]: r["smiles"] for r in recs})
    return out


def format_hapticity(entry: Dict[str, Any]) -> str:
    """Compact label, e.g. ``η⁵-EtCp ×2 · η⁴-COD`` (``μ-`` prefix for bridging ligands)."""
    parts = []
    for lig in entry.get("ligands", []):
        eta = f"η{str(lig['eta']).translate(_SUPERSCRIPT)}"
        prefix = "μ-" if lig.get("bridging") else ""
        count = f" ×{lig['count']}" if int(lig.get("count", 1)) > 1 else ""
        parts.append(f"{prefix}{eta}-{lig['ligand']}{count}")
    return " · ".join(parts)


def _is_metal_center(atom: Chem.Atom) -> bool:
    z = atom.GetAtomicNum()
    return not (z in (1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 52, 53) or z == 0)


def _pi_candidate(mol: Chem.Mol, center: Chem.Atom) -> bool:
    """True when the center bonds to an unsaturated ring/chain carbon (or ring N) outside chelate rings."""
    ri = mol.GetRingInfo()
    c_idx = center.GetIdx()
    for bond in center.GetBonds():
        nb = bond.GetOtherAtom(center)
        if nb.GetSymbol() not in ("C", "N"):
            continue
        if nb.GetSymbol() == "C" and any(b.GetOtherAtom(nb).GetSymbol() == "O" and b.GetBondType() == Chem.BondType.TRIPLE
                                         for b in nb.GetBonds()):
            continue  # carbonyl C≡O
        rings = [r for r in ri.AtomRings() if nb.GetIdx() in r and c_idx not in r]
        if rings:
            for ring in rings:
                aromatic6 = len(ring) == 6 and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring)
                unsat = any(mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % len(ring)]).GetBondType() != Chem.BondType.SINGLE
                            for k in range(len(ring)))
                if aromatic6 and bond.GetBondType() != Chem.BondType.DATIVE:
                    continue  # sigma-aryl (eta1)
                if unsat and len(ring) >= 3:
                    return True
        elif nb.GetSymbol() == "C" and not nb.IsInRing():
            if any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(nb).GetSymbol() == "C" for b in nb.GetBonds()):
                return True  # acyclic diene/pentadienyl/alkene written through one carbon
    return False


def find_pi_ligand_candidates(records: Iterable[Dict[str, Any]]) -> List[str]:
    """IDs of SMILES-bearing records whose metal center bonds to an unsaturated ring or chain."""
    out = []
    for rec in records:
        smi = rec.get("smiles")
        if not smi or rec.get("db_type") == "reaction":
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        if computed_hapticity(smi) or any(_is_metal_center(a) and _pi_candidate(mol, a) for a in mol.GetAtoms()):
            out.append(str(rec["id"]))
    return out


def computed_hapticity(smiles: str) -> List[int]:
    """Sorted eta of every dative pi-ligand in ``smiles`` (all coordination centers), e.g. ``[5, 5]``."""
    from element_physics import hapto_groups, is_coordination_center_atom

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    return sorted(len(g) for a in mol.GetAtoms() if is_coordination_center_atom(a.GetSymbol(), a.GetAtomicNum())
                  for g in hapto_groups(mol, a.GetIdx()))


def reference_hapticity(entry: Dict[str, Any]) -> List[int]:
    """Sorted eta list a dative SMILES must reproduce for one reference entry (count expanded)."""
    if entry.get("smiles_form", "dative") != "dative":
        return []  # sigma / cluster forms carry no dative pi-ligand
    return sorted(int(l["eta"]) for l in entry.get("ligands", []) for _ in range(int(l.get("count", 1))))


def check_hapticity_reference(records: Iterable[Dict[str, Any]],
                              annotations: Optional[Dict[str, Dict[str, Any]]] = None) -> Dict[str, Tuple[List[int], List[int]]]:
    """``{id: (computed, reference)}`` for every annotated record whose SMILES eta disagrees with the reference."""
    ann = load_hapticity_annotations() if annotations is None else annotations
    bad: Dict[str, Tuple[List[int], List[int]]] = {}
    for rec in records:
        entry = ann.get(str(rec.get("id")))
        if entry is None or not rec.get("smiles"):
            continue
        got, ref = computed_hapticity(rec["smiles"]), reference_hapticity(entry)
        if got != ref:
            bad[str(rec["id"])] = (got, ref)
    return bad


def attach_hapticity(records: Iterable[Dict[str, Any]], annotations: Optional[Dict[str, Dict[str, Any]]] = None) -> int:
    """Set ``rec['hapticity']`` (display label) and ``rec['hapticity_note']`` from the curated file."""
    ann = load_hapticity_annotations() if annotations is None else annotations
    n = 0
    for rec in records:
        entry = ann.get(str(rec.get("id")))
        if entry is None:
            for sid in rec.get("secondary_ids") or []:
                entry = ann.get(str(sid))
                if entry is not None:
                    break
        if entry is None:
            continue
        rec["hapticity"] = format_hapticity(entry)
        if entry.get("note"):
            rec["hapticity_note"] = entry["note"]
        n += 1
    return n
