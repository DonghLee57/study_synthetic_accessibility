"""Ligand redistribution (scrambling) reactions for heteroleptic precursors.

For a mononuclear heteroleptic complex M(A)_{nA}(B)_{nB}(S) whose anionic (X-type)
ligands A, B carry the same formal charge q (sum of bond orders to M), the balanced
redistribution into homoleptic analogues is

    N * M(A)_{nA}(B)_{nB}(S)  ->  nA * M(A)_N(S)  +  nB * M(B)_N(S),   N = nA + nB

and generalizes to k ligand types of the same charge. Neutral L-type donors S
(dative/charge-separated donors, CO) and ligands of other charges are spectators that
stay on every species. The reaction energy per mole of heteroleptic is

    dE_redist = sum_i (n_i / N) * E[M(L_i)_N(S)] - E[M(A)_{nA}(B)_{nB}(S)]    # units: same as E

dE_redist < 0 means the heteroleptic is thermodynamically unstable toward splitting
into homoleptics (purification/isolation risk). Statistical mixing favours the
heteroleptic by -RT ln(N! / prod n_i!) at most (returned as ``stat_mix_kcal_298``).
Only the molecular graph is used, so the same rule applies to every DB record.
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem, RDLogger

from element_physics import find_central_atom_intrinsic

RDLogger.DisableLog("rdApp.*")

# Covalent non-metal / metalloid centres: their M-C/M-N/P-C bonds do not scramble under
# precursor synthesis or storage conditions, so redistribution is not a meaningful risk.
NON_SCRAMBLING_CENTERS = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "Te", "I"}

R_KCAL = 1.987204e-3  # units: kcal/(mol*K)


def _skeleton_key(frag: Chem.Mol, att: List[Tuple[int, Chem.BondType]]) -> str:
    """Depiction-independent ligand identity: heavy-atom skeleton (all bonds single, no H,
    no charges) plus metal-bond count/order. Merges SMILES depictions of one ligand that
    differ only in double-bond/H placement or attachment carbon (e.g. MeCp tautomers)."""
    rw = Chem.RWMol()
    for a in frag.GetAtoms():
        rw.AddAtom(Chem.Atom(a.GetAtomicNum()))
    for b in frag.GetBonds():
        rw.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    heavy = Chem.RemoveHs(m, sanitize=False) if any(a.GetAtomicNum() > 1 for a in m.GetAtoms()) else m
    skel = Chem.MolToSmiles(heavy, isomericSmiles=False, allHsExplicit=False)
    orders = sorted(2 if bt == Chem.BondType.DOUBLE else (3 if bt == Chem.BondType.TRIPLE else 1) for _, bt in att)
    return f"{skel}|M{''.join(map(str, orders))}"


def _eta1_depiction(frag: Chem.Mol, att: List[Tuple[int, Chem.BondType]]) -> Optional[Tuple[Chem.Mol, List[Tuple[int, Chem.BondType]]]]:
    """Hapto pi anion drawn with dative bonds only (eta5 Cp/pyrrolyl, pentadienyl; one atom at -1) -> the
    eta1 depiction the redistribution pipeline uses (Kekule form, that atom neutral and sigma-bonded to M).
    Such a ligand is L2X (Cp, pyrrolyl) or LX/L2X (pentadienyl) in the covalent bond classification; its one
    X unit puts it in the same charge group as NMe2, OR, Me. The eta1 SMILES only seeds the 3D start: the
    hapticity is found in 3D (run_ligand_redistribution --mode hapto / permodel-relax; e.g. TiCp4 ends
    eta5x2/eta1x2)."""
    neg = [a.GetIdx() for a in frag.GetAtoms() if a.GetFormalCharge() == -1]
    if len(att) < 2 or len(neg) != 1 or any(a.GetFormalCharge() not in (0, -1) for a in frag.GetAtoms()):
        return None
    rw = Chem.RWMol(frag)
    rw.UpdatePropertyCache(strict=False)
    try:
        Chem.Kekulize(rw, clearAromaticFlags=True)
    except Exception:  # noqa: BLE001
        return None
    rw.GetAtomWithIdx(neg[0]).SetFormalCharge(0)
    return rw.GetMol(), [(neg[0], Chem.BondType.SINGLE)]


def _piece(mol: Chem.Mol, atom_ids: Tuple[int, ...], attach: Dict[int, List[Chem.BondType]]) -> Dict[str, Any]:
    """Extract one ligand piece with its metal-attachment atoms and bond types."""
    idx_map = {old: new for new, old in enumerate(atom_ids)}
    rw = Chem.RWMol()
    for old in atom_ids:
        a = Chem.Atom(mol.GetAtomWithIdx(old))
        rw.AddAtom(a)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in idx_map and j in idx_map:
            rw.AddBond(idx_map[i], idx_map[j], b.GetBondType())
    frag = rw.GetMol()
    att = [(idx_map[old], bt) for old, bts in attach.items() if old in idx_map for bt in bts]
    if att and all(bt == Chem.BondType.DATIVE for _, bt in att):
        eta1 = _eta1_depiction(frag, att)
        if eta1 is not None:  # L2X pi ligand counted by its X unit: same key, charge and species SMILES as its eta1 drawing
            frag, att = eta1
            attach = {old: [Chem.BondType.SINGLE] for old in atom_ids if idx_map[old] == att[0][0]}
    key = _skeleton_key(frag, att)
    charge_units = 0
    dative = True
    for old, bts in attach.items():
        if old not in idx_map:
            continue
        atom = mol.GetAtomWithIdx(old)
        for bt in bts:
            if bt == Chem.BondType.DATIVE or atom.GetFormalCharge() > 0:
                continue
            dative = False
            charge_units += 2 if bt == Chem.BondType.DOUBLE else (3 if bt == Chem.BondType.TRIPLE else 1)
    is_co = (
        frag.GetNumAtoms() == 2
        and sorted(a.GetSymbol() for a in frag.GetAtoms()) == ["C", "O"]
        and frag.GetBondWithIdx(0).GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
    )
    # Medium-ring polyolefins (cod, cot) are neutral L2 donors even when a SMILES draws a sigma M-C bond.
    Chem.FastFindRings(frag)
    ri = frag.GetRingInfo()
    is_ring_olefin = any(
        frag.GetAtomWithIdx(i).GetSymbol() == "C"
        and any(
            len(r) >= 7 and any(frag.GetBondBetweenAtoms(r[k], r[(k + 1) % len(r)]).GetBondType() == Chem.BondType.DOUBLE
                               for k in range(len(r)))
            for r in ri.AtomRings() if i in r
        )
        for i, _ in att
    )
    ltype = "L" if (dative or is_co or is_ring_olefin) else "X"
    return {"mol": frag, "attach": att, "key": key, "type": ltype, "charge": charge_units if ltype == "X" else 0,
            "formal_charge": sum(a.GetFormalCharge() for a in frag.GetAtoms())}


def _assemble(metal: Chem.Atom, pieces: List[Dict[str, Any]]) -> Optional[str]:
    """Rebuild a neutral mononuclear complex SMILES from a metal atom and ligand pieces."""
    rw = Chem.RWMol()
    m = Chem.Atom(metal.GetAtomicNum())
    m.SetNoImplicit(True)
    m.SetNumExplicitHs(0)
    m_idx = rw.AddAtom(m)
    lig_charge = 0
    for p in pieces:
        offset = rw.GetNumAtoms()
        for a in p["mol"].GetAtoms():
            rw.AddAtom(Chem.Atom(a))
        for b in p["mol"].GetBonds():
            rw.AddBond(offset + b.GetBeginAtomIdx(), offset + b.GetEndAtomIdx(), b.GetBondType())
        for ai, bt in p["attach"]:
            rw.AddBond(m_idx, offset + ai, bt)
        lig_charge += p["formal_charge"]
    rw.GetAtomWithIdx(m_idx).SetFormalCharge(-lig_charge)
    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        try:
            mol.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        except Exception:
            return None
    smi = Chem.MolToSmiles(mol)
    return smi if Chem.MolFromSmiles(smi) is not None else None


def enumerate_redistribution(smiles: str) -> Dict[str, Any]:
    """Return the balanced redistribution reaction for ``smiles`` or a skip reason."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"applicable": False, "reason": "invalid_smiles"}
    c_idx, c_sym, _ = find_central_atom_intrinsic(mol)
    center = mol.GetAtomWithIdx(int(c_idx))
    if c_sym in NON_SCRAMBLING_CENTERS:
        return {"applicable": False, "reason": "covalent_nonmetal_center", "center": c_sym}
    if sum(1 for a in mol.GetAtoms() if a.GetSymbol() == c_sym) != 1:
        return {"applicable": False, "reason": "multinuclear_or_center_ambiguous", "center": c_sym}
    if center.GetTotalNumHs() > 0:
        return {"applicable": False, "reason": "metal_hydride_implicit_H", "center": c_sym}
    attach: Dict[int, List[Chem.BondType]] = defaultdict(list)
    for b in center.GetBonds():
        attach[b.GetOtherAtomIdx(int(c_idx))].append(b.GetBondType())
    rw = Chem.RWMol(mol)
    rw.RemoveAtom(int(c_idx))
    # map indices after removal back to original
    keep = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() != int(c_idx)]
    frags = Chem.GetMolFrags(rw.GetMol(), asMols=False, sanitizeFrags=False)
    pieces = [_piece(mol, tuple(keep[i] for i in fr), attach) for fr in frags]

    x_by_charge: Dict[int, Counter] = defaultdict(Counter)
    piece_by_key: Dict[str, Dict[str, Any]] = {}
    for p in pieces:
        piece_by_key.setdefault(p["key"], p)
        if p["type"] == "X":
            x_by_charge[p["charge"]][p["key"]] += 1
    groups = {q: c for q, c in x_by_charge.items() if len(c) >= 2}
    if not groups:
        kind = "homoleptic" if len({p["key"] for p in pieces if p["type"] == "X"}) <= 1 else "mixed_charge_only"
        return {"applicable": False, "reason": kind, "center": c_sym}

    # Redistribute within the largest same-charge group; other ligands are spectators.
    q, counts = max(groups.items(), key=lambda kv: sum(kv[1].values()))
    n_tot = sum(counts.values())
    spectators = [p for p in pieces if not (p["type"] == "X" and p["charge"] == q and p["key"] in counts)]
    products = []
    for key, n_i in sorted(counts.items()):
        smi = _assemble(center, spectators + [piece_by_key[key]] * n_tot)
        if smi is None:
            return {"applicable": False, "reason": "homoleptic_build_failed", "center": c_sym}
        products.append({"ligand": key, "n": n_i, "coef": n_i / n_tot, "smiles": smi})
    het = _assemble(center, pieces)
    mult = math.factorial(n_tot) / math.prod(math.factorial(n) for n in counts.values())
    return {
        "applicable": True, "center": c_sym, "charge_group": q, "n_total": n_tot,
        "heteroleptic_smiles": het or Chem.MolToSmiles(mol), "products": products,
        "n_spectators": len(spectators),
        "stat_mix_kcal_298": round(-R_KCAL * 298.15 * math.log(mult), 3),
    }
