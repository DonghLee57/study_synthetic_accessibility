"""Textbook-style 2D depiction of metal complexes with pi-bound (eta-n) ligands.

RDKit draws an eta5-Cp written as five dative bonds as a star of five metal-carbon lines, and a Cp written as a
sigma bond as an eta1 cyclopentadiene. Papers draw a pi ligand as its ring or diene with one line from the metal to
the centre of the bound atoms. This module finds the pi-bound groups in any of the SMILES notations used in the
database, lays out the metal and its sigma ligands with RDKit, places each pi ligand outward from the metal, and
draws one metal-to-centroid line per bound group (midpoint for eta2 alkenes), a circle inside eta5 rings, and no
formal charges that only come from the dative notation.

Notations recognised:
- hapticity dative SMILES: every bound atom has a bond to the metal (``[cH]1->[Zr+]...``);
- one dative bond standing for the whole pi system (``c1ccccc1->[Ru]``, ``C1=CCCC=CCC1->[Ir]``): expanded to the
  aromatic ring, the conjugated diene, or each isolated C=C of that ligand;
- sigma-bonded cyclopentadienyl (``[CH]1C=CC=C1[Ru]``): drawn eta5 when the metal carries at most two such rings
  (Cp4M keeps its sigma rings, since their hapticity is mixed).
Anything else (bridging pi ligands, several metals, a pi ligand that is also sigma-bonded) returns ``None`` so the
caller can fall back to the plain RDKit depiction.
"""
from __future__ import annotations

import math

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point2D, Point3D

ORGANIC_Z = {1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 33, 34, 35, 36, 52, 53, 54}


def _metals(mol):
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() not in ORGANIC_Z]


def _is_carbonyl_like(atom):
    """C of CO / CNR / carbene-type sigma donors: keep as an ordinary bond."""
    return any(b.GetBondType() == Chem.BondType.TRIPLE for b in atom.GetBonds())


def _fragment_without(mol, removed_bonds, start):
    """Atoms reachable from ``start`` without crossing metals or ``removed_bonds``."""
    metals = set(_metals(mol))
    seen, stack = {start}, [start]
    while stack:
        i = stack.pop()
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            j = nb.GetIdx()
            if j in seen or j in metals:
                continue
            seen.add(j)
            stack.append(j)
    return seen


def _pi_groups_from_single_dative(mol, c_idx, frag):
    """Expand one dative C->M bond to the pi system it stands for."""
    atom = mol.GetAtomWithIdx(c_idx)
    ri = mol.GetRingInfo()
    if atom.GetIsAromatic():
        for ring in sorted(ri.AtomRings(), key=len):
            if c_idx in ring and all(mol.GetAtomWithIdx(j).GetIsAromatic() for j in ring):
                return [list(ring)]
        return None
    cc = [b for b in mol.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE
          and b.GetBeginAtomIdx() in frag and b.GetEndAtomIdx() in frag
          and b.GetBeginAtom().GetSymbol() == "C" and b.GetEndAtom().GetSymbol() == "C"]
    if not any(c_idx in (b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in cc):
        return None
    # merge conjugated C=C (sharing a single bond) into one group: diene -> eta4; isolated alkenes stay eta2
    groups = [{b.GetBeginAtomIdx(), b.GetEndAtomIdx()} for b in cc]
    merged = True
    while merged:
        merged = False
        for i in range(len(groups)):
            for j in range(i + 1, len(groups)):
                if any(mol.GetBondBetweenAtoms(a, b) for a in groups[i] for b in groups[j]):
                    groups[i] |= groups.pop(j)
                    merged = True
                    break
            if merged:
                break
    return [sorted(g) for g in groups if len(g) <= 6]


def find_hapto_groups(mol):
    """Return ``(metal, [(ligand_atoms, [group_atoms, ...], kind), ...])`` or ``None``.

    ``kind`` is ``"ring5"`` for an eta5 five-membered ring (drawn with a circle), else ``"pi"``.
    """
    metals = _metals(mol)
    if len(metals) != 1:
        return None
    m = metals[0]
    matom = mol.GetAtomWithIdx(m)
    nbrs = [n.GetIdx() for n in matom.GetNeighbors()]
    ri = mol.GetRingInfo()

    # 1) atoms bound to the metal that are also bonded to another metal-bound atom (explicit hapticity)
    bound = set(nbrs)
    explicit = set()
    for i in nbrs:
        a = mol.GetAtomWithIdx(i)
        if a.GetSymbol() in ("C", "N") and not _is_carbonyl_like(a) and \
                any(n.GetIdx() in bound and n.GetIdx() != m for n in a.GetNeighbors()):
            explicit.add(i)
    groups_by_lig = {}
    removed = set()
    seen = set()
    for i in sorted(explicit):
        if i in seen:
            continue
        comp, stack = {i}, [i]
        while stack:
            k = stack.pop()
            for n in mol.GetAtomWithIdx(k).GetNeighbors():
                if n.GetIdx() in explicit and n.GetIdx() not in comp:
                    comp.add(n.GetIdx())
                    stack.append(n.GetIdx())
        seen |= comp
        removed |= {(m, k) for k in comp}
        groups_by_lig.setdefault(min(comp), []).append(sorted(comp))

    # 2) a single dative bond from a pi carbon
    for i in nbrs:
        if i in explicit:
            continue
        a = mol.GetAtomWithIdx(i)
        b = mol.GetBondBetweenAtoms(m, i)
        if a.GetSymbol() != "C" or _is_carbonyl_like(a) or b.GetBondType() != Chem.BondType.DATIVE:
            continue
        frag = _fragment_without(mol, set(), i)
        gs = _pi_groups_from_single_dative(mol, i, frag)
        if gs:
            removed.add((m, i))
            groups_by_lig[i] = gs

    # 3) sigma-bonded cyclopentadienyl rings
    cp_sigma = []
    for i in nbrs:
        if i in explicit or any(i == r[1] for r in removed):
            continue
        a = mol.GetAtomWithIdx(i)
        if a.GetSymbol() != "C" or mol.GetBondBetweenAtoms(m, i).GetBondType() != Chem.BondType.SINGLE:
            continue
        for ring in ri.AtomRings():
            if len(ring) == 5 and i in ring and all(mol.GetAtomWithIdx(j).GetSymbol() == "C" for j in ring) and \
                    sum(mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % 5]).GetBondType() == Chem.BondType.DOUBLE
                        for k in range(5)) >= 1 and \
                    not any(mol.GetBondBetweenAtoms(m, j) for j in ring if j != i):
                cp_sigma.append((i, list(ring)))
                break
    if 0 < len(cp_sigma) <= 2:
        for i, ring in cp_sigma:
            removed.add((m, i))
            groups_by_lig[i] = [ring]

    if not groups_by_lig:
        return None
    # ligands: fragments after removing the hapto bonds; each must no longer touch the metal
    out = []
    used = set()
    for key, gs in groups_by_lig.items():
        frag = _fragment_without(mol, removed, gs[0][0])
        if frag & used:
            # several groups of one ligand found separately (e.g. COD with two explicit eta2 groups)
            for entry in out:
                if entry[0] & frag:
                    entry[1].extend(gs)
            continue
        used |= frag
        out.append([frag, list(gs), None])
    for entry in out:
        frag, gs, _ = entry
        for j in frag:
            b = mol.GetBondBetweenAtoms(m, j)
            if b is not None and (m, j) not in removed:
                return None  # pi ligand also sigma-bonded: leave to RDKit
        ring5 = len(gs) == 1 and len(gs[0]) == 5 and any(set(r) == set(gs[0]) for r in ri.AtomRings())
        entry[2] = "ring5" if ring5 else "pi"
    return m, [tuple(e) for e in out], removed


def _chain_template(mol, group):
    """Consecutive hexagon vertices for an open-chain pi group (allyl V, s-cis diene, U-pentadienyl), else None."""
    g = set(group)
    if not 3 <= len(g) <= 6 or any(set(r) <= g for r in mol.GetRingInfo().AtomRings()):
        return None
    deg = {i: sum(1 for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in g) for i in g}
    ends = [i for i, k in deg.items() if k == 1]
    if len(ends) != 2 or any(k > 2 for k in deg.values()):
        return None  # not a simple chain (e.g. trimethylenemethane)
    order, prev = [ends[0]], None
    while len(order) < len(g):
        nxt = [n.GetIdx() for n in mol.GetAtomWithIdx(order[-1]).GetNeighbors()
               if n.GetIdx() in g and n.GetIdx() != prev and n.GetIdx() not in order]
        prev = order[-1]
        order.append(nxt[0])
    r = 1.5
    return {i: np.array([r * math.cos(math.radians(90 + 60 * k)), r * math.sin(math.radians(90 + 60 * k))])
            for k, i in enumerate(order)}


def _ligand_coords(mol, frag, groups=()):
    """2D coordinates of one ligand drawn on its own (original bonds); open-chain pi groups held curved."""
    idx = sorted(frag)
    em = Chem.RWMol()
    mp = {}
    for i in idx:
        a = mol.GetAtomWithIdx(i)
        na = Chem.Atom(a.GetAtomicNum())
        na.SetNoImplicit(True)
        na.SetNumExplicitHs(a.GetTotalNumHs())
        mp[i] = em.AddAtom(na)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in mp and j in mp:
            bt = b.GetBondType()
            em.AddBond(mp[i], mp[j], Chem.BondType.SINGLE if bt == Chem.BondType.DATIVE else bt)
    sub = em.GetMol()
    sub.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(sub)
    fixed = {}
    for g in groups:
        t = _chain_template(mol, g)
        if t:
            fixed.update({mp[i]: Point2D(float(p[0]), float(p[1])) for i, p in t.items()})
    if fixed:
        rdDepictor.SetPreferCoordGen(False)
        rdDepictor.Compute2DCoords(sub, coordMap=fixed)
    else:
        rdDepictor.SetPreferCoordGen(True)
        rdDepictor.Compute2DCoords(sub)
    c = sub.GetConformer()
    return {i: np.array([c.GetAtomPosition(mp[i]).x, c.GetAtomPosition(mp[i]).y]) for i in idx}


# 1,5-cyclooctadiene bound through both C=C, as the tub is usually drawn: both double bonds face the metal, one
# CH2CH2 bridge runs behind them (outer contour), the other in front (inside the contour). Bond-length units; the
# metal sits at (-1.2, 0). Order: inner and outer C of the first C=C, the far bridge, outer and inner C of the
# second C=C, the near bridge.
_COD_TUB = [(0.0, 0.45), (0.3, 1.3), (1.25, 0.6), (1.25, -0.6), (0.3, -1.3), (0.0, -0.45), (0.6, -0.35),
            (0.6, 0.35)]


def _cod_ring(mol, frag, gs):
    """Ring order a1..a8 (a1=a2 and a5=a6 the bound C=C) for a 1,5-COD bound eta2,eta2 with no substituents."""
    if len(gs) != 2 or any(len(g) != 2 for g in gs) or len(frag) != 8:
        return None
    ring = next((list(r) for r in mol.GetRingInfo().AtomRings() if len(r) == 8 and set(r) == set(frag)), None)
    if ring is None:
        return None
    a, b = set(gs[0]), set(gs[1])
    for k in range(8):
        r = ring[k:] + ring[:k]
        for rr in (r, r[::-1]):
            if {rr[0], rr[1]} in (a, b) and {rr[4], rr[5]} in (a, b) and {rr[0], rr[1]} != {rr[4], rr[5]}:
                return rr
    return None


def _rot(v, ang):
    c, s = math.cos(ang), math.sin(ang)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])


def layout(mol):
    """Return ``(draw_mol, extras)`` or ``None``; ``extras`` = lines and circles in molecule coordinates."""
    found = find_hapto_groups(mol)
    if found is None:
        return None
    m, ligs, removed = found
    hapto_atoms = set().union(*[l[0] for l in ligs])

    # skeleton: metal + sigma ligands + a dummy star per pi ligand, so RDKit reserves angular room for it
    sk = Chem.RWMol()
    mp = {}
    for a in mol.GetAtoms():
        if a.GetIdx() in hapto_atoms:
            continue
        na = Chem.Atom(a.GetAtomicNum())
        na.SetNoImplicit(True)
        mp[a.GetIdx()] = sk.AddAtom(na)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in mp and j in mp:
            sk.AddBond(mp[i], mp[j], Chem.BondType.SINGLE)
    dummies = []
    for frag, gs, kind in ligs:
        d = sk.AddAtom(Chem.Atom(0))
        sk.AddBond(mp[m], d, Chem.BondType.SINGLE)
        for _ in range(3 if len(frag) > 6 else 2):
            e = sk.AddAtom(Chem.Atom(0))
            sk.AddBond(d, e, Chem.BondType.SINGLE)
        dummies.append(d)
    skm = sk.GetMol()
    skm.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(skm)
    rdDepictor.SetPreferCoordGen(False)
    rdDepictor.Compute2DCoords(skm)
    sc = skm.GetConformer()
    P = {}
    origin = np.array([sc.GetAtomPosition(mp[m]).x, sc.GetAtomPosition(mp[m]).y])
    for i, k in mp.items():
        P[i] = np.array([sc.GetAtomPosition(k).x, sc.GetAtomPosition(k).y]) - origin

    extras = {"lines": [], "circles": []}
    sandwich = len(ligs) == 2 and len(mp) == 1  # metal with two pi ligands only: draw them left and right
    for k, ((frag, gs, kind), d) in enumerate(zip(ligs, dummies)):
        dvec = np.array([sc.GetAtomPosition(d).x, sc.GetAtomPosition(d).y]) - origin
        if sandwich:
            dvec = np.array([-1.0 if k == 0 else 1.0, 0.0])
        elif len(ligs) == 1 and len(mp) == 1:
            dvec = np.array([0.0, -1.0])
        u = dvec / (np.linalg.norm(dvec) or 1.0)
        cod = _cod_ring(mol, frag, gs)
        if cod is not None:
            ang = math.atan2(u[1], u[0])
            for j, (x, y) in zip(cod, _COD_TUB):
                P[j] = _rot(np.array([(x + 1.2) * 1.5, y * 1.5]), ang)
            for g in ([cod[0], cod[1]], [cod[4], cod[5]]):
                extras["lines"].append((m, np.mean([P[j] for j in g], axis=0)))
            continue
        L = _ligand_coords(mol, frag, gs)
        cents = [np.mean([L[j] for j in g], axis=0) for g in gs]
        anchor = np.mean(cents, axis=0)
        body = np.mean(list(L.values()), axis=0) - anchor
        chain = _chain_template(mol, gs[0]) if len(gs) == 1 else None
        if chain:  # open-chain pi group: its mouth faces the metal, so the line crosses no bond
            keys = list(chain)
            back = np.mean([L[keys[(len(keys) - 1) // 2]], L[keys[len(keys) // 2]]], axis=0)
            body = back - anchor
        if np.linalg.norm(body) < 0.3:
            if len(cents) >= 2:  # two eta2 groups of a ring (COD): put the line through both alkenes across u
                w = cents[1] - cents[0]
                body = np.array([-w[1], w[0]])
            else:
                body = np.array([1.0, 0.0])
        target = _rot(u, math.radians(60 if k == 0 else -60)) if sandwich and not chain else u
        ang = math.atan2(target[1], target[0]) - math.atan2(body[1], body[0])
        gatoms = set().union(*gs)
        best = None
        for off in (0, 36, -36, 18, -18, 60, -60):  # turn the ligand so no substituent lies on the metal line
            R = {j: _rot(p - anchor, ang + math.radians(off)) for j, p in L.items()}
            reach = max(0.0, max(-(p @ u) for p in R.values()))
            dist = reach + 1.25
            others = [R[j] for j in R if j not in gatoms]
            if not others:
                best = (R, dist)
                break
            # substituents on the metal line count fully; on its continuation past the centre, less
            def seg(p, a, b):
                t = np.clip((p - a) @ (b - a) / ((b - a) @ (b - a)), 0, 1)
                return np.linalg.norm(p - (a + t * (b - a)))
            near = min(seg(p, -u * dist, np.zeros(2)) for p in others)
            far = min(seg(p, np.zeros(2), u * 1.8) for p in others)
            score = min(near, far + 0.6) - 0.02 * abs(off)
            if best is None or score > best[2]:
                best = (R, dist, score)
        R, dist = best[0], best[1]
        for j in R:
            P[j] = R[j] + u * dist
        line_groups = gs if len(gs) == 1 else [sorted(set().union(*gs))]
        for g in line_groups:
            c = np.mean([P[j] for j in g], axis=0)
            extras["lines"].append((m, c))
            if kind == "ring5":
                r = min(np.linalg.norm(P[j] - c) for j in g) * 0.55
                extras["circles"].append((c, r))

    # drawing molecule: original atoms, hapto bonds removed, no charges from the dative notation
    dm = Chem.RWMol(mol)
    for (a, b) in removed:
        if dm.GetBondBetweenAtoms(a, b) is not None:
            dm.RemoveBond(a, b)
    if sum(a.GetFormalCharge() for a in mol.GetAtoms()) == 0:
        for a in dm.GetAtoms():
            if a.GetFormalCharge():
                a.SetNumExplicitHs(a.GetTotalNumHs())
                a.SetNoImplicit(True)
                a.SetFormalCharge(0)
                a.SetNumRadicalElectrons(0)
    for a in dm.GetAtoms():
        a.SetNumRadicalElectrons(0)
        if a.GetSymbol() == "C" and any(b.GetBondType() == Chem.BondType.TRIPLE for b in a.GetBonds()):
            a.SetProp("atomLabel", "C")
    for frag, gs, kind in ligs:
        if kind == "ring5":
            ring = next(r for r in mol.GetRingInfo().AtomRings() if set(r) == set(gs[0]))
            for k in range(5):
                bd = dm.GetBondBetweenAtoms(ring[k], ring[(k + 1) % 5])
                bd.SetBondType(Chem.BondType.SINGLE)
                bd.SetIsAromatic(False)
            for j in ring:
                dm.GetAtomWithIdx(j).SetIsAromatic(False)
    for b in dm.GetBonds():
        if b.GetBondType() == Chem.BondType.DATIVE:
            b.SetBondType(Chem.BondType.SINGLE)
    out = dm.GetMol()
    out.UpdatePropertyCache(strict=False)
    try:
        Chem.Kekulize(out, clearAromaticFlags=True)
    except Exception:
        pass
    conf = Chem.Conformer(out.GetNumAtoms())
    conf.Set3D(False)
    for i in range(out.GetNumAtoms()):
        p = P.get(i, np.zeros(2))
        conf.SetAtomPosition(i, Point3D(float(p[0]), float(p[1]), 0.0))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out, extras


def draw(drawer, mol) -> bool:
    """Draw ``mol`` textbook-style on ``drawer``; return False (drawing nothing) when not applicable."""
    prefer = rdDepictor.GetPreferCoordGen()  # layout() switches this global; later depictions must not see it
    try:
        res = layout(mol)
    finally:
        rdDepictor.SetPreferCoordGen(prefer)
    if res is None:
        return False
    dm, extras = res
    opts = drawer.drawOptions()
    opts.prepareMolsBeforeDrawing = False
    drawer.DrawMolecule(dm)
    conf = dm.GetConformer()
    drawer.SetColour((0.0, 0.0, 0.0))
    drawer.SetLineWidth(max(1, int(round(opts.bondLineWidth))))
    drawer.SetFillPolys(False)
    for m, c in extras["lines"]:
        mp = conf.GetAtomPosition(m)
        v = np.array([c[0] - mp.x, c[1] - mp.y])
        n = np.linalg.norm(v) or 1.0
        s = np.array([mp.x, mp.y]) + v / n * 0.45  # start outside the metal label
        drawer.DrawLine(Point2D(float(s[0]), float(s[1])), Point2D(float(c[0]), float(c[1])))
    for c, r in extras["circles"]:
        drawer.DrawArc(Point2D(float(c[0]), float(c[1])), float(r), 0.0, 360.0)
    return True
