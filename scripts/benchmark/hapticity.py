"""eta5 geometry builder for cyclopentadienyl-type ligands drawn eta1 in SMILES.

SMILES cannot encode hapticity, so Cp / MeCp / pyrrolyl ligands come out of RDKit embedding
sigma-bonded (eta1), often with the ring H misplaced (CH2 in the ring, bare C on the metal).
This module rebuilds each such ligand as a planar aromatic C5/C4N anion with one exo
substituent per ring atom and places it face-on to the metal (ring centroid at
R_cov(M) + 0.40 A along the old metal->ring direction), choosing the rotation about the
M-centroid axis that maximizes the minimum distance to the rest of the complex.

Hapticity is a choice, not an input: `hapticity_variants` enumerates how many Cp rings are
placed eta5 (all, all-1, all-2; >=1), the caller relaxes every variant plus the original
eta1 geometry, and keeps the lowest-energy one (same rule as conformer selection).
"""

from __future__ import annotations

import itertools
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from ase.data import atomic_numbers, covalent_radii
from rdkit import Chem
from rdkit.Chem import AllChem

CENTROID_OFFSET_A = 0.40  # units: A, added to R_cov(M) for the initial M-centroid distance


def cp_ligands(mol: Chem.Mol, center: int) -> List[Dict[str, Any]]:
    """Find 5-ring pi ligands (Cp, substituted Cp, pyrrolyl) bound to the center."""
    ri = mol.GetRingInfo()
    out = []
    for nb in mol.GetAtomWithIdx(center).GetNeighbors():
        for ring in ri.AtomRings():
            if len(ring) != 5 or nb.GetIdx() not in ring:
                continue
            if any(mol.GetAtomWithIdx(i).GetSymbol() not in ("C", "N") for i in ring):
                continue
            ring_bonds = [mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % 5]) for k in range(5)]
            if sum(b.GetBondType() != Chem.BondType.SINGLE for b in ring_bonds) < 2:
                continue
            # fragment = everything reachable from nb without crossing the center
            frag, stack = {nb.GetIdx()}, [nb.GetIdx()]
            while stack:
                for x in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
                    if x.GetIdx() != center and x.GetIdx() not in frag:
                        frag.add(x.GetIdx())
                        stack.append(x.GetIdx())
            # ring atoms in cyclic order starting at the attachment atom
            order = [nb.GetIdx()]
            prev = None
            while len(order) < 5:
                cur = order[-1]
                nxt = [x.GetIdx() for x in mol.GetAtomWithIdx(cur).GetNeighbors()
                       if x.GetIdx() in ring and x.GetIdx() != prev and x.GetIdx() not in order]
                prev = cur
                order.append(nxt[0])
            out.append({"attach": nb.GetIdx(), "ring": order, "frag": sorted(frag)})
            break
    return out


def _ligand_anion(mol: Chem.Mol, lig: Dict[str, Any]) -> Tuple[Chem.Mol, List[int]]:
    """Fragment -> aromatic cyclopentadienide/pyrrolide with exo H fixed; returns (mol3d, ring idx)."""
    fmap = {old: new for new, old in enumerate(lig["frag"])}
    rw = Chem.RWMol()
    for old in lig["frag"]:
        a = Chem.Atom(mol.GetAtomWithIdx(old).GetAtomicNum())
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in fmap and j in fmap:
            rw.AddBond(fmap[i], fmap[j], Chem.BondType.SINGLE)
    ring = [fmap[i] for i in lig["ring"]]
    ring_set = set(ring)

    def exo(i: int) -> List[int]:
        return [x.GetIdx() for x in rw.GetAtomWithIdx(i).GetNeighbors() if x.GetIdx() not in ring_set]

    att = ring[0]
    if rw.GetAtomWithIdx(att).GetSymbol() == "C" and not exo(att):
        donor = next((i for i in ring if sum(rw.GetAtomWithIdx(h).GetSymbol() == "H" for h in exo(i)) >= 2), None)
        if donor is not None:
            h = next(h for h in exo(donor) if rw.GetAtomWithIdx(h).GetSymbol() == "H")
            rw.RemoveBond(donor, h)
            rw.AddBond(att, h, Chem.BondType.SINGLE)
    for k, (i, j) in enumerate(zip(ring, ring[1:] + ring[:1])):
        rw.GetBondBetweenAtoms(i, j).SetBondType(Chem.BondType.DOUBLE if k in (1, 3) else Chem.BondType.SINGLE)
    rw.GetAtomWithIdx(att).SetFormalCharge(-1)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(m, params) < 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(m, params) < 0:
            raise RuntimeError("ligand embedding failed")
    return m, ring


def _rotation(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rotation matrix taking unit vector a onto unit vector b."""
    v, c = np.cross(a, b), float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-8:
        if c > 0:
            return np.eye(3)
        p = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        p -= a * np.dot(p, a)
        p /= np.linalg.norm(p)
        return 2.0 * np.outer(p, p) - np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx / (1.0 + c)


def _axis_rot(u: np.ndarray, th: float) -> np.ndarray:
    ux = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    return np.eye(3) + np.sin(th) * ux + (1 - np.cos(th)) * ux @ ux


def build_variant(mol: Chem.Mol, pos: np.ndarray, center: int, ligs: List[Dict[str, Any]],
                  eta5: Sequence[int]) -> Tuple[List[str], np.ndarray, int, List[List[int]]]:
    """Return (symbols, positions, center index, ring atom indices of every Cp ligand) with `eta5` placed face-on."""
    drop = {i for k in eta5 for i in ligs[k]["frag"]}
    keep = [i for i in range(mol.GetNumAtoms()) if i not in drop]
    syms = [mol.GetAtomWithIdx(i).GetSymbol() for i in keep]
    xyz = [pos[i] for i in keep]
    m_pos = pos[center]
    d = float(covalent_radii[atomic_numbers[mol.GetAtomWithIdx(center).GetSymbol()]]) + CENTROID_OFFSET_A
    new_of = {old: new for new, old in enumerate(keep)}
    rings_out: List[List[int]] = [[new_of[i] for i in lig["ring"]] for k, lig in enumerate(ligs) if k not in eta5]
    for k in eta5:
        lig = ligs[k]
        anion, ring = _ligand_anion(mol, lig)
        X = anion.GetConformer().GetPositions()
        cen = X[ring].mean(axis=0)
        X = X - cen
        normal = np.linalg.svd(X[ring])[2][2]
        u = pos[lig["ring"]].mean(axis=0) - m_pos
        u /= np.linalg.norm(u)
        target = m_pos + d * u
        others_wo_m = np.delete(np.array(xyz), keep.index(center), axis=0)
        best, best_score = None, -1.0
        for sgn in (1.0, -1.0):
            R0 = _rotation(sgn * normal, -u)  # ring normal points at the metal
            for th in np.linspace(0, 2 * np.pi, 24, endpoint=False):
                Y = (X @ R0.T) @ _axis_rot(u, th).T + target
                score = float(np.min(np.linalg.norm(Y[:, None, :] - others_wo_m[None, :, :], axis=2))) if len(others_wo_m) else 9.9
                if score > best_score:
                    best, best_score = Y, score
        base = len(syms)
        syms += [a.GetSymbol() for a in anion.GetAtoms()]
        xyz += list(best)
        rings_out.append([base + r for r in ring])
    return syms, np.array(xyz), new_of[center], rings_out


def hapticity_variants(n: int) -> List[Tuple[int, ...]]:
    """Which ligands go eta5: all, all-1, all-2 (>=1); at most 3 index choices per count."""
    out: List[Tuple[int, ...]] = []
    for k in range(n, max(0, n - 3), -1):
        out += list(itertools.combinations(range(n), k))[:3]
    return out


def measure_hapticity(syms: List[str], pos: np.ndarray, center: int, rings: List[List[int]]) -> List[int]:
    """Count ring atoms within R_cov(M)+R_cov(X)+0.35 A of the metal for each ring."""
    rm = float(covalent_radii[atomic_numbers[syms[center]]])
    out = []
    for ring in rings:
        out.append(int(sum(
            np.linalg.norm(pos[i] - pos[center]) <= rm + float(covalent_radii[atomic_numbers[syms[i]]]) + 0.35
            for i in ring)))
    return out
