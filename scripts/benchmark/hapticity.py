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


def _pi_fragments(mol_h: Chem.Mol, center: int, groups: List[List[int]]) -> List[List[int]]:
    """All atoms (H included) of each pi-ligand: reachable from its donors without crossing the center."""
    out = []
    for grp in groups:
        comp, stack = set(grp), list(grp)
        while stack:
            for nb in mol_h.GetAtomWithIdx(stack.pop()).GetNeighbors():
                j = nb.GetIdx()
                if j != center and j not in comp:
                    comp.add(j)
                    stack.append(j)
        out.append(sorted(comp))
    return out


def _submol(mol_h: Chem.Mol, idx: List[int], keep_charge: bool = True) -> Chem.Mol:
    """Induced subgraph of ``idx`` (atom order kept) as a sanitized Mol."""
    imap = {old: new for new, old in enumerate(idx)}
    rw = Chem.RWMol()
    for old in idx:
        src = mol_h.GetAtomWithIdx(old)
        a = Chem.Atom(src.GetAtomicNum())
        a.SetFormalCharge(src.GetFormalCharge() if keep_charge else 0)
        a.SetNoImplicit(True)
        a.SetIsAromatic(src.GetIsAromatic())
        rw.AddAtom(a)
    for b in mol_h.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in imap and j in imap:
            rw.AddBond(imap[i], imap[j], b.GetBondType())
            rw.GetBondWithIdx(rw.GetNumBonds() - 1).SetIsAromatic(b.GetIsAromatic())
    m = rw.GetMol()
    Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    return m


def _core_directions(mol_h: Chem.Mol, center: int, frags: List[List[int]], seed: int) -> Optional[Tuple[np.ndarray, List[np.ndarray]]]:
    """Embed the metal core with one bulky placeholder (I) per pi-ligand; return core coords and ligand directions."""
    lig_atoms = {i for f in frags for i in f}
    core = [i for i in range(mol_h.GetNumAtoms()) if i not in lig_atoms]
    m = Chem.RWMol(_submol(mol_h, core))
    c_new = core.index(center)
    m.GetAtomWithIdx(c_new).SetFormalCharge(0)
    ph = []
    for _ in frags:
        k = m.AddAtom(Chem.Atom(53))
        m.AddBond(c_new, k, Chem.BondType.SINGLE)
        ph.append(k)
    m = m.GetMol()
    m.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useRandomCoords = True
    if AllChem.EmbedMolecule(m, params) < 0:
        # metal carbonyl cores (Co(CO)2 + placeholder) can fail bounds smoothing with dative C->M
        m = Chem.RWMol(m)
        for b in m.GetBonds():
            if b.GetBondType() == Chem.BondType.DATIVE:
                b.SetBondType(Chem.BondType.SINGLE)
        m = m.GetMol()
        m.UpdatePropertyCache(strict=False)
        params.ignoreSmoothingFailures = True
        if AllChem.EmbedMolecule(m, params) < 0:
            from tmc_sa_scorer import build_coordination_template_3d  # ideal polyhedron + BFS fallback

            tpl = build_coordination_template_3d(m, c_new)
            if tpl is None:
                return None
            m = tpl[0]
    if AllChem.UFFHasAllMoleculeParams(m):
        try:
            AllChem.UFFOptimizeMolecule(m, maxIters=200)
        except Exception:
            pass
    P = m.GetConformer().GetPositions()
    P = P - P[c_new]
    dirs = [P[k] / max(1e-6, float(np.linalg.norm(P[k]))) for k in ph]
    donors = [P[nb.GetIdx()] for nb in m.GetAtomWithIdx(c_new).GetNeighbors() if nb.GetIdx() < len(core)]
    sig = [v / max(1e-6, float(np.linalg.norm(v))) for v in donors]
    return P[: len(core)], _spread_pi_directions(dirs, sig)


def _spread_pi_directions(dirs: List[np.ndarray], sig: List[np.ndarray], w_pi: float = 4.0, steps: int = 300) -> List[np.ndarray]:
    """Relax pi-ligand directions on the unit sphere against each other and the fixed sigma donors.

    UFF metal types fix the placeholder angles to the parent polyhedron (octahedral Ru gives a
    90 deg bent "sandwich" with ring H...H at 1.3-1.7 A); a Thomson-type repulsion with the
    bulkier pi-ligands weighted ``w_pi`` restores trans sandwiches and opens piano stools.
    """
    U = [np.asarray(u, dtype=float) for u in dirs]
    if len(U) + len(sig) < 2:
        return U
    for _ in range(steps):
        new = []
        for i, u in enumerate(U):
            f = np.zeros(3)
            for j, v in enumerate(U):
                if j != i:
                    dv = u - v
                    f += w_pi * dv / max(1e-3, float(np.linalg.norm(dv))) ** 3
            for v in sig:
                dv = u - v
                f += dv / max(1e-3, float(np.linalg.norm(dv))) ** 3
            f -= np.dot(f, u) * u  # tangential component only
            step = 0.02 * f / max(1.0, float(np.linalg.norm(f)))
            w = u + step
            new.append(w / float(np.linalg.norm(w)))
        U = new
    return U


def _best_ligand_conformer(lig: Chem.Mol, donors: List[int], seed: int) -> np.ndarray:
    """Free-ligand conformer whose donor atoms are most planar and compact (s-cis diene, tub COD)."""
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(lig, numConfs=12, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(lig, numConfs=12, params=params))
    if not cids:
        raise RuntimeError("pi-ligand embedding failed")
    best, best_score = None, 1e9
    for cid in cids:
        X = lig.GetConformer(cid).GetPositions()
        D = X[donors] - X[donors].mean(axis=0)
        score = float(np.linalg.svd(D)[1][-1]) + float(np.max(np.linalg.norm(D, axis=1)))
        if score < best_score:
            best, best_score = X, score
    return best


SIGMA_BOND_TOL = 0.15  # |d(M-X) / (R_cov(M) + R_cov(X)) - 1| above which a sigma donor is moved to the R_cov sum
SIGMA_CLASH_VDW = 0.60  # a sigma donor closer than this x Bondi vdW sum to another ligand's atom is a clash
N_EMBED_SEEDS = 10  # core embeddings tried (seed, seed+1, ...) until the sigma donors are clear


def set_sigma_bond_lengths(mol_h: Chem.Mol, center: int, core: List[int], core_pos: np.ndarray) -> np.ndarray:
    """Move each single-donor sigma ligand (single or dative M-X bond) rigidly along M-X to the R_cov sum.

    UFF on the placeholder core leaves carbonyls at Ir-C 2.5 A (1.2 x R_cov); the stretched CO then
    leaves the metal during relaxation. Multiple bonds (M=O, M=N) are left alone: they are shorter
    than the single-bond R_cov sum. If the shifted ligand comes closer than SIGMA_CLASH_VDW x the
    Bondi vdW sum to an atom outside it, it is turned about X so that its other atoms point away
    from the metal and spun about M-X to the clearest of 36 angles (ETKDG left an F of Ni(PF3)4
    pointing at Ni; the shift alone put F-F at 1.53 A).
    ``core_pos`` is relative to the center (A), in ``core`` order.
    """
    from element_physics import BONDI_VDW_RADII

    def vdw(i: int) -> float:
        sym = mol_h.GetAtomWithIdx(i).GetSymbol()
        return BONDI_VDW_RADII.get(sym, float(covalent_radii[atomic_numbers[sym]]) + 0.70)

    def clearance(branch: set) -> float:
        rest = [k for k in core if k not in branch and k != center]
        return min((float(np.linalg.norm(pos[at[j]] - pos[at[k]])) / (vdw(j) + vdw(k)) for j in branch for k in rest),
                   default=9.9)

    pos = core_pos.copy()
    at = {old: k for k, old in enumerate(core)}
    rm = float(covalent_radii[mol_h.GetAtomWithIdx(center).GetAtomicNum()])
    for nb in mol_h.GetAtomWithIdx(center).GetNeighbors():
        x = nb.GetIdx()
        if x not in at or nb.GetAtomicNum() == 1:
            continue
        if mol_h.GetBondBetweenAtoms(center, x).GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DATIVE):
            continue
        branch, stack = {x}, [x]
        while stack:
            for y in mol_h.GetAtomWithIdx(stack.pop()).GetNeighbors():
                j = y.GetIdx()
                if j != center and j not in branch:
                    branch.add(j)
                    stack.append(j)
        if sum(mol_h.GetBondBetweenAtoms(center, j) is not None for j in branch) > 1:
            continue  # chelate: a rigid shift would stretch its other donor
        r = rm + float(covalent_radii[nb.GetAtomicNum()])  # units: A
        d = float(np.linalg.norm(pos[at[x]]))
        if abs(d / r - 1.0) > SIGMA_BOND_TOL:
            shift = (r - d) * pos[at[x]] / d
            for j in branch:
                pos[at[j]] += shift
            tail = [at[j] for j in branch if j != x]
            if tail and clearance(branch) < SIGMA_CLASH_VDW:
                u = pos[at[x]] / np.linalg.norm(pos[at[x]])
                c = pos[tail].mean(axis=0) - pos[at[x]]
                if np.linalg.norm(c) > 1e-6:
                    rel = (pos[tail] - pos[at[x]]) @ _rotation(c / np.linalg.norm(c), u).T
                    best, best_clear = None, -1.0
                    for th in np.linspace(0, 2 * np.pi, 36, endpoint=False):
                        pos[tail] = pos[at[x]] + rel @ _axis_rot(u, th).T
                        cl = clearance(branch)
                        if cl > best_clear:
                            best, best_clear = pos[tail].copy(), cl
                    pos[tail] = best
    return pos


# Elements that are not metals: a monodentate ligand branch made only of these is a terminal ligand.
_NONMETAL_Z = frozenset({1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 51, 52, 53, 54})


def d_electron_count(mol_h: Chem.Mol, center: int) -> Optional[int]:
    """d-electron count of a d-block ``center``: group number minus the formal oxidation state, which is the
    formal charge plus the bond orders of the non-dative (X-type) bonds. ``None`` outside the d-block.
    Ni(PF3)4 -> Ni(0) d10; Cl2Pt(PMe3)2 -> Pt(II) d8."""
    z = mol_h.GetAtomWithIdx(center).GetAtomicNum()
    if 21 <= z <= 30:
        group = z - 18
    elif 39 <= z <= 48:
        group = z - 36
    elif z == 57 or 72 <= z <= 80:
        group = 3 if z == 57 else z - 68
    else:
        return None
    atom = mol_h.GetAtomWithIdx(center)
    ox = atom.GetFormalCharge() + sum(int(round(b.GetBondTypeAsDouble())) for b in atom.GetBonds()
                                      if b.GetBondType() != Chem.BondType.DATIVE)
    return group - ox


def _fit_polyhedron(dirs: np.ndarray, ideal: np.ndarray) -> Tuple[np.ndarray, Tuple[int, ...]]:
    """Proper rotation R and assignment p (ligand k -> vertex p[k]) that best map ``ideal`` onto the unit
    vectors ``dirs`` (least squares, every permutation tried: CN <= 6)."""
    best = (np.inf, np.eye(3), tuple(range(len(dirs))))
    for perm in itertools.permutations(range(len(ideal)), len(dirs)):
        v = ideal[list(perm)]
        u_, _, vt = np.linalg.svd(v.T @ dirs)
        d = np.sign(np.linalg.det(vt.T @ u_.T)) or 1.0
        rot = vt.T @ np.diag([1.0, 1.0, d]) @ u_.T
        res = float(np.sum((v @ rot.T - dirs) ** 2))
        if res < best[0] - 1e-9:
            best = (res, rot, perm)
    return best[1], best[2]


def regularize_monodentate_centers(mol_h: Chem.Mol, pos: np.ndarray) -> np.ndarray:
    """Turn the ligands of each monodentate dative metal center onto the ideal polyhedron.

    RDKit leaves a metal with dative bonds UNSPECIFIED, and the distance bounds then allow any L-M-L angle
    of ~70-180 deg: ETKDG gave Ni(PF3)4 and Pt(PF3)4 near square planar (P-M-P 165/171 deg), and 20 seeds
    never gave a tetrahedron. For a coordination center with a dative bond, no pi group, 2-6 neighbors,
    only terminal ligands (no chelate ring, no metal in the ligand) and no covalent bond except to a one-atom
    ligand (H, halide, oxo), each ligand is turned rigidly about the center onto the vertex of the ideal
    polyhedron (CN4: square planar for d8, else tetrahedral) found by a least-squares fit and turned about
    its donor so that the centroid of the donor's substituents lies on the M-L axis, away from the metal
    (the ETKDG tilt left two F of the PF3 in AuCl(PF3) 2.9 A from Au, and the relaxation bound F to Au and
    dropped PF3); then ``set_sigma_bond_lengths`` puts each M-L at the R_cov sum. A covalent bond to a larger ligand is excluded
    because SMILES often draws a chelate kappa1 (Ru(CO)2(mhdk)2, Ag(fod)(PEt3)): its graph CN is not the real
    one. Returns new positions (A).
    """
    from element_physics import hapto_groups, is_coordination_center_atom
    from tmc_sa_scorer import _ideal_coordination_unit_vectors

    pos = np.asarray(pos, dtype=float).copy()
    every = list(range(mol_h.GetNumAtoms()))
    for atom in mol_h.GetAtoms():
        c = atom.GetIdx()
        if not is_coordination_center_atom(atom.GetSymbol(), atom.GetAtomicNum()):
            continue
        if not any(b.GetBondType() == Chem.BondType.DATIVE for b in atom.GetBonds()) or hapto_groups(mol_h, c):
            continue
        if any(b.GetBondType() != Chem.BondType.DATIVE and b.GetOtherAtom(atom).GetDegree() > 1 for b in atom.GetBonds()):
            continue  # covalent bond to a polyatomic ligand: possibly a kappa1-drawn chelate
        nbs = [nb.GetIdx() for nb in atom.GetNeighbors()]
        if not 2 <= len(nbs) <= 6:
            continue
        branches = []
        for x in nbs:
            branch, stack = {x}, [x]
            while stack:
                for y in mol_h.GetAtomWithIdx(stack.pop()).GetNeighbors():
                    j = y.GetIdx()
                    if j != c and j not in branch:
                        branch.add(j)
                        stack.append(j)
            branches.append(sorted(branch))
        if any(set(nbs) & set(br) - {x} for x, br in zip(nbs, branches)):
            continue  # chelate or bridge
        if any(mol_h.GetAtomWithIdx(j).GetAtomicNum() not in _NONMETAL_Z for br in branches for j in br):
            continue  # cluster or metal-containing ligand
        dirs = np.array([(pos[x] - pos[c]) / max(1e-9, float(np.linalg.norm(pos[x] - pos[c]))) for x in nbs])
        square = len(nbs) == 4 and d_electron_count(mol_h, c) == 8
        ideal = _ideal_coordination_unit_vectors(len(nbs), atom.GetAtomicNum(), square_planar=square)
        rot, perm = _fit_polyhedron(dirs, ideal)
        for k, br in enumerate(branches):
            turn = _rotation(dirs[k], rot @ ideal[perm[k]])
            pos[br] = (pos[br] - pos[c]) @ turn.T + pos[c]
            x = nbs[k]
            subs = [y.GetIdx() for y in mol_h.GetAtomWithIdx(x).GetNeighbors() if y.GetIdx() != c]
            if subs:  # point the donor's substituents away from the metal (lone pair at M, M-C-O linear)
                lp = pos[subs].mean(axis=0) - pos[x]
                if np.linalg.norm(lp) > 1e-6:
                    out = pos[x] - pos[c]
                    turn = _rotation(lp / np.linalg.norm(lp), out / np.linalg.norm(out))
                    pos[br] = (pos[br] - pos[x]) @ turn.T + pos[x]
        pos = set_sigma_bond_lengths(mol_h, c, every, pos - pos[c]) + pos[c]
    return pos


def sigma_donor_clearance(mol_h: Chem.Mol, center: int, pos: np.ndarray, pi_atoms: set) -> float:
    """Smallest d / (Bondi vdW sum) between a sigma donor and any atom not bonded to it (center excluded)."""
    from element_physics import BONDI_VDW_RADII

    def vdw(i: int) -> float:
        sym = mol_h.GetAtomWithIdx(i).GetSymbol()
        return BONDI_VDW_RADII.get(sym, float(covalent_radii[atomic_numbers[sym]]) + 0.70)

    best = 9.9
    for nb in mol_h.GetAtomWithIdx(center).GetNeighbors():
        x = nb.GetIdx()
        if x in pi_atoms or nb.GetAtomicNum() == 1:
            continue
        own = {x, center} | {y.GetIdx() for y in nb.GetNeighbors()}
        for j in range(mol_h.GetNumAtoms()):
            if j not in own:
                best = min(best, float(np.linalg.norm(pos[j] - pos[x])) / (vdw(x) + vdw(j)))
    return best


def sigma_bond_deviation(mol_h: Chem.Mol, center: int, pos: np.ndarray, pi_atoms: set) -> float:
    """Largest |d / (R_cov(M) + R_cov(X)) - 1| over single/dative sigma donors, chelating ones included.

    ``set_sigma_bond_lengths`` cannot move a chelate ring donor: the hapto embed of Cu(hfac)(vtms)
    left one hfac O at 2.66 A (1.35 x) for seed 42 and 1.75 A for seed 43.
    """
    zc = mol_h.GetAtomWithIdx(center).GetAtomicNum()
    worst = 0.0
    for b in mol_h.GetAtomWithIdx(center).GetBonds():
        nb = b.GetOtherAtom(mol_h.GetAtomWithIdx(center))
        if nb.GetIdx() in pi_atoms or nb.GetAtomicNum() == 1:
            continue
        if b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DATIVE):
            continue
        r = float(covalent_radii[zc] + covalent_radii[nb.GetAtomicNum()])
        worst = max(worst, abs(float(np.linalg.norm(pos[nb.GetIdx()] - pos[center])) / r - 1.0))
    return worst


def embed_hapto_3d(mol_h: Chem.Mol, center: int, seed: int = 42, require_bonded: bool = False) -> Optional[np.ndarray]:
    """3D coordinates for a complex whose pi-ligands are written with dative bonds (``->``).

    Plain ETKDG treats every dative bond as a 2-center bond, so eta5 rings come out tilted with
    M-C spread over 1.2-2.9 A. Here the metal core (sigma ligands + single-atom donors) is
    embedded with one placeholder atom per pi-ligand to fix the ligand directions; each
    pi-ligand is embedded alone (most planar/compact donor set over 12 conformers) and placed
    face-on: donor centroid on the direction at ``d = sqrt(r^2 - rho^2)`` from the metal, where
    ``r = R_cov(M) + R_cov(C)`` and ``rho`` is the mean donor-centroid radius, ring normal along
    the direction (bulk away from the metal), rotated about it to maximize the closest contact.
    Sigma donors off their covalent distance are moved to it (``set_sigma_bond_lengths``); if a sigma
    donor still clashes with another ligand (``sigma_donor_clearance`` < SIGMA_CLASH_VDW) or a chelating
    donor is still off its covalent distance (``sigma_bond_deviation`` > SIGMA_BOND_TOL), the core is
    re-embedded with the next seed, up to N_EMBED_SEEDS, keeping the clearest geometry. The
    chelate check applies only with ``require_bonded`` (start geometries used without relaxation):
    for Cu(hfac)(vtms) the bonded seed relaxes (7net-omni, fmax 0.02) to a minimum 0.24 eV above
    the one reached from seed 42, so relaxed features keep the default.
    Returns positions in ``mol_h`` atom order (A), or ``None`` if the complex has no pi-ligand.
    """
    from element_physics import hapto_groups  # local import: element_physics imports this module lazily

    groups = hapto_groups(mol_h, center)
    if not groups:
        return None
    frags = _pi_fragments(mol_h, center, groups)
    pi_atoms = {i for g in groups for i in g}
    best, best_key = None, (False, -1.0)
    for k in range(N_EMBED_SEEDS):
        pos = _place_hapto(mol_h, center, groups, frags, seed + k)
        if pos is None:
            if k == 0:
                return None
            continue
        clear = sigma_donor_clearance(mol_h, center, pos, pi_atoms)
        bonded = not require_bonded or sigma_bond_deviation(mol_h, center, pos, pi_atoms) <= SIGMA_BOND_TOL
        if clear >= SIGMA_CLASH_VDW and bonded:
            return pos
        if (bonded, clear) > best_key:
            best, best_key = pos, (bonded, clear)
    return best


def _place_hapto(mol_h: Chem.Mol, center: int, groups: List[List[int]], frags: List[List[int]], seed: int) -> Optional[np.ndarray]:
    """One embedding of ``embed_hapto_3d``: metal core from ``seed``, then each pi-ligand face-on."""
    lig_atoms = {i for f in frags for i in f}
    core = [i for i in range(mol_h.GetNumAtoms()) if i not in lig_atoms]
    got = _core_directions(mol_h, center, frags, seed)
    if got is None:
        return None
    core_pos, dirs = got
    core_pos = set_sigma_bond_lengths(mol_h, center, core, core_pos)
    pos = np.zeros((mol_h.GetNumAtoms(), 3))
    pos[core] = core_pos
    placed = list(core)
    rm = float(covalent_radii[mol_h.GetAtomWithIdx(center).GetAtomicNum()])
    for grp, frag, u in zip(groups, frags, dirs):
        lig = _submol(mol_h, frag)
        donors = [frag.index(i) for i in grp]
        X = _best_ligand_conformer(lig, donors, seed)
        cen = X[donors].mean(axis=0)
        X = X - cen
        normal = np.linalg.svd(X[donors])[2][2]
        if float(np.dot(X.mean(axis=0), normal)) > 0:
            normal = -normal  # bulk on the far side once normal is aligned toward the metal (-u)
        rho = float(np.mean(np.linalg.norm(X[donors], axis=1)))
        r = rm + float(covalent_radii[6])
        d = float(np.sqrt(max(r * r - rho * rho, 1.2 * 1.2)))
        R0 = _rotation(normal, -u)
        others = pos[placed]
        best, best_score = None, -1.0
        for th in np.linspace(0, 2 * np.pi, 36, endpoint=False):
            Y = (X @ R0.T) @ _axis_rot(u, th).T + d * u
            far = [k for k in range(len(placed)) if placed[k] != center]
            score = float(np.min(np.linalg.norm(Y[:, None, :] - others[far][None, :, :], axis=2))) if far else 9.9
            if score > best_score:
                best, best_score = Y, score
        pos[frag] = best
        placed += frag
    return pos
