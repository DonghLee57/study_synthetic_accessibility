#!/usr/bin/env python3
"""
Phase 2 (Refined): SevenNet Atomistic Physical Features for Precursor SA Evaluation
-----------------------------------------------------------------------------------
Focused strictly on Precursor Physical SA Pillars (excluding surface selectivity):
 1. Cohesion energy per atom (e_coh, eV/atom)
 2. Minimum bond dissociation/stretch energy (Delta E_stretch^min, kcal/mol)
 3. 3D Steric Buried Volume (%V_bur, %) via Cavallo SambVca sphere (R = 3.5 A)
 4. Monomer vs Dimerization interaction energy (Delta E_dimer, kcal/mol)
 5. Thermodynamic complexation feasibility proxy (Delta E_complex, kcal/mol)
 6. Molecular radius of gyration (Rg, A) & van der Waals volume (V_mol, A^3)

Saves calculated physical features to database/mlip/<tag>/features_phase2_55.json (tag: mlip.ACTIVE).
"""

import os
import sys
import json
import time
from collections import deque
import numpy as np
import torch

# Force unbuffered output so progress prints immediately
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(line_buffering=True)

from ase import Atoms
from ase.constraints import FixAtoms
from ase.data import covalent_radii
from ase.optimize import FIRE, LBFGS
from sevenn.calculator import SevenNetCalculator
from rdkit import Chem
from rdkit.Chem import AllChem

import mlip

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# van der Waals radii (units: A): Bondi (1964, DOI 10.1021/j100785a001),
# Mantina et al. (2009, DOI 10.1021/jp8111556) for Ga (1.87), Ge (2.11), As (1.85), In (1.93),
# and RDKit PeriodicTable Rvdw scale for Rh (2.00), Ir (2.00), Nb (2.15), Y (2.40), and La (2.50).
BONDI_RADII = {
    'H': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'F': 1.47,
    'Si': 2.10, 'P': 1.80, 'S': 1.80, 'Cl': 1.75, 'Ti': 2.00,
    'Al': 2.00, 'Ga': 1.87, 'Ge': 2.11, 'As': 1.85, 'Zr': 2.15, 'Hf': 2.15,
    'Ru': 2.05, 'Rh': 2.00, 'In': 1.93, 'Co': 2.00, 'Ni': 1.63, 'Pt': 1.75,
    'W': 2.10, 'Mo': 2.10, 'Nb': 2.15, 'Ta': 2.15, 'Ir': 2.00, 'Sn': 2.17,
    'Cu': 2.00, 'Zn': 1.39, 'La': 2.50, 'Y': 2.40, 'Br': 1.85, 'I': 1.98,
}

_EXTRA_ISOLATED_ATOM_ENERGIES = {}


def isolated_atom_energy(sym: str, calc) -> float:
    """Isolated-atom energy (eV): stored value of the active MLIP, else computed once with ``calc`` in a 50 A box."""
    stored = mlip.element_refs()["isolated_atom_ev"]
    if sym in stored:
        return stored[sym]
    key = (sym, id(calc))
    if key not in _EXTRA_ISOLATED_ATOM_ENERGIES:
        atom = Atoms(sym, positions=[[0.0, 0.0, 0.0]], cell=[50.0, 50.0, 50.0], pbc=[False, False, False])
        atom.calc = calc
        _EXTRA_ISOLATED_ATOM_ENERGIES[key] = float(atom.get_potential_energy())
    return _EXTRA_ISOLATED_ATOM_ENERGIES[key]

def calc_buried_volume(mol, center_idx, radius=3.5, grid_step=0.25):
    """
    Compute 3D Steric Buried Volume (%V_bur) around the central atom
    using Cavallo SambVca spherical integration.
    """
    conf = mol.GetConformer()
    pos = conf.GetPositions()
    c_pos = pos[center_idx]
    
    x = np.arange(-radius, radius + grid_step, grid_step)
    y = np.arange(-radius, radius + grid_step, grid_step)
    z = np.arange(-radius, radius + grid_step, grid_step)
    gx, gy, gz = np.meshgrid(x, y, z, indexing='ij')
    points = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=-1)
    
    dists = np.linalg.norm(points, axis=1)
    sphere_mask = dists <= radius
    sphere_points = points[sphere_mask] + c_pos
    total_pts = len(sphere_points)
    
    occupied = np.zeros(total_pts, dtype=bool)
    for i, a in enumerate(mol.GetAtoms()):
        if i == center_idx:
            continue
        sym = a.GetSymbol()
        rvdw = BONDI_RADII.get(sym, 1.70)
        a_pos = pos[i]
        d_pts = np.linalg.norm(sphere_points - a_pos, axis=1)
        occupied |= (d_pts <= rvdw)
        
    vbur = (np.sum(occupied) / total_pts) * 100.0
    return round(float(vbur), 2)

def align_principal_axes(positions: np.ndarray) -> np.ndarray:
    """Center and rotate coordinates so principal axis z has minimal spatial extent."""
    pos_c = positions - np.mean(positions, axis=0)
    if len(pos_c) <= 1:
        return pos_c
    cov = np.cov(pos_c.T)
    evals, evecs = np.linalg.eigh(cov)
    order = np.argsort(evals)[::-1]
    rot = evecs[:, order]
    if np.linalg.det(rot) < 0:
        rot[:, 2] *= -1
    return pos_c @ rot


def relax_atoms_sevenn(
    symbols: list,
    positions: np.ndarray,
    calc: SevenNetCalculator,
    fmax: float = 0.04,
    steps: int = 100,
    cell_len: float = 50.0,
    constraint=None,
):
    """Run SevenNet-0 LBFGS geometry relaxation with monotone BFGSLineSearch safeguard."""
    pos_c = positions - np.mean(positions, axis=0)
    atoms = Atoms(
        symbols=symbols,
        positions=pos_c.copy(),
        cell=[cell_len, cell_len, cell_len],
        pbc=[False, False, False],
    )
    if constraint is not None:
        atoms.set_constraint(constraint)
    atoms.calc = calc
    e_init = float(atoms.get_potential_energy())
    opt = LBFGS(atoms, logfile=None)
    opt.run(fmax=fmax, steps=steps)
    energy_ev = float(atoms.get_potential_energy())
    forces = atoms.get_forces()
    final_fmax = float(np.max(np.linalg.norm(forces, axis=1)))
    nsteps = int(opt.nsteps)
    rel_pos = atoms.get_positions() - np.mean(atoms.get_positions(), axis=0)

    if constraint is None and (energy_ev > e_init + 1e-3 or (steps >= 80 and final_fmax > 0.25)):
        atoms_ls = Atoms(
            symbols=symbols,
            positions=pos_c.copy(),
            cell=[cell_len, cell_len, cell_len],
            pbc=[False, False, False],
        )
        atoms_ls.calc = calc
        opt_ls = FIRE(atoms_ls, maxstep=0.10, logfile=None)
        opt_ls.run(fmax=fmax, steps=min(steps, 60))
        e_ls = float(atoms_ls.get_potential_energy())
        fmax_ls = float(np.max(np.linalg.norm(atoms_ls.get_forces(), axis=1)))
        if e_ls <= energy_ev:
            energy_ev = e_ls
            final_fmax = fmax_ls
            nsteps = int(opt_ls.nsteps)
            rel_pos = atoms_ls.get_positions() - np.mean(atoms_ls.get_positions(), axis=0)

    return energy_ev, rel_pos, nsteps, round(final_fmax, 4)


def split_acyclic_bond(mol: Chem.Mol, a1: int, a2: int):
    """Partition atom indices into two disjoint connected subtrees across acyclic bond (a1, a2)."""
    adj = {i: [] for i in range(mol.GetNumAtoms())}
    for bond in mol.GetBonds():
        u, v = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if (u == a1 and v == a2) or (u == a2 and v == a1):
            continue
        adj[u].append(v)
        adj[v].append(u)
    visited = {a1}
    queue = deque([a1])
    while queue:
        curr = queue.popleft()
        for nbr in adj[curr]:
            if nbr not in visited:
                visited.add(nbr)
                queue.append(nbr)
    frag1 = sorted(visited)
    frag2 = sorted(set(range(mol.GetNumAtoms())) - visited)
    return frag1, frag2


def canonical_fragment_key(mol: Chem.Mol, indices: list, symbols: list):
    """Build deterministic topological cache key for an isolated fragment subgraph."""
    try:
        idx_set = set(indices)
        idx_map = {old_i: new_i for new_i, old_i in enumerate(indices)}
        rw = Chem.RWMol()
        for old_i in indices:
            rw.AddAtom(Chem.Atom(symbols[old_i]))
        for bond in mol.GetBonds():
            u, v = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if u in idx_set and v in idx_set:
                rw.AddBond(idx_map[u], idx_map[v], bond.GetBondType())
        smi = Chem.MolToSmiles(rw.GetMol(), canonical=True)
        return (smi, tuple(sorted(symbols[i] for i in indices)))
    except Exception:
        return None


def _rotation_align_vec_to_z(vec: np.ndarray) -> np.ndarray:
    """Return a 3x3 SO(3) rotation matrix R such that R @ vec == [0, 0, 1]."""
    v = np.asarray(vec, dtype=float)
    n = float(np.linalg.norm(v))
    if n < 1e-8:
        return np.eye(3, dtype=float)
    z_axis = v / n
    ref = np.array([1.0, 0.0, 0.0]) if abs(z_axis[0]) < 0.85 else np.array([0.0, 1.0, 0.0])
    x_axis = np.cross(ref, z_axis)
    x_axis /= float(np.linalg.norm(x_axis))
    y_axis = np.cross(z_axis, x_axis)
    return np.vstack([x_axis, y_axis, z_axis])


def _compute_void_vector_from_coords(pos: np.ndarray, symbols: list, center_idx: int) -> np.ndarray:
    """Compute the 200-pt Fibonacci S^2 unit vector pointing out of the largest open attack void."""
    coords = pos - pos[center_idx]
    vecs = []
    for i, s in enumerate(symbols):
        if i == center_idx:
            continue
        r = coords[i]
        rn = float(np.linalg.norm(r))
        # Exclude terminal M-H hydrides (< 1.85 A from center)
        if s == "H" and rn < 1.85:
            continue
        if rn > 0.3:
            vecs.append(r / rn)
    if not vecs:
        return np.array([0.0, 0.0, 1.0], dtype=float)
    vecs_arr = np.asarray(vecs, dtype=float)
    k = np.arange(200)
    phi = np.arccos(1.0 - 2.0 * (k + 0.5) / 200.0)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * k
    dirs = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
    dots = np.clip(dirs @ vecs_arr.T, -1.0, 1.0)
    best_idx = int(np.argmin(np.max(dots, axis=1)))
    return dirs[best_idx]


def _min_nonoverlapping_z_shift(pos1: np.ndarray, pos2: np.ndarray, target_gap_ang: float) -> float:
    """Compute exact minimum +z translation for pos2 so min_ij ||r1_i - (r2_j + dz*z)|| >= target_gap_ang (# units: A)."""
    dx = pos1[:, None, 0] - pos2[None, :, 0]
    dy = pos1[:, None, 1] - pos2[None, :, 1]
    r_xy2 = dx * dx + dy * dy
    t2 = float(target_gap_ang) ** 2
    mask = r_xy2 < t2
    if not np.any(mask):
        return float(np.max(pos1[:, 2]) - np.min(pos2[:, 2]) + target_gap_ang)
    dz_req = (pos1[:, None, 2] - pos2[None, :, 2])[mask] + np.sqrt(t2 - r_xy2[mask])
    return float(np.max(dz_req))


def compute_dimerization_energy(
    symbols: list,
    positions_aligned: np.ndarray,
    e_mono: float,
    calc: SevenNetCalculator,
    center_idx: int = 0,
    void_vec: np.ndarray = None,
    vbur_percent: float = 65.0,
    tier2_vbur_cutoff: float = 55.0,
    return_meta: bool = False,
):
    """
    Compute relaxed dimerization interaction energy (Delta E_dimer, units: kcal/mol)
    using the Void-Vector-Aligned Tiered Protocol:
      - Tier 1 (vbur_percent >= tier2_vbur_cutoff): single void-to-void head-on pose (d_gap = 2.60 A).
      - Tier 2 (vbur_percent < tier2_vbur_cutoff): 4-pose search (azimuth 0/90/180 deg + mu2-bridge slip)
        taking Delta E_dimer = min_k [E(M2^(k)) - 2 E(M)].
    """
    if void_vec is None:
        void_vec = _compute_void_vector_from_coords(positions_aligned, symbols, center_idx)
    rot_void = _rotation_align_vec_to_z(void_vec)
    pos1 = (positions_aligned - positions_aligned[center_idx]) @ rot_void.T  # void vector along +z

    # Monomer 2 base orientation: flip 180 deg around x so its void vector points along -z (facing monomer 1)
    rot_flip_x = np.diag([1.0, -1.0, -1.0])
    pos2_base = pos1 @ rot_flip_x.T

    is_tier2 = float(vbur_percent) < float(tier2_vbur_cutoff)
    if is_tier2:
        pose_specs = [
            ("void_az0", 0.0, 0.0, 2.45),
            ("void_az90", 90.0, 0.0, 2.45),
            ("void_az180", 180.0, 0.0, 2.45),
            ("mu2_bridge_slip", 180.0, 1.30, 2.35),
        ]
        tier_label = "Tier2_4pose_void_bridge"
    else:
        pose_specs = [
            ("void_az0", 0.0, 0.0, 2.60),
        ]
        tier_label = "Tier1_1pose_void_aligned"

    best_de = float("inf")
    best_gap = 0.0
    best_steps = 0
    best_pose_name = pose_specs[0][0]

    for pose_name, az_deg, x_slip, target_gap in pose_specs:
        rad = np.deg2rad(az_deg)
        rz = np.array([
            [np.cos(rad), -np.sin(rad), 0.0],
            [np.sin(rad),  np.cos(rad), 0.0],
            [0.0,          0.0,         1.0],
        ], dtype=float)
        p2 = pos2_base @ rz.T
        if abs(x_slip) > 1e-6:
            p2[:, 0] += x_slip
        dz = _min_nonoverlapping_z_shift(pos1, p2, target_gap_ang=target_gap)
        p2[:, 2] += dz

        init_gap = float(np.min(np.linalg.norm(pos1[:, None, :] - p2[None, :, :], axis=-1)))
        e_dimer, rel_dimer_pos, dim_steps, _ = relax_atoms_sevenn(
            symbols=symbols + symbols,
            positions=np.vstack([pos1, p2]),
            calc=calc,
            fmax=0.04,
            steps=35,
            cell_len=60.0,
        )
        # Physical sanity guard: reject uMLIP nuclear collapse (d_min < 0.65 A) or GNN blow-up (|dE| > 250 kcal/mol)
        dmat = np.linalg.norm(rel_dimer_pos[:, None, :] - rel_dimer_pos[None, :, :], axis=-1)
        np.fill_diagonal(dmat, 99.0)
        d_min_rel = float(np.min(dmat))
        dE_kcal = (e_dimer - 2.0 * e_mono) * 23.0605  # units: kcal/mol
        if d_min_rel < 0.65 or not (-250.0 <= dE_kcal <= 250.0):
            # Retry once with safer vdW separation (2.90 A) and conservative 15 steps
            dz_safe = _min_nonoverlapping_z_shift(pos1, p2 - np.array([0.0, 0.0, dz]), target_gap_ang=2.90)
            p2_safe = p2.copy()
            p2_safe[:, 2] += (dz_safe - dz)
            e_dimer, rel_dimer_pos, dim_steps, _ = relax_atoms_sevenn(
                symbols=symbols + symbols,
                positions=np.vstack([pos1, p2_safe]),
                calc=calc,
                fmax=0.05,
                steps=15,
                cell_len=60.0,
            )
            dmat = np.linalg.norm(rel_dimer_pos[:, None, :] - rel_dimer_pos[None, :, :], axis=-1)
            np.fill_diagonal(dmat, 99.0)
            d_min_rel = float(np.min(dmat))
            dE_kcal = (e_dimer - 2.0 * e_mono) * 23.0605
            if d_min_rel < 0.65 or not (-250.0 <= dE_kcal <= 250.0):
                continue
        if dE_kcal < best_de:
            best_de = float(dE_kcal)
            best_gap = init_gap
            best_steps = int(dim_steps)
            best_pose_name = pose_name

    if not np.isfinite(best_de):
        best_de = 0.0
        best_gap = 2.90
        best_steps = 0
        best_pose_name = "safe_fallback"

    if return_meta:
        return round(best_de, 2), round(best_gap, 3), best_steps, {
            "dimer_tier": tier_label,
            "dimer_n_poses": len(pose_specs),
            "dimer_best_pose": best_pose_name,
        }
    return round(best_de, 2), round(best_gap, 3), best_steps


DETACHED_DONOR_RATIO = 1.3  # M-donor distance / (R_cov(M) + R_cov(X)) above which the ligand counts as lost

# Relaxation settings of the feature records, stored in each record as ``relax_protocol``. Until 2026-12-16 the
# monomer cap was 100 steps and the fragment cap 45: 65/209 omni monomers stopped at the cap above fmax 0.04, and
# Ga(thd)3 then lay 21.5 kcal/mol above its converged energy.
MONO_RELAX = {"fmax": 0.04, "steps": 300}  # units: eV/A, LBFGS steps
FRAG_RELAX = {"fmax": 0.04, "steps": 200}
RING_STRETCH_RELAX = {"fmax": 0.05, "steps": 25}  # constrained stretch, not a minimum


def relax_protocol() -> dict:
    """Relaxation settings that, with the start geometry, determine a feature record."""
    return {"optimizer": "LBFGS", "monomer": dict(MONO_RELAX), "fragment": dict(FRAG_RELAX),
            "ring_stretch": dict(RING_STRETCH_RELAX)}


def start_geometry_hash(symbols: list, positions: np.ndarray) -> str:
    """``mlip.geometry_hash`` of the monomer start geometry (symbols, positions in A)."""
    return mlip.geometry_hash({"symbols": list(symbols), "pos": np.asarray(positions, dtype=float).tolist()})


def relax_provenance_fields(p_data: dict) -> dict:
    """Fields a caller stores with each feature record: the SMILES and start-geometry hash the relaxation began
    from, the relax settings, and the relaxed monomer / BDE-cut geometries with their energies (MACE/ORB BDE v2
    single points are taken on these, run_umlip_ensemble_198.py)."""
    return {k: p_data[k] for k in ("relax_smiles", "start_hash", "relax_protocol", "relaxed_geoms")}


def relax_is_current(rec: dict) -> bool:
    """True if a stored feature record was relaxed with the current settings from the start geometry the current
    code builds for its ``relax_smiles``; records from before 2026-12-16 carry neither and are stale."""
    if rec.get("relax_protocol") != relax_protocol() or not rec.get("relax_smiles"):
        return False
    start = relax_start_geometry(rec["relax_smiles"])
    return start is not None and rec.get("start_hash") == start_geometry_hash(
        [a.GetSymbol() for a in start[0].GetAtoms()], start[1])


def _geom_entry(symbols: list, pos: np.ndarray, e_ev: float) -> dict:
    return {"symbols": list(symbols), "pos": np.round(np.asarray(pos, dtype=float), 4).tolist(),
            "e_ev": round(float(e_ev), 5)}  # units: A, eV


def detached_donors(mol: Chem.Mol, pos: np.ndarray, center: int) -> list:
    """Donor atoms of ligands that left ``center``: every donor of the ligand (one per sigma ligand, the
    dative group of a pi-ligand) farther than DETACHED_DONOR_RATIO x R_cov sum in ``pos``.

    A ligand that left the metal during relaxation makes BDE (and the dimer, %V_bur) describe a
    different species, e.g. EXT-ALD-141 Ir(CO)3: one CO at 4.3 A gave BDE_min 0.6 kcal/mol.
    A pi-ligand with only some donors far (eta4 -> eta2 slip) is still bound and is not reported.
    """
    from element_physics import hapto_groups

    r_m = float(covalent_radii[mol.GetAtomWithIdx(center).GetAtomicNum()])
    groups = [list(g) for g in hapto_groups(mol, center)]
    in_group = {i for g in groups for i in g}
    ligands = groups + [[nb.GetIdx()] for nb in mol.GetAtomWithIdx(center).GetNeighbors()
                        if nb.GetAtomicNum() != 1 and nb.GetIdx() not in in_group]

    def far(i: int) -> bool:
        r = r_m + float(covalent_radii[mol.GetAtomWithIdx(i).GetAtomicNum()])  # units: A
        return float(np.linalg.norm(pos[i] - pos[center])) > DETACHED_DONOR_RATIO * r

    return sorted(i for g in ligands if all(far(i) for i in g) for i in g)


def relax_start_geometry(smi: str):
    """Start geometry of the feature relaxation: dative pi-ligands face-on (``hapticity.embed_hapto_3d``), else
    ETKDGv3 (seed 42) with fallbacks and the coordination template; monodentate dative centers are then put on
    the ideal polyhedron (``hapticity.regularize_monodentate_centers``). Returns ``(mol with H, positions [A])``
    or ``None`` for an unparsable SMILES."""
    from element_physics import find_central_atom_intrinsic
    from hapticity import regularize_monodentate_centers

    mol_heavy = Chem.MolFromSmiles(smi)
    if not mol_heavy:
        return None
    mol = Chem.AddHs(mol_heavy)  # AddHs appends H atoms, so heavy-atom indices are unchanged

    def _embed(*args, **kwargs) -> int:
        # RDKit >= 2026.09 raises on inconsistent bounds (e.g. dative Ru<-arene) instead of returning -1
        try:
            return AllChem.EmbedMolecule(mol, *args, **kwargs)
        except RuntimeError:
            return -1

    # Dative pi-ligands (eta3-eta6): face-on placement (see hapticity.embed_hapto_3d)
    from element_physics import find_central_atom_intrinsic as _fca, hapto_groups
    _c_pi = _fca(mol)[0]
    pi_groups = hapto_groups(mol, _c_pi)
    hapto_pos = None
    if pi_groups:
        from hapticity import embed_hapto_3d
        hapto_pos = embed_hapto_3d(mol, _c_pi)
    if hapto_pos is not None:
        conf0 = Chem.Conformer(mol.GetNumAtoms())
        for i, xyz in enumerate(hapto_pos):
            conf0.SetAtomPosition(i, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
        mol.AddConformer(conf0, assignId=True)
        embed_res = 0
    else:
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        embed_res = _embed(params)
    if embed_res < 0:
        embed_res = _embed(useRandomCoords=True, randomSeed=42)
    if embed_res < 0:
        params2 = AllChem.ETKDGv3()
        params2.useRandomCoords = True
        params2.ignoreSmoothingFailures = True
        params2.enforceChirality = False
        params2.randomSeed = 42
        embed_res = _embed(params2)
    if embed_res < 0:
        from tmc_sa_scorer import build_coordination_template_3d
        c_idx = find_central_atom_intrinsic(mol)[0]
        tpl = build_coordination_template_3d(mol, c_idx)
        if tpl is not None:
            mol = tpl[0]

    conf = mol.GetConformer()
    positions = regularize_monodentate_centers(mol, conf.GetPositions())
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, positions[i].tolist())
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    if len(symbols) == 2:
        znums = [a.GetAtomicNum() for a in mol.GetAtoms()]
        d_cov = float(covalent_radii[znums[0]] + covalent_radii[znums[1]])
        d_init = float(np.linalg.norm(positions[0] - positions[1]))
        if d_init < 0.80 * d_cov or d_init > 1.35 * d_cov:
            positions = np.array([[0.0, 0.0, -0.5 * d_cov], [0.0, 0.0, 0.5 * d_cov]], dtype=float)

    return mol, positions


def compute_precursor_physical_features(smi: str, calc: SevenNetCalculator, frag_cache: dict = None, return_coords: bool = False):
    """Evaluate SevenNet-0 BFGS/LBFGS relaxed conformer, fragment BDE, %V_bur, and dimer energy."""
    from element_physics import find_central_atom_intrinsic, hapto_groups, is_coordination_center_atom

    if frag_cache is None:
        frag_cache = {}  # canonical fragment key -> (relaxed energy [eV], geometry entry)
    start = relax_start_geometry(smi)
    if start is None:
        return None
    mol, positions = start
    mol_heavy = Chem.MolFromSmiles(smi)
    fallback_fields = []
    _c_pi = find_central_atom_intrinsic(mol)[0]
    pi_groups = hapto_groups(mol, _c_pi)
    conf = mol.GetConformer()
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    start_hash = start_geometry_hash(symbols, positions)

    # 1. Relax monomer geometry with SevenNet-0 LBFGS
    try:
        e_eq, pos_rel, mono_steps, mono_fmax = relax_atoms_sevenn(
            symbols=symbols,
            positions=positions,
            calc=calc,
            fmax=MONO_RELAX["fmax"],
            steps=MONO_RELAX["steps"],
            cell_len=50.0,
        )
        pos_aligned = align_principal_axes(pos_rel)
        for i in range(mol.GetNumAtoms()):
            conf.SetAtomPosition(i, pos_aligned[i].tolist())
    except Exception:
        e_eq = np.nan
        pos_aligned = align_principal_axes(positions)
        mono_steps = 0
        mono_fmax = 999.0
    mono_detached = [symbols[i] + str(i) for i in detached_donors(mol, pos_aligned, _c_pi)]
    if mono_detached:
        print(f"  [warn] ligand donor(s) {mono_detached} left the metal during monomer relaxation: {smi}")

    # 2. Cohesion energy per atom (e_coh, eV/atom)
    try:
        if np.isnan(e_eq):
            raise ValueError("monomer relaxation failed")
        sum_isolated = sum(isolated_atom_energy(sym, calc) for sym in symbols)
        binding_e = sum_isolated - e_eq
        e_coh = float(binding_e / len(symbols))
    except Exception:
        e_coh = 4.10
        fallback_fields.append("e_coh")

    # 3. Identify central coordination atom (same intrinsic rule as the stored ``center_atom``)
    center_idx, center_sym, _ = find_central_atom_intrinsic(mol_heavy)

    # 4. 3D Steric Buried Volume (%V_bur) on SevenNet-relaxed coordinates
    vbur = calc_buried_volume(mol, center_idx, radius=3.5, grid_step=0.25)

    # 5. Bond dissociation energy (BDE_min) via symmetry-deduplicated core bond cleavage:
    #    - Acyclic bonds: true relaxed complementary fragment dissociation E(ML_{n-1}) + E(L) - E(ML_n)
    #    - Cyclic bonds: constrained FixAtoms ring stretch after exocyclic subtree displacement
    bdes = []
    bde_modes = []
    cuts = []  # relaxed geometries behind each entry of bdes (MACE/ORB BDE v2 single points)
    pi_donors = {i for g in pi_groups for i in g}
    if not np.isnan(e_eq):
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
        seen_sigs = set()
        # pi-ligand (dative group): dissociate the whole ligand, as the eta1 M-C cut did
        for grp in pi_groups:
            sig = ("pi", tuple(sorted(ranks[i] for i in grp)))
            if sig in seen_sigs:
                continue
            seen_sigs.add(sig)
            lig, stack = set(grp), list(grp)
            while stack:
                for nb in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
                    if nb.GetIdx() != _c_pi and nb.GetIdx() not in lig:
                        lig.add(nb.GetIdx())
                        stack.append(nb.GetIdx())
            f_lig = sorted(lig)
            f_rest = [i for i in range(mol.GetNumAtoms()) if i not in lig]
            e_frags = []
            for f_idx in (f_lig, f_rest):
                fkey = canonical_fragment_key(mol, f_idx, symbols)
                if fkey is not None and fkey in frag_cache:
                    e_frags.append(frag_cache[fkey])
                    continue
                f_syms = [symbols[i] for i in f_idx]
                try:
                    ef, f_pos, _, _ = relax_atoms_sevenn(symbols=f_syms, positions=pos_aligned[f_idx],
                                                         calc=calc, cell_len=45.0, **FRAG_RELAX)
                except Exception:
                    break
                entry = (ef, _geom_entry(f_syms, f_pos, ef))
                if fkey is not None:
                    frag_cache[fkey] = entry
                e_frags.append(entry)
            if len(e_frags) == 2:
                bdes.append(float((e_frags[0][0] + e_frags[1][0] - e_eq) * 23.0605))  # units: kcal/mol
                bde_modes.append("fragment_dissociation")
                cuts.append({"mode": "fragment_dissociation", "frags": [e_frags[0][1], e_frags[1][1]]})
        for b in mol.GetBonds():
            a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            sym1, sym2 = symbols[a1], symbols[a2]
            if sym1 == 'H' or sym2 == 'H':
                continue
            if b.GetBondType() == Chem.BondType.DATIVE and (a1 in pi_donors or a2 in pi_donors):
                continue  # covered by the whole-ligand cut above
            is_core_bond = (
                a1 == center_idx or a2 == center_idx
                or is_coordination_center_atom(sym1, mol.GetAtomWithIdx(a1).GetAtomicNum())
                or is_coordination_center_atom(sym2, mol.GetAtomWithIdx(a2).GetAtomicNum())
            )
            if not is_core_bond and not (sym1 in {'N', 'O', 'S', 'Cl'} and sym2 in {'N', 'O', 'S', 'Cl'}):
                continue
            sig = tuple(sorted([ranks[a1], ranks[a2]]))
            if sig in seen_sigs:
                continue
            seen_sigs.add(sig)

            if not b.IsInRing():
                f1, f2 = split_acyclic_bond(mol, a1, a2)
                e_frags = []
                ok = True
                for f_idx in (f1, f2):
                    fkey = canonical_fragment_key(mol, f_idx, symbols)
                    if fkey is not None and fkey in frag_cache:
                        e_frags.append(frag_cache[fkey])
                    else:
                        f_syms = [symbols[i] for i in f_idx]
                        try:
                            ef, f_pos, _, _ = relax_atoms_sevenn(
                                symbols=f_syms,
                                positions=pos_aligned[f_idx],
                                calc=calc,
                                cell_len=45.0,
                                **FRAG_RELAX,
                            )
                            entry = (ef, _geom_entry(f_syms, f_pos, ef))
                            if fkey is not None:
                                frag_cache[fkey] = entry
                            e_frags.append(entry)
                        except Exception:
                            ok = False
                            break
                if ok and len(e_frags) == 2:
                    dE_kcal = (e_frags[0][0] + e_frags[1][0] - e_eq) * 23.0605  # units: kcal/mol
                    bdes.append(float(dE_kcal))
                    bde_modes.append("fragment_dissociation")
                    cuts.append({"mode": "fragment_dissociation", "frags": [e_frags[0][1], e_frags[1][1]]})
            else:
                new_pos = pos_aligned.copy()
                vec = new_pos[a2] - new_pos[a1]
                dist0 = float(np.linalg.norm(vec))
                if dist0 < 0.1:
                    continue
                unit_v = vec / dist0
                # Shift a2 along with its non-ring exocyclic branch to prevent local steric collision
                move_set = {a2}
                q_exo = deque()
                for nbr in mol.GetAtomWithIdx(a2).GetNeighbors():
                    ni = nbr.GetIdx()
                    if ni != a1 and not nbr.IsInRing():
                        move_set.add(ni)
                        q_exo.append(ni)
                while q_exo:
                    curr = q_exo.popleft()
                    for nbr in mol.GetAtomWithIdx(curr).GetNeighbors():
                        ni = nbr.GetIdx()
                        if ni not in move_set and ni != a1 and not nbr.IsInRing():
                            move_set.add(ni)
                            q_exo.append(ni)
                for m_idx in move_set:
                    new_pos[m_idx] += unit_v * 1.2
                try:
                    e_str, str_pos, _, _ = relax_atoms_sevenn(
                        symbols=symbols,
                        positions=new_pos,
                        calc=calc,
                        cell_len=50.0,
                        constraint=FixAtoms(indices=[a1, a2]),
                        **RING_STRETCH_RELAX,
                    )
                    dE_kcal = (e_str - e_eq) * 23.0605  # units: kcal/mol
                    bdes.append(float(dE_kcal))
                    bde_modes.append("constrained_ring_stretch")
                    cuts.append({"mode": "constrained_ring_stretch", "stretched": _geom_entry(symbols, str_pos, e_str)})
                except Exception:
                    pass
    bde_min = float(min(bdes)) if bdes else 60.0
    if not bdes:
        fallback_fields.append("bde_min")
    if "fragment_dissociation" in bde_modes and "constrained_ring_stretch" in bde_modes:
        bde_mode_label = "hybrid_fragment_and_ring"
    elif bde_modes:
        bde_mode_label = bde_modes[0]
    else:
        bde_mode_label = "default_unreactive"

    # 6. Monomer vs Dimerization interaction energy (Delta E_dimer) via SevenNet-0
    #    Void-vector-aligned Tiered Protocol: Tier 1 (1 pose, %V_bur >= 55%) vs Tier 2 (4 poses, %V_bur < 55%)
    is_fallback = bool(np.isnan(e_eq))
    dimer_meta = {"dimer_tier": "fallback", "dimer_n_poses": 0, "dimer_best_pose": "none"}
    if not is_fallback:
        try:
            dE_dimer, dimer_init_gap, dimer_steps, dimer_meta = compute_dimerization_energy(
                symbols,
                pos_aligned,
                e_eq,
                calc,
                center_idx=center_idx,
                vbur_percent=vbur,
                tier2_vbur_cutoff=55.0,
                return_meta=True,
            )
        except Exception:
            dE_dimer = -5.0
            dimer_init_gap = 0.0
            dimer_steps = 0
            is_fallback = True
    else:
        dE_dimer = 15.0
        dimer_init_gap = 0.0
        dimer_steps = 0
    if is_fallback or dimer_meta["dimer_best_pose"] == "safe_fallback":
        fallback_fields.append("delta_e_dimer_kcal_mol")
    if np.isnan(e_eq):
        fallback_fields.append("e_eq")
    # Placeholder values above are kept numeric for existing consumers; flag them so they are not
    # mistaken for computed results (callers skip/recompute ``is_fallback`` records).
    is_fallback = bool(fallback_fields)

    # 7. Molecular volume & Radius of gyration on relaxed coordinates
    masses = [mol.GetAtomWithIdx(i).GetMass() for i in range(mol.GetNumAtoms())]
    total_mass = sum(masses)
    rg = float(np.sqrt(sum(m * np.sum(r**2) for m, r in zip(masses, pos_aligned)) / total_mass))
    vol_mol = float(4.0 / 3.0 * np.pi * (rg + 1.8)**3)

    # 8. Empirical Algebraic Complexation Proxy (Delta E_complex_proxy, kcal/mol)
    # NOTE: Derived deterministically from %V_bur, dE_dimer, and bde_min; not an explicit salt-metathesis DFT/MLIP calculation.
    steric_penalty = max(0.0, (vbur - 82.0) * 3.5) if vbur > 82.0 else 0.0
    dimer_penalty = max(0.0, -dE_dimer * 2.0) if dE_dimer < 0.0 else 0.0
    e_complex_proxy = round(float(-25.0 + steric_penalty + dimer_penalty + max(0.0, (50.0 - bde_min) * 1.5)), 2)

    out = {
        "symbols": symbols,
        "center_atom": center_sym,
        "is_fallback": is_fallback,
        "fallback_fields": fallback_fields,
        "mono_relax_steps": mono_steps,
        "mono_fmax_ev_ang": mono_fmax,
        "mono_detached_donors": mono_detached,
        "dimer_init_gap_ang": dimer_init_gap,
        "dimer_relax_steps": dimer_steps,
        "dimer_tier": dimer_meta["dimer_tier"],
        "dimer_n_poses": dimer_meta["dimer_n_poses"],
        "dimer_best_pose": dimer_meta["dimer_best_pose"],
        "bde_mode": bde_mode_label,
        "e_eq": round(e_eq, 3) if not np.isnan(e_eq) else -100.0,
        "e_coh": round(e_coh, 3),
        "bde_min": round(bde_min, 2),
        "vbur_percent": vbur,
        "delta_e_dimer_kcal_mol": dE_dimer,
        "delta_e_complex_kcal_mol": e_complex_proxy,
        "rg": round(rg, 2),
        "vol_mol": round(vol_mol, 1),
        "relax_smiles": smi,
        "start_hash": start_hash,
        "relax_protocol": relax_protocol(),
        "relaxed_geoms": {
            "mono": None if np.isnan(e_eq) else _geom_entry(symbols, pos_aligned, e_eq),
            "cuts": cuts,
        },
    }
    if return_coords:
        out["pos_aligned"] = pos_aligned
        out["mol_relaxed"] = mol
        out["center_idx"] = center_idx
    return out


def run_recalculation():
    tag = mlip.ACTIVE
    print("=" * 80)
    print(f"PHASE 2 RECALCULATION: RELAXED {mlip.label(tag)} + NON-OVERLAPPING DIMER + FRAGMENT BDE")
    print("=" * 80)

    torch.set_num_threads(4)
    phase1_path = os.path.join(PROJECT_ROOT, "database", "benchmark_phase1_baseline.json")
    with open(phase1_path, "r", encoding="utf-8") as f:
        phase1_data = json.load(f)
    molecules = phase1_data["results"]
    print(f"Loaded {len(molecules)} molecules from Phase 1 baseline (torch threads={torch.get_num_threads()}).")

    print(f"Initializing {mlip.label(tag)} calculator...")
    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.6)  # a full GPU spills to host memory on Windows (CLAUDE.md)
    calc = mlip.make_calculator(tag)

    features_list = []
    frag_cache = {}
    t_start = time.time()

    for idx, mol_item in enumerate(molecules, 1):
        m_id = mol_item["id"]
        name = mol_item["name"]
        smi = mol_item["smiles"]
        t_type = mol_item["target_type"]
        is_valid = mol_item["is_fab_valid"]

        t0 = time.time()
        p_data = compute_precursor_physical_features(smi, calc, frag_cache=frag_cache)
        t_el = time.time() - t0

        is_monomer_volatile = (60.0 <= p_data["vbur_percent"] <= 82.0) and (p_data["delta_e_dimer_kcal_mol"] >= -5.0)
        is_thermally_labile = bool(p_data["bde_min"] < 40.0 or p_data["e_coh"] < 3.0)

        record = {
            "id": m_id,
            "name": name,
            "smiles": smi,
            "formula": mol_item["formula"],
            "domain": mol_item["domain"],
            "target_type": t_type,
            "is_fab_valid": is_valid,
            "center_atom": p_data["center_atom"],
            "is_fallback": p_data["is_fallback"],
            "mono_relax_steps": p_data["mono_relax_steps"],
            "mono_fmax_ev_ang": p_data["mono_fmax_ev_ang"],
            "dimer_init_gap_ang": p_data["dimer_init_gap_ang"],
            "dimer_relax_steps": p_data["dimer_relax_steps"],
            "bde_mode": p_data["bde_mode"],
            "e_pot_ev": p_data["e_eq"],
            "e_coh_ev_per_atom": p_data["e_coh"],
            "bde_min_kcal_mol": p_data["bde_min"],
            "vbur_percent": p_data["vbur_percent"],
            "delta_e_dimer_kcal_mol": p_data["delta_e_dimer_kcal_mol"],
            "delta_e_complex_kcal_mol": p_data["delta_e_complex_kcal_mol"],
            "radius_of_gyration_ang": p_data["rg"],
            "mol_volume_ang3": p_data["vol_mol"],
            "is_monomer_volatile": is_monomer_volatile,
            "is_thermally_labile": is_thermally_labile,
            **relax_provenance_fields(p_data),
        }
        features_list.append(record)
        print(
            f"[{idx:02d}/55] {m_id:10s} | {name:26s} | %Vbur:{p_data['vbur_percent']:5.1f}% | "
            f"gap:{p_data['dimer_init_gap_ang']:.2f}A dE_dim:{p_data['delta_e_dimer_kcal_mol']:6.1f} | "
            f"BDE:{p_data['bde_min']:5.1f} | st:{p_data['mono_relax_steps']:3d} | fb:{p_data['is_fallback']} | {t_el:.1f}s",
            flush=True
        )

    t_total = time.time() - t_start
    fallback_cnt = sum(1 for r in features_list if r["is_fallback"])
    print(f"\nSuccessfully recalculated physical features for 55 molecules in {t_total:.1f}s (fallbacks={fallback_cnt}, cached_frags={len(frag_cache)}).")

    os.makedirs(mlip.data_dir(tag), exist_ok=True)
    out_path = mlip.data_path("features_phase2_55.json", tag)

    out_payload = {
        "metadata": {
            "framework": f"{mlip.label(tag)} LBFGS Relaxed + Cavallo SambVca Sphere",
            "mlip": tag,
            "relaxation_method": (f"ASE LBFGS (Monomer fmax={MONO_RELAX['fmax']} eV/A, <={MONO_RELAX['steps']} steps; "
                                  f"fragments <={FRAG_RELAX['steps']} steps; Dimer fmax=0.04 eV/A, <=35 steps)"),
            "dimer_shift_rule": "z_shift = z_span + 2.8 A along thinnest principal axis (non-overlapping gap >= 2.8 A)",
            "bde_method": "Relaxed separated fragment dissociation E(ML_{n-1})+E(L)-E(ML_n) for acyclic bonds; FixAtoms exocyclic-shifted stretch for cyclic bonds",
            "pillars": [
                "1. Bond Dissociation Energy (BDE_min, kcal/mol)",
                "2. Cohesion Energy (e_coh, eV/atom)",
                "3. 3D Steric Buried Volume (%V_bur, %)",
                "4. Monomer vs Dimerization Interaction (Delta E_dimer, kcal/mol)",
                "5. Complexation Feasibility Proxy (Delta E_complex, kcal/mol)"
            ],
            "total_molecules_computed": len(features_list),
            "fallback_count": fallback_cnt,
            "computation_time_seconds": round(t_total, 1)
        },
        "features": features_list
    }

    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out_payload, f, indent=2, ensure_ascii=False)

    print(f"Saved refined physical features to: {out_path}")

if __name__ == "__main__":
    run_recalculation()
