#!/usr/bin/env python3
"""
Intrinsic Element-Property Physics & First-Principles Thermochemical Module
---------------------------------------------------------------------------
Eliminates hardcoded element-symbol branching (e.g., ``if center == "Si"``) and
fixed element whitelists (``METAL_SET``, ``CENTER_ATOMIC_NUMS``) by deriving:

  1. Periodic-table central-atom identification and d-block classification from
     Pauling electronegativity (chi_P), Cordero covalent radius (R_cov), and
     atomic-number block structure.
  2. Design 1 Element-Property-Driven Buried Volume (%V_bur at adaptive probe
     radius R_probe(Z_M) = R_cov(Z_M) + 1.85 A) with universal lower bound
     V_min^univ(pi_true) = 44.0 - 3.0 * min(3, pi_true).
  3. Thermochemical Descriptor 4 replacement: Standard-State Formation Energy
     per Coordination Bond (Delta E_f^std / v_M) computed relative to consistent
     elemental reference chemical potentials mu_Z^std of the active MLIP (mlip.py).
  4. Statistical-mechanics gas-phase dimerization free energy
     Delta G_dimer(T) = Delta E_dimer - T * Delta S_dimer^trans+rot(m, I, T).
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

import numpy as np
from ase import Atoms
from ase.data import atomic_masses, atomic_numbers, covalent_radii
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

import mlip

PT = Chem.GetPeriodicTable()

# Pauling electronegativity (dimensionless; Pauling 1932 / Allred 1961)
PAULING_EN: Dict[str, float] = {
    "H": 2.20, "Li": 0.98, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "Al": 1.61, "Si": 1.90, "P": 2.19, "S": 2.58, "Cl": 3.16,
    "Ti": 1.54, "Cr": 1.66, "Co": 1.88, "Ni": 1.91, "Cu": 1.90, "Zn": 1.65,
    "Ga": 1.81, "Ge": 2.01, "As": 2.18, "Br": 2.96,
    "Y": 1.22, "Zr": 1.33, "Nb": 1.60, "Mo": 2.16, "Ru": 2.20, "Rh": 2.28,
    "In": 1.78, "Sn": 1.96, "I": 2.66,
    "La": 1.10, "Hf": 1.30, "Ta": 1.50, "W": 2.36, "Pt": 2.28, "Ir": 2.20,
}

# van der Waals radii (units: A): Bondi (1964, DOI 10.1021/j100785a001),
# Mantina et al. (2009, DOI 10.1021/jp8111556) for Ga/Ge/As/In, RDKit scale for Nb/Rh/Ir/Y/La.
BONDI_VDW_RADII: Dict[str, float] = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "Al": 2.00, "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75,
    "Ti": 2.00, "Cr": 2.00, "Fe": 2.00, "Co": 2.00, "Ni": 1.63, "Cu": 2.00, "Zn": 1.39,
    "Ga": 1.87, "Ge": 2.11, "As": 1.85, "Br": 1.85,
    "Y": 2.40, "Zr": 2.15, "Nb": 2.15, "Mo": 2.10, "Ru": 2.05, "Rh": 2.00,
    "In": 1.93, "Sn": 2.17, "I": 1.98,
    "La": 2.50, "Hf": 2.15, "Ta": 2.15, "W": 2.10, "Pt": 1.75, "Ir": 2.00, "Au": 1.66,
}

MAIN_NONMETALS = {"H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"}

# Elemental standard-state chemical potentials mu_Z^std (eV/atom) come from the active MLIP:
# ``mlip.element_refs()["standard_state_ev"]`` (database/mlip/<tag>/element_refs.json).

# Physical constants for statistical mechanics and unit conversions
EV_TO_KCAL_MOL: float = 23.060548  # units: (kcal/mol) / eV
KB_SI: float = 1.380649e-23  # units: J/K
H_SI: float = 6.62607015e-34  # units: J*s
AMU_TO_KG: float = 1.6605390666e-27  # units: kg/amu
R_KCAL_MOL_K: float = 1.987204258e-3  # units: kcal/(mol*K)

# Design 1 universal shell extension beyond central atom covalent radius (units: A)
DELTA_R_SHELL_ANG: float = 1.85  # units: A


def is_d_block_atomic_num(z: int) -> bool:
    """Return True iff atomic number ``z`` belongs to the 3d, 4d, or 5d transition series."""
    return (21 <= z <= 30) or (39 <= z <= 48) or (71 <= z <= 80)


def is_coordination_center_atom(sym: str, z: int) -> bool:
    """
    Determine via periodic properties whether an atom can act as an electropositive/
    d-block coordination center rather than an organic backbone/halide/chalcogen atom.
    """
    if sym in MAIN_NONMETALS:
        return False
    chi = PAULING_EN.get(sym, 2.0)
    return chi <= 2.40 or is_d_block_atomic_num(z)


def compute_coordination_state(
    mol: Chem.Mol,
    atom_idx: int,
    pi_hapticity: Optional[int] = None,
) -> Dict[str, float]:
    """
    Compute state-dependent multi-property coordination vectors for atom ``atom_idx`` so
    transition metals are NEVER governed by a single static scalar cutoff or single radius.

    Physics/Algorithm:
        1. Mean bond polarity contrast ($\\overline{\\Delta\\chi}_i$) and Hannay-Smyth ionicity
           ($\\bar{f}_{\\text{ionic}}$) including both heavy neighbors and H substituents.
        2. Sanderson / Parr-Pearson effective electronegativity shift $\\chi_{\\text{eff}}(M \\mid \\text{env})$.
        3. Oxidation- and CN-adapted effective covalent radius (Bloomer/Pyykko polar contraction +
           coordination-shell steric expansion):
           $$R_{\\text{eff}}(M \\mid \\text{env}) = R_{\\text{cov}}^{(1)}(Z_M)
             \\left[1 - 0.06\\,\\max(0, \\overline{\\Delta\\chi}_{ML}) + 0.025\\,(CN_{\\text{eff}} - 4)\\right]$$
        4. Tolman 18e / Main-Group 8e valence electron count ($N_{\\text{ve}}$) and electron
           deficiency ($\\Delta N_{\\text{ve}} / N_{\\text{sat}}$), plus continuous orbital-manifold
           coordination propensity $S_{\\text{coord}} \\in [0, 1]$.
    """
    atom = mol.GetAtomWithIdx(atom_idx)
    sym = atom.GetSymbol()
    z = atom.GetAtomicNum()
    chi0 = float(PAULING_EN.get(sym, 2.0))
    r_cov1 = float(covalent_radii[z])  # units: A
    n_val = float(PT.GetNOuterElecs(z))
    is_tm = is_d_block_atomic_num(z)
    pi_h = int(compute_refined_pi_hapticity(mol, atom_idx) if pi_hapticity is None else pi_hapticity)

    # Each pi-ligand (dative group) counts as one attachment with a one-electron (covalent) share,
    # matching the eta^1 sigma bond it replaces; its hapticity enters through ``2 * pi_h`` below.
    pi_reps = {grp[0] for grp in hapto_groups(mol, atom_idx)}
    nbrs = ligand_attachment_atoms(mol, atom_idx)
    n_imp_h = int(atom.GetTotalNumHs())
    total_bonds = len(nbrs) + n_imp_h
    if total_bonds == 0:
        return {
            "chi_eff": round(chi0, 3),
            "delta_chi_mean": 0.0,
            "ionicity_mean": 0.0,
            "r_eff_ang": round(r_cov1, 3),  # units: A
            "r_probe_d2_ang": round(r_cov1 + DELTA_R_SHELL_ANG, 3),  # units: A
            "cn_eff": 0.0,
            "n_ve": n_val,
            "ve_deficit": 1.0,
            "coord_propensity": 1.0 if is_tm else 0.0,
        }

    dchis: List[float] = []
    ionics: List[float] = []
    e_lig = 0.0
    for nb in nbrs:
        dchi = float(PAULING_EN.get(nb.GetSymbol(), 2.0)) - chi0
        dchis.append(dchi)
        ionics.append(1.0 - math.exp(-0.25 * (dchi ** 2)))
        bond = mol.GetBondBetweenAtoms(atom_idx, nb.GetIdx())
        if nb.GetIdx() in pi_reps:
            e_lig += 1.0
        elif bond is not None and bond.GetBondType() == Chem.BondType.DATIVE:
            e_lig += 2.0
        elif bond is not None:
            e_lig += float(bond.GetBondTypeAsDouble())
        else:
            e_lig += 1.0

    # Include implicit H atoms symmetrically in bond polarity and electron count
    for _ in range(n_imp_h):
        dchi_h = float(PAULING_EN["H"]) - chi0
        dchis.append(dchi_h)
        ionics.append(1.0 - math.exp(-0.25 * (dchi_h ** 2)))
        e_lig += 1.0

    cn_eff = float(total_bonds) + 2.0 * float(pi_h)
    mean_dchi = float(np.mean(dchis))
    mean_ion = float(np.mean(ionics))

    sum_signed_ionic = sum(math.copysign(ion, dc) for ion, dc in zip(ionics, dchis))
    chi_eff = chi0 + 0.12 * sum_signed_ionic

    r_scale = 1.0 - 0.06 * max(0.0, mean_dchi) + 0.025 * (cn_eff - 4.0)
    r_eff = max(0.75 * r_cov1, min(1.22 * r_cov1, r_cov1 * r_scale))  # units: A
    r_probe_d2 = r_eff + DELTA_R_SHELL_ANG  # units: A

    # Charge-separated dative SMILES put the anion charge on the pi-ligand (Cp^- balances [M+]); count
    # the neutral ligand and metal, as for the eta^1 form, by adding that charge back.
    q_pi = sum(mol.GetAtomWithIdx(i).GetFormalCharge() for grp in hapto_groups(mol, atom_idx) for i in grp)
    n_ve = n_val - float(atom.GetFormalCharge() + q_pi) + e_lig + 4.0 * float(pi_h)
    n_sat = 18.0 if is_tm else 8.0
    ve_deficit = max(0.0, (n_sat - n_ve) / n_sat)

    coord_propensity = 0.0
    if is_tm:
        # Open d-orbital acceptor manifold + donor polarity modulation
        coord_propensity = 0.65 + 0.35 * max(0.0, min(1.0, (mean_dchi + 0.20) / 1.50))
    elif sym not in MAIN_NONMETALS and mean_dchi > 0.05:
        coord_propensity = 0.55 + 0.45 * min(1.0, mean_dchi / 1.20)
    if pi_h > 0 and coord_propensity > 0.0:
        coord_propensity = min(1.0, coord_propensity + 0.10)

    return {
        "chi_eff": round(float(chi_eff), 3),
        "delta_chi_mean": round(float(mean_dchi), 3),
        "ionicity_mean": round(float(mean_ion), 3),
        "r_eff_ang": round(float(r_eff), 3),
        "r_probe_d2_ang": round(float(r_probe_d2), 3),
        "cn_eff": round(float(cn_eff), 2),
        "n_ve": round(float(n_ve), 1),
        "ve_deficit": round(float(ve_deficit), 3),
        "coord_propensity": round(float(coord_propensity), 3),
    }


def find_central_atom_intrinsic(mol: Chem.Mol) -> Tuple[int, str, int]:
    """
    Identify the central atom via continuous periodic & coordination-state propensity
    (replacing static ``METAL_SET`` whitelists and single ``chi <= 2.40`` cutoffs).
    """
    candidates: List[Tuple[int, float, int, float, float, int, int, str, int]] = []
    for a in mol.GetAtoms():
        idx = a.GetIdx()
        sym = a.GetSymbol()
        z = a.GetAtomicNum()
        chi = PAULING_EN.get(sym, 2.0)
        rcov = float(covalent_radii[z])  # units: A
        deg = a.GetDegree()
        st = compute_coordination_state(mol, idx, pi_hapticity=0)
        is_coord = 1 if (st["coord_propensity"] >= 0.50 or is_coordination_center_atom(sym, z)) else 0
        candidates.append((is_coord, st["coord_propensity"], deg, rcov, -chi, -idx, idx, sym, z))
    best = max(candidates)
    return int(best[6]), str(best[7]), int(best[8])


def get_element_properties(sym: str, z: int) -> Dict[str, float]:
    """
    Return periodic-table atomic invariants for element ``(sym, z)``:
    ``r_cov_ang`` (units: A), ``r_probe_ang`` (units: A), ``n_val`` (valence electrons),
    ``chi_pauling`` (dimensionless), and ``r_vdw_ang`` (units: A).
    """
    r_cov = float(covalent_radii[z])  # units: A
    r_probe = round(r_cov + DELTA_R_SHELL_ANG, 3)  # units: A
    n_val = float(PT.GetNOuterElecs(z))
    chi = float(PAULING_EN.get(sym, 2.0))
    r_vdw = float(BONDI_VDW_RADII.get(sym, r_cov + 0.70))  # units: A
    return {
        "r_cov_ang": round(r_cov, 3),
        "r_probe_ang": r_probe,
        "n_val": n_val,
        "chi_pauling": round(chi, 3),
        "r_vdw_ang": round(r_vdw, 3),
    }


def hapto_groups(mol: Chem.Mol, center_idx: int) -> List[List[int]]:
    """
    Return the donor-atom sets of the pi-ligands bound to ``center_idx`` (one list per ligand).

    Physics/Algorithm:
        Pi-ligands are written with RDKit dative bonds from every coordinated ligand atom to the
        metal (``->``; eta^5-Cp = 5 bonds, eta^4-diene/COD = 4, eta^6-arene = 6, eta^3-C3R3 = 3).
        Dative donors are grouped by ligand: two donors belong to the same ligand when they are
        connected without passing through a coordination center. A group with >= 2 carbon donors
        is a pi-ligand with ``eta = len(group)`` (a ring N of pyrrolyl counts as a donor of its
        ring). Single-atom donors (CO, amines, phosphines) and sigma (non-dative) bonds are not
        pi-ligands, so the eta^1 sigma-Cp of main-group hydrides and M-N-M rings such as
        Ga2(NMe2)6 or (GaMe2NH2)3 give zero.
    """
    c_atom = mol.GetAtomWithIdx(center_idx)
    donors = [
        b.GetBeginAtomIdx() for b in c_atom.GetBonds()
        if b.GetBondType() == Chem.BondType.DATIVE and b.GetEndAtomIdx() == center_idx
    ]
    if len(donors) < 2:
        return []
    blocked = {a.GetIdx() for a in mol.GetAtoms() if is_coordination_center_atom(a.GetSymbol(), a.GetAtomicNum())}
    blocked.add(center_idx)
    donor_set, groups, seen = set(donors), [], set()
    for d in donors:
        if d in seen:
            continue
        comp, stack = {d}, [d]
        while stack:
            for nb in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
                j = nb.GetIdx()
                if j not in comp and j not in blocked:
                    comp.add(j)
                    stack.append(j)
        grp = sorted(comp & donor_set)
        seen.update(grp)
        if sum(1 for i in grp if mol.GetAtomWithIdx(i).GetAtomicNum() == 6) >= 2:
            groups.append(grp)
    return groups


def ligand_attachment_atoms(mol: Chem.Mol, center_idx: int) -> List[Chem.Atom]:
    """Neighbors of ``center_idx`` with each pi-ligand collapsed to one attachment (its first donor)."""
    skip = {i for grp in hapto_groups(mol, center_idx) for i in grp[1:]}
    return [nb for nb in mol.GetAtomWithIdx(center_idx).GetNeighbors() if nb.GetIdx() not in skip]


def pi_bound_aromatic_ring_count(mol: Chem.Mol) -> int:
    """Aromatic rings whose atoms all donate to one metal (eta^5-Cp^-, eta^6-arene): not sigma-aryl."""
    pi_atoms = set()
    for a in mol.GetAtoms():
        if is_coordination_center_atom(a.GetSymbol(), a.GetAtomicNum()):
            for grp in hapto_groups(mol, a.GetIdx()):
                pi_atoms.update(grp)
    return sum(
        1 for ring in mol.GetRingInfo().AtomRings()
        if set(ring) <= pi_atoms and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring)
    )


def has_unsaturated_sigma_ligand(mol: Chem.Mol, center_idx: int) -> bool:
    """True if ``center_idx`` sigma-bonds a carbon that carries or sits in a ring with C=C/aromatic bonds."""
    ri = mol.GetRingInfo()
    c_atom = mol.GetAtomWithIdx(center_idx)
    for b in c_atom.GetBonds():
        if b.GetBondType() == Chem.BondType.DATIVE:
            continue
        nb = b.GetOtherAtom(c_atom)
        if nb.GetAtomicNum() != 6:
            continue
        if any(x.GetBondType() != Chem.BondType.SINGLE and x.GetOtherAtom(nb).GetAtomicNum() == 6 for x in nb.GetBonds()):
            return True
        for ring in ri.AtomRings():
            if nb.GetIdx() in ring and len(ring) >= 3 and any(
                mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % len(ring)]).GetBondType() != Chem.BondType.SINGLE
                for k in range(len(ring))
            ):
                return True
    return False


def compute_refined_pi_hapticity(mol: Chem.Mol, center_idx: int) -> int:
    """
    Count pi-coordinated ligands on ``center_idx`` as the number of dative-bond groups.

    Physics/Algorithm:
        ``pi_hapticity_index = len(hapto_groups(mol, center_idx))``: each ligand whose atoms
        donate to the metal through >= 2 dative bonds (eta >= 2) counts once, whatever its eta.
        Sigma-aryl (``WPh5``, ``CrPh3``), sigma-Cp of main-group hydrides and metal-amide rings
        are not pi-ligands. Eta per ligand is ``len(group)``; see :func:`hapto_groups`.
    """
    c_atom = mol.GetAtomWithIdx(center_idx)
    if not is_coordination_center_atom(c_atom.GetSymbol(), c_atom.GetAtomicNum()):
        return 0
    return len(hapto_groups(mol, center_idx))


def compute_intrinsic_topology(smiles: str) -> Dict[str, object]:
    """
    Element-agnostic coordination & ring topology analysis replacing ``CENTER_ATOMIC_NUMS``
    and ``TM_ATOMIC_NUMS`` whitelists.
    """
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"Invalid SMILES: {smiles}"
    c_idx, c_sym, c_z = find_central_atom_intrinsic(mol)
    is_coord = is_coordination_center_atom(c_sym, c_z)
    is_tm = is_d_block_atomic_num(c_z)

    pi_hapticity = compute_refined_pi_hapticity(mol, c_idx)
    ri = mol.GetRingInfo()
    chelate_ring_count = 0
    for ring in ri.AtomRings():
        if not (4 <= len(ring) <= 7):
            continue
        if c_idx in ring:
            hetero_donors = sum(1 for i in ring if mol.GetAtomWithIdx(i).GetAtomicNum() in (7, 8, 15, 16))
            if hetero_donors >= 2:
                chelate_ring_count += 1

    nbrs = ligand_attachment_atoms(mol, c_idx)
    # Exclude Group 12 d10 closed-shell centers (Zn=30, Cd=48, Hg=80) which lack empty d-orbitals
    # for beta-hydride elimination, and exclude ring-bound Cp/cyclic ligands.
    is_homoleptic_tm_sp3 = bool(
        is_tm
        and c_z not in (30, 48, 80)
        and len(nbrs) > 0
        and all(
            nb.GetAtomicNum() == 6
            and nb.GetHybridization() == Chem.HybridizationType.SP3
            and (not nb.IsInRing())
            for nb in nbrs
        )
        and pi_hapticity == 0
    )

    metal_c_bonds = sum(1 for nb in nbrs if nb.GetAtomicNum() == 6) if (is_coord and nbrs) else 0
    metal_hetero_bonds = sum(1 for nb in nbrs if nb.GetAtomicNum() in (7, 8, 9, 15, 16, 17, 35, 53)) if (is_coord and nbrs) else 0
    total_bonds = len(nbrs) if is_coord else 0

    metal_c_sigma_frac = (metal_c_bonds / total_bonds) if total_bonds > 0 else 0.0
    metal_hetero_frac = (metal_hetero_bonds / total_bonds) if total_bonds > 0 else 0.0
    is_homoleptic_mc = 1.0 if (is_coord and total_bonds > 0 and metal_c_bonds == total_bonds) else 0.0

    aro_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    pi_bound_aro = pi_bound_aromatic_ring_count(mol)  # eta5-Cp^- / eta6-arene rings are not sigma-aryl
    # Intrinsic M-OH pattern around any coordination center
    metal_oh_count = sum(
        1
        for nb in nbrs
        if is_coord and nb.GetAtomicNum() == 8 and nb.GetTotalNumHs() >= 1 and nb.GetDegree() <= 2
    )
    # Intrinsic Design 2 disproportionation detector: non-d-block main-group/metalloid center
    # with homoatomic M-M catenation AND terminal hydride M-H.
    # Excludes commercial disilane (Si2H6, exactly 2 Si atoms with only H neighbors), while
    # retaining halogenated/substituted catenated silanes (ClSiH2-SiH2Cl), longer chains (Si3H8+),
    # and heavier catenated main-group hydrides (Ge2H6, Sn2H6, Al/Ga hydrides).
    is_plain_disilane = (
        mol.GetNumHeavyAtoms() == 2
        and all(a.GetAtomicNum() == 14 and a.GetTotalNumHs() == 3 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    )
    catenated_mg_hydride = (not is_plain_disilane) and any(
        (not is_d_block_atomic_num(a.GetAtomicNum()))
        and (a.GetSymbol() not in MAIN_NONMETALS)
        and (a.GetTotalNumHs() >= 1)
        and any(nb.GetAtomicNum() == a.GetAtomicNum() for nb in a.GetNeighbors())
        for a in mol.GetAtoms()
    )
    # Intrinsic Design 2 retro-hydrometallation / protonolysis detector: non-d-block center
    # carrying BOTH reactive M-H hydride AND pi-conjugated unsaturation (e.g., Cp2AlH, Cp2GaH).
    pi_conj_mg_hydride = any(
        (not is_d_block_atomic_num(a.GetAtomicNum()))
        and (a.GetSymbol() not in MAIN_NONMETALS)
        and (a.GetTotalNumHs() >= 1)
        and (compute_refined_pi_hapticity(mol, a.GetIdx()) >= 1 or has_unsaturated_sigma_ligand(mol, a.GetIdx()))
        for a in mol.GetAtoms()
    )
    coord_state = compute_coordination_state(mol, c_idx, pi_hapticity=pi_hapticity)
    is_coord_state = bool(coord_state["coord_propensity"] >= 0.50 or is_coord)
    coord_flagged = (
        is_homoleptic_tm_sp3
        or (metal_oh_count >= 2)
        or (is_coord_state and aro_rings - pi_bound_aro >= 3 and metal_c_sigma_frac >= 0.9)
        or catenated_mg_hydride
        or pi_conj_mg_hydride
    )

    return {
        "center_idx": c_idx,
        "center_atom": c_sym,
        "center_z": c_z,
        "is_coord_center": is_coord_state,
        "is_d_block": is_tm,
        "pi_hapticity_index": int(pi_hapticity),
        "chelate_ring_count": int(chelate_ring_count),
        "is_homoleptic_tm_sp3_refined": is_homoleptic_tm_sp3,
        "catenated_main_group_hydride": bool(catenated_mg_hydride),
        "pi_conjugated_main_group_hydride": bool(pi_conj_mg_hydride),
        "metal_c_sigma_frac": float(metal_c_sigma_frac),
        "metal_hetero_frac": float(metal_hetero_frac),
        "is_homoleptic_mc": float(is_homoleptic_mc),
        "metal_oh_count": float(metal_oh_count),
        "aromatic_rings": int(aro_rings),
        "pi_bound_aromatic_rings": int(pi_bound_aro),
        "coord_flagged": bool(coord_flagged),
        **coord_state,
    }


def universal_vbur_lower_bound(pi_hapticity: int) -> float:
    """
    Universal Design 1 steric lower bound ``V_min^univ`` (units: %) for probe sphere
    ``R_probe(Z_M) = R_cov(Z_M) + 1.85 A``. Contains zero element-name branching.

    Physics/Algorithm:
        $$V_{\\min}^{\\text{univ}}(\\eta_{\\pi}) = 44.0 - 5.0 \\min(2,\\, \\eta_{\\pi})$$
    """
    return round(44.0 - 5.0 * min(2, max(0, int(pi_hapticity))), 1)


ETKDG_DETACHED_RATIO = 1.3  # M-donor / (R_cov(M) + R_cov(X)) above which an embedded donor counts as detached
ETKDG_N_SEEDS = 10  # ETKDG seeds tried (42, 43, ...) while a donor is detached


def _etkdg_uff_positions(mol_h: Chem.Mol, seed: int) -> Optional[np.ndarray]:
    """One ETKDGv3 (random-coordinate fallback) + UFF embedding of ``mol_h`` in place; positions (A) or None."""
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useRandomCoords = True
    try:
        cid = AllChem.EmbedMolecule(mol_h, params)
    except Exception:
        cid = -1
    if cid < 0:
        try:
            cid = AllChem.EmbedMolecule(mol_h, useRandomCoords=True, randomSeed=seed)
        except Exception:
            cid = -1
    if cid < 0:
        return None
    if AllChem.UFFHasAllMoleculeParams(mol_h):
        try:
            AllChem.UFFOptimizeMolecule(mol_h, maxIters=120)
        except Exception:
            pass
    conf = mol_h.GetConformer()
    return np.array(
        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in range(mol_h.GetNumAtoms())],
        dtype=float,
    )  # units: A


_NONMETAL_Z = {1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 33, 34, 35, 36, 52, 53, 54}


def _embed_metals(mol_h: Chem.Mol, c_idx: int) -> List[int]:
    """The center and every metal bonded to it (both Co of a Co2(CO)6 cluster)."""
    return [c_idx] + [nb.GetIdx() for nb in mol_h.GetAtomWithIdx(c_idx).GetNeighbors() if nb.GetAtomicNum() not in _NONMETAL_Z]


def _max_donor_stretch(mol_h: Chem.Mol, c_idx: int, pos: np.ndarray) -> float:
    """Largest d(M-X) / (R_cov(M) + R_cov(X)) over the non-H, non-metal donors of the center and of the
    metals bonded to it (ASE covalent radii)."""
    from ase.data import covalent_radii

    worst = 0.0
    for m in _embed_metals(mol_h, c_idx):
        r_m = float(covalent_radii[mol_h.GetAtomWithIdx(m).GetAtomicNum()])
        for nb in mol_h.GetAtomWithIdx(m).GetNeighbors():
            if nb.GetAtomicNum() in _NONMETAL_Z and nb.GetAtomicNum() != 1:
                d = float(np.linalg.norm(pos[nb.GetIdx()] - pos[m]))  # units: A
                worst = max(worst, d / (r_m + float(covalent_radii[nb.GetAtomicNum()])))
    return worst


def _pull_in_sigma_donors(mol_h: Chem.Mol, c_idx: int, pos: np.ndarray) -> np.ndarray:
    """Move each single-donor ligand (one bond to any metal, e.g. CO) whose donor is beyond
    ETKDG_DETACHED_RATIO x R_cov sum rigidly along M-X to the R_cov sum; chelates are left alone."""
    from ase.data import covalent_radii

    metals = set(_embed_metals(mol_h, c_idx))
    pos = pos.copy()
    for m in metals:
        r_m = float(covalent_radii[mol_h.GetAtomWithIdx(m).GetAtomicNum()])
        for nb in mol_h.GetAtomWithIdx(m).GetNeighbors():
            x = nb.GetIdx()
            if x in metals or nb.GetAtomicNum() == 1:
                continue
            branch, stack = {x}, [x]
            while stack:
                for y in mol_h.GetAtomWithIdx(stack.pop()).GetNeighbors():
                    j = y.GetIdx()
                    if j not in metals and j not in branch:
                        branch.add(j)
                        stack.append(j)
            n_metal_bonds = sum(1 for j in branch for y in mol_h.GetAtomWithIdx(j).GetNeighbors() if y.GetIdx() in metals)
            if n_metal_bonds != 1:
                continue  # chelate or bridging ligand: a rigid shift would stretch its other donor
            v = pos[x] - pos[m]
            d = float(np.linalg.norm(v))  # units: A
            r = r_m + float(covalent_radii[nb.GetAtomicNum()])  # units: A
            if d > ETKDG_DETACHED_RATIO * r:
                shift = (r - d) * v / d
                for j in branch:
                    pos[j] += shift
    return pos


def embed_etkdg_3d(smiles: str, detached_ratio: float = ETKDG_DETACHED_RATIO) -> Optional[Tuple[Chem.Mol, np.ndarray, List[str], int, str, int]]:
    """Generate deterministic ETKDGv3 + UFF 3D atomic coordinates and intrinsic center atom.

    ``detached_ratio`` is where the seed search stops; ``shared_start_geometry`` asks for 1.15 when the
    default leaves a chelate donor off, which no rigid shift can fix."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    c_idx, c_sym, c_z = find_central_atom_intrinsic(mol)
    mol_h = Chem.AddHs(mol)
    if hapto_groups(mol_h, c_idx):
        # dative pi-ligands (eta3-eta6): face-on placement instead of 2-center ETKDG bonds
        from hapticity import embed_hapto_3d

        hpos = embed_hapto_3d(mol_h, c_idx)
        if hpos is not None:
            conf = Chem.Conformer(mol_h.GetNumAtoms())
            for i, xyz in enumerate(hpos):
                conf.SetAtomPosition(i, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
            mol_h.RemoveAllConformers()
            mol_h.AddConformer(conf, assignId=True)
            return mol_h, np.asarray(hpos, dtype=float), [a.GetSymbol() for a in mol_h.GetAtoms()], c_idx, c_sym, c_z
    # Seed 42 first; the next seeds only when it leaves a metal donor detached (> ETKDG_DETACHED_RATIO x R_cov
    # sum, e.g. a Cu(hfac) O at 1.35), keeping the least stretched embedding; a single-donor ligand still
    # detached after the last seed (a CCTBA CO at 1.36) is pulled in to the R_cov sum.
    best_pos, best_ratio = None, float("inf")
    for seed in range(42, 42 + ETKDG_N_SEEDS):
        pos = _etkdg_uff_positions(mol_h, seed)
        if pos is None:
            if seed == 42:
                return None
            continue
        ratio = _max_donor_stretch(mol_h, c_idx, pos)
        if ratio < best_ratio:
            best_pos, best_ratio = pos, ratio
        if ratio <= detached_ratio:
            break
    pos = best_pos
    if best_ratio > ETKDG_DETACHED_RATIO:
        pos = _pull_in_sigma_donors(mol_h, c_idx, pos)
    conf = mol_h.GetConformer()
    for i, xyz in enumerate(pos):
        conf.SetAtomPosition(i, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
    syms = [a.GetSymbol() for a in mol_h.GetAtoms()]
    return mol_h, pos, syms, c_idx, c_sym, c_z


def calc_buried_volume_sphere(
    pos: np.ndarray,
    syms: List[str],
    center_idx: int,
    radius_ang: float,
    grid_step_ang: float = 0.25,
) -> float:
    """
    Compute SambVca-style buried volume ``%V_bur`` (units: %) inside spherical probe
    ``radius_ang`` centered on ``center_idx``.

    Physics/Algorithm:
        $$\\%V_{\\text{bur}}(R_{\\text{probe}}) = \\frac{V_{\\text{ligand}} \\cap V_{\\text{sphere}}(R_{\\text{probe}})}{V_{\\text{sphere}}(R_{\\text{probe}})} \\times 100$$
    """
    coords = pos - pos[center_idx]  # units: A
    vdw_radii = np.array([BONDI_VDW_RADII.get(s, float(covalent_radii[atomic_numbers.get(s, 6)]) + 0.70) for s in syms])  # units: A
    g = np.arange(-radius_ang, radius_ang + grid_step_ang * 0.5, grid_step_ang)
    gx, gy, gz = np.meshgrid(g, g, g, indexing="ij")
    pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    r2 = np.sum(pts ** 2, axis=1)
    sphere_pts = pts[r2 <= radius_ang ** 2]
    if len(sphere_pts) == 0:
        return 0.0

    other_mask = np.arange(len(syms)) != center_idx
    other_coords = coords[other_mask]
    other_r2 = vdw_radii[other_mask] ** 2
    if len(other_coords) == 0:
        return 0.0

    occupied = np.zeros(len(sphere_pts), dtype=bool)
    chunk = 2000
    for i in range(0, len(sphere_pts), chunk):
        p_chunk = sphere_pts[i:i + chunk]
        d2 = np.sum((p_chunk[:, None, :] - other_coords[None, :, :]) ** 2, axis=2)
        occupied[i:i + chunk] = np.any(d2 <= other_r2[None, :], axis=1)
    return round(float(np.mean(occupied) * 100.0), 2)


def calc_design2_steric_electronic_metrics(
    mol_h: Chem.Mol,
    pos: np.ndarray,
    syms: List[str],
    center_idx: int,
    radius_d2_ang: float,
    grid_step_ang: float = 0.28,
) -> Dict[str, float]:
    """
    Compute Design 2 electronic-polarity and hydride-weighted buried volume
    (``vbur_d2_percent``, units: %) inside the state-dependent probe sphere
    ``R_probe^D2(M | env) = R_eff(M | env) + 1.85 A``, plus the maximum open
    solid-angle attack void cone (``void_cone_deg``, units: deg).

    Physics/Algorithm:
        Terminal hydrides bonded directly to center ``M`` provide zero inert kinetic
        passivation (``w_MH = 0.0``), while donor/ligand atoms carry Pauling-polarity
        shielding weights ``w_j = clip(1.0 + 0.20 * (chi_P(j) - 2.55), 0.75, 1.25)``.
        Void cone angle measures the largest unshielded approach vector across
        non-hydride steric neighbors via a 200-point Fibonacci $S^2$ quadrature.
    """
    coords = pos - pos[center_idx]  # units: A
    c_atom = mol_h.GetAtomWithIdx(center_idx)
    center_h_indices = {nb.GetIdx() for nb in c_atom.GetNeighbors() if nb.GetAtomicNum() == 1}
    vdw_radii = np.array([BONDI_VDW_RADII.get(s, float(covalent_radii[atomic_numbers.get(s, 6)]) + 0.70) for s in syms])  # units: A

    weights = np.ones(len(syms), dtype=float)
    for j, s in enumerate(syms):
        if j in center_h_indices:
            weights[j] = 0.0
        else:
            chi_j = float(PAULING_EN.get(s, 2.0))
            weights[j] = min(1.25, max(0.75, 1.0 + 0.20 * (chi_j - 2.55)))

    g = np.arange(-radius_d2_ang, radius_d2_ang + grid_step_ang * 0.5, grid_step_ang)
    gx, gy, gz = np.meshgrid(g, g, g, indexing="ij")
    pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    sphere_pts = pts[np.sum(pts ** 2, axis=1) <= radius_d2_ang ** 2]

    other_mask = np.arange(len(syms)) != center_idx
    other_coords = coords[other_mask]
    other_r2 = vdw_radii[other_mask] ** 2
    other_w = weights[other_mask]

    if len(sphere_pts) > 0 and len(other_coords) > 0:
        pt_w = np.zeros(len(sphere_pts), dtype=float)
        chunk = 2000
        for i in range(0, len(sphere_pts), chunk):
            p_chunk = sphere_pts[i:i + chunk]
            d2 = np.sum((p_chunk[:, None, :] - other_coords[None, :, :]) ** 2, axis=2)
            in_atom = d2 <= other_r2[None, :]
            pt_w[i:i + chunk] = np.max(np.where(in_atom, other_w[None, :], 0.0), axis=1)
        vbur_d2 = round(float(np.mean(pt_w) * 100.0), 2)
    else:
        vbur_d2 = 0.0

    # Angular maximum void cone excluding reactive M-H hydrides
    non_mh_mask = other_mask & np.array([i not in center_h_indices for i in range(len(syms))])
    vecs = coords[non_mh_mask]
    norms = np.linalg.norm(vecs, axis=1)
    vecs = vecs[norms > 0.3] / norms[norms > 0.3][:, None]
    if len(vecs) > 0:
        k = np.arange(200)
        phi = np.arccos(1.0 - 2.0 * (k + 0.5) / 200.0)
        theta = np.pi * (1.0 + 5.0 ** 0.5) * k
        dirs = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
        dots = np.clip(dirs @ vecs.T, -1.0, 1.0)
        max_dots = np.max(dots, axis=1)
        best_dir_idx = int(np.argmin(max_dots))
        void_deg = round(float(np.degrees(np.arccos(max_dots[best_dir_idx]))), 2)
        void_vec = [round(float(x), 5) for x in dirs[best_dir_idx]]
    else:
        void_deg = 180.0
        void_vec = [0.0, 0.0, 1.0]

    return {
        "vbur_d2_percent": vbur_d2,  # units: %
        "void_cone_deg": void_deg,  # units: deg
        "void_cone_vec": void_vec,  # unit vector on S^2
        "center_hydride_count": float(len(center_h_indices)),
    }


def compute_stat_mech_tdelta_s_dimer(pos: np.ndarray, syms: List[str], temperature_k: float = 373.15) -> float:
    """
    Compute statistical-mechanics gas-phase entropic penalty ``-T * Delta S_dimer^trans+rot``
    (units: kcal/mol at ``temperature_k`` and 1 bar) for ``2 M -> M2`` via Sackur-Tetrode
    and rigid-rotor rotational partition functions from 3D principal inertia eigenvalues.
    """
    pressure_pa = 1.0e5  # units: Pa (1 bar)
    masses = np.array([atomic_masses[atomic_numbers[s]] for s in syms], dtype=float)  # units: amu
    m_kg = float(np.sum(masses)) * AMU_TO_KG  # units: kg
    com = np.sum(pos * masses[:, None], axis=0) / np.sum(masses)
    rc = (pos - com) * 1.0e-10  # units: m
    i_tensor = np.zeros((3, 3))
    for m_amu, r in zip(masses, rc):
        m = m_amu * AMU_TO_KG
        i_tensor += m * (np.dot(r, r) * np.eye(3) - np.outer(r, r))
    eigvals = np.maximum(np.linalg.eigvalsh(i_tensor), 1.0e-50)  # units: kg*m^2

    q_trans_m = ((2.0 * math.pi * m_kg * KB_SI * temperature_k / (H_SI ** 2)) ** 1.5) * (KB_SI * temperature_k / pressure_pa)
    s_trans_m = R_KCAL_MOL_K * (math.log(q_trans_m) + 2.5)  # units: kcal/(mol*K)
    s_trans_d = s_trans_m + 1.5 * R_KCAL_MOL_K * math.log(2.0)
    ds_trans = s_trans_d - 2.0 * s_trans_m

    is_linear = eigvals[0] < 1.0e-3 * eigvals[2]  # I_A ~ 0 relative to I_B = I_C
    if np.sum(masses > 0) >= 2 and is_linear and eigvals[2] > 1.0e-48:
        theta_r_lin = (H_SI ** 2) / (8.0 * (math.pi ** 2) * eigvals[2] * KB_SI)  # units: K
        s_rot_m = R_KCAL_MOL_K * (math.log(max(temperature_k / theta_r_lin, 1.0)) + 1.0)
    elif np.sum(masses > 0) >= 2 and eigvals[0] > 1.0e-48:
        theta_r = (H_SI ** 2) / (8.0 * (math.pi ** 2) * eigvals * KB_SI)  # units: K
        q_rot_m = math.sqrt(math.pi) / math.sqrt(theta_r[0] * theta_r[1] * theta_r[2]) * (temperature_k ** 1.5)
        s_rot_m = R_KCAL_MOL_K * (math.log(max(q_rot_m, 1.0)) + 1.5)
    else:
        s_rot_m = 0.0
    s_rot_d = s_rot_m + 1.5 * R_KCAL_MOL_K * math.log(3.2)
    ds_rot = s_rot_d - 2.0 * s_rot_m

    return round(float(-temperature_k * (ds_trans + ds_rot)), 2)


def compute_formation_energy_metrics(
    e_pot_ev: float,
    syms: List[str],
    center_degree: int,
    refs_ev: Optional[Dict[str, float]] = None,
) -> Dict[str, float]:
    """
    Compute standard-state thermodynamic formation energy per atom and per coordination bond:

    Physics/Algorithm:
        $$\\Delta E_{f}^{\\text{std}} = E_{\\text{pot}}^{\\text{MLIP}} - \\sum_Z n_Z \\mu_Z^{\\text{std}}, \\qquad
          \\frac{\\Delta E_{f}^{\\text{std}}}{v_M} = \\frac{\\Delta E_{f}^{\\text{std}} \\times 23.060548}{\\max(1, \\deg(M))}$$
    """
    ref_map = refs_ev if refs_ev is not None else mlip.element_refs()["standard_state_ev"]
    e_ref_sum = sum(ref_map[s] for s in syms)  # units: eV
    de_form_ev = float(e_pot_ev) - e_ref_sum  # units: eV
    de_form_kcal = de_form_ev * EV_TO_KCAL_MOL  # units: kcal/mol
    v_m = max(1, int(center_degree))
    return {
        "delta_e_form_ev_per_atom": round(de_form_ev / max(1, len(syms)), 4),
        "delta_e_form_kcal_mol": round(de_form_kcal, 2),
        "delta_e_form_per_bond_kcal_mol": round(de_form_kcal / v_m, 2),
    }
