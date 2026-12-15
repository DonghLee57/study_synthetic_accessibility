#!/usr/bin/env python3
"""SevenNet NEB / CI-NEB Benchmark for Semiconductor Precursor Decomposition.

Evaluates the accuracy, saddle-point fidelity, and kinetic selectivity of the
active SevenNet model (mlip.ACTIVE) against published peer-reviewed DFT and ab initio
benchmark pathways for volatile semiconductor precursors already present in
the project database (`benchmark_unified_latest_160.json`).

Stage 1: 11-image EW-CI-NEB IS -> FS (run_single_ci_neb).
Stage 2: the band is split at intermediates until each segment is one elementary step (PathResolver:
         Sella saddle, batched Hessian, Sella IRC). Ea = highest point of the resolved path.
Stage 3: coarse EW-CI-NEB between consecutive minima for the whole-path landscape (landscape_neb).
`--resolve-paths` runs stages 2-3 on the bands already stored in the output JSON.

Outputs:
  - database/mlip/<tag>/decomp_neb_benchmark.json (tag = mlip.ACTIVE)
  - database/mlip/<tag>/neb_traj/<rxn>_stationary.traj, <rxn>_landscape.traj, landscape.png
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
import math
import os
import sys
import tempfile
import time
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
import torch
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import Trajectory
from ase.mep import NEB, idpp_interpolate
from ase.optimize import FIRE
from ase.vibrations import Vibrations
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from sevenn.calculator import SevenNetCalculator

PROJECT_ROOT = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "scripts", "benchmark"))
import mlip  # noqa: E402

from run_phase2_sevenn_features import relax_atoms_sevenn  # noqa: E402

EV_TO_KCAL_MOL: float = 23.06054783  # units: (kcal/mol) / eV
CM1_IMAG_THRESHOLD: float = 20.0  # units: cm^-1; filter near-zero rigid/rotational noise


@dataclass(frozen=True)
class ReactionBenchmarkSpec:
    """Metadata and literature quantum-chemical reference for one elementary reaction."""

    reaction_id: str
    precursor_id: str
    precursor_name: str
    precursor_smiles: str
    reaction_equation: str
    mechanism_class: str
    lit_authors: str
    lit_year: int
    lit_journal: str
    lit_doi: str
    lit_method: str
    lit_ea_kcal_mol: float  # units: kcal/mol
    lit_ea_note: str
    lit_delta_e_rxn_kcal_mol: Optional[float]  # units: kcal/mol


BENCHMARK_SPECS: List[ReactionBenchmarkSpec] = [
    ReactionBenchmarkSpec(
        reaction_id="HCDS_SiCl2_elim",
        precursor_id="PREC_SI_06",
        precursor_name="HCDS",
        precursor_smiles="Cl[Si](Cl)(Cl)[Si](Cl)(Cl)Cl",
        reaction_equation="Si2Cl6 -> SiCl4 + SiCl2",
        mechanism_class="Disilane 1,2-Cl shift / alpha-elimination",
        lit_authors="Swihart & Carr; Noda et al.",
        lit_year=1997,
        lit_journal="J. Phys. Chem. A 101, 7434 / J. Phys. Chem. A 126",
        lit_doi="10.1021/jp971651t",
        lit_method="BAC-MP4 / CCSD(T)//B3LYP (cf. 10.1021/acs.jpca.2c06195)",
        lit_ea_kcal_mol=49.0,
        lit_ea_note="48.3-49.5 kcal/mol ab initio / experimental high-P limit",
        lit_delta_e_rxn_kcal_mol=None,
    ),
    ReactionBenchmarkSpec(
        reaction_id="DCDS_SiHCl_elim",
        precursor_id="NEG-009",
        precursor_name="1,2-Dichlorodisilane",
        precursor_smiles="Cl[SiH2][SiH2]Cl",
        reaction_equation="ClH2Si-SiH2Cl -> SiH3Cl + SiHCl",
        mechanism_class="Disilane 1,2-H shift / alpha-elimination",
        lit_authors="Swihart & Carr",
        lit_year=1997,
        lit_journal="J. Phys. Chem. A 101, 7434-7445",
        lit_doi="10.1021/jp971651t",
        lit_method="BAC-MP4 / G2//MP2",
        lit_ea_kcal_mol=45.0,
        lit_ea_note="Predicted ~45 kcal/mol for SiHCl extrusion",
        lit_delta_e_rxn_kcal_mol=None,
    ),
    ReactionBenchmarkSpec(
        reaction_id="GaEt3_betaH_elim",
        precursor_id="EXT-ALD-035",
        precursor_name="GaEt3",
        precursor_smiles="CC[Ga](CC)CC",
        reaction_equation="Ga(C2H5)3 -> HGa(C2H5)2 + C2H4",
        mechanism_class="Group-13 organometallic beta-H elimination",
        lit_authors="Lee, Kim, & Anderson",
        lit_year=2009,
        lit_journal="ECS Trans. 25(8), 107",
        lit_doi="10.1149/1.3207574",
        lit_method="B3LYP DFT",
        lit_ea_kcal_mol=40.3,
        lit_ea_note="beta-H elimination 40.3 kcal/mol vs Ga-C homolysis 65.0 kcal/mol",
        lit_delta_e_rxn_kcal_mol=None,
    ),
    ReactionBenchmarkSpec(
        reaction_id="TEOS_C2H4_elim",
        precursor_id="PREC_SI_07",
        precursor_name="TEOS",
        precursor_smiles="CCO[Si](OCC)(OCC)OCC",
        reaction_equation="Si(OEt)4 -> Si(OH)(OEt)3 + C2H4",
        mechanism_class="Main-group alkoxide 4-centered beta-H-to-O elimination",
        lit_authors="Nurkowski, Buerger, Akroyd, & Kraft",
        lit_year=2015,
        lit_journal="Proc. Combust. Inst. 35, 229-236",
        lit_doi="10.1016/j.proci.2014.06.093",
        lit_method="B97-1/6-311+G(d,p) (0 K enthalpy)",
        lit_ea_kcal_mol=59.35,
        lit_ea_note="248.32 kJ/mol zero-point-corrected barrier",
        lit_delta_e_rxn_kcal_mol=12.20,
    ),
    ReactionBenchmarkSpec(
        reaction_id="TTIP_acetone_elim",
        precursor_id="PREC_TI_02",
        precursor_name="TTIP",
        precursor_smiles="CC(C)O[Ti](OC(C)C)(OC(C)C)OC(C)C",
        reaction_equation="Ti(OiPr)4 -> HTi(OiPr)3 + (CH3)2CO",
        mechanism_class="TM alkoxide 4-centered alpha-H-to-Ti ketone elimination",
        lit_authors="Ershov, Kochubei, Kiselev, & Baklanov",
        lit_year=2018,
        lit_journal="J. Phys. Chem. A 122, 1064-1070",
        lit_doi="10.1021/acs.jpca.7b10396",
        lit_method="DFT + DLPNO-CCSD(T)",
        lit_ea_kcal_mol=49.0,
        lit_ea_note="Preferred unimolecular decomposition channel (~49 kcal/mol)",
        lit_delta_e_rxn_kcal_mol=None,
    ),
    ReactionBenchmarkSpec(
        reaction_id="TTIP_propene_elim",
        precursor_id="PREC_TI_02",
        precursor_name="TTIP",
        precursor_smiles="CC(C)O[Ti](OC(C)C)(OC(C)C)OC(C)C",
        reaction_equation="Ti(OiPr)4 -> HO-Ti(OiPr)3 + C3H6",
        mechanism_class="TM alkoxide 4-centered beta-H-to-O propene elimination",
        lit_authors="Ershov, Kochubei, Kiselev, & Baklanov",
        lit_year=2018,
        lit_journal="J. Phys. Chem. A 122, 1064-1070",
        lit_doi="10.1021/acs.jpca.7b10396",
        lit_method="DFT + DLPNO-CCSD(T)",
        lit_ea_kcal_mol=62.0,
        lit_ea_note="Disfavored competing channel (~13 kcal/mol above acetone channel)",
        lit_delta_e_rxn_kcal_mol=None,
    ),
    ReactionBenchmarkSpec(
        reaction_id="TDMAT_NH3_transam",
        precursor_id="PREC_TI_01",
        precursor_name="TDMAT",
        precursor_smiles="CN(C)[Ti](N(C)C)(N(C)C)N(C)C",
        reaction_equation="Ti(NMe2)4 + NH3 -> Ti(NMe2)3(NH2) + HNMe2",
        mechanism_class="Bimolecular ALD/CVD transamination proton transfer",
        lit_authors="Sen, Banu, Debnath, Ghosh, & Das",
        lit_year=2014,
        lit_journal="Dalton Trans. 43, 8877-8887",
        lit_doi="10.1039/c4dt00690a",
        lit_method="B3LYP DFT (adduct-referenced initial barrier)",
        lit_ea_kcal_mol=7.3,
        lit_ea_note="Initial transamination barrier from adduct (cf. Cross & Schlegel 2000: 8.4)",
        lit_delta_e_rxn_kcal_mol=None,
    ),
    ReactionBenchmarkSpec(
        reaction_id="CpZr_NMe2_betaH_elim",
        precursor_id="PREC_HK_07",
        precursor_name="Cp(NMe2)3Zr (ZAC)",
        precursor_smiles="CN(C)[Zr](N(C)C)(N(C)C)C1=CC=CC1",
        reaction_equation="CpZr(NMe2)3 -> CpZr(NMe2)(eta2-NMeCH2) + HNMe2",
        mechanism_class="Inter-ligand beta-H transfer / dimethylamine elimination",
        lit_authors="Van, Jang, Jung, Noh, Moon, Kil, Chung, & Shong",
        lit_year=2022,
        lit_journal="J. Phys. Chem. C 126(42), 18090-18099",
        lit_doi="10.1021/acs.jpcc.2c04425",
        lit_method="M06L DFT (gas-phase beta-H elimination to HNMe2)",
        lit_ea_kcal_mol=34.63,
        lit_ea_note="144.9 kJ/mol beta-H transfer between two -NMe2 ligands",
        lit_delta_e_rxn_kcal_mol=20.8,
    ),
]


def embed_mol_3d(smiles: str, seed: int = 42) -> Chem.Mol:
    """Generate a 3D RDKit conformer with explicit hydrogens.

    Physics/Algorithm: Uses ETKDGv3 distance geometry with random-coordinate
    fallback for main-group and organometallic coordination compounds.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    status = AllChem.EmbedMolecule(mol, params)
    if status < 0:
        status = AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed)
    if status < 0:
        raise RuntimeError(f"RDKit 3D embedding failed for {smiles}")
    return mol


def unit_vec(v: np.ndarray) -> np.ndarray:
    """Return normalized vector, raising if norm is near zero."""
    norm = float(np.linalg.norm(v))
    if norm < 1e-12:
        raise ValueError("Cannot normalize near-zero vector")
    return v / norm


def kabsch_align(
    mobile_pos: np.ndarray,
    ref_pos: np.ndarray,
    anchor_indices: List[int],
) -> np.ndarray:
    """Rigidly align `mobile_pos` onto `ref_pos` using Kabsch SVD on spectator anchors.

    Physics/Algorithm: Minimizes mass-unweighted RMSD over non-reacting spectator
    atoms to suppress rigid-body translation/rotation coupling along the NEB band.
    """
    p_mob = mobile_pos[anchor_indices]  # units: A
    p_ref = ref_pos[anchor_indices]  # units: A
    c_mob = np.mean(p_mob, axis=0)
    c_ref = np.mean(p_ref, axis=0)

    h_mat = (p_mob - c_mob).T @ (p_ref - c_ref)
    u_mat, _, vt_mat = np.linalg.svd(h_mat)
    rot = u_mat @ vt_mat
    if np.linalg.det(rot) < 0.0:
        u_mat[:, -1] *= -1.0
        rot = u_mat @ vt_mat

    aligned = (mobile_pos - c_mob) @ rot + c_ref  # units: A
    return aligned - np.mean(aligned, axis=0)


def relax_mol_smiles(
    smiles: str,
    calc: SevenNetCalculator,
    fmax: float = 0.03,
    steps: int = 150,
) -> Tuple[float, List[str], np.ndarray, float]:
    """Embed SMILES and relax isolated molecule in a 50 A non-PBC box."""
    mol = embed_mol_3d(smiles)
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    pos = mol.GetConformer().GetPositions()
    e_ev, pos_rel, _, final_fmax = relax_atoms_sevenn(
        symbols=symbols, positions=pos, calc=calc, fmax=fmax, steps=steps, cell_len=50.0
    )
    return float(e_ev), symbols, pos_rel, float(final_fmax)


def get_subtree_indices(mol: Chem.Mol, root: int, blocked: int) -> List[int]:
    """Collect connected atom indices reachable from `root` without crossing `blocked`."""
    visited = {root}
    stack = [root]
    while stack:
        curr = stack.pop()
        for nbr in mol.GetAtomWithIdx(curr).GetNeighbors():
            nidx = nbr.GetIdx()
            if nidx != blocked and nidx not in visited:
                visited.add(nidx)
                stack.append(nidx)
    return sorted(visited)


def _place_atom_along_bond(
    pos: np.ndarray, atom_idx: int, target_idx: int, dist: float
) -> None:
    """Translate `atom_idx` to distance `dist` (A) from `target_idx` along current ray."""
    vec = unit_vec(pos[atom_idx] - pos[target_idx])
    pos[atom_idx] = pos[target_idx] + dist * vec


def _displace_fragment(
    pos: np.ndarray, frag_indices: List[int], direction: np.ndarray, shift: float
) -> None:
    """Rigidly shift a molecular fragment along `direction` by `shift` A."""
    u = unit_vec(direction)
    pos[frag_indices] = pos[frag_indices] + shift * u


SEED_SISI_SCALE: float = 1.10  # disilane 1,2-shift seed: Si-Si = 1.10 x its IS length
SEED_BRIDGE_SCALE: float = 1.15  # ... X bridging both Si at 1.15 x its IS Si-X length


def _build_disilane_shift_pair(
    smiles: str,
    calc: SevenNetCalculator,
    shift_element: str,
    p1_smiles: str,
    p2_smiles: str,
) -> Dict[str, Any]:
    """Build IS, adduct FS, and separated products for Si2X6 -> SiX4 + SiX2 shifts."""
    mol = embed_mol_3d(smiles)
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    si_indices = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Si"]
    si0, si1 = si_indices[0], si_indices[1]

    e_is, pos_is, _, fmax_is = relax_atoms_sevenn(
        symbols=symbols,
        positions=mol.GetConformer().GetPositions(),
        calc=calc,
        fmax=0.03,
        steps=160,
    )

    nbrs_si1 = [
        n.GetIdx()
        for n in mol.GetAtomWithIdx(si1).GetNeighbors()
        if n.GetIdx() != si0 and n.GetSymbol() == shift_element
    ]
    shift_idx = nbrs_si1[0]
    leaving_idx = [si1] + [
        n.GetIdx()
        for n in mol.GetAtomWithIdx(si1).GetNeighbors()
        if n.GetIdx() not in (si0, shift_idx)
    ]

    pos_fs_guess = pos_is.copy()
    bond_len = 2.04 if shift_element == "Cl" else 1.48  # units: A
    axis = unit_vec(pos_is[si1] - pos_is[si0])
    # Place migrated substituent on Si0 away from Si1 approach vector when shift_element == "H"
    if shift_element == "H":
        perp_in = unit_vec(pos_is[shift_idx] - pos_is[si1])
        pos_fs_guess[shift_idx] = pos_fs_guess[si0] + bond_len * unit_vec(axis + 0.8 * perp_in)
        _displace_fragment(pos_fs_guess, leaving_idx, axis, shift=2.30)
    else:
        pos_fs_guess[shift_idx] = pos_fs_guess[si0] + bond_len * axis
        _displace_fragment(pos_fs_guess, leaving_idx, axis, shift=1.40)

    e_fs, pos_fs_raw, _, fmax_fs = relax_atoms_sevenn(
        symbols=symbols, positions=pos_fs_guess, calc=calc, fmax=0.03, steps=200
    )

    anchor_indices = [si0] + [
        n.GetIdx() for n in mol.GetAtomWithIdx(si0).GetNeighbors() if n.GetIdx() != si1
    ]
    pos_fs = kabsch_align(pos_fs_raw, pos_is, anchor_indices=anchor_indices)

    # TS seed from the IS: a 1,2-shift TS sits near the IS (omni: Si-Si 2.54 A with Cl bridging, 2.67 A with H),
    # not at the IS/FS midpoint (Si-Si 4.6 A, where the start band breaks Si-Si first)
    d_sisi = float(np.linalg.norm(pos_is[si1] - pos_is[si0]))
    pos_ts_seed = pos_is.copy()
    _displace_fragment(pos_ts_seed, leaving_idx, axis, shift=(SEED_SISI_SCALE - 1.0) * d_sisi)
    mid = 0.5 * (pos_ts_seed[si0] + pos_ts_seed[si1])
    rel = pos_is[shift_idx] - mid
    perp = unit_vec(rel - np.dot(rel, axis) * axis)
    d_bridge = SEED_BRIDGE_SCALE * float(np.linalg.norm(pos_is[shift_idx] - pos_is[si1]))
    half = 0.5 * SEED_SISI_SCALE * d_sisi
    pos_ts_seed[shift_idx] = mid + np.sqrt(d_bridge ** 2 - half ** 2) * perp

    e_p1, _, _, _ = relax_mol_smiles(p1_smiles, calc=calc)
    e_p2, _, _, _ = relax_mol_smiles(p2_smiles, calc=calc)

    d_si0_shift_fs = float(np.linalg.norm(pos_fs[si0] - pos_fs[shift_idx]))
    d_si0_si1_fs = float(np.linalg.norm(pos_fs[si0] - pos_fs[si1]))
    si0_coord_fs = sum(
        1
        for i in range(len(symbols))
        if i != si0 and np.linalg.norm(pos_fs[si0] - pos_fs[i]) < 2.45
    )
    si1_coord_fs = sum(
        1
        for i in range(len(symbols))
        if i != si1 and np.linalg.norm(pos_fs[si1] - pos_fs[i]) < 2.45
    )
    valid_fs = (
        d_si0_shift_fs < 2.35
        and d_si0_si1_fs > 2.95
        and si0_coord_fs == 4
        and si1_coord_fs == 2
    )

    reactive_indices = sorted({si0, si1, shift_idx} | set(anchor_indices[:3]))
    return {
        "symbols": symbols,
        "pos_is": pos_is,
        "pos_ts_seed": pos_ts_seed,
        "pos_fs": pos_fs,
        "e_is_ev": float(e_is),
        "e_fs_ev": float(e_fs),
        "e_sep_prod_ev": float(e_p1 + e_p2),
        "e_sep_react_ev": float(e_is),
        "fmax_is": float(fmax_is),
        "fmax_fs": float(fmax_fs),
        "valid_fs": bool(valid_fs),
        "fs_check": {
            "d_si0_shift_A": round(d_si0_shift_fs, 3),
            "d_si0_si1_A": round(d_si0_si1_fs, 3),
            "si0_coord": int(si0_coord_fs),
            "si1_coord": int(si1_coord_fs),
        },
        "bond_probe": [
            ("breaking_Si1_X", si1, shift_idx),
            ("forming_Si0_X", si0, shift_idx),
            ("cleaving_Si0_Si1", si0, si1),
        ],
        "reactive_indices": reactive_indices,
    }


def _build_gaet3_pair(calc: SevenNetCalculator) -> Dict[str, Any]:
    """Build IS, adduct FS, and separated products for GaEt3 -> HGaEt2 + C2H4."""
    smiles = "CC[Ga](CC)CC"
    mol = embed_mol_3d(smiles)
    conf = mol.GetConformer()
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    ga_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Ga")
    c_alpha = mol.GetAtomWithIdx(ga_idx).GetNeighbors()[0].GetIdx()
    c_beta = next(
        n.GetIdx()
        for n in mol.GetAtomWithIdx(c_alpha).GetNeighbors()
        if n.GetSymbol() == "C"
    )
    h_beta = next(
        n.GetIdx()
        for n in mol.GetAtomWithIdx(c_beta).GetNeighbors()
        if n.GetSymbol() == "H"
    )

    # Set syn-coplanar reactive dihedral Ga-Ca-Cb-Hb = 0 deg before relaxation
    rdMolTransforms.SetDihedralDeg(conf, ga_idx, c_alpha, c_beta, h_beta, 0.0)
    e_is, pos_is, _, fmax_is = relax_atoms_sevenn(
        symbols=symbols, positions=conf.GetPositions(), calc=calc, fmax=0.03, steps=180
    )

    c2h4_all = set(get_subtree_indices(mol, c_alpha, blocked=ga_idx))
    c2h4_keep = sorted(c2h4_all - {h_beta})
    spectators = sorted(set(range(len(symbols))) - c2h4_all)

    pos_fs_guess = pos_is.copy()
    ga_to_c2h4 = unit_vec(0.5 * (pos_is[c_alpha] + pos_is[c_beta]) - pos_is[ga_idx])
    pos_fs_guess[h_beta] = pos_is[ga_idx] + 1.60 * unit_vec(pos_is[h_beta] - pos_is[ga_idx])
    _place_atom_along_bond(pos_fs_guess, c_beta, c_alpha, dist=1.34)
    _displace_fragment(pos_fs_guess, c2h4_keep, ga_to_c2h4, shift=1.35)

    e_fs, pos_fs_raw, _, fmax_fs = relax_atoms_sevenn(
        symbols=symbols, positions=pos_fs_guess, calc=calc, fmax=0.03, steps=220
    )
    pos_fs = kabsch_align(pos_fs_raw, pos_is, anchor_indices=spectators)

    pos_ts_seed = pos_is + 0.35 * (pos_fs - pos_is)
    pos_ts_seed[h_beta] = 0.5 * (pos_ts_seed[ga_idx] + pos_ts_seed[c_beta]) + 0.25 * unit_vec(
        pos_is[h_beta] - 0.5 * (pos_is[ga_idx] + pos_is[c_beta])
    )

    e_hgaet2, _, _, _ = relax_mol_smiles("CC[GaH]CC", calc=calc)
    e_c2h4, _, _, _ = relax_mol_smiles("C=C", calc=calc)

    d_ga_h = float(np.linalg.norm(pos_fs[ga_idx] - pos_fs[h_beta]))
    d_cc = float(np.linalg.norm(pos_fs[c_alpha] - pos_fs[c_beta]))
    d_ga_ca = float(np.linalg.norm(pos_fs[ga_idx] - pos_fs[c_alpha]))
    valid_fs = d_ga_h < 1.85 and d_cc < 1.42 and d_ga_ca > 2.55

    return {
        "symbols": symbols,
        "pos_is": pos_is,
        "pos_ts_seed": pos_ts_seed,
        "pos_fs": pos_fs,
        "e_is_ev": float(e_is),
        "e_fs_ev": float(e_fs),
        "e_sep_prod_ev": float(e_hgaet2 + e_c2h4),
        "e_sep_react_ev": float(e_is),
        "fmax_is": float(fmax_is),
        "fmax_fs": float(fmax_fs),
        "valid_fs": bool(valid_fs),
        "fs_check": {
            "d_Ga_H_A": round(d_ga_h, 3),
            "d_CC_A": round(d_cc, 3),
            "d_Ga_Ca_A": round(d_ga_ca, 3),
        },
        "bond_probe": [
            ("breaking_Cb_H", c_beta, h_beta),
            ("forming_Ga_H", ga_idx, h_beta),
            ("cleaving_Ga_Ca", ga_idx, c_alpha),
            ("forming_C_C", c_alpha, c_beta),
        ],
        "reactive_indices": [ga_idx, c_alpha, c_beta, h_beta],
    }


def _build_teos_pair(calc: SevenNetCalculator) -> Dict[str, Any]:
    """Build IS, adduct FS, and separated products for Si(OEt)4 -> Si(OH)(OEt)3 + C2H4."""
    smiles = "CCO[Si](OCC)(OCC)OCC"
    mol = embed_mol_3d(smiles)
    conf = mol.GetConformer()
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    si_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Si")
    o_rxn = mol.GetAtomWithIdx(si_idx).GetNeighbors()[0].GetIdx()
    c_alpha = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(o_rxn).GetNeighbors() if n.GetSymbol() == "C"
    )
    c_beta = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(c_alpha).GetNeighbors() if n.GetSymbol() == "C"
    )
    h_beta = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(c_beta).GetNeighbors() if n.GetSymbol() == "H"
    )

    rdMolTransforms.SetDihedralDeg(conf, si_idx, o_rxn, c_alpha, c_beta, 170.0)
    rdMolTransforms.SetDihedralDeg(conf, o_rxn, c_alpha, c_beta, h_beta, 0.0)
    e_is, pos_is, _, fmax_is = relax_atoms_sevenn(
        symbols=symbols, positions=conf.GetPositions(), calc=calc, fmax=0.03, steps=200
    )

    et_all = set(get_subtree_indices(mol, c_alpha, blocked=o_rxn))
    c2h4_keep = sorted(et_all - {h_beta})
    spectators = sorted(set(range(len(symbols))) - et_all)

    pos_fs_guess = pos_is.copy()
    leave_dir = unit_vec(0.5 * (pos_is[c_alpha] + pos_is[c_beta]) - pos_is[o_rxn])
    pos_fs_guess[h_beta] = pos_is[o_rxn] + 0.98 * unit_vec(pos_is[h_beta] - pos_is[o_rxn])
    _place_atom_along_bond(pos_fs_guess, c_beta, c_alpha, dist=1.34)
    _displace_fragment(pos_fs_guess, c2h4_keep, leave_dir, shift=1.35)

    e_fs, pos_fs_raw, _, fmax_fs = relax_atoms_sevenn(
        symbols=symbols, positions=pos_fs_guess, calc=calc, fmax=0.03, steps=220
    )
    pos_fs = kabsch_align(pos_fs_raw, pos_is, anchor_indices=spectators)

    pos_ts_seed = pos_is + 0.35 * (pos_fs - pos_is)
    pos_ts_seed[h_beta] = 0.5 * (pos_ts_seed[o_rxn] + pos_ts_seed[c_beta]) + 0.20 * unit_vec(
        pos_is[h_beta] - 0.5 * (pos_is[o_rxn] + pos_is[c_beta])
    )

    e_silanol, _, _, _ = relax_mol_smiles("O[Si](OCC)(OCC)OCC", calc=calc)
    e_c2h4, _, _, _ = relax_mol_smiles("C=C", calc=calc)

    d_o_h = float(np.linalg.norm(pos_fs[o_rxn] - pos_fs[h_beta]))
    d_cc = float(np.linalg.norm(pos_fs[c_alpha] - pos_fs[c_beta]))
    d_o_ca = float(np.linalg.norm(pos_fs[o_rxn] - pos_fs[c_alpha]))
    valid_fs = d_o_h < 1.15 and d_cc < 1.42 and d_o_ca > 2.40

    return {
        "symbols": symbols,
        "pos_is": pos_is,
        "pos_ts_seed": pos_ts_seed,
        "pos_fs": pos_fs,
        "e_is_ev": float(e_is),
        "e_fs_ev": float(e_fs),
        "e_sep_prod_ev": float(e_silanol + e_c2h4),
        "e_sep_react_ev": float(e_is),
        "fmax_is": float(fmax_is),
        "fmax_fs": float(fmax_fs),
        "valid_fs": bool(valid_fs),
        "fs_check": {
            "d_O_H_A": round(d_o_h, 3),
            "d_CC_A": round(d_cc, 3),
            "d_O_Ca_A": round(d_o_ca, 3),
        },
        "bond_probe": [
            ("breaking_Cb_H", c_beta, h_beta),
            ("forming_O_H", o_rxn, h_beta),
            ("cleaving_O_Ca", o_rxn, c_alpha),
            ("forming_C_C", c_alpha, c_beta),
        ],
        "reactive_indices": [si_idx, o_rxn, c_alpha, c_beta, h_beta],
    }


def _build_ttip_acetone_pair(calc: SevenNetCalculator) -> Dict[str, Any]:
    """Build IS, adduct FS, and separated products for Ti(OiPr)4 -> HTi(OiPr)3 + acetone."""
    smiles = "CC(C)O[Ti](OC(C)C)(OC(C)C)OC(C)C"
    mol = embed_mol_3d(smiles)
    conf = mol.GetConformer()
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    ti_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Ti")
    o_rxn = mol.GetAtomWithIdx(ti_idx).GetNeighbors()[0].GetIdx()
    c_alpha = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(o_rxn).GetNeighbors() if n.GetSymbol() == "C"
    )
    h_alpha = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(c_alpha).GetNeighbors() if n.GetSymbol() == "H"
    )

    rdMolTransforms.SetDihedralDeg(conf, ti_idx, o_rxn, c_alpha, h_alpha, 0.0)
    e_is, pos_is, _, fmax_is = relax_atoms_sevenn(
        symbols=symbols, positions=conf.GetPositions(), calc=calc, fmax=0.03, steps=220
    )

    oipr_all = set(get_subtree_indices(mol, o_rxn, blocked=ti_idx))
    acetone_keep = sorted(oipr_all - {h_alpha})
    spectators = sorted(set(range(len(symbols))) - oipr_all)

    pos_fs_guess = pos_is.copy()
    leave_dir = unit_vec(pos_is[c_alpha] - pos_is[ti_idx])
    pos_fs_guess[h_alpha] = pos_is[ti_idx] + 1.72 * unit_vec(pos_is[h_alpha] - pos_is[ti_idx])
    _displace_fragment(pos_fs_guess, acetone_keep, leave_dir, shift=1.45)
    # Contract O=C carbonyl bond slightly to facilitate acetone relaxation
    _place_atom_along_bond(pos_fs_guess, o_rxn, c_alpha, dist=1.22)

    e_fs, pos_fs_raw, _, fmax_fs = relax_atoms_sevenn(
        symbols=symbols, positions=pos_fs_guess, calc=calc, fmax=0.03, steps=220
    )
    pos_fs = kabsch_align(pos_fs_raw, pos_is, anchor_indices=spectators)

    # Seed concerted 4-centered [Ti-O-Ca-Ha] saddle geometry without prior Ti-O dissociation
    pos_ts_seed = pos_is + 0.25 * (pos_fs - pos_is)
    _place_atom_along_bond(pos_ts_seed, c_alpha, o_rxn, dist=1.32)
    bisec = unit_vec(
        unit_vec(pos_ts_seed[ti_idx] - pos_ts_seed[o_rxn])
        + unit_vec(pos_ts_seed[c_alpha] - pos_ts_seed[o_rxn])
    )
    pos_ts_seed[h_alpha] = 0.5 * (pos_ts_seed[ti_idx] + pos_ts_seed[c_alpha]) + 0.20 * bisec

    e_hti, _, _, _ = relax_mol_smiles("CC(C)O[TiH](OC(C)C)OC(C)C", calc=calc)
    e_ace, _, _, _ = relax_mol_smiles("CC(=O)C", calc=calc)

    d_ti_h = float(np.linalg.norm(pos_fs[ti_idx] - pos_fs[h_alpha]))
    d_co = float(np.linalg.norm(pos_fs[o_rxn] - pos_fs[c_alpha]))
    d_ti_o = float(np.linalg.norm(pos_fs[ti_idx] - pos_fs[o_rxn]))
    valid_fs = d_ti_h < 2.05 and d_co < 1.35 and d_ti_o > 2.25

    return {
        "symbols": symbols,
        "pos_is": pos_is,
        "pos_ts_seed": pos_ts_seed,
        "pos_fs": pos_fs,
        "e_is_ev": float(e_is),
        "e_fs_ev": float(e_fs),
        "e_sep_prod_ev": float(e_hti + e_ace),
        "e_sep_react_ev": float(e_is),
        "fmax_is": float(fmax_is),
        "fmax_fs": float(fmax_fs),
        "valid_fs": bool(valid_fs),
        "fs_check": {
            "d_Ti_H_A": round(d_ti_h, 3),
            "d_CO_A": round(d_co, 3),
            "d_Ti_O_A": round(d_ti_o, 3),
        },
        "bond_probe": [
            ("breaking_Ca_H", c_alpha, h_alpha),
            ("forming_Ti_H", ti_idx, h_alpha),
            ("cleaving_Ti_O", ti_idx, o_rxn),
            ("forming_C_O", c_alpha, o_rxn),
        ],
        "reactive_indices": [ti_idx, o_rxn, c_alpha, h_alpha],
    }


def _build_ttip_propene_pair(calc: SevenNetCalculator) -> Dict[str, Any]:
    """Build IS, adduct FS, and separated products for Ti(OiPr)4 -> HO-Ti(OiPr)3 + C3H6."""
    smiles = "CC(C)O[Ti](OC(C)C)(OC(C)C)OC(C)C"
    mol = embed_mol_3d(smiles)
    conf = mol.GetConformer()
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    ti_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Ti")
    o_rxn = mol.GetAtomWithIdx(ti_idx).GetNeighbors()[0].GetIdx()
    c_alpha = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(o_rxn).GetNeighbors() if n.GetSymbol() == "C"
    )
    c_beta = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(c_alpha).GetNeighbors() if n.GetSymbol() == "C"
    )
    h_beta = next(
        n.GetIdx() for n in mol.GetAtomWithIdx(c_beta).GetNeighbors() if n.GetSymbol() == "H"
    )

    rdMolTransforms.SetDihedralDeg(conf, ti_idx, o_rxn, c_alpha, c_beta, 170.0)
    rdMolTransforms.SetDihedralDeg(conf, o_rxn, c_alpha, c_beta, h_beta, 0.0)
    e_is, pos_is, _, fmax_is = relax_atoms_sevenn(
        symbols=symbols, positions=conf.GetPositions(), calc=calc, fmax=0.03, steps=220
    )

    ipr_all = set(get_subtree_indices(mol, c_alpha, blocked=o_rxn))
    propene_keep = sorted(ipr_all - {h_beta})
    spectators = sorted(set(range(len(symbols))) - ipr_all)

    pos_fs_guess = pos_is.copy()
    leave_dir = unit_vec(0.5 * (pos_is[c_alpha] + pos_is[c_beta]) - pos_is[o_rxn])
    pos_fs_guess[h_beta] = pos_is[o_rxn] + 0.98 * unit_vec(pos_is[h_beta] - pos_is[o_rxn])
    _place_atom_along_bond(pos_fs_guess, c_beta, c_alpha, dist=1.34)
    _displace_fragment(pos_fs_guess, propene_keep, leave_dir, shift=1.40)

    e_fs, pos_fs_raw, _, fmax_fs = relax_atoms_sevenn(
        symbols=symbols, positions=pos_fs_guess, calc=calc, fmax=0.03, steps=220
    )
    pos_fs = kabsch_align(pos_fs_raw, pos_is, anchor_indices=spectators)

    pos_ts_seed = pos_is + 0.35 * (pos_fs - pos_is)
    pos_ts_seed[h_beta] = 0.5 * (pos_ts_seed[o_rxn] + pos_ts_seed[c_beta]) + 0.20 * unit_vec(
        pos_is[h_beta] - 0.5 * (pos_is[o_rxn] + pos_is[c_beta])
    )

    e_tioh, _, _, _ = relax_mol_smiles("O[Ti](OC(C)C)(OC(C)C)OC(C)C", calc=calc)
    e_propene, _, _, _ = relax_mol_smiles("CC=C", calc=calc)

    d_o_h = float(np.linalg.norm(pos_fs[o_rxn] - pos_fs[h_beta]))
    d_cc = float(np.linalg.norm(pos_fs[c_alpha] - pos_fs[c_beta]))
    d_o_ca = float(np.linalg.norm(pos_fs[o_rxn] - pos_fs[c_alpha]))
    valid_fs = d_o_h < 1.15 and d_cc < 1.42 and d_o_ca > 2.40

    return {
        "symbols": symbols,
        "pos_is": pos_is,
        "pos_ts_seed": pos_ts_seed,
        "pos_fs": pos_fs,
        "e_is_ev": float(e_is),
        "e_fs_ev": float(e_fs),
        "e_sep_prod_ev": float(e_tioh + e_propene),
        "e_sep_react_ev": float(e_is),
        "fmax_is": float(fmax_is),
        "fmax_fs": float(fmax_fs),
        "valid_fs": bool(valid_fs),
        "fs_check": {
            "d_O_H_A": round(d_o_h, 3),
            "d_CC_A": round(d_cc, 3),
            "d_O_Ca_A": round(d_o_ca, 3),
        },
        "bond_probe": [
            ("breaking_Cb_H", c_beta, h_beta),
            ("forming_O_H", o_rxn, h_beta),
            ("cleaving_O_Ca", o_rxn, c_alpha),
            ("forming_C_C", c_alpha, c_beta),
        ],
        "reactive_indices": [ti_idx, o_rxn, c_alpha, c_beta, h_beta],
    }


def _build_tdmat_nh3_pair(calc: SevenNetCalculator) -> Dict[str, Any]:
    """Build adduct IS, transaminated FS, and separated species for TDMAT + NH3."""
    e_tdmat, sym_td, pos_td, _ = relax_mol_smiles(
        "CN(C)[Ti](N(C)C)(N(C)C)N(C)C", calc=calc, fmax=0.03, steps=200
    )
    e_nh3, sym_nh3, pos_nh3, _ = relax_mol_smiles("N", calc=calc, fmax=0.03, steps=150)

    mol_td = embed_mol_3d("CN(C)[Ti](N(C)C)(N(C)C)N(C)C")
    ti_idx = next(a.GetIdx() for a in mol_td.GetAtoms() if a.GetSymbol() == "Ti")
    n_ligs = [a.GetIdx() for a in mol_td.GetAtomWithIdx(ti_idx).GetNeighbors()]

    # Approach NH3 along an open tetrahedral face opposite one Ti-N bond
    face_dir = -unit_vec(pos_td[n_ligs[0]] - pos_td[ti_idx])
    # Orient NH3 so N points toward Ti and hydrogens trail outward
    n_nh3_pos = pos_nh3[0]
    h_mean = np.mean(pos_nh3[1:], axis=0)
    nh3_axis = unit_vec(h_mean - n_nh3_pos)
    # Build orthonormal basis rotation from nh3_axis -> face_dir
    v_cross = np.cross(nh3_axis, face_dir)
    s_norm = float(np.linalg.norm(v_cross))
    if s_norm > 1e-8:
        k_mat = np.array(
            [
                [0.0, -v_cross[2], v_cross[1]],
                [v_cross[2], 0.0, -v_cross[0]],
                [-v_cross[1], v_cross[0], 0.0],
            ]
        )
        c_dot = float(np.dot(nh3_axis, face_dir))
        rot = np.eye(3) + k_mat + (k_mat @ k_mat) * (1.0 / (1.0 + c_dot + 1e-12))
    else:
        rot = np.eye(3)
    pos_nh3_oriented = (pos_nh3 - n_nh3_pos) @ rot.T + pos_td[ti_idx] + 2.40 * face_dir

    symbols = sym_td + sym_nh3
    pos_adduct_guess = np.vstack([pos_td, pos_nh3_oriented])
    e_is, pos_is, _, fmax_is = relax_atoms_sevenn(
        symbols=symbols, positions=pos_adduct_guess, calc=calc, fmax=0.03, steps=220
    )

    n_ammonia = len(sym_td)
    h_ammonia = [n_ammonia + 1, n_ammonia + 2, n_ammonia + 3]
    # Pick closest -NMe2 amide ligand to any NH3 proton
    best_pair = min(
        (
            (float(np.linalg.norm(pos_is[n_l] - pos_is[h_a])), n_l, h_a)
            for n_l in n_ligs
            for h_a in h_ammonia
        ),
        key=lambda x: x[0],
    )
    _, n_leave, h_transfer = best_pair
    leaving_nme2 = sorted(set(get_subtree_indices(mol_td, n_leave, blocked=ti_idx)))
    hnme2_all = leaving_nme2 + [h_transfer]
    spectators = sorted(set(range(len(sym_td))) - set(leaving_nme2))

    pos_fs_guess = pos_is.copy()
    leave_dir = unit_vec(pos_is[n_leave] - pos_is[ti_idx])
    pos_fs_guess[h_transfer] = pos_is[n_leave] + 1.03 * unit_vec(
        pos_is[n_ammonia] - pos_is[n_leave]
    )
    # Move incoming NH2 closer to Ti and push HNMe2 out
    nh2_indices = [i for i in [n_ammonia] + h_ammonia if i != h_transfer]
    nh2_shift = unit_vec(pos_is[ti_idx] - pos_is[n_ammonia]) * max(
        0.0, float(np.linalg.norm(pos_is[ti_idx] - pos_is[n_ammonia])) - 1.92
    )
    pos_fs_guess[nh2_indices] = pos_fs_guess[nh2_indices] + nh2_shift
    _displace_fragment(pos_fs_guess, hnme2_all, leave_dir, shift=1.35)

    e_fs, pos_fs_raw, _, fmax_fs = relax_atoms_sevenn(
        symbols=symbols, positions=pos_fs_guess, calc=calc, fmax=0.03, steps=240
    )
    pos_fs = kabsch_align(pos_fs_raw, pos_is, anchor_indices=spectators)

    pos_ts_seed = 0.5 * (pos_is + pos_fs)
    pos_ts_seed[h_transfer] = 0.5 * (pos_ts_seed[n_ammonia] + pos_ts_seed[n_leave])

    e_prod_ti, _, _, _ = relax_mol_smiles("CN(C)[Ti](N)(N(C)C)N(C)C", calc=calc)
    e_hnme2, _, _, _ = relax_mol_smiles("CNC", calc=calc)

    d_nleave_h = float(np.linalg.norm(pos_fs[n_leave] - pos_fs[h_transfer]))
    d_ti_nammonia = float(np.linalg.norm(pos_fs[ti_idx] - pos_fs[n_ammonia]))
    d_ti_nleave = float(np.linalg.norm(pos_fs[ti_idx] - pos_fs[n_leave]))
    valid_fs = d_nleave_h < 1.18 and d_ti_nammonia < 2.15 and d_ti_nleave > 2.55

    return {
        "symbols": symbols,
        "pos_is": pos_is,
        "pos_ts_seed": pos_ts_seed,
        "pos_fs": pos_fs,
        "e_is_ev": float(e_is),
        "e_fs_ev": float(e_fs),
        "e_sep_prod_ev": float(e_prod_ti + e_hnme2),
        "e_sep_react_ev": float(e_tdmat + e_nh3),
        "fmax_is": float(fmax_is),
        "fmax_fs": float(fmax_fs),
        "valid_fs": bool(valid_fs),
        "fs_check": {
            "d_Nleave_H_A": round(d_nleave_h, 3),
            "d_Ti_Nnh2_A": round(d_ti_nammonia, 3),
            "d_Ti_Nleave_A": round(d_ti_nleave, 3),
        },
        "bond_probe": [
            ("breaking_Nnh3_H", n_ammonia, h_transfer),
            ("forming_Nleave_H", n_leave, h_transfer),
            ("forming_Ti_Nnh2", ti_idx, n_ammonia),
            ("cleaving_Ti_Nleave", ti_idx, n_leave),
        ],
        "reactive_indices": [ti_idx, n_ammonia, h_transfer, n_leave],
    }


def _build_piano_stool_cpzr_coords() -> Tuple[
    List[str], np.ndarray, List[int], List[int], List[List[int]], List[List[List[int]]]
]:
    """Construct analytical eta5-CpZr(NMe2)3 three-legged piano-stool geometry.

    Physics/Algorithm: RDKit ETKDGv3/UFF treats Cp SMILES as eta1 and lacks Zr3
    typing, causing haptic ring collapse; analytical C3v-like placement initializes
    symmetrical eta5-Cp coordination (Zr-centroid 2.22 A, Zr-N 2.07 A).
    """
    symbols: List[str] = ["Zr"]
    coords: List[np.ndarray] = [np.array([0.0, 0.0, 0.0])]
    z_cp, r_c, r_h = 2.22, 1.21, 2.29  # units: A
    cp_c_idx: List[int] = []
    for k in range(5):
        ang = 2.0 * math.pi * k / 5.0
        cp_c_idx.append(len(symbols))
        symbols.append("C")
        coords.append(np.array([r_c * math.cos(ang), r_c * math.sin(ang), z_cp]))
        symbols.append("H")
        coords.append(np.array([r_h * math.cos(ang), r_h * math.sin(ang), z_cp + 0.05]))

    d_zr_n, d_n_c, d_c_h, tilt = 2.07, 1.46, 1.09, math.radians(108.0)  # units: A, rad
    n_indices: List[int] = []
    c_me_indices: List[List[int]] = []
    h_me_indices: List[List[List[int]]] = []
    for leg in range(3):
        phi = 2.0 * math.pi * leg / 3.0 + math.radians(15.0)
        u_radial = np.array([math.cos(phi), math.sin(phi), 0.0])
        u_tang = np.array([-math.sin(phi), math.cos(phi), 0.0])
        u_z = np.array([0.0, 0.0, 1.0])
        u_zn = math.sin(tilt) * u_radial + math.cos(tilt) * u_z
        p_n = d_zr_n * u_zn
        n_indices.append(len(symbols))
        symbols.append("N")
        coords.append(p_n)

        perp = unit_vec(np.cross(u_zn, u_tang))
        plane_1 = math.cos(math.radians(25.0)) * u_tang + math.sin(math.radians(25.0)) * perp
        c_pair: List[int] = []
        h_pair: List[List[int]] = []
        for sgn in (+1.0, -1.0):
            u_nc = (
                math.cos(math.radians(60.0)) * u_zn
                + sgn * math.sin(math.radians(60.0)) * plane_1
            )
            p_c = p_n + d_n_c * u_nc
            c_pair.append(len(symbols))
            symbols.append("C")
            coords.append(p_c)
            b1 = -u_nc
            ref = u_tang if abs(float(np.dot(b1, u_tang))) < 0.8 else u_z
            e1 = unit_vec(np.cross(b1, ref))
            e2 = unit_vec(np.cross(b1, e1))
            ch_list: List[int] = []
            for hk in range(3):
                ha = 2.0 * math.pi * hk / 3.0 + leg * 0.4
                u_ch = math.cos(math.radians(109.5)) * b1 + math.sin(
                    math.radians(109.5)
                ) * (math.cos(ha) * e1 + math.sin(ha) * e2)
                ch_list.append(len(symbols))
                symbols.append("H")
                coords.append(p_c + d_c_h * u_ch)
            h_pair.append(ch_list)
        c_me_indices.append(c_pair)
        h_me_indices.append(h_pair)

    return symbols, np.array(coords, dtype=float), cp_c_idx, n_indices, c_me_indices, h_me_indices


def _build_cpzr_nme2_betah_pair(calc: SevenNetCalculator) -> Dict[str, Any]:
    """Build IS, adduct FS, and separated products for CpZr(NMe2)3 -> CpZr(NMe2)(eta2-NMeCH2) + HNMe2."""
    symbols, pos0, cp_c, n_idx, c_me, h_me = _build_piano_stool_cpzr_coords()
    zr_idx = 0

    e_is, pos_is, _, fmax_is = relax_atoms_sevenn(
        symbols=symbols, positions=pos0, calc=calc, fmax=0.03, steps=220
    )

    n_donor, n_leave = n_idx[0], n_idx[1]
    best: Optional[Tuple[float, int, int]] = None
    for ci in range(2):
        c_i = c_me[0][ci]
        for hi in h_me[0][ci]:
            dist = float(np.linalg.norm(pos_is[hi] - pos_is[n_leave]))
            if best is None or dist < best[0]:
                best = (dist, c_i, hi)
    assert best is not None
    _, c_alpha, h_transfer = best

    leg1_idx = [n_leave, c_me[1][0], c_me[1][1]] + h_me[1][0] + h_me[1][1]
    frag_hnme2 = leg1_idx + [h_transfer]
    anchor_indices = [zr_idx, n_idx[2]] + cp_c

    u_out = unit_vec(pos_is[n_leave] - pos_is[zr_idx])
    u_zr_ca = unit_vec(pos_is[c_alpha] - pos_is[zr_idx])

    pos_fs_guess = pos_is.copy()
    pos_fs_guess[h_transfer] = pos_is[n_leave] + 1.02 * unit_vec(
        pos_is[c_alpha] - pos_is[n_leave]
    )
    pos_fs_guess[c_alpha] = pos_is[zr_idx] + 2.22 * u_zr_ca
    _displace_fragment(pos_fs_guess, frag_hnme2, u_out, shift=2.40)

    e_fs, pos_fs_raw, _, fmax_fs = relax_atoms_sevenn(
        symbols=symbols, positions=pos_fs_guess, calc=calc, fmax=0.03, steps=260
    )
    pos_fs = kabsch_align(pos_fs_raw, pos_is, anchor_indices=anchor_indices)

    # Separated products (20 A shift of HNMe2 along u_out to decouple Zr...N adduct binding)
    pos_sep_guess = pos_is.copy()
    pos_sep_guess[h_transfer] = pos_is[n_leave] + 1.02 * (-u_out)
    pos_sep_guess[c_alpha] = pos_is[zr_idx] + 2.22 * u_zr_ca
    _displace_fragment(pos_sep_guess, frag_hnme2, u_out, shift=15.0)
    e_sep_prod, _, _, _ = relax_atoms_sevenn(
        symbols=symbols, positions=pos_sep_guess, calc=calc, fmax=0.03, steps=240
    )

    # Seed concerted proton transfer between C_alpha and N_leave with partial Zr-N_leave stretch
    pos_ts_seed = pos_is + 0.45 * (pos_fs - pos_is)
    mid_cn = 0.5 * (pos_ts_seed[c_alpha] + pos_ts_seed[n_leave])
    outward_dir = unit_vec(mid_cn - pos_ts_seed[zr_idx])
    pos_ts_seed[h_transfer] = mid_cn + 0.15 * outward_dir

    d_nleave_h = float(np.linalg.norm(pos_fs[n_leave] - pos_fs[h_transfer]))
    d_zr_ca = float(np.linalg.norm(pos_fs[zr_idx] - pos_fs[c_alpha]))
    d_zr_nleave = float(np.linalg.norm(pos_fs[zr_idx] - pos_fs[n_leave]))
    valid_fs = d_nleave_h < 1.15 and d_zr_ca < 2.45 and d_zr_nleave > 2.28

    return {
        "symbols": symbols,
        "pos_is": pos_is,
        "pos_ts_seed": pos_ts_seed,
        "pos_fs": pos_fs,
        "e_is_ev": float(e_is),
        "e_fs_ev": float(e_fs),
        "e_sep_prod_ev": float(e_sep_prod),
        "e_sep_react_ev": float(e_is),
        "fmax_is": float(fmax_is),
        "fmax_fs": float(fmax_fs),
        "valid_fs": bool(valid_fs),
        "fs_check": {
            "d_Nleave_H_A": round(d_nleave_h, 3),
            "d_Zr_Ca_A": round(d_zr_ca, 3),
            "d_Zr_Nleave_A": round(d_zr_nleave, 3),
        },
        "bond_probe": [
            ("breaking_Ca_H", c_alpha, h_transfer),
            ("forming_Nleave_H", n_leave, h_transfer),
            ("forming_Zr_Ca", zr_idx, c_alpha),
            ("cleaving_Zr_Nleave", zr_idx, n_leave),
        ],
        "reactive_indices": [zr_idx, n_donor, c_alpha, h_transfer, n_leave],
    }


REACTION_BUILDERS: Dict[str, Callable[[SevenNetCalculator], Dict[str, Any]]] = {
    "HCDS_SiCl2_elim": lambda calc: _build_disilane_shift_pair(
        "Cl[Si](Cl)(Cl)[Si](Cl)(Cl)Cl", calc, "Cl", "Cl[Si](Cl)(Cl)Cl", "Cl[Si]Cl"
    ),
    "DCDS_SiHCl_elim": lambda calc: _build_disilane_shift_pair(
        "Cl[SiH2][SiH2]Cl", calc, "H", "Cl[SiH3]", "Cl[SiH]"
    ),
    "GaEt3_betaH_elim": _build_gaet3_pair,
    "TEOS_C2H4_elim": _build_teos_pair,
    "TTIP_acetone_elim": _build_ttip_acetone_pair,
    "TTIP_propene_elim": _build_ttip_propene_pair,
    "TDMAT_NH3_transam": _build_tdmat_nh3_pair,
    "CpZr_NMe2_betaH_elim": _build_cpzr_nme2_betah_pair,
}


def compute_core_vibrations(
    atoms_ts: Atoms,
    calc: SevenNetCalculator,
    reactive_indices: List[int],
    delta: float = 0.02,
) -> Dict[str, Any]:
    """Evaluate finite-difference Hessian eigenvalues restricted to reactive core atoms.

    Physics/Algorithm: Checks whether the climbing-image structure lies on a
    genuine saddle mode along the active bond-forming/breaking subspace.
    """
    ts_copy = atoms_ts.copy()
    ts_copy.calc = calc
    with tempfile.TemporaryDirectory() as tmpdir:
        vib_name = os.path.join(tmpdir, "vib")
        vib = Vibrations(
            ts_copy, indices=reactive_indices, name=vib_name, delta=delta
        )
        vib.run()
        freqs = vib.get_frequencies()

    imag_cm1: List[float] = []
    real_cm1: List[float] = []
    for f in freqs:
        if abs(f.imag) > CM1_IMAG_THRESHOLD:
            imag_cm1.append(round(float(abs(f.imag)), 1))
        elif abs(f.real) > CM1_IMAG_THRESHOLD:
            real_cm1.append(round(float(f.real), 1))
    imag_cm1.sort(reverse=True)
    return {
        "n_imag_modes_gt20cm1": len(imag_cm1),
        "imag_freqs_cm1": imag_cm1,
        "min_real_freq_cm1": min(real_cm1) if real_cm1 else None,
        "max_real_freq_cm1": max(real_cm1) if real_cm1 else None,
    }


NEB_METHOD = ("ASE improvedtangent NEB + CI-NEB (IDPP initial path, FIRE optimizer, "
              "energy-weighted springs)")


def energy_weighted_springs(energies: np.ndarray, k_min: float, k_max: float) -> List[float]:
    """Energy-weighted spring constants (Henkelman & Jonsson, JCP 113, 9978 (2000); ORCA NEB).

    Spring i joins images i and i+1 and uses E_i' = max(E_i, E_i+1). Springs above the higher
    endpoint stiffen linearly up to k_max at the highest image, so images gather near the TS.
    """
    e = np.asarray(energies, dtype=float)
    e_ref = max(e[0], e[-1])
    e_max = float(e.max())
    e_spring = np.maximum(e[:-1], e[1:])
    if e_max - e_ref < 1e-12:
        return [k_min] * len(e_spring)
    w = np.clip((e_spring - e_ref) / (e_max - e_ref), 0.0, 1.0)
    return [float(k) for k in k_min + (k_max - k_min) * w]


def initial_band(
    atoms_is: Atoms,
    atoms_fs: Atoms,
    n_intermediate: int,
    calc: Any,
    k_spring: float,
    atoms_seed: Optional[Atoms] = None,
) -> List[Atoms]:
    """Stage-1 start band IS, n_intermediate images, FS: linear interpolation, then IDPP.

    With a TS seed the band is built in two halves, IS -> seed and seed -> FS, and the seed sits at the
    middle image. ASE's idpp_interpolate optimizes from the current positions, so the images are first
    interpolated linearly (starting all of them on IS gives uneven, non-monotonic bands).
    """
    images: List[Atoms] = [atoms_is]
    for _ in range(n_intermediate):
        im = atoms_is.copy()
        im.calc = calc
        images.append(im)
    images.append(atoms_fs)

    if atoms_seed is not None:
        mid_idx = n_intermediate // 2 + 1
        left_band = [atoms_is.copy() for _ in range(mid_idx)] + [atoms_seed.copy()]
        right_band = [atoms_seed.copy()] + [
            atoms_seed.copy() for _ in range(n_intermediate - mid_idx)
        ] + [atoms_fs.copy()]
        for part in (left_band, right_band):
            part_neb = NEB(part, method="improvedtangent")
            part_neb.interpolate()
            idpp_interpolate(part_neb, traj=None, log=None, fmax=0.10, steps=120)
        for idx in range(1, mid_idx):
            images[idx].set_positions(left_band[idx].get_positions())
        images[mid_idx].set_positions(atoms_seed.get_positions())
        for offset in range(1, n_intermediate - mid_idx + 1):
            images[mid_idx + offset].set_positions(
                right_band[offset].get_positions()
            )
    else:
        start = NEB(images, k=k_spring, method="improvedtangent", allow_shared_calculator=True)
        start.interpolate()
        idpp_interpolate(start, traj=None, log=None, fmax=0.10, steps=150)
    return images


SEED_BREAK_SCALE: float = 1.3  # is_anchored seed: donor-X = 1.3 x its IS length
SEED_FORM_SCALE: float = 1.07  # is_anchored seed: acceptor-X = 1.07 x its FS length
SEED_RESTRAINT_K: float = 20.0  # units: eV/A^2


class BondRestraint:
    """Two-sided harmonic restraint 0.5 k (d - d0)^2 on atom pairs, as an ASE constraint (relaxations only)."""

    def __init__(self, pairs: List[Tuple[int, int, float]], k: float = SEED_RESTRAINT_K) -> None:
        self.pairs, self.k = pairs, k

    def adjust_positions(self, atoms: Atoms, new: np.ndarray) -> None:
        pass

    def get_removed_dof(self, atoms: Atoms) -> int:
        return 0

    def adjust_potential_energy(self, atoms: Atoms) -> float:
        p = atoms.positions
        return float(sum(0.5 * self.k * (np.linalg.norm(p[j] - p[i]) - d0) ** 2 for i, j, d0 in self.pairs))

    def adjust_forces(self, atoms: Atoms, forces: np.ndarray) -> None:
        p = atoms.positions
        for i, j, d0 in self.pairs:
            v = p[j] - p[i]
            d = np.linalg.norm(v)
            f = -self.k * (d - d0) * v / d
            forces[j] += f
            forces[i] -= f


def choose_ts_seed(pair: Dict[str, Any], calc: Any, n_intermediate: int,
                   k_spring: float) -> Tuple[Atoms, Dict[str, Any]]:
    """Stage-1 TS seed. bond_probe[0] / [1] are (donor, X) / (acceptor, X) of the transferring atom X.

    Candidates, each relaxed with the donor-X and acceptor-X distances restrained, everything else free:
      builder_relaxed: the builder's seed (keeps its fragment motion toward the FS), distances as in that seed;
      is_anchored: the IS with X moved to SEED_BREAK_SCALE x d_IS(donor-X), SEED_FORM_SCALE x d_FS(acceptor-X).
    The builder seeds alone sit 90-265 kcal/mol above the IS (omni). The candidate whose start band
    (initial_band) has the lower top is kept: neither wins for every reaction.
    """
    sym = pair["symbols"]
    (_, dn, x), (_, ac, _) = pair["bond_probe"][:2]
    d = lambda p, i, j: float(np.linalg.norm(p[i] - p[j]))  # noqa: E731
    sd, pis, pfs = pair["pos_ts_seed"], pair["pos_is"], pair["pos_fs"]
    starts = {
        "builder_relaxed": (sd, d(sd, dn, x), d(sd, ac, x)),
        "is_anchored": (pis, SEED_BREAK_SCALE * d(pis, dn, x), SEED_FORM_SCALE * d(pfs, ac, x)),
    }
    seeds: Dict[str, Atoms] = {}
    band_max: Dict[str, float] = {}
    for name, (p0, d_b, d_f) in starts.items():
        p = p0.copy()
        for _ in range(200):  # put X on the target distances before relaxing
            p[x] += 0.5 * ((d_b - d(p, x, dn)) * unit_vec(p[x] - p[dn]) + (d_f - d(p, x, ac)) * unit_vec(p[x] - p[ac]))
        at = Atoms(sym, positions=p, cell=[50.0, 50.0, 50.0], pbc=False)
        at.set_constraint(BondRestraint([(dn, x, d_b), (ac, x, d_f)]))
        at.calc = calc
        FIRE(at, maxstep=0.1, logfile=None).run(fmax=0.05, steps=800)
        at.set_constraint()
        seeds[name] = Atoms(sym, positions=at.get_positions(), cell=[50.0, 50.0, 50.0], pbc=False)
        band = initial_band(Atoms(sym, positions=pis), Atoms(sym, positions=pfs), n_intermediate, calc, k_spring,
                            seeds[name])
        e, _ = batch_eval(calc, sym, [im.get_positions() for im in band])
        band_max[name] = round((max(e) - pair["e_is_ev"]) * EV_TO_KCAL_MOL, 2)
    chosen = min(band_max, key=band_max.get)
    return seeds[chosen], {"chosen": chosen, "band_max_kcal_mol": band_max}


def run_single_ci_neb(
    spec: ReactionBenchmarkSpec,
    calc: SevenNetCalculator,
    n_intermediate: int = 9,
    k_spring: float = 0.10,
    k_spring_max: Optional[float] = 1.0,
    neb_steps: int = 300,
    cineb_steps: int = 400,
    neb_fmax: float = 0.15,
    cineb_fmax: float = 0.07,
    maxstep: float = 0.05,
    check_endpoints_only: bool = False,
    plateau_window: int = 50,
    plateau_tol_kcal: float = 0.1,
    plateau_fmax: float = 0.10,
) -> Dict[str, Any]:
    """Construct endpoints, run IDPP + NEB + CI-NEB, and diagnose transition state."""
    t0 = time.perf_counter()
    pair = REACTION_BUILDERS[spec.reaction_id](calc)
    symbols: List[str] = pair["symbols"]

    if check_endpoints_only:
        seed_bonds = {}
        if "pos_ts_seed" in pair:
            for label, a_i, b_j in pair["bond_probe"]:
                seed_bonds[label] = {
                    "IS_A": round(float(np.linalg.norm(pair["pos_is"][a_i] - pair["pos_is"][b_j])), 3),
                    "SEED_A": round(float(np.linalg.norm(pair["pos_ts_seed"][a_i] - pair["pos_ts_seed"][b_j])), 3),
                    "FS_A": round(float(np.linalg.norm(pair["pos_fs"][a_i] - pair["pos_fs"][b_j])), 3),
                }
        return {
            "reaction_id": spec.reaction_id,
            "valid_fs": pair["valid_fs"],
            "fs_check": pair["fs_check"],
            "fmax_is": pair["fmax_is"],
            "fmax_fs": pair["fmax_fs"],
            "de_adduct_kcal": round((pair["e_fs_ev"] - pair["e_is_ev"]) * EV_TO_KCAL_MOL, 2),
            "de_sep_kcal": round((pair["e_sep_prod_ev"] - pair["e_sep_react_ev"]) * EV_TO_KCAL_MOL, 2),
            "seed_bonds_A": seed_bonds,
            "wall_time_s": round(time.perf_counter() - t0, 2),
        }

    def _make_atoms(pos: np.ndarray, energy_ev: float) -> Atoms:
        at = Atoms(
            symbols=symbols,
            positions=pos.copy(),
            cell=[50.0, 50.0, 50.0],
            pbc=[False, False, False],
        )
        forces = np.zeros_like(pos)
        at.calc = SinglePointCalculator(at, energy=energy_ev, forces=forces)
        return at

    atoms_is = _make_atoms(pair["pos_is"], pair["e_is_ev"])
    atoms_fs = _make_atoms(pair["pos_fs"], pair["e_fs_ev"])

    atoms_seed, seed_info = (
        choose_ts_seed(pair, calc, n_intermediate, k_spring)
        if "pos_ts_seed" in pair and n_intermediate >= 3
        else (None, None)
    )
    images = initial_band(atoms_is, atoms_fs, n_intermediate, calc, k_spring, atoms_seed)
    neb = NEB(
        images,
        k=k_spring,
        climb=False,
        method="improvedtangent",
        allow_shared_calculator=True,
    )

    # The images share one calculator, so re-reading forces/energies would recompute every image:
    # evaluate each band geometry once (the images then keep single points).
    def _single_points(pos_list: List[np.ndarray]) -> Tuple[List[float], List[np.ndarray]]:
        e_list, f_list = [], []
        for pos in pos_list:
            at = _make_atoms(pos, 0.0)
            at.calc = calc
            e_list.append(float(at.get_potential_energy()))
            f_list.append(at.get_forces().copy())
        return e_list, f_list

    cache_band_forces(neb, _single_points, k_spring, k_spring_max)

    def _optimize_band(fmax: float, steps: int, use_plateau: bool) -> Tuple[int, str, float]:
        """FIRE on the band. Stops at fmax, or (plateau) when the barrier has moved by at most
        plateau_tol_kcal over the last plateau_window steps while the band fmax <= plateau_fmax."""
        opt = FIRE(neb, maxstep=maxstep, logfile=None)
        barrier_hist: List[float] = []
        reason = "max_steps"
        for _ in opt.irun(fmax=fmax, steps=steps):
            f_band = float(np.max(np.linalg.norm(neb.band_forces, axis=1)))
            e_img = neb.energies
            barrier_hist.append(float(max(e_img[1:-1]) - e_img[0]) * EV_TO_KCAL_MOL)  # units: kcal/mol
            if f_band <= fmax:
                reason = "fmax"
                break
            recent = barrier_hist[-plateau_window:]
            if (use_plateau and len(barrier_hist) > plateau_window and f_band <= plateau_fmax
                    and max(recent) - min(recent) <= plateau_tol_kcal):
                reason = "barrier_plateau"
                break
        return int(opt.nsteps), reason, barrier_hist[-1]

    # Plain NEB first so the band relaxes (removes the seed-image spike) before the climb
    nsteps_neb, stop_neb, ea_plain_kcal = _optimize_band(neb_fmax, neb_steps, use_plateau=False)

    neb.climb = True
    nsteps_ci, stop_ci, _ = _optimize_band(cineb_fmax, cineb_steps, use_plateau=True)

    # Read residual NEB forces and image energies cleanly
    neb_forces = neb.get_forces()
    final_neb_fmax = float(np.max(np.linalg.norm(neb_forces, axis=1)))
    energies_ev = [float(im.get_potential_energy()) for im in images]
    e_is_ev = energies_ev[0]
    e_fs_ev = energies_ev[-1]
    rel_kcal = [round((e - e_is_ev) * EV_TO_KCAL_MOL, 3) for e in energies_ev]

    ts_idx = int(np.argmax(energies_ev))
    ea_cineb_kcal = float((energies_ev[ts_idx] - e_is_ev) * EV_TO_KCAL_MOL)
    ea_from_sep_kcal = float(
        (energies_ev[ts_idx] - pair["e_sep_react_ev"]) * EV_TO_KCAL_MOL
    )
    de_adduct_kcal = float((e_fs_ev - e_is_ev) * EV_TO_KCAL_MOL)
    de_sep_kcal = float(
        (pair["e_sep_prod_ev"] - pair["e_sep_react_ev"]) * EV_TO_KCAL_MOL
    )

    pos_ts = images[ts_idx].get_positions()
    bond_lengths = {}
    for label, a_i, b_j in pair["bond_probe"]:
        bond_lengths[label] = {
            "IS_A": round(float(np.linalg.norm(pair["pos_is"][a_i] - pair["pos_is"][b_j])), 3),
            "TS_A": round(float(np.linalg.norm(pos_ts[a_i] - pos_ts[b_j])), 3),
            "FS_A": round(float(np.linalg.norm(pair["pos_fs"][a_i] - pair["pos_fs"][b_j])), 3),
        }

    # Extract full 7-image reaction-coordinate profile and 3D coordinates
    pos0_centroid = np.mean(images[0].get_positions(), axis=0)
    raw_positions = [im.get_positions() - pos0_centroid for im in images]
    cum_arc_A: List[float] = [0.0]
    for img_i in range(1, len(raw_positions)):
        step_dist = float(np.linalg.norm(raw_positions[img_i] - raw_positions[img_i - 1]))
        cum_arc_A.append(cum_arc_A[-1] + step_dist)
    total_arc_A = cum_arc_A[-1] if cum_arc_A[-1] > 1e-8 else 1.0

    band_images_payload: List[Dict[str, Any]] = []
    for img_i, pos_i in enumerate(raw_positions):
        step_bonds = {
            label: round(float(np.linalg.norm(pos_i[a_i] - pos_i[b_j])), 3)
            for label, a_i, b_j in pair["bond_probe"]
        }
        band_images_payload.append(
            {
                "index": img_i,
                "reaction_coord_A": round(cum_arc_A[img_i], 4),
                "reaction_coord_norm": round(cum_arc_A[img_i] / total_arc_A, 4),
                "energy_rel_kcal_mol": rel_kcal[img_i],
                "bond_lengths_A": step_bonds,
                "positions_A": np.round(pos_i, 4).tolist(),
            }
        )

    # Check true saddle-point vibrational signature on internal TS image
    if 0 < ts_idx < len(images) - 1:
        vib_diag = compute_core_vibrations(
            images[ts_idx], calc=calc, reactive_indices=pair["reactive_indices"]
        )
    else:
        vib_diag = {
            "n_imag_modes_gt20cm1": 0,
            "imag_freqs_cm1": [],
            "min_real_freq_cm1": None,
            "max_real_freq_cm1": None,
            "note": "Maximum occurred at endpoint rather than internal image",
        }

    elapsed_s = round(time.perf_counter() - t0, 2)
    signed_err = round(ea_cineb_kcal - spec.lit_ea_kcal_mol, 2)

    return {
        "spec": asdict(spec),
        "status": {
            "valid_fs_topology": pair["valid_fs"],
            "fs_check": pair["fs_check"],
            "fmax_is_ev_A": pair["fmax_is"],
            "fmax_fs_ev_A": pair["fmax_fs"],
            "nsteps_neb": nsteps_neb,
            "nsteps_cineb": nsteps_ci,
            "final_neb_fmax_ev_A": round(final_neb_fmax, 4),
            "converged_cineb": bool(final_neb_fmax <= cineb_fmax + 1e-6 or stop_ci == "barrier_plateau"),
            "stop_neb": stop_neb,
            "stop_cineb": stop_ci,
            "ea_plain_neb_kcal_mol": round(ea_plain_kcal, 2),
            "ts_seed": seed_info,
            "ts_image_index": ts_idx,
            "n_images_total": len(images),
            "wall_time_s": elapsed_s,
        },
        "energies_kcal_mol": {
            "lit_ea_kcal_mol": spec.lit_ea_kcal_mol,
            "sevenn_ea_cineb_kcal_mol": round(ea_cineb_kcal, 2),
            "sevenn_ea_vs_sep_react_kcal_mol": round(ea_from_sep_kcal, 2),
            "signed_error_ea_kcal_mol": signed_err,
            "abs_error_ea_kcal_mol": round(abs(signed_err), 2),
            "sevenn_delta_e_adduct_kcal_mol": round(de_adduct_kcal, 2),
            "sevenn_delta_e_sep_kcal_mol": round(de_sep_kcal, 2),
            "lit_delta_e_rxn_kcal_mol": spec.lit_delta_e_rxn_kcal_mol,
            "band_profile_rel_kcal_mol": rel_kcal,
        },
        "ts_diagnostics": {
            "bond_lengths_A": bond_lengths,
            "core_vibrations": vib_diag,
        },
        "band_trajectory": {
            "symbols": symbols,
            "reactive_indices": [int(idx) for idx in pair["reactive_indices"]],
            "bond_probe_pairs": [
                {"label": label, "i": int(a_i), "j": int(b_j)}
                for label, a_i, b_j in pair["bond_probe"]
            ],
            "total_arc_length_A": round(total_arc_A, 4),
            "images": band_images_payload,
        },
    }


# ---------------------------------------------------------------------------------------------
# Stage 2: path resolution (split the CI-NEB band at intermediates; Sella saddle + IRC per step)
# Stage 3: whole-path landscape (coarse EW-CI-NEB between consecutive minima of the resolved path)
# Ea of the reaction = highest point of the resolved path (an endothermic FS counts).
# ---------------------------------------------------------------------------------------------
GPU_MEM_FRACTION: float = 0.6  # cap the caching allocator; a full GPU spills to host memory on Windows
BATCH_MAX_ATOMS: int = 900  # atoms per batched model call
PATH_SAME_E_KCAL: float = 3.0  # units: kcal/mol; isomorphic minima closer than this are the same state
PATH_IMAG_MIN_CM1: float = 80.0  # units: cm^-1; chemical steps >= 100i, fragment rotations 50-75i
PATH_FLAT_KCAL: float = 1.0  # units: kcal/mol; band top at most this above its higher end = no barrier
PATH_MAX_JUMP_A: float = 1.0  # units: A; ... unless an atom moves more than this between two images
PATH_MAX_DEPTH: int = 4
LANDSCAPE_SPACING_A: float = 0.5  # units: A of 3N-vector arc length per image
LANDSCAPE_FMAX: float = 0.1  # units: eV/A; 0.3 is already met by the IDPP start band
PATH_METHOD = ("stage 2: segments split at intermediates (deep band minima, IRC ends that are new minima); per "
               "segment Sella saddle (Cartesian, band tangent) + batched FD Hessian (1 imaginary mode > 80 cm-1) + "
               "Sella IRC; stage 3: coarse EW-CI-NEB between consecutive minima (0.5 A spacing, fmax 0.1)")


def batch_eval(calc: SevenNetCalculator, symbols: List[str],
               pos_list: List[np.ndarray]) -> Tuple[List[float], List[np.ndarray]]:
    """Energies (eV) and forces (eV/A) of several geometries of one molecule in as few model calls as possible.

    The geometries sit on a compact 3D grid in a periodic box, further apart than the cutoff (per-geometry
    energy = sum of its atomic energies). sevenn's non-periodic graph builder would make the cell
    max|pos| * 5 * cutoff wide, which makes the neighbour list very slow for spread-out images.
    """
    nat = len(symbols)
    n_chunks = -(-len(pos_list) * nat // BATCH_MAX_ATOMS)
    per = -(-len(pos_list) // n_chunks)  # equal chunks: the same tensor shapes every step
    energies: List[float] = []
    forces: List[np.ndarray] = []
    for c0 in range(0, len(pos_list), per):
        chunk = pos_list[c0:c0 + per]
        side = int(np.ceil(len(chunk) ** (1.0 / 3.0)))
        ext = max(float(np.ptp(p, axis=0).max()) for p in chunk)
        step = ext + 2.0 * calc.cutoff + 2.0  # units: A; gap between periodic neighbours > cutoff
        pos = np.concatenate([p - p.min(axis=0) + 1.0 + step * np.array([k % side, (k // side) % side, k // side ** 2])
                              for k, p in enumerate(chunk)])
        at = Atoms(symbols=list(symbols) * len(chunk), positions=pos, cell=[step * side] * 3, pbc=True)
        at.calc = calc
        f_all = at.get_forces()
        e_atoms = calc.results["energies"]
        for k in range(len(chunk)):
            energies.append(float(np.sum(e_atoms[k * nat:(k + 1) * nat])))
            forces.append(f_all[k * nat:(k + 1) * nat].copy())
    return energies, forces


def _with_sp(atoms: Atoms, energy: float, forces: np.ndarray) -> Atoms:
    x = atoms.copy()
    x.calc = SinglePointCalculator(x, energy=energy, forces=forces)
    return x


def _sp_eval(atoms: Atoms, calc: SevenNetCalculator) -> Atoms:
    e, f = batch_eval(calc, atoms.get_chemical_symbols(), [atoms.get_positions()])
    return _with_sp(atoms, e[0], f[0])


def _relax(atoms: Atoms, calc: SevenNetCalculator, fmax: float = 0.05, steps: int = 2000) -> Atoms:
    x = atoms.copy()
    x.calc = calc
    FIRE(x, maxstep=0.1, logfile=None).run(fmax=fmax, steps=steps)
    return _with_sp(x, x.get_potential_energy(), x.get_forces())


def covalent_graph(atoms: Atoms):
    """Element-labelled bond graph (ASE natural cutoffs, mult 1.0)."""
    import networkx as nx
    from ase.neighborlist import NeighborList, natural_cutoffs

    nl = NeighborList(natural_cutoffs(atoms, mult=1.0), self_interaction=False, bothways=True)
    nl.update(atoms)
    g = nx.from_numpy_array(nl.get_connectivity_matrix().toarray())
    nx.set_node_attributes(g, dict(enumerate(atoms.get_chemical_symbols())), "el")
    return g


def same_state(a: Atoms, b: Atoms) -> bool:
    """Same chemical state: |dE| < PATH_SAME_E_KCAL and isomorphic covalent graphs (equivalent atoms may swap)."""
    import networkx as nx

    if abs(a.get_potential_energy() - b.get_potential_energy()) * EV_TO_KCAL_MOL >= PATH_SAME_E_KCAL:
        return False
    return nx.is_isomorphic(covalent_graph(a), covalent_graph(b), node_match=lambda u, v: u["el"] == v["el"])


def _kabsch_rotation(p: np.ndarray, q: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rotation R and centroids with (p - pc) @ R + qc ~ q (all atoms)."""
    pc, qc = p.mean(axis=0), q.mean(axis=0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    return u @ np.diag([1.0, 1.0, d]) @ vt, pc, qc


def _fit_positions(mobile: Atoms, ref: Atoms) -> np.ndarray:
    rot, pc, qc = _kabsch_rotation(mobile.get_positions(), ref.get_positions())
    return (mobile.get_positions() - pc) @ rot + qc


def _rmsd(a: Atoms, b: Atoms) -> float:
    return float(np.sqrt(np.mean(np.sum((_fit_positions(a, b) - b.get_positions()) ** 2, axis=1))))


def hessian_modes(atoms: Atoms, calc: SevenNetCalculator,
                  delta: float = 0.01) -> Tuple[np.ndarray, np.ndarray]:
    """Frequencies (cm^-1, imaginary negative) and Cartesian modes from a batched central-difference Hessian
    over all atoms (same result as ase.vibrations.Vibrations, one batched evaluation)."""
    from ase.units import _amu, _e

    sym = atoms.get_chemical_symbols()
    p0 = atoms.get_positions()
    n = len(atoms)
    geoms = []
    for i in range(n):
        for c in range(3):
            for s in (1.0, -1.0):
                p = p0.copy()
                p[i, c] += s * delta
                geoms.append(p)
    _, forces = batch_eval(calc, sym, geoms)
    hess = np.zeros((3 * n, 3 * n))
    for k in range(3 * n):
        hess[k] = -(forces[2 * k] - forces[2 * k + 1]).ravel() / (2.0 * delta)
    hess = 0.5 * (hess + hess.T)
    m = np.repeat(atoms.get_masses(), 3)
    w2, v = np.linalg.eigh(hess / np.sqrt(np.outer(m, m)))
    conv = 1e10 * np.sqrt(_e / _amu) / (2.0 * np.pi * 2.99792458e10)  # sqrt(eV/A^2/amu) -> cm^-1
    freqs = np.sign(w2) * np.sqrt(np.abs(w2)) * conv
    modes = (v / np.sqrt(m)[:, None]).T.reshape(-1, n, 3)
    return freqs, modes


def _resample(pos_list: List[np.ndarray], n_int: int) -> List[np.ndarray]:
    """n_int positions evenly spaced (3N-vector arc length) along the piecewise-linear path pos_list."""
    p = np.array(pos_list)
    seg = np.linalg.norm((p[1:] - p[:-1]).reshape(len(p) - 1, -1), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    out = []
    for t in np.linspace(0.0, s[-1], n_int + 2)[1:-1]:
        k = min(int(np.searchsorted(s, t, side="right")) - 1, len(p) - 2)
        out.append(p[k] + (t - s[k]) / seg[k] * (p[k + 1] - p[k]))
    return out


def _arc_length(images: List[Atoms]) -> np.ndarray:
    p = np.array([im.get_positions() for im in images])
    return np.concatenate([[0.0], np.cumsum(np.linalg.norm((p[1:] - p[:-1]).reshape(len(p) - 1, -1), axis=1))])


def cache_band_forces(neb: NEB, evaluate: Callable[[List[np.ndarray]], Tuple[List[float], List[np.ndarray]]],
                      k_min: float, k_max: Optional[float]) -> None:
    """Make ``neb.get_forces`` evaluate the moving images once per band geometry.

    ASE optimizers ask for the gradient three times per step (step, log, convergence), twice at unchanged
    positions. ``evaluate(positions)`` returns the energies (eV) and forces of the moving images; the images
    keep them as single points. With ``k_max``, energy-weighted springs are set from the current energies
    before the NEB forces. The last band force array is kept in ``neb.band_forces``.
    """
    images = neb.images
    plain_get_forces = neb.get_forces
    done: Dict[str, Any] = {}

    def get_forces(*args, **kwargs):
        geom = np.concatenate([im.get_positions() for im in images]).tobytes()
        if done.get("geom") != geom:
            e_list, f_list = evaluate([im.get_positions() for im in images[1:-1]])
            for im, e, f in zip(images[1:-1], e_list, f_list):
                im.calc = SinglePointCalculator(im, energy=e, forces=f)
            if k_max is not None:
                e_all = [images[0].get_potential_energy(), *e_list, images[-1].get_potential_energy()]
                neb.k = energy_weighted_springs(e_all, k_min, k_max)
            done["geom"], done["climb"] = geom, None
        if done["climb"] != neb.climb:  # the climbing image changes the forces at unchanged positions
            neb.band_forces = plain_get_forces(*args, **kwargs)
            done["climb"] = neb.climb
        return neb.band_forces

    neb.get_forces = get_forces


def make_batched_neb(images: List[Atoms], calc: SevenNetCalculator, k_min: float, k_max: float) -> NEB:
    """improvedtangent NEB (end images need energies) whose moving images are evaluated in one batched call
    per band geometry; energy-weighted springs follow the current energies. The last band force array is
    kept in ``neb.band_forces``."""
    sym = images[0].get_chemical_symbols()
    neb = NEB(images, k=k_min, climb=False, method="improvedtangent", allow_shared_calculator=True)
    cache_band_forces(neb, lambda pos_list: batch_eval(calc, sym, pos_list), k_min, k_max)
    return neb


def optimize_batched_neb(neb: NEB, fmax: float, steps: int, maxstep: float = 0.05,
                         plateau: Optional[Tuple[int, float, float]] = None) -> Dict[str, Any]:
    """FIRE on a make_batched_neb band. Stops at fmax, or (plateau = (window, tol_kcal, plateau_fmax)) when the
    barrier moved by at most tol_kcal over the last window steps while the band fmax <= plateau_fmax."""
    hist: List[float] = []
    reason, f_band = "max_steps", float("nan")
    for _ in FIRE(neb, maxstep=maxstep, logfile=None).irun(fmax=fmax, steps=steps):
        f_band = float(np.max(np.linalg.norm(neb.band_forces, axis=1)))
        e = neb.energies
        hist.append(float(max(e[1:-1]) - e[0]) * EV_TO_KCAL_MOL)
        if f_band <= fmax:
            reason = "fmax"
            break
        if plateau is not None:
            window, tol, p_fmax = plateau
            recent = hist[-window:]
            if neb.climb and len(hist) > window and f_band <= p_fmax and max(recent) - min(recent) <= tol:
                reason = "barrier_plateau"
                break
    return {"steps": len(hist), "stop": reason, "fmax": round(f_band, 3)}


def match_atoms(mobile: Atoms, ref: Atoms, rounds: int = 3) -> Tuple[Atoms, np.ndarray]:
    """Copy of `mobile` with equal-element atoms renumbered (Hungarian assignment after Kabsch fit) to sit
    closest to `ref`, rejected if more covalent bonds then differ from `ref`. Returns (atoms, perm).

    A path minimum can be the IRC end of a saddle with equivalent atoms swapped (same_state allows it);
    interpolating to the unswapped copy drags atoms across the molecule. Nearest-atom matching alone
    scrambles H atoms between carbons when the structures differ by large rotations.
    """
    from scipy.optimize import linear_sum_assignment

    sym = np.array(mobile.get_chemical_symbols())
    perm = np.arange(len(mobile))
    q = ref.get_positions()
    for _ in range(rounds):
        x = mobile[perm]
        rot, pc, qc = _kabsch_rotation(x.get_positions(), q)
        p = (x.get_positions() - pc) @ rot + qc
        new = perm.copy()
        for el in set(sym):
            idx = np.where(sym == el)[0]
            cost = np.linalg.norm(p[idx][:, None, :] - q[idx][None, :, :], axis=2) ** 2
            r, c = linear_sum_assignment(cost)
            new[idx[c]] = perm[idx[r]]
        if np.array_equal(new, perm):
            break
        perm = new

    def n_changes(at: Atoms) -> int:
        edges = lambda g: {frozenset(e) for e in g.edges()}
        return len(edges(covalent_graph(at)) ^ edges(covalent_graph(ref)))

    out = mobile[perm]
    if n_changes(out) > n_changes(mobile):
        out, perm = mobile.copy(), np.arange(len(mobile))
    if mobile.calc is not None:
        out.calc = SinglePointCalculator(out, energy=mobile.get_potential_energy(), forces=mobile.get_forces()[perm])
    return out, perm


class PathResolver:
    """Stage 2 for one reaction: resolve(A, B) splits the path between minima A and B until every segment is
    one elementary step.

    1. band A -> B: the stage-1 CI-NEB band for IS -> FS, otherwise a new EW-CI-NEB (stage-1 settings) from
       the pieces of the parent band, or IDPP.
    2. band top <= PATH_FLAT_KCAL above the higher end and no atom jump > PATH_MAX_JUMP_A: barrierless.
       A deep interior band minimum is relaxed and becomes a split point (or, if it is A or B again, the
       band's detour is cut off and the kept part restarts from IDPP).
    3. Sella saddle search (band top and its midpoints, then the segments with the largest atom jumps);
       candidates need exactly one imaginary mode > PATH_IMAG_MIN_CM1.
    4. Sella IRC both ways, ends relaxed. The first candidate whose IRC converges, whose ends relax and that
       can be placed is used: an end that is not A or B is a new intermediate (recursion); a saddle between
       two copies of A (or of B) with equivalent atoms swapped is dropped and its far end resolved.
    No usable saddle: the band top stays as the barrier estimate ("band_max").
    """

    def __init__(self, calc: SevenNetCalculator, n_intermediate: int = 9, k_spring: float = 0.10,
                 k_spring_max: float = 1.0, maxstep: float = 0.05) -> None:
        self.calc = calc
        self.n_int = n_intermediate
        self.k_min, self.k_max, self.maxstep = k_spring, k_spring_max, maxstep
        self.segments: List[Dict[str, Any]] = []
        self.e_is = 0.0

    def rel(self, atoms: Atoms) -> float:
        return round((atoms.get_potential_energy() - self.e_is) * EV_TO_KCAL_MOL, 2)

    def band(self, a: Atoms, b: Atoms, init: Optional[List[np.ndarray]]) -> Tuple[List[Atoms], Dict[str, Any]]:
        if init is None:
            b_fit = b.copy()
            b_fit.set_positions(_fit_positions(b, a))
            b_end = _sp_eval(b_fit, self.calc)  # forces in the rotated frame
        else:
            b_end = b.copy()
            b_end.calc = SinglePointCalculator(b_end, energy=b.get_potential_energy(), forces=b.get_forces())
        a_end = a.copy()
        a_end.calc = SinglePointCalculator(a_end, energy=a.get_potential_energy(), forces=a.get_forces())
        images = [a_end] + [a.copy() for _ in range(self.n_int)] + [b_end]
        if init is None:  # linear start first: IDPP from images that all sit on A can wander off
            start = NEB(images, method="improvedtangent")
            start.interpolate()
            idpp_interpolate(start, traj=None, log=None, fmax=0.10, steps=150)
        else:
            path = [a.get_positions()] + list(init[1:-1]) + [b.get_positions()]
            for im, q in zip(images[1:-1], _resample(path, self.n_int)):
                im.set_positions(q)
        neb = make_batched_neb(images, self.calc, self.k_min, self.k_max)
        info = {"neb": optimize_batched_neb(neb, 0.15, 300, self.maxstep)}
        neb.climb = True
        info["ci"] = optimize_batched_neb(neb, 0.07, 400, self.maxstep, plateau=(50, 0.1, 0.10))
        neb.get_forces()  # image energies/forces of the final positions
        return images, info

    def saddles(self, band: List[Atoms], a: Atoms, tries: List[Dict[str, Any]]):
        """Yield (saddle, freqs) from Sella runs started at the band top and its midpoints, then inside the
        segments with the largest atom jumps: converged, exactly one imaginary mode > PATH_IMAG_MIN_CM1, and not
        a repeat of an earlier one. Every run is logged in `tries`."""
        from sella import Sella

        e = np.array([im.get_potential_energy() for im in band])
        p = [im.get_positions() for im in band]
        interior_max = [i for i in range(1, len(e) - 1) if e[i] > e[i - 1] and e[i] > e[i + 1]]
        starts = []
        if interior_max:
            i = max(interior_max, key=lambda j: e[j])
            tan = (p[i + 1] - p[i - 1]).ravel()
            starts += [("top", p[i], tan), ("mid_left", 0.5 * (p[i - 1] + p[i]), tan),
                       ("mid_right", 0.5 * (p[i] + p[i + 1]), tan)]
        jumps = [float(np.max(np.linalg.norm(p[k + 1] - p[k], axis=1))) for k in range(len(p) - 1)]
        for r, k in enumerate(sorted(range(len(jumps)), key=lambda j: -jumps[j])[:3]):
            tan = (p[k + 1] - p[k]).ravel()
            for frac in ((0.5, 0.33, 0.67) if r == 0 else (0.5,)):
                starts.append((f"seg{k}_{frac}", (1 - frac) * p[k] + frac * p[k + 1], tan))
        found: List[Atoms] = []
        for label, pos, tan in starts:
            ts = band[0].copy()
            ts.set_positions(pos)
            ts.calc = self.calc
            opt = Sella(ts, order=1, internal=False, logfile=None)
            opt.pes.v0 = tan @ opt.pes.get_Ufree()
            conv = bool(opt.run(fmax=0.03, steps=500))
            freqs, modes = hessian_modes(ts, self.calc)
            n_imag = int(np.sum(freqs < -PATH_IMAG_MIN_CM1))
            tries.append({"start": label, "converged": conv, "steps": int(opt.nsteps),
                          "dE_from_A_kcal_mol": round((ts.get_potential_energy() - a.get_potential_energy()) * EV_TO_KCAL_MOL, 2),
                          "imag_cm1": [round(float(f), 1) for f in freqs[freqs < -PATH_IMAG_MIN_CM1]]})
            if not (conv and n_imag == 1):
                continue
            ts = _with_sp(ts, ts.get_potential_energy(), ts.get_forces())
            if any(abs(ts.get_potential_energy() - x.get_potential_energy()) * EV_TO_KCAL_MOL < 0.05
                   and _rmsd(ts, x) < 0.1 for x in found):
                tries[-1]["repeat"] = True
                continue
            found.append(ts)
            yield ts, freqs

    def irc_ends(self, ts: Atoms) -> Tuple[List[Atoms], List[str]]:
        """Relaxed ends of a Sella IRC in both directions, and how each IRC ran: "dx0.1", "dx0.05" (after an
        inner-loop convergence failure), or "dx0.05_keep_going" (failed again; not a trustworthy IRC)."""
        import warnings

        from sella import IRC
        from sella.optimize.irc import IRCInnerLoopConvergenceFailure

        ends, how = [], []
        for direction in ("forward", "reverse"):
            for dx, keep_going in ((0.1, False), (0.05, False), (0.05, True)):
                x = ts.copy()
                x.calc = self.calc
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        IRC(x, logfile=None, dx=dx, eta=1e-4, gamma=0.1, keep_going=keep_going).run(
                            fmax=0.05, steps=600, direction=direction)
                except IRCInnerLoopConvergenceFailure:
                    continue
                how.append(f"dx{dx}" + ("_keep_going" if keep_going else ""))
                break
            ends.append(_relax(x, self.calc))
        return ends, how

    def _pt(self, kind: str, atoms: Atoms, tag: str, **extra: Any) -> Dict[str, Any]:
        return {"type": kind, "atoms": atoms, "segment": tag, **extra}

    def resolve(self, a: Atoms, b: Atoms, depth: int, band: Optional[List[Atoms]] = None, tag: str = "0",
                init: Optional[List[np.ndarray]] = None) -> List[Dict[str, Any]]:
        """Ordered path points after A (saddles / band tops and minima), ending with B."""
        seg: Dict[str, Any] = {"tag": tag}
        if band is None:
            band, seg["neb"] = self.band(a, b, init)
        e_band = [self.rel(im) for im in band]
        seg["band_rel_kcal_mol"] = e_band
        self.segments.append(seg)
        top = int(np.argmax(e_band[1:-1])) + 1
        flat = e_band[top] <= max(e_band[0], e_band[-1]) + PATH_FLAT_KCAL
        jump = max(float(np.max(np.linalg.norm(band[k + 1].get_positions() - band[k].get_positions(), axis=1)))
                   for k in range(len(band) - 1))
        seg["max_atom_jump_A"] = round(jump, 2)
        end_b = [self._pt("min", b, tag)]

        def barrierless() -> List[Dict[str, Any]]:
            seg["kind"] = "barrierless"
            over = [self._pt("band_max_flat", band[top], tag)] if e_band[top] > max(e_band[0], e_band[-1]) else []
            return over + end_b

        if flat and jump <= PATH_MAX_JUMP_A:
            return barrierless()
        if depth < PATH_MAX_DEPTH:
            for i in range(1, len(e_band) - 1):
                if not (e_band[i] < e_band[i - 1] and e_band[i] < e_band[i + 1]):
                    continue
                if min(max(e_band[:i]), max(e_band[i + 1:])) - e_band[i] < PATH_SAME_E_KCAL:
                    continue
                m = _relax(band[i], self.calc)
                left = [im.get_positions() for im in band[:i + 1]]
                right = [im.get_positions() for im in band[i:]]
                # a copy of A or B (equivalent atoms may be swapped): the kept part restarts from IDPP, since
                # the cut band can carry the swap (HCDS: Cl exchange over 52 kcal/mol to reach B's labels)
                if same_state(m, a):
                    seg["kind"] = f"band returns to A at image {i}: restart from there"
                    return self.resolve(m, b, depth + 1, tag=tag + "r")
                if same_state(m, b):
                    seg["kind"] = f"band reaches B at image {i}"
                    return self.resolve(a, m, depth + 1, tag=tag + "r")[:-1] + end_b
                seg["kind"] = f"split at band minimum {i}"
                return (self.resolve(a, m, depth + 1, tag=tag + "a", init=left)
                        + self.resolve(m, b, depth + 1, tag=tag + "b", init=right))
        seg["sella"], seg["rejected_saddles"] = [], []
        for ts, freqs in self.saddles(band, a, seg["sella"]):
            # a saddle is used only if its IRC is trustworthy, both ends relax, and it can be placed on A -> B
            imag = round(float(np.min(freqs)), 1)
            (e1, e2), runs = self.irc_ends(ts)
            f_end = max(float(np.max(np.linalg.norm(x.get_forces(), axis=1))) for x in (e1, e2))
            why = ("IRC inner loop did not converge" if any(r.endswith("keep_going") for r in runs) else
                   f"IRC end not relaxed (fmax {f_end:.2f})" if f_end > 0.1 else None)
            if why is None:
                if same_state(e1, a) or same_state(e2, b) or (
                        not same_state(e2, a) and _rmsd(e1, a) + _rmsd(e2, b) <= _rmsd(e2, a) + _rmsd(e1, b)):
                    ea_end, eb_end = e1, e2
                else:
                    ea_end, eb_end = e2, e1
                a_ok, b_ok = same_state(ea_end, a), same_state(eb_end, b)
                degenerate = not (a_ok and b_ok) and same_state(ea_end, eb_end)
                if degenerate and not ((a_ok or b_ok) and depth < PATH_MAX_DEPTH):
                    why = "IRC ends are the same state, neither A nor B"
            if why is not None:
                seg["rejected_saddles"].append({"rel_kcal_mol": self.rel(ts), "imag_cm1": imag, "irc_runs": runs,
                                                "reason": why})
                continue
            seg.update({"ts_rel_kcal_mol": self.rel(ts), "imag_cm1": imag, "irc_runs": runs,
                        "irc_a_side_rel_kcal_mol": self.rel(ea_end), "irc_b_side_rel_kcal_mol": self.rel(eb_end),
                        "irc_a_is_A": a_ok, "irc_b_is_B": b_ok})
            if degenerate and b_ok:
                seg["kind"] = "degenerate saddle between two copies of B: resolve A -> its A-side end"
                return self.resolve(a, ea_end, depth + 1, tag=tag + "a")[:-1] + end_b
            if degenerate:
                seg["kind"] = "degenerate saddle between two copies of A: resolve its far end -> B"
                return self.resolve(eb_end, b, depth + 1, tag=tag + "b")
            break
        else:  # no usable saddle
            if flat:
                return barrierless()
            seg["kind"] = "unresolved (band top, no usable saddle)"
            return [self._pt("band_max", band[top], tag)] + end_b
        seg["kind"] = "elementary" if (a_ok and b_ok) else "split"
        out: List[Dict[str, Any]] = []
        if not a_ok:
            out += (self.resolve(a, ea_end, depth + 1, tag=tag + "a") if depth < PATH_MAX_DEPTH
                    else [self._pt("min_unresolved_gap_before", ea_end, tag)])
        out.append(self._pt("ts", ts, tag, imag_cm1=imag))
        if b_ok:
            return out + end_b
        out.append(self._pt("min", eb_end, tag))
        return out + (self.resolve(eb_end, b, depth + 1, tag=tag + "b") if depth < PATH_MAX_DEPTH
                      else [self._pt("min_unresolved_gap_after", b, tag)])


def _start_band(points: List[Atoms], spacing: float) -> Tuple[List[Atoms], int]:
    """Images A -> X... -> B through the given points, IDPP per leg, ~one image per `spacing` A. The end minima
    are renumbered onto their neighbouring point (match_atoms). Returns (images, number of renumbered atoms)."""
    pts = list(points)
    moved = 0
    if len(pts) > 2:
        pts[0], perm = match_atoms(pts[0], pts[1])
        moved += int(np.sum(perm != np.arange(len(perm))))
    pts[-1], perm = match_atoms(pts[-1], pts[-2])
    moved += int(np.sum(perm != np.arange(len(perm))))
    legs = [pts[0].copy()]
    for q in pts[1:]:
        q = q.copy()
        q.set_positions(_fit_positions(q, legs[-1]))
        legs.append(q)
    images = [legs[0]]
    for a, b in zip(legs[:-1], legs[1:]):
        n_seg = max(int(np.ceil(float(np.linalg.norm(b.get_positions() - a.get_positions())) / spacing)), 2)
        sub = [a.copy() for _ in range(n_seg)] + [b.copy()]
        neb = NEB(sub, method="improvedtangent")
        neb.interpolate()
        idpp_interpolate(neb, traj=None, log=None, fmax=0.10, steps=150)
        images += sub[1:]
    return images, moved


def landscape_neb(points: List[Atoms], calc: SevenNetCalculator, spacing: float = LANDSCAPE_SPACING_A,
                  fmax: float = LANDSCAPE_FMAX, k_spring: float = 0.10, k_spring_max: float = 1.0,
                  steps: int = 400) -> Tuple[List[Atoms], Dict[str, Any]]:
    """Stage 3 for one pair of consecutive minima: coarse EW-CI-NEB through the point(s) found between them."""
    images, moved = _start_band(points, spacing)
    sym = images[0].get_chemical_symbols()
    e_list, f_list = batch_eval(calc, sym, [images[0].get_positions(), images[-1].get_positions()])
    for im, e, f in zip((images[0], images[-1]), e_list, f_list):
        im.calc = SinglePointCalculator(im, energy=e, forces=f)
    neb = make_batched_neb(images, calc, k_spring, k_spring_max)
    info: Dict[str, Any] = {"renumbered_atoms": moved, "n_images": len(images),
                            "neb": optimize_batched_neb(neb, fmax, steps)}
    neb.climb = True
    info["ci"] = optimize_batched_neb(neb, fmax, steps)
    neb.get_forces()  # image energies/forces of the final positions
    return [_with_sp(im, im.get_potential_energy(), im.get_forces()) for im in images], info


def resolve_reaction_path(result: Dict[str, Any], calc: SevenNetCalculator, n_intermediate: int = 9,
                          k_spring: float = 0.10, k_spring_max: float = 1.0,
                          maxstep: float = 0.05) -> Tuple[Dict[str, Any], List[Atoms], List[Atoms]]:
    """Stages 2 and 3 for one stage-1 result (its stored CI-NEB band).

    Returns (path_resolution record, stationary-point frames, landscape band frames); the frames carry
    energies and forces and are renumbered and rotated onto their predecessor (for ase gui).
    """
    t0 = time.perf_counter()
    traj = result["band_trajectory"]
    sym = traj["symbols"]
    pos = [np.array(im["positions_A"]) for im in traj["images"]]
    e_list, f_list = batch_eval(calc, sym, pos)
    band = [_with_sp(Atoms(symbols=sym, positions=p), e, f) for p, e, f in zip(pos, e_list, f_list)]
    resolver = PathResolver(calc, n_intermediate, k_spring, k_spring_max, maxstep)
    resolver.e_is = band[0].get_potential_energy()
    points = [resolver._pt("min", band[0], "-")] + resolver.resolve(band[0], band[-1], 0, band=band)
    rel = [resolver.rel(pt["atoms"]) for pt in points]
    i_max = int(np.argmax(rel))

    landscape, land_frames = [], []
    mins = [i for i, pt in enumerate(points) if pt["type"].startswith("min")]
    for i, j in zip(mins[:-1], mins[1:]):
        frames, info = landscape_neb([pt["atoms"] for pt in points[i:j + 1]], calc, k_spring=k_spring,
                                     k_spring_max=k_spring_max)
        e_rel = [resolver.rel(im) for im in frames]
        landscape.append({"from_point": i, "to_point": j, **info,
                          "arc_A": [round(float(x), 3) for x in _arc_length(frames)], "rel_kcal_mol": e_rel})
        if land_frames:  # rotate the segment onto the previous one; the shared minimum is already there
            rot, pc, qc = _kabsch_rotation(frames[0].get_positions(), land_frames[-1].get_positions())
            frames = [_with_sp(_moved(im, rot, pc, qc), im.get_potential_energy(), im.get_forces() @ rot)
                      for im in frames][1:]
        land_frames += frames

    stat_frames = [points[0]["atoms"]]
    for pt in points[1:]:
        x, _ = match_atoms(pt["atoms"], stat_frames[-1])
        rot, pc, qc = _kabsch_rotation(x.get_positions(), stat_frames[-1].get_positions())
        stat_frames.append(_with_sp(_moved(x, rot, pc, qc), x.get_potential_energy(), x.get_forces() @ rot))

    record = {
        "ea_path_kcal_mol": rel[i_max],
        "ea_point_type": points[i_max]["type"],
        "ea_is_fs": i_max == len(points) - 1,
        "de_rxn_kcal_mol": rel[-1],
        "points": [{"type": pt["type"], "rel_kcal_mol": r, "segment": pt["segment"],
                    **({"imag_cm1": pt["imag_cm1"]} if "imag_cm1" in pt else {}),
                    "positions_A": np.round(pt["atoms"].get_positions(), 4).tolist()}
                   for pt, r in zip(points, rel)],
        "segments": resolver.segments,
        "landscape": landscape,
        "wall_time_s": round(time.perf_counter() - t0, 1),
    }
    return record, stat_frames, land_frames


def _moved(atoms: Atoms, rot: np.ndarray, pc: np.ndarray, qc: np.ndarray) -> Atoms:
    x = atoms.copy()
    x.set_positions((atoms.get_positions() - pc) @ rot + qc)
    return x


def attach_path_resolution(result: Dict[str, Any], record: Dict[str, Any]) -> None:
    """Store a stage-2/3 record in a stage-1 result and add the path-Ea error fields."""
    result["path_resolution"] = record
    en = result["energies_kcal_mol"]
    err = round(record["ea_path_kcal_mol"] - en["lit_ea_kcal_mol"], 2)
    en["sevenn_ea_path_kcal_mol"] = record["ea_path_kcal_mol"]
    en["signed_error_ea_path_kcal_mol"] = err
    en["abs_error_ea_path_kcal_mol"] = round(abs(err), 2)


def write_path_trajs(out_dir: str, reaction_id: str, stat_frames: List[Atoms], land_frames: List[Atoms]) -> None:
    """<reaction_id>_stationary.traj (resolved path points) and <reaction_id>_landscape.traj (stage-3 bands)."""
    os.makedirs(out_dir, exist_ok=True)
    for name, frames in (("stationary", stat_frames), ("landscape", land_frames)):
        with Trajectory(os.path.join(out_dir, f"{reaction_id}_{name}.traj"), "w") as tr:
            for at in frames:
                tr.write(at)


def plot_path_landscapes(results: List[Dict[str, Any]], out_png: str) -> None:
    """One panel per reaction: stage-3 bands on a joined arc-length axis; minima as black squares (IS / Int / FS)
    with a vertical line and a level tick, segment tops above both ends as red diamonds."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = [r for r in results if "path_resolution" in r]
    ncol = 4
    nrow = -(-len(rows) // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(18, 4.2 * nrow + 0.4), squeeze=False)
    for ax in axes.ravel()[len(rows):]:
        ax.axis("off")
    for ax, r in zip(axes.ravel(), rows):
        pr = r["path_resolution"]
        ax.set_title(r["spec"]["reaction_id"], fontsize=10)
        off, minima, tops, ys = 0.0, [], [], []
        for k, seg in enumerate(pr["landscape"]):
            s = [off + x for x in seg["arc_A"]]
            e = seg["rel_kcal_mol"]
            ax.plot(s, e, "-", color="#1a73e8", lw=1.6, marker="o", ms=3, zorder=3,
                    label=f"band (fmax {LANDSCAPE_FMAX})" if k == 0 else None)
            ys += e
            if k == 0:
                minima.append((s[0], e[0]))
            minima.append((s[-1], e[-1]))
            i = max(range(1, len(e) - 1), key=lambda j: e[j])
            if e[i] > max(e[0], e[-1]) + 0.5:
                via = [p for p in pr["points"][seg["from_point"] + 1:seg["to_point"]]]
                tops.append((s[i], e[i], via))
            off = s[-1]
        span = max(off, 1e-6)
        for n, (x, y) in enumerate(minima):
            name = "IS" if n == 0 else "FS" if n == len(minima) - 1 else f"Int{n}"
            ax.axvline(x, color="#9aa0a6", ls=":", lw=1.0, zorder=1)
            ax.hlines(y, x - 0.04 * span, x + 0.04 * span, color="#202124", lw=2.2, zorder=4)
            ax.plot([x], [y], "s", color="#202124", ms=7, zorder=5, label="minimum (IS / Int / FS)" if n == 0 else None)
            ax.annotate(f"{name}\n{y:.1f}", (x, y), textcoords="offset points", xytext=(0, -22), ha="center",
                        fontsize=7.5, fontweight="bold" if name.startswith("Int") else "normal")
        for m, (x, y, via) in enumerate(tops):
            txt = ", ".join(f"{'TS' if p['type'] == 'ts' else p['type']} {p['rel_kcal_mol']:.1f}" for p in via)
            ax.plot([x], [y], "D", color="#d93025", ms=7, zorder=5, label="band top (CI image)" if m == 0 else None)
            ha = "right" if (m == 0 and len(tops) > 1) else "left" if m > 0 else "center"
            ax.annotate(f"{y:.1f}\n({txt or 'no saddle search'})", (x, y), textcoords="offset points",
                        xytext=(0, 6), ha=ha, fontsize=7, color="#d93025")
        ax.set_xlabel("Cartesian arc length (A)", fontsize=8)
        ax.set_ylabel("E - E_IS (kcal/mol)", fontsize=8)
        ax.set_ylim(min(ys) - 9, max(ys) * 1.18 + 5)
        ax.grid(alpha=0.2)
    handles, labels = axes.ravel()[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9, frameon=False)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=110)
    plt.close(fig)


def run_path_resolution(results: List[Dict[str, Any]], calc: SevenNetCalculator, traj_dir: str,
                        n_intermediate: int = 9, k_spring: float = 0.10, k_spring_max: float = 1.0,
                        maxstep: float = 0.05) -> None:
    """Stages 2-3 for every result: attach the records and write the trajectories."""
    for res in results:
        rid = res["spec"]["reaction_id"]
        print(f"Resolving path of {rid} ...")
        record, stat_frames, land_frames = resolve_reaction_path(res, calc, n_intermediate, k_spring,
                                                                 k_spring_max, maxstep)
        attach_path_resolution(res, record)
        write_path_trajs(traj_dir, rid, stat_frames, land_frames)
        pts = ", ".join(f"{p['type']} {p['rel_kcal_mol']}" for p in record["points"])
        print(f"  Ea(path)={record['ea_path_kcal_mol']} ({record['ea_point_type']}) vs lit "
              f"{res['spec']['lit_ea_kcal_mol']}; {pts}; t={record['wall_time_s']}s")


def path_settings() -> Dict[str, Any]:
    return {"method": PATH_METHOD, "same_state_kcal_mol": PATH_SAME_E_KCAL, "imag_min_cm1": PATH_IMAG_MIN_CM1,
            "flat_kcal_mol": PATH_FLAT_KCAL, "max_atom_jump_A": PATH_MAX_JUMP_A, "max_depth": PATH_MAX_DEPTH,
            "sella_fmax_ev_A": 0.03, "irc": "sella.IRC dx 0.1, fmax 0.05, ends relaxed (FIRE fmax 0.05)",
            "landscape_spacing_A": LANDSCAPE_SPACING_A, "landscape_fmax_ev_A": LANDSCAPE_FMAX}


def summarize_results(results: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Compute aggregate benchmark error statistics and selectivity metrics."""
    abs_errs = [r["energies_kcal_mol"]["abs_error_ea_kcal_mol"] for r in results]
    signed_errs = [r["energies_kcal_mol"]["signed_error_ea_kcal_mol"] for r in results]
    converged_n = sum(1 for r in results if r["status"]["converged_cineb"])
    true_ts_n = sum(
        1
        for r in results
        if r["ts_diagnostics"]["core_vibrations"]["n_imag_modes_gt20cm1"] == 1
    )

    by_id = {r["spec"]["reaction_id"]: r for r in results}
    ttip_sel: Optional[Dict[str, Any]] = None
    if "TTIP_acetone_elim" in by_id and "TTIP_propene_elim" in by_id:
        ea_ace = by_id["TTIP_acetone_elim"]["energies_kcal_mol"][
            "sevenn_ea_cineb_kcal_mol"
        ]
        ea_pro = by_id["TTIP_propene_elim"]["energies_kcal_mol"][
            "sevenn_ea_cineb_kcal_mol"
        ]
        lit_diff = (
            by_id["TTIP_propene_elim"]["spec"]["lit_ea_kcal_mol"]
            - by_id["TTIP_acetone_elim"]["spec"]["lit_ea_kcal_mol"]
        )
        sevenn_diff = round(ea_pro - ea_ace, 2)
        ttip_sel = {
            "lit_delta_ea_propene_minus_acetone_kcal_mol": round(lit_diff, 2),
            "sevenn_delta_ea_propene_minus_acetone_kcal_mol": sevenn_diff,
            "correct_channel_order": bool(sevenn_diff > 0.0),
        }

    return {
        "n_reactions": len(results),
        "n_valid_fs_topology": sum(
            1 for r in results if r["status"]["valid_fs_topology"]
        ),
        "n_converged_cineb": converged_n,
        "n_exact_1_imag_core_ts": true_ts_n,
        "mae_ea_kcal_mol": round(float(np.mean(abs_errs)), 2) if abs_errs else None,
        "rmse_ea_kcal_mol": (
            round(float(np.sqrt(np.mean(np.square(signed_errs)))), 2)
            if signed_errs
            else None
        ),
        "bias_mean_signed_err_kcal_mol": (
            round(float(np.mean(signed_errs)), 2) if signed_errs else None
        ),
        "ttip_selectivity": ttip_sel,
        **_summarize_path(results),
    }


def _summarize_path(results: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Error statistics of the stage-2 path Ea (only when every result has a path_resolution record)."""
    if not results or not all("path_resolution" in r for r in results):
        return {}
    errs = [r["energies_kcal_mol"]["signed_error_ea_path_kcal_mol"] for r in results]
    by_id = {r["spec"]["reaction_id"]: r for r in results}
    sel = None
    if "TTIP_acetone_elim" in by_id and "TTIP_propene_elim" in by_id:
        diff = round(by_id["TTIP_propene_elim"]["energies_kcal_mol"]["sevenn_ea_path_kcal_mol"]
                     - by_id["TTIP_acetone_elim"]["energies_kcal_mol"]["sevenn_ea_path_kcal_mol"], 2)
        sel = {"sevenn_delta_ea_path_propene_minus_acetone_kcal_mol": diff, "correct_channel_order": bool(diff > 0.0)}
    points = [p for r in results for p in r["path_resolution"]["points"]]
    return {
        "mae_ea_path_kcal_mol": round(float(np.mean(np.abs(errs))), 2),
        "rmse_ea_path_kcal_mol": round(float(np.sqrt(np.mean(np.square(errs)))), 2),
        "bias_ea_path_kcal_mol": round(float(np.mean(errs)), 2),
        "n_path_saddles_irc_checked": sum(1 for p in points if p["type"] == "ts"),
        "n_path_band_tops_without_saddle": sum(1 for p in points if p["type"] == "band_max"),
        "n_ea_path_at_fs": sum(1 for r in results if r["path_resolution"]["ea_is_fs"]),
        "n_irc_keep_going": sum(1 for r in results for sg in r["path_resolution"].get("segments", [])
                                for how in sg.get("irc_runs", []) if how.endswith("keep_going")),
        "ttip_selectivity_path": sel,
    }


def cpzr_channel_b_de_sep(rxn: Dict[str, Any], calc: SevenNetCalculator, steps: int = 800) -> Tuple[float, Atoms]:
    """CpZr competing channel B: CpZr(NMe2)3 -> Zr(NMe2)2(eta2-N(Me)CH2) + C5H6, separated-product dE (kcal/mol).

    From the stored IS (band image 0): the H that channel A moves to N (bond probe breaking_Ca_H) goes endo onto
    the Cp carbon nearest C_alpha, C_alpha closes the metallaaziridine (Zr-C 2.22 A), and C5H6 is shifted 15 A
    away from Zr; the whole system is relaxed as one (as channel A's separated products). Returns (dE, products).
    """
    traj = rxn["band_trajectory"]
    sym = traj["symbols"]
    pos_is = np.array(traj["images"][0]["positions_A"])
    _, _, cp_c, _, _, _ = _build_piano_stool_cpzr_coords()
    probe = {p["label"]: p for p in traj["bond_probe_pairs"]}
    c_alpha, h_t = probe["breaking_Ca_H"]["i"], probe["breaking_Ca_H"]["j"]
    cp_h = [i for i, el in enumerate(sym) if el == "H" and min(np.linalg.norm(pos_is[i] - pos_is[c]) for c in cp_c) < 1.2]
    u = unit_vec(pos_is[cp_c].mean(axis=0) - pos_is[0])
    c_star = min(cp_c, key=lambda c: float(np.linalg.norm(pos_is[c] - pos_is[c_alpha])))
    guess = pos_is.copy()
    guess[h_t] = pos_is[c_star] - 1.10 * u
    guess[c_alpha] = pos_is[0] + 2.22 * unit_vec(pos_is[c_alpha] - pos_is[0])
    _displace_fragment(guess, cp_c + cp_h + [h_t], u, shift=15.0)
    e_is = _sp_eval(Atoms(sym, pos_is), calc).get_potential_energy()
    e_prod, pos_prod, _, _ = relax_atoms_sevenn(symbols=sym, positions=guess, calc=calc, fmax=0.03, steps=steps)
    return round((e_prod - e_is) * EV_TO_KCAL_MOL, 2), Atoms(sym, pos_prod)


def add_cpzr_channel_b(results: List[Dict[str, Any]], calc: SevenNetCalculator) -> None:
    """Store channel B dE_sep on the CpZr record (`energies_kcal_mol.sevenn_delta_e_sep_channel_b_kcal_mol`)."""
    for rxn in results:
        if rxn["spec"]["reaction_id"] == "CpZr_NMe2_betaH_elim":
            rxn["energies_kcal_mol"]["sevenn_delta_e_sep_channel_b_kcal_mol"] = cpzr_channel_b_de_sep(rxn, calc)[0]


def export_band_trajs(bench_path: str, out_dir: str, calc: SevenNetCalculator) -> Dict[str, float]:
    """Write each reaction's final band to <out_dir>/<reaction_id>.traj (IS ... FS).

    Every image carries the MLIP single-point energy and forces on the stored positions.
    Returns, per reaction, max |recomputed - stored| relative image energy in kcal/mol.
    """
    with open(bench_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    os.makedirs(out_dir, exist_ok=True)
    max_dev: Dict[str, float] = {}
    for rxn in data["reactions"]:
        band = rxn["band_trajectory"]
        energies_ev: List[float] = []
        with Trajectory(os.path.join(out_dir, f"{rxn['spec']['reaction_id']}.traj"), "w") as traj:
            for im in band["images"]:
                at = Atoms(symbols=band["symbols"], positions=im["positions_A"],
                           cell=[50.0, 50.0, 50.0], pbc=[False, False, False])
                at.calc = calc
                e_ev, f_ev_a = at.get_potential_energy(), at.get_forces()
                at.calc = SinglePointCalculator(at, energy=e_ev, forces=f_ev_a)
                traj.write(at)
                energies_ev.append(e_ev)
        rel_kcal = (np.array(energies_ev) - energies_ev[0]) * EV_TO_KCAL_MOL
        stored_kcal = np.array([im["energy_rel_kcal_mol"] for im in band["images"]])
        max_dev[rxn["spec"]["reaction_id"]] = float(np.max(np.abs(rel_kcal - stored_kcal)))
    return max_dev


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run the SevenNet CI-NEB decomposition benchmark (stage 1) and path resolution (stages 2-3) on DB precursors."
    )
    parser.add_argument(
        "--reactions",
        nargs="+",
        default=None,
        help="Optional subset of reaction_ids to run.",
    )
    parser.add_argument(
        "--images",
        type=int,
        default=9,
        help="Number of intermediate NEB images (default: 9, total 11).",
    )
    parser.add_argument(
        "--output",
        default=mlip.data_path("decomp_neb_benchmark.json"),
        help="Output JSON path.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="PyTorch intra-op CPU threads (default: 4).",
    )
    parser.add_argument(
        "--check-endpoints-only",
        action="store_true",
        help="Validate relaxed IS/FS/TS-seed endpoints and separated thermodynamics only.",
    )
    parser.add_argument(
        "--neb-steps",
        type=int,
        default=300,
        help="Max regular NEB optimization steps before climbing (default: 300; stops at fmax 0.15).",
    )
    parser.add_argument(
        "--cineb-steps",
        type=int,
        default=400,
        help="Max CI-NEB climbing steps (default: 400; stops at fmax 0.07 or on a barrier plateau).",
    )
    parser.add_argument(
        "--k-spring",
        type=float,
        default=0.10,
        help="NEB spring constant (eV/A^2, default: 0.10).",
    )
    parser.add_argument(
        "--k-spring-max",
        type=float,
        default=1.0,
        help="Energy-weighted springs: k rises from --k-spring to this value at the highest image (eV/A^2; default: 1.0).",
    )
    parser.add_argument(
        "--maxstep",
        type=float,
        default=0.05,
        help="FIRE optimizer maxstep (A, default: 0.05).",
    )
    parser.add_argument(
        "--merge-parts",
        nargs="+",
        default=None,
        help="Merge partial JSON outputs in canonical order and save to --output.",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Only verify existing output JSON schema without recomputing.",
    )
    parser.add_argument(
        "--export-traj",
        default=None,
        help="Write the bands stored in --output as ASE .traj files (with MLIP energies/forces) to this directory.",
    )
    parser.add_argument(
        "--channel-b",
        action="store_true",
        help="Compute the CpZr channel B (C5H6 loss) dE_sep on the bands stored in --output and update it.",
    )
    parser.add_argument(
        "--resolve-paths",
        action="store_true",
        help="Run only stages 2-3 (path resolution, landscape) on the CI-NEB bands stored in --output and update it.",
    )
    parser.add_argument(
        "--traj-dir",
        default=mlip.data_path("neb_traj"),
        help="Directory for the stage 2-3 trajectories and landscape.png (default: <mlip data>/neb_traj).",
    )
    args = parser.parse_args()

    if args.merge_parts:
        by_id: Dict[str, Any] = {}
        settings: Optional[Dict[str, Any]] = None
        method = NEB_METHOD
        for part_path in args.merge_parts:
            with open(part_path, "r", encoding="utf-8") as fh:
                part_data = json.load(fh)
            for rxn in part_data.get("reactions", []):
                by_id[rxn["spec"]["reaction_id"]] = rxn
            settings = part_data.get("settings", settings)
            method = part_data.get("method", method)
        ordered = [by_id[s.reaction_id] for s in BENCHMARK_SPECS if s.reaction_id in by_id]
        merged_payload = {
            "model": f"{mlip.label()} ({mlip.ACTIVE})",
            "method": method,
            "settings": settings,
            "summary": summarize_results(ordered),
            "reactions": ordered,
        }
        os.makedirs(os.path.dirname(args.output), exist_ok=True)
        with open(args.output, "w", encoding="utf-8") as fh:
            json.dump(merged_payload, fh, indent=2)
        print("Merged", len(ordered), "reactions into:", args.output)
        print(json.dumps(merged_payload["summary"], indent=2))
        return

    if args.verify_only:
        with open(args.output, "r", encoding="utf-8") as fh:
            saved = json.load(fh)
        print("Verified benchmark JSON:", args.output)
        print(json.dumps(saved["summary"], indent=2))
        return

    torch.set_num_threads(args.threads)
    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(GPU_MEM_FRACTION)
    calc = mlip.make_calculator()

    if args.export_traj:
        max_dev = export_band_trajs(args.output, args.export_traj, calc)
        for rxn_id, dev in max_dev.items():
            print(f"  {rxn_id}: max |dE_rel| recomputed vs stored = {dev:.3f} kcal/mol")
        print("Wrote", len(max_dev), "trajectories to:", args.export_traj)
        return

    if args.channel_b:
        with open(args.output, "r", encoding="utf-8") as fh:
            saved = json.load(fh)
        add_cpzr_channel_b(saved["reactions"], calc)
        with open(args.output, "w", encoding="utf-8") as fh:
            json.dump(saved, fh, indent=2)
        print("CpZr channel B dE_sep:", [r["energies_kcal_mol"].get("sevenn_delta_e_sep_channel_b_kcal_mol") for r in saved["reactions"]])
        return

    if args.resolve_paths:
        with open(args.output, "r", encoding="utf-8") as fh:
            saved = json.load(fh)
        todo = [r for r in saved["reactions"]
                if not args.reactions or r["spec"]["reaction_id"] in set(args.reactions)]
        st = saved["settings"]
        run_path_resolution(todo, calc, args.traj_dir, st["n_intermediate_images"], st["k_spring"],
                            st["k_spring_max"], st["maxstep_A"])
        plot_path_landscapes(saved["reactions"], os.path.join(args.traj_dir, "landscape.png"))
        saved["method"] = NEB_METHOD + "; " + PATH_METHOD
        saved["settings"]["path_resolution"] = path_settings()
        saved["summary"] = summarize_results(saved["reactions"])
        with open(args.output, "w", encoding="utf-8") as fh:
            json.dump(saved, fh, indent=2)
        print("Updated", args.output)
        print(json.dumps(saved["summary"], indent=2))
        return

    specs = BENCHMARK_SPECS
    if args.reactions:
        selected = set(args.reactions)
        specs = [s for s in BENCHMARK_SPECS if s.reaction_id in selected]

    if args.check_endpoints_only:
        ep_results = []
        for spec in specs:
            ep = run_single_ci_neb(
                spec=spec, calc=calc, n_intermediate=args.images, check_endpoints_only=True
            )
            ep_results.append(ep)
            print(
                f"{ep['reaction_id']}: valid_fs={ep['valid_fs']}, "
                f"dE_add={ep['de_adduct_kcal']} kcal/mol, "
                f"dE_sep={ep['de_sep_kcal']} kcal/mol, "
                f"fs_check={ep['fs_check']}, t={ep['wall_time_s']}s"
            )
        return

    results: List[Dict[str, Any]] = []
    for spec in specs:
        print(f"Running {spec.reaction_id} ({spec.reaction_equation}) ...")
        res = run_single_ci_neb(
            spec=spec,
            calc=calc,
            n_intermediate=args.images,
            k_spring=args.k_spring,
            k_spring_max=args.k_spring_max,
            neb_steps=args.neb_steps,
            cineb_steps=args.cineb_steps,
            maxstep=args.maxstep,
        )
        results.append(res)
        st = res["status"]
        en = res["energies_kcal_mol"]
        vb = res["ts_diagnostics"]["core_vibrations"]
        print(
            f"  [valid_fs={st['valid_fs_topology']}, conv={st['converged_cineb']}, "
            f"fmax={st['final_neb_fmax_ev_A']:.4f}] "
            f"Lit Ea={en['lit_ea_kcal_mol']:.2f} vs 7net={en['sevenn_ea_cineb_kcal_mol']:.2f} kcal/mol "
            f"(dE_sep={en['sevenn_delta_e_sep_kcal_mol']:.2f}), "
            f"n_imag={vb['n_imag_modes_gt20cm1']} {vb['imag_freqs_cm1']}, "
            f"t={st['wall_time_s']}s"
        )

    run_path_resolution(results, calc, args.traj_dir, args.images, args.k_spring, args.k_spring_max, args.maxstep)
    plot_path_landscapes(results, os.path.join(args.traj_dir, "landscape.png"))
    add_cpzr_channel_b(results, calc)

    payload = {
        "model": f"{mlip.label()} ({mlip.ACTIVE})",
        "method": NEB_METHOD + "; " + PATH_METHOD,
        "settings": {
            "n_intermediate_images": args.images, "k_spring": args.k_spring, "k_spring_max": args.k_spring_max, "maxstep_A": args.maxstep,
            "neb_steps": args.neb_steps, "neb_fmax_ev_A": 0.15,
            "cineb_steps": args.cineb_steps, "cineb_fmax_ev_A": 0.07,
            "plateau_rule": "CI-NEB also counts as converged when the barrier moves <= 0.1 kcal/mol "
                            "over 50 steps while band fmax <= 0.10 eV/A",
            "path_resolution": path_settings(),
        },
        "summary": summarize_results(results),
        "reactions": results,
    }
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print("\nSaved results to:", args.output)
    print(json.dumps(payload["summary"], indent=2))


if __name__ == "__main__":
    main()
