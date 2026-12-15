"""Regression tests for the 8 correctness fixes from the dev_sw code review.

Uses an ASE Lennard-Jones calculator in place of SevenNet so the 3D pipeline runs
in seconds; only control flow and bookkeeping are checked, not physical values.
"""

from __future__ import annotations

import math
import os
import sys
import types

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.lj import LennardJones

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH_DIR = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
if BENCH_DIR not in sys.path:
    sys.path.insert(0, BENCH_DIR)

import element_physics  # noqa: E402
import run_ligand_redistribution  # noqa: E402
import run_phase2_sevenn_features as p2  # noqa: E402
import mlip  # noqa: E402
import tmc_sa_scorer  # noqa: E402

PB_AMIDE = "C[Si](C)(C)N([Si](C)(C)C)[Pb]N([Si](C)(C)C)[Si](C)(C)C"
FERROCENE = "[Fe](C1C=CC=C1)C1C=CC=C1"
NA_TBUO = "[Na]OC(C)(C)C"


def _lj() -> LennardJones:
    return LennardJones(sigma=1.0, epsilon=0.01, rc=4.0, smooth=True)


class _FailBelowN(LennardJones):
    """LJ calculator that raises for any system smaller than ``n_min`` atoms (fragment relaxations)."""

    def __init__(self, n_min: int):
        super().__init__(sigma=1.0, epsilon=0.01, rc=4.0, smooth=True)
        self.n_min = n_min

    def calculate(self, atoms=None, properties=None, system_changes=None):
        if atoms is not None and len(atoms) < self.n_min:
            raise RuntimeError("simulated fragment failure")
        super().calculate(atoms, properties, system_changes)


# 1. Central atom of the 3D pipeline must match the intrinsic rule (no METAL_SET whitelist)
@pytest.mark.parametrize("smi,expected", [(PB_AMIDE, "Pb"), (FERROCENE, "Fe")])
def test_phase2_center_atom_is_intrinsic(smi, expected):
    out = p2.compute_precursor_physical_features(smi, _lj(), frag_cache={}, return_coords=True)
    assert out["center_atom"] == expected
    assert out["symbols"][out["center_idx"]] == expected


# 2. Elements missing from the stored isolated-atom energies must not fall back to -1.0 eV
def test_phase2_e_coh_uses_calculator_for_missing_elements():
    calc = _lj()
    out = p2.compute_precursor_physical_features(NA_TBUO, calc, frag_cache={})
    syms = out["symbols"]
    stored = mlip.element_refs()["isolated_atom_ev"]
    assert "Na" not in stored
    na = Atoms("Na", positions=[[0.0, 0.0, 0.0]], cell=[50.0] * 3, pbc=False)
    na.calc = _lj()
    e_na = float(na.get_potential_energy())  # LJ single atom: 0.0 eV
    e_iso = sum(e_na if s == "Na" else stored[s] for s in syms)
    expected = (e_iso - out["e_eq"]) / len(syms)
    assert out["e_coh"] == pytest.approx(expected, abs=2e-3)


# 3. permodel-prep must read eta1 coordinates in RDKit order even after --mode hapto
def test_eta1_pos_prefers_stored_eta1_reference():
    eta1 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
    eta5 = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    sp = {"e_sevenn_ev": -10.0, "pos": eta5, "hapticity_searched": True,
          "eta1_reference": {"e_sevenn_ev": -9.0, "pos": eta1}}
    assert run_ligand_redistribution._eta1_pos(sp) == eta1
    # never searched: stored pos is the eta1 minimum
    assert run_ligand_redistribution._eta1_pos({"e_sevenn_ev": -9.0, "pos": eta1}) == eta1
    # searched by an older run that kept eta1: energies equal, pos is still eta1
    sp_kept = {"e_sevenn_ev": -9.0, "pos": eta1, "hapticity_searched": True,
               "eta1_reference": {"e_sevenn_ev": -9.0}}
    assert run_ligand_redistribution._eta1_pos(sp_kept) == eta1
    # searched by an older run where eta5 won and eta1 coordinates were lost
    sp_lost = {"e_sevenn_ev": -10.0, "pos": eta5, "hapticity_searched": True,
               "eta1_reference": {"e_sevenn_ev": -9.0}}
    with pytest.raises(ValueError):
        run_ligand_redistribution._eta1_pos(sp_lost)


# 4. With 3 valid models a 2/3 majority must raise the consensus risk flag
def test_ensemble_three_models_majority_flags():
    res = tmc_sa_scorer.compute_ensemble_sapis_metrics(
        base_sa=2.0, vbur_val=60.0, v_min=44.0, is_coord_center=True,
        model_metrics={
            "A": {"bde_min": 12.0, "de_dimer": -30.0},
            "B": {"bde_min": 15.0, "de_dimer": -28.0},
            "C": {"bde_min": 80.0, "de_dimer": 1.0},
        },
    )
    assert "low_bde_thermal_risk" in res["phys_risk_flags"]
    assert "dimer_association_risk" in res["phys_risk_flags"]  # renamed upstream (13ea081)


def test_ensemble_two_models_still_require_both():
    res = tmc_sa_scorer.compute_ensemble_sapis_metrics(
        base_sa=2.0, vbur_val=60.0, v_min=44.0, is_coord_center=True,
        model_metrics={"A": {"bde_min": 12.0}, "B": {"bde_min": 80.0}},
    )
    assert "low_bde_thermal_risk" not in res["phys_risk_flags"]


# 5. Failed ligand scoring must not return the best possible score 1.0
def test_ligand_sa_scoring_failure_falls_back_to_sa_val(monkeypatch):
    def _boom(_mol):
        raise RuntimeError("scorer failure")

    monkeypatch.setattr(tmc_sa_scorer.sascorer, "calculateScore", _boom)
    assert tmc_sa_scorer.compute_ligand_sa("CCO[Ti](OCC)(OCC)OCC", 2.5, 9.9, br_scorer=None) == 2.5


def test_ligand_sa_simple_inorganic_ligands_still_one():
    assert tmc_sa_scorer.compute_ligand_sa("Cl[Ti](Cl)(Cl)Cl", 6.0, 9.9, br_scorer=None) == 1.0


# 6. Gate and TMC-SA must use the same Track 1 SA (BR-SAScore for non-coordinating inhibitors)
def test_unified_track1_base_sa_for_inhibitor(monkeypatch):
    syba_pkg = types.ModuleType("syba")
    syba_mod = types.ModuleType("syba.syba")
    syba_mod.SybaClassifier = object
    monkeypatch.setitem(sys.modules, "syba", syba_pkg)
    monkeypatch.setitem(sys.modules, "syba.syba", syba_mod)
    if "xgboost" not in sys.modules:
        try:
            import xgboost  # noqa: F401
        except ImportError:
            monkeypatch.setitem(sys.modules, "xgboost", types.ModuleType("xgboost"))
    import run_unified_latest_160_analysis as uni

    phys = {"ligand_sa": 4.6, "br_sascore": 3.2}
    assert uni._track1_base_sa(phys, 4.6, "Inhibitor", is_coord_center=False) == 3.2
    assert uni._track1_base_sa(phys, 4.6, "Inhibitor", is_coord_center=True) == 4.6
    assert uni._track1_base_sa(phys, 4.6, "Precursor", is_coord_center=False) == 4.6
    assert uni._track1_base_sa(None, 2.7, "Inhibitor", is_coord_center=False) == 2.7


# 7. Linear rotors need the linear rotational partition function
def _ref_tds_dimer(pos, syms, temperature_k, linear):
    """Independent -T*DeltaS_dimer (kcal/mol) from Sackur-Tetrode + rigid rotor (sigma = 1)."""
    kb, h, amu, r = 1.380649e-23, 6.62607015e-34, 1.6605390666e-27, 1.987204258e-3
    from ase.data import atomic_masses, atomic_numbers

    m = np.array([atomic_masses[atomic_numbers[s]] for s in syms])
    m_kg = m.sum() * amu
    q_tr = (2 * math.pi * m_kg * kb * temperature_k / h ** 2) ** 1.5 * kb * temperature_k / 1.0e5
    s_tr = r * (math.log(q_tr) + 2.5)
    ds_tr = (s_tr + 1.5 * r * math.log(2.0)) - 2 * s_tr
    rc = (pos - (pos * m[:, None]).sum(0) / m.sum()) * 1e-10
    inertia = sum(mi * amu * (np.dot(x, x) * np.eye(3) - np.outer(x, x)) for mi, x in zip(m, rc))
    ev = np.linalg.eigvalsh(inertia)
    if linear:
        theta = h ** 2 / (8 * math.pi ** 2 * ev[2] * kb)
        s_rot = r * (math.log(temperature_k / theta) + 1.0)
    else:
        theta = h ** 2 / (8 * math.pi ** 2 * ev * kb)
        s_rot = r * (math.log(math.sqrt(math.pi) * temperature_k ** 1.5 / math.sqrt(np.prod(theta))) + 1.5)
    ds_rot = (s_rot + 1.5 * r * math.log(3.2)) - 2 * s_rot
    return -temperature_k * (ds_tr + ds_rot)


def test_tds_dimer_linear_molecule():
    pos = np.array([[0.0, 0.0, -1.16], [0.0, 0.0, 0.0], [0.0, 0.0, 1.16]])
    syms = ["O", "C", "O"]
    got = element_physics.compute_stat_mech_tdelta_s_dimer(pos, syms, temperature_k=373.15)
    assert got == pytest.approx(_ref_tds_dimer(pos, syms, 373.15, linear=True), abs=0.01)


def test_tds_dimer_nonlinear_molecule_unchanged():
    pos = np.array([[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])
    syms = ["O", "H", "H"]
    got = element_physics.compute_stat_mech_tdelta_s_dimer(pos, syms, temperature_k=373.15)
    assert got == pytest.approx(_ref_tds_dimer(pos, syms, 373.15, linear=False), abs=0.01)


# 8. Placeholder values must be flagged, not silently stored as computed results
def test_phase2_bde_placeholder_is_flagged():
    n_atoms = 15  # NaOtBu with explicit H
    out = p2.compute_precursor_physical_features(NA_TBUO, _FailBelowN(n_atoms), frag_cache={})
    assert len(out["symbols"]) == n_atoms
    assert out["bde_mode"] == "default_unreactive"
    assert "bde_min" in out["fallback_fields"]
    assert out["is_fallback"] is True
