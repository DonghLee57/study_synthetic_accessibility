#!/usr/bin/env python3
"""Unit tests for the SevenNet-0 decomposition NEB benchmark schema and helpers."""

from __future__ import annotations

import json
import os
import sys
import unittest

import numpy as np
import torch
from ase import Atoms
from ase.build import molecule
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import read

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "scripts", "benchmark"))

import mlip  # noqa: E402

import run_sevenn_decomp_neb_benchmark as nb  # noqa: E402
from run_sevenn_decomp_neb_benchmark import (  # noqa: E402
    BENCHMARK_SPECS,
    REACTION_BUILDERS,
    kabsch_align,
    match_atoms,
    same_state,
    summarize_results,
)
from neb_html_section import (  # noqa: E402
    build_neb_storyline_html,
    build_neb_technical_html,
    build_neb_trajectory_payload_json,
    compute_arrhenius_t_threshold_c,
    compute_neb_kinetics_context,
)


class TestSevenNetDecompNebBenchmark(unittest.TestCase):
    """Verify literature benchmark metadata, Kabsch alignment, and aggregation logic."""

    def test_specs_match_builders_and_have_dois(self) -> None:
        self.assertGreaterEqual(len(BENCHMARK_SPECS), 7)
        spec_ids = [s.reaction_id for s in BENCHMARK_SPECS]
        self.assertEqual(len(spec_ids), len(set(spec_ids)))
        for spec in BENCHMARK_SPECS:
            self.assertIn(spec.reaction_id, REACTION_BUILDERS)
            self.assertTrue(spec.lit_doi.startswith("10."))
            self.assertGreater(spec.lit_ea_kcal_mol, 0.0)

    def test_kabsch_align_recovers_rigid_rotation_and_translation(self) -> None:
        rng = np.random.default_rng(7)
        ref = rng.normal(size=(8, 3))
        ref -= np.mean(ref, axis=0)
        theta = 0.65
        rot_true = np.array(
            [
                [np.cos(theta), -np.sin(theta), 0.0],
                [np.sin(theta), np.cos(theta), 0.0],
                [0.0, 0.0, 1.0],
            ]
        )
        mobile = (ref @ rot_true) + np.array([2.5, -1.2, 0.8])
        aligned = kabsch_align(mobile, ref, anchor_indices=[0, 1, 2, 3, 4])
        self.assertLess(float(np.max(np.abs(aligned - ref))), 1e-10)

    def test_summarize_results_computes_mae_and_ttip_selectivity(self) -> None:
        mock = [
            {
                "spec": {"reaction_id": "TTIP_acetone_elim", "lit_ea_kcal_mol": 49.0},
                "status": {"valid_fs_topology": True, "converged_cineb": True},
                "energies_kcal_mol": {
                    "sevenn_ea_cineb_kcal_mol": 44.0,
                    "signed_error_ea_kcal_mol": -5.0,
                    "abs_error_ea_kcal_mol": 5.0,
                },
                "ts_diagnostics": {"core_vibrations": {"n_imag_modes_gt20cm1": 1}},
            },
            {
                "spec": {"reaction_id": "TTIP_propene_elim", "lit_ea_kcal_mol": 62.0},
                "status": {"valid_fs_topology": True, "converged_cineb": True},
                "energies_kcal_mol": {
                    "sevenn_ea_cineb_kcal_mol": 65.0,
                    "signed_error_ea_kcal_mol": 3.0,
                    "abs_error_ea_kcal_mol": 3.0,
                },
                "ts_diagnostics": {"core_vibrations": {"n_imag_modes_gt20cm1": 1}},
            },
        ]
        summary = summarize_results(mock)
        self.assertEqual(summary["n_reactions"], 2)
        self.assertEqual(summary["mae_ea_kcal_mol"], 4.0)
        self.assertEqual(summary["bias_mean_signed_err_kcal_mol"], -1.0)
        self.assertTrue(summary["ttip_selectivity"]["correct_channel_order"])

    def test_saved_benchmark_artifact_integrity(self) -> None:
        bench_path = mlip.data_path("decomp_neb_benchmark.json")
        self.assertTrue(os.path.exists(bench_path), f"Missing {bench_path}")
        with open(bench_path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        summary = data["summary"]
        self.assertEqual(summary["n_reactions"], 8)
        self.assertEqual(summary["n_valid_fs_topology"], 8)
        self.assertGreaterEqual(summary["n_converged_cineb"], 5)
        self.assertGreaterEqual(summary["n_exact_1_imag_core_ts"], 4)
        self.assertLess(summary["mae_ea_kcal_mol"], 7.0)
        by_id = {r["spec"]["reaction_id"]: r for r in data["reactions"]}
        cpzr = by_id["CpZr_NMe2_betaH_elim"]
        self.assertLess(cpzr["energies_kcal_mol"]["abs_error_ea_kcal_mol"], 0.5)
        self.assertEqual(cpzr["ts_diagnostics"]["core_vibrations"]["n_imag_modes_gt20cm1"], 1)
        for rxn in data["reactions"]:
            self.assertTrue(rxn["status"]["valid_fs_topology"])
            n_images = rxn["status"]["n_images_total"]
            self.assertEqual(n_images, data["settings"]["n_intermediate_images"] + 2)
            self.assertEqual(len(rxn["energies_kcal_mol"]["band_profile_rel_kcal_mol"]), n_images)
            self.assertTrue(rxn["spec"]["lit_doi"].startswith("10."))
            traj = rxn.get("band_trajectory")
            self.assertIsNotNone(traj)
            self.assertEqual(len(traj["images"]), n_images)
            self.assertGreater(traj["total_arc_length_A"], 0.5)
            n_atoms = len(traj["symbols"])
            self.assertGreaterEqual(n_atoms, 8)
            for idx, im in enumerate(traj["images"]):
                self.assertEqual(im["index"], idx)
                self.assertEqual(len(im["positions_A"]), n_atoms)

    def test_neb_html_section_kinetics_and_render(self) -> None:
        neb_path = mlip.data_path("decomp_neb_benchmark.json")
        unified_path = os.path.join(
            PROJECT_ROOT, "database", "benchmark_unified_latest_160.json"
        )
        ctx = compute_neb_kinetics_context(neb_path, unified_path)
        self.assertEqual(ctx["corr_gas"]["n"], 5)
        self.assertGreater(ctx["corr_gas"]["r_lit"], 0.95)
        self.assertGreater(ctx["corr_gas"]["r_7n"], 0.80)
        self.assertGreater(ctx["corr_gas"]["r_7n"], ctx["corr_gas"]["r_bde"])
        self.assertAlmostEqual(
            compute_arrhenius_t_threshold_c(41.55, pre_exp_s=1.0e13),
            332.3,
            places=1,
        )

        story_html = build_neb_storyline_html(neb_path, unified_path)
        tech_html = build_neb_technical_html(neb_path, unified_path)
        for chunk in (story_html, tech_html):
            self.assertIn("CpZr", chunk)
            self.assertNotIn("\x07", chunk)
            self.assertNotIn("\x0c", chunk)
            self.assertNotIn("\\x08", chunk)
        self.assertIn("T_{\\text{decomp}}", tech_html)
        self.assertIn('G{"자동 품질 판정 기준', tech_html)
        self.assertIn('id="neb-explorer-storyline"', story_html)
        self.assertIn('id="neb-explorer-technical"', tech_html)
        self.assertIn("All-8 CI-NEB Minimum Energy Paths", tech_html)

        payload_raw = build_neb_trajectory_payload_json(neb_path, unified_path)
        payload = json.loads(payload_raw.replace("<\\/", "</"))
        self.assertEqual(len(payload["reactions"]), 8)
        with open(neb_path, "r", encoding="utf-8") as fh:
            n_images = json.load(fh)["settings"]["n_intermediate_images"] + 2
        for item in payload["reactions"]:
            self.assertEqual(len(item["images"]), n_images)
            self.assertEqual(item["images"][0]["reaction_coord_norm"], 0.0)
            self.assertEqual(item["images"][-1]["reaction_coord_norm"], 1.0)
            self.assertEqual(len(item["best_basis"]), 3)
            n_sym = len(item["symbols"])
            self.assertGreaterEqual(n_sym, 8)
            self.assertEqual(len(item["images"][0]["positions_A"]), n_sym)


def _with_energy(at: Atoms, e: float = 0.0) -> Atoms:
    at = at.copy()
    at.calc = SinglePointCalculator(at, energy=e, forces=np.zeros((len(at), 3)))
    return at


class TestPathResolutionHelpers(unittest.TestCase):
    """Stage-2/3 helpers. Model-dependent checks use sevennet-nano-5.5 with flash (CLAUDE.md plumbing tests)."""

    calc = None

    @classmethod
    def setUpClass(cls) -> None:
        if torch.cuda.is_available():
            cls.calc = mlip.make_calculator("sevennet-nano-5.5")

    def _need_calc(self) -> None:
        if self.calc is None:
            self.skipTest("flash kernels need CUDA")

    def test_batch_eval_matches_single_calls(self) -> None:
        self._need_calc()
        ref = molecule("C2H6")
        rng = np.random.default_rng(3)
        geoms = [ref.get_positions() + rng.normal(scale=0.05, size=(len(ref), 3)) for _ in range(5)]
        old = nb.BATCH_MAX_ATOMS
        try:
            nb.BATCH_MAX_ATOMS = 17  # 5 x 8 atoms -> 3 equal chunks of 2 geometries
            e_b, f_b = nb.batch_eval(self.calc, ref.get_chemical_symbols(), geoms)
        finally:
            nb.BATCH_MAX_ATOMS = old
        for p, e, f in zip(geoms, e_b, f_b):
            at = Atoms(ref.get_chemical_symbols(), positions=p)
            at.calc = self.calc
            self.assertAlmostEqual(e, float(at.get_potential_energy()), delta=1e-4)
            self.assertLess(float(np.max(np.abs(f - at.get_forces()))), 1e-4)

    def test_hessian_modes_match_ase_vibrations(self) -> None:
        self._need_calc()
        import tempfile
        from ase.vibrations import Vibrations

        at = molecule("H2O")
        at.calc = self.calc
        freqs, modes = nb.hessian_modes(at, self.calc, delta=0.01)
        with tempfile.TemporaryDirectory() as tmp:
            vib = Vibrations(at, name=os.path.join(tmp, "vib"), delta=0.01)
            vib.run()
            ref = vib.get_frequencies()
        signed = np.where(np.abs(ref.imag) > 0, -np.abs(ref.imag), ref.real)
        self.assertLess(float(np.max(np.abs(np.sort(freqs) - np.sort(signed)))), 0.5)  # units: cm^-1
        self.assertEqual(modes.shape, (9, 3, 3))

    def test_same_state_allows_swapped_equivalent_atoms_only(self) -> None:
        ref = molecule("C2H6")
        perm = [0, 1, 3, 2, 4, 6, 5, 7]  # swap H atoms within each methyl
        swapped = ref[perm]
        self.assertTrue(same_state(_with_energy(ref), _with_energy(swapped)))
        broken = ref.copy()
        broken.positions[2] += 3.0 * (broken.positions[2] - broken.positions[0])  # pull one H off
        self.assertFalse(same_state(_with_energy(ref), _with_energy(broken)))
        self.assertFalse(same_state(_with_energy(ref, 0.0), _with_energy(swapped, 0.2)))  # 4.6 kcal/mol apart

    def test_match_atoms_undoes_a_swap(self) -> None:
        ref = molecule("C2H6")
        rng = np.random.default_rng(5)
        mobile = ref[[0, 1, 4, 3, 2, 7, 6, 5]]
        mobile.positions += rng.normal(scale=0.02, size=(len(ref), 3))
        out, perm = match_atoms(_with_energy(mobile, -1.0), ref)
        self.assertLess(float(np.max(np.abs(out.get_positions() - mobile.get_positions()[perm]))), 1e-12)
        self.assertLess(nb._rmsd(out, ref), 0.05)
        self.assertEqual(out.get_potential_energy(), -1.0)
        same, perm_id = match_atoms(_with_energy(ref), ref)
        self.assertTrue(np.array_equal(perm_id, np.arange(len(ref))))

    def test_summarize_path_statistics(self) -> None:
        def rxn(rid: str, ea_path: float, lit: float, pts: list) -> dict:
            return {"spec": {"reaction_id": rid, "lit_ea_kcal_mol": lit},
                    "status": {"valid_fs_topology": True, "converged_cineb": True},
                    "energies_kcal_mol": {"sevenn_ea_cineb_kcal_mol": ea_path, "signed_error_ea_kcal_mol": 0.0,
                                          "abs_error_ea_kcal_mol": 0.0, "sevenn_ea_path_kcal_mol": ea_path,
                                          "signed_error_ea_path_kcal_mol": ea_path - lit},
                    "ts_diagnostics": {"core_vibrations": {"n_imag_modes_gt20cm1": 1}},
                    "path_resolution": {"ea_is_fs": pts[-1] == "min_fs", "points": [{"type": t} for t in pts]}}

        res = [rxn("TTIP_acetone_elim", 46.0, 49.0, ["min", "ts", "min"]),
               rxn("TTIP_propene_elim", 55.0, 62.0, ["min", "ts", "min", "band_max", "min"])]
        summ = summarize_results(res)
        self.assertEqual(summ["mae_ea_path_kcal_mol"], 5.0)
        self.assertEqual(summ["bias_ea_path_kcal_mol"], -5.0)
        self.assertEqual(summ["n_path_saddles_irc_checked"], 2)
        self.assertEqual(summ["n_path_band_tops_without_saddle"], 1)
        self.assertTrue(summ["ttip_selectivity_path"]["correct_channel_order"])
        del res[0]["path_resolution"]
        self.assertNotIn("mae_ea_path_kcal_mol", summarize_results(res))

    def test_saved_path_resolution_artifact(self) -> None:
        with open(mlip.data_path("decomp_neb_benchmark.json"), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        self.assertIn("path_resolution", data["settings"])
        self.assertLess(data["summary"]["mae_ea_path_kcal_mol"], 5.0)
        traj_dir = mlip.data_path("neb_traj")
        self.assertTrue(os.path.exists(os.path.join(traj_dir, "landscape.png")))
        for rxn in data["reactions"]:
            rid = rxn["spec"]["reaction_id"]
            pr = rxn["path_resolution"]
            rel = [p["rel_kcal_mol"] for p in pr["points"]]
            self.assertEqual(pr["points"][0]["type"], "min")
            self.assertEqual(rel[0], 0.0)
            self.assertEqual(pr["ea_path_kcal_mol"], max(rel))
            self.assertEqual(rxn["energies_kcal_mol"]["sevenn_ea_path_kcal_mol"], pr["ea_path_kcal_mol"])
            for p in pr["points"]:
                if p["type"] == "ts":
                    self.assertLess(p["imag_cm1"], -nb.PATH_IMAG_MIN_CM1)
            minima = [i for i, p in enumerate(pr["points"]) if p["type"].startswith("min")]
            self.assertEqual(len(pr["landscape"]), len(minima) - 1)
            for seg in pr["landscape"]:
                self.assertEqual(len(seg["arc_A"]), seg["n_images"])
                self.assertEqual(len(seg["rel_kcal_mol"]), seg["n_images"])
                self.assertAlmostEqual(seg["rel_kcal_mol"][0], rel[seg["from_point"]], delta=0.05)
                self.assertAlmostEqual(seg["rel_kcal_mol"][-1], rel[seg["to_point"]], delta=0.05)
            stat = read(os.path.join(traj_dir, f"{rid}_stationary.traj"), ":")
            land = read(os.path.join(traj_dir, f"{rid}_landscape.traj"), ":")
            self.assertEqual(len(stat), len(pr["points"]))
            self.assertEqual(len(land), sum(s["n_images"] for s in pr["landscape"]) - (len(pr["landscape"]) - 1))
            e_is = stat[0].get_potential_energy()
            for at, r in zip(stat, rel):
                self.assertAlmostEqual((at.get_potential_energy() - e_is) * nb.EV_TO_KCAL_MOL, r, delta=0.01)
                self.assertEqual(at.get_forces().shape, (len(at), 3))


if __name__ == "__main__":
    unittest.main()
