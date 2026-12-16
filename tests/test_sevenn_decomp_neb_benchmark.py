#!/usr/bin/env python3
"""Unit tests for the SevenNet-0 decomposition NEB benchmark schema and helpers."""

from __future__ import annotations

import json
import os
import re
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
    decode_trajectory_payload,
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
        bench_path = mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG)
        self.assertTrue(os.path.exists(bench_path), f"Missing {bench_path}")
        with open(bench_path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        summary = data["summary"]
        self.assertEqual(summary["n_reactions"], 8)
        self.assertEqual(summary["n_valid_fs_topology"], 8)
        self.assertGreaterEqual(summary["n_converged_cineb"], 5)
        self.assertGreaterEqual(summary["n_exact_1_imag_core_ts"], 4)
        # Ea = highest point of the resolved path, not the CI-NEB top image (README decision 2026-12-13).
        self.assertLess(summary["mae_ea_path_kcal_mol"], 7.0)
        by_id = {r["spec"]["reaction_id"]: r for r in data["reactions"]}
        cpzr = by_id["CpZr_NMe2_betaH_elim"]
        # CpZr: IRC-checked inner TS (H transfer), barrierless HNMe2 loss, so the path max is the endothermic FS.
        cpzr_path = cpzr["path_resolution"]
        self.assertTrue(cpzr_path["ea_is_fs"])
        self.assertTrue(any(p["type"] == "ts" and p["imag_cm1"] < -80.0 for p in cpzr_path["points"]))
        self.assertLess(cpzr["energies_kcal_mol"]["abs_error_ea_path_kcal_mol"], 5.0)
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

    def test_merge_parts_keeps_method_and_settings(self) -> None:
        import tempfile
        from unittest import mock

        with open(mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        with tempfile.TemporaryDirectory() as tmp:
            parts = []
            for name, rxns in (("a", data["reactions"][:4]), ("b", data["reactions"][4:])):
                parts.append(os.path.join(tmp, f"part_{name}.json"))
                with open(parts[-1], "w", encoding="utf-8") as fh:
                    json.dump({**data, "reactions": rxns}, fh)
            out = os.path.join(tmp, "merged.json")
            with mock.patch.object(sys, "argv", ["nb", "--merge-parts", *parts, "--output", out]), \
                    mock.patch("builtins.print"):
                nb.main()
            with open(out, "r", encoding="utf-8") as fh:
                merged = json.load(fh)
        self.assertEqual(merged["method"], data["method"])
        self.assertEqual(merged["settings"], data["settings"])
        self.assertEqual(merged["summary"], data["summary"])
        self.assertEqual([r["spec"]["reaction_id"] for r in merged["reactions"]],
                         [r["spec"]["reaction_id"] for r in data["reactions"]])

    def test_report_sections_use_active_mlip_neb_numbers(self) -> None:
        # CpZr anchors quoted outside the NEB section come from the active-MLIP data, not SevenNet-0 constants
        # (7net-0: Ea 34.67, BDE_min 69.96, Channel B dE_sep 56.57 / +21.90, TEOS 52.40).
        from history_and_expansion_html_section import build_analysis_history_technical_html
        from inverse_design_model import build_inverse_design_technical_html, compute_inverse_design_analysis
        from ligand_coord_html_section import build_ligand_coord_technical_html
        from mechanistic_ml_model import build_mechanistic_technical_html

        neb_path = mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG)
        unified_path = mlip.derived_path("benchmark_unified_latest_160.json")
        with open(neb_path, "r", encoding="utf-8") as fh:
            by_id = {r["spec"]["reaction_id"]: r for r in json.load(fh)["reactions"]}
        cpzr = by_id["CpZr_NMe2_betaH_elim"]["energies_kcal_mol"]
        chan_b = cpzr["sevenn_delta_e_sep_channel_b_kcal_mol"]
        self.assertGreater(chan_b, cpzr["sevenn_ea_path_kcal_mol"])  # the report says Cp loss is the costlier channel
        ctx = compute_neb_kinetics_context(neb_path, unified_path)
        ea, bde = ctx["by_id"]["CpZr_NMe2_betaH_elim"]["ea_7n"], ctx["by_id"]["CpZr_NMe2_betaH_elim"]["bde_min"]

        pages = {
            "neb": build_neb_technical_html(neb_path, unified_path),
            "mechanistic": build_mechanistic_technical_html(unified_path, neb_path),
            "inverse": build_inverse_design_technical_html(unified_path, inv_stats=compute_inverse_design_analysis(unified_path)),
            "ligand": build_ligand_coord_technical_html(unified_path),
            "history": build_analysis_history_technical_html(
                unified_path, neb_path, mlip.derived_path("patent_lit_expansion_candidates.json")),
        }
        current = {f"{v:.2f}" for v in (ea, bde, chan_b)}  # with PRECURSOR_MLIP=7net-0, BDE_min 69.96 is current data
        for name, page in pages.items():
            for old in ("56.57", "34.67", "69.96", "21.90", "52.40"):  # whole numbers, not SVG coordinates like 134.67
                if old in current:
                    continue
                self.assertIsNone(re.search(rf"(?<![\d.]){re.escape(old)}(?!\d)", page), (name, old))
        self.assertIn(f"{chan_b:.2f}", pages["neb"])
        self.assertIn(f"{chan_b:.2f}", pages["mechanistic"])
        for name in ("mechanistic", "inverse", "ligand", "history"):
            self.assertIn(f"{ea:.2f}", pages[name], name)
            self.assertIn(f"{bde:.2f}", pages[name], name)

    def test_neb_html_section_kinetics_and_render(self) -> None:
        neb_path = mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG)
        unified_path = mlip.derived_path("benchmark_unified_latest_160.json")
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
        self.assertNotIn('neb-explorer-widget', story_html)  # one explorer, in the technical tab
        self.assertIn('id="neb-explorer-technical"', tech_html)
        self.assertIn("All-8 Resolved-Path Energy Landscapes", tech_html)
        cpzr = ctx["by_id"]["CpZr_NMe2_betaH_elim"]
        self.assertEqual(cpzr["ea_7n"], max(p["rel"] for p in cpzr["path_points"]))
        self.assertIn("TS 33.7", story_html)  # resolved-path text, not a hard-coded TS frequency

        payload_raw = build_neb_trajectory_payload_json(neb_path, unified_path)
        payload = decode_trajectory_payload(json.loads(payload_raw.replace("<\\/", "</")))
        self.assertEqual(len(payload["reactions"]), 8)
        with open(neb_path, "r", encoding="utf-8") as fh:
            raw_by_id = {r["spec"]["reaction_id"]: r for r in json.load(fh)["reactions"]}
        for item in payload["reactions"]:
            # The explorer steps through the stage-3 landscape (whole resolved path), not the stage-1 band.
            raw = raw_by_id[item["reaction_id"]]
            land = raw["path_resolution"]["landscape"]
            self.assertEqual(len(item["images"]), sum(s["n_images"] for s in land) - (len(land) - 1))
            self.assertEqual(item["images"][0]["energy_rel_kcal_mol"], 0.0)
            # Minima are the segment joints (exact); a TS frame is the coarse stage-3 band top, <= 3 kcal/mol low.
            # A band top without a saddle ("top") is itself a stage-2 band estimate, so the stage-3 band may pass
            # above it (DCDS flat top 41.25, stage-3 frame 41.42): within the 1 kcal/mol barrierless threshold.
            for pf in item["point_frames"]:
                e_frame = item["images"][pf["frame"]]["energy_rel_kcal_mol"]
                if pf["label"] in ("IS", "Int", "FS"):
                    self.assertAlmostEqual(e_frame, pf["rel"], delta=0.05)
                elif pf["label"] == "top":
                    self.assertAlmostEqual(e_frame, pf["rel"], delta=1.0, msg=(item["reaction_id"], pf))
                else:
                    self.assertTrue(pf["rel"] - 3.0 <= e_frame <= pf["rel"] + 0.05, (item["reaction_id"], pf, e_frame))
            self.assertIn(item["ts_image_index"], [pf["frame"] for pf in item["point_frames"]])
            labels = [p["label"] for p in item["point_frames"]]
            self.assertEqual(len(labels), len(raw["path_resolution"]["points"]))
            self.assertEqual((labels[0], labels[-1]), ("IS", "FS"))
            # Frames are renumbered onto the stationary FS, so the bond probes read the IS and FS lengths
            # (positions kept to 0.01 A).
            bl = raw["ts_diagnostics"]["bond_lengths_A"]
            for frame, key in ((0, "IS_A"), (-1, "FS_A")):
                pos = np.array(item["images"][frame]["positions_A"])
                for pr in item["bond_probe_pairs"]:
                    d = float(np.linalg.norm(pos[pr["i"]] - pos[pr["j"]]))
                    self.assertAlmostEqual(d, bl[pr["label"]][key], delta=0.02)
            self.assertEqual(item["images"][0]["reaction_coord_norm"], 0.0)
            self.assertEqual(item["images"][-1]["reaction_coord_norm"], 1.0)
            self.assertEqual(len(item["best_basis"]), 3)
            n_sym = len(item["symbols"])
            self.assertGreaterEqual(n_sym, 8)
            self.assertEqual(len(item["images"][0]["positions_A"]), n_sym)
            self.assertEqual(item["ea_path"], ctx["by_id"][item["reaction_id"]]["ea_7n"])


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

    def test_band_detour_to_an_end_copy_restarts_with_idpp(self) -> None:
        # HCDS (omni): the stage-1 band reached a copy of FS (equivalent Cl swapped) at image 2 and then ran a
        # Cl exchange over 52 kcal/mol to reach the stored FS labels. The kept part (A -> copy, or copy -> B)
        # must start from a fresh IDPP band: resampled from the cut band it inherits the swap (0r: a
        # 227 kcal/mol image, CI not converged) and the detour comes back.
        from unittest import mock

        ref = molecule("C2H6")
        swapped = ref[[0, 1, 3, 2, 4, 6, 5, 7]]
        kcal = 1.0 / nb.EV_TO_KCAL_MOL
        a, b = _with_energy(ref, 0.0), _with_energy(swapped, 28.5 * kcal)
        cases = {"band reaches B": _with_energy(ref, 28.8 * kcal),  # copy of B, not B's labels
                 "band returns to A": _with_energy(swapped, 0.2 * kcal)}  # copy of A
        for kind, copy in cases.items():
            calls = []

            def fake_band(x, y, init):
                calls.append(init)
                e_mid = 0.5 * (x.get_potential_energy() + y.get_potential_energy())
                return [x, _with_energy(x, e_mid), y], {}

            band = [a, _with_energy(ref, 34.0 * kcal), copy, _with_energy(ref, 52.0 * kcal), b]
            resolver = nb.PathResolver(None)
            resolver.band = fake_band
            with mock.patch.object(nb, "_relax", lambda at, calc, **kw: at):
                points = resolver.resolve(a, b, 0, band=band)
            self.assertTrue(resolver.segments[0]["kind"].startswith(kind), resolver.segments[0]["kind"])
            self.assertEqual(calls, [None], kind)
            self.assertIs(points[-1]["atoms"], b)

    def test_initial_band_is_evenly_spaced(self) -> None:
        # Stage-1 start band from the stored DCDS endpoints: IDPP must start from a linear interpolation.
        # Started with every image on IS, the band came out uneven (max/mean step 4.8) and non-monotonic.
        with open(mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG), "r", encoding="utf-8") as fh:
            rxn = {r["spec"]["reaction_id"]: r for r in json.load(fh)["reactions"]}["DCDS_SiHCl_elim"]
        traj = rxn["band_trajectory"]
        a = Atoms(traj["symbols"], positions=traj["images"][0]["positions_A"])
        b = Atoms(traj["symbols"], positions=traj["images"][-1]["positions_A"])
        seed = Atoms(traj["symbols"], positions=traj["images"][5]["positions_A"])
        for atoms_seed in (None, seed):
            images = nb.initial_band(a.copy(), b.copy(), 9, None, 0.1, atoms_seed)
            pos = np.array([im.get_positions() for im in images])
            step = np.linalg.norm(np.diff(pos, axis=0).reshape(len(images) - 1, -1), axis=1)
            if atoms_seed is None:
                dist = np.linalg.norm((pos - pos[0]).reshape(len(images), -1), axis=1)
                self.assertTrue(np.all(np.diff(dist) > 0.0), np.round(dist, 2))
                halves = [step]
            else:  # seed at the middle image; each half IS -> seed, seed -> FS evenly spaced
                np.testing.assert_allclose(pos[5], seed.get_positions())
                halves = [step[:5], step[5:]]
            for h in halves:
                self.assertLess(h.max() / h.mean(), 1.5, np.round(step, 2))

    def test_choose_ts_seed_restrains_transfer_and_keeps_lowest_band(self) -> None:
        # Stage-1 TS seed: two restrained relaxations (the builder seed; the IS with the transferring atom moved
        # to stretched / near-bonded distances), the one whose start band has the lower top is kept.
        if self.calc is None:
            self.skipTest("SevenNet nano model unavailable")
        with open(mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG), "r", encoding="utf-8") as fh:
            rxn = {r["spec"]["reaction_id"]: r for r in json.load(fh)["reactions"]}["DCDS_SiHCl_elim"]
        traj = rxn["band_trajectory"]
        sym = traj["symbols"]
        pos = [np.array(im["positions_A"]) for im in traj["images"]]
        e_is = nb.batch_eval(self.calc, sym, [pos[0]])[0][0]
        pair = {"symbols": sym, "pos_is": pos[0], "pos_fs": pos[-1], "pos_ts_seed": pos[5], "e_is_ev": e_is,
                "bond_probe": [(p["label"], p["i"], p["j"]) for p in traj["bond_probe_pairs"]]}
        seed, info = nb.choose_ts_seed(pair, self.calc, 9, 0.1)
        self.assertEqual(set(info["band_max_kcal_mol"]), {"builder_relaxed", "is_anchored"})
        self.assertEqual(info["chosen"], min(info["band_max_kcal_mol"], key=info["band_max_kcal_mol"].get))
        (_, dn, x), (_, ac, _) = pair["bond_probe"][:2]
        d = lambda p, i, j: float(np.linalg.norm(p[i] - p[j]))  # noqa: E731
        targets = {"builder_relaxed": (d(pos[5], dn, x), d(pos[5], ac, x)),
                   "is_anchored": (nb.SEED_BREAK_SCALE * d(pos[0], dn, x), nb.SEED_FORM_SCALE * d(pos[-1], ac, x))}
        got = seed.get_positions()
        for want, have in zip(targets[info["chosen"]], (d(got, dn, x), d(got, ac, x))):
            self.assertAlmostEqual(have, want, delta=0.1)

    def test_disilane_shift_seed_bridges_near_the_is(self) -> None:
        # 1,2-shift TS seed: Si-Si stretched 10 % from the IS, X bridging both Si at 1.15 x its IS Si-X length
        # (the IS/FS midpoint put Si-Si at 4.6 A, so the start band broke Si-Si before X moved).
        self._need_calc()
        d = lambda p, i, j: float(np.linalg.norm(p[i] - p[j]))  # noqa: E731
        for rid in ("HCDS_SiCl2_elim", "DCDS_SiHCl_elim"):
            with self.subTest(rid):
                pair = REACTION_BUILDERS[rid](self.calc)
                (_, si1, x), _, (_, si0, _) = pair["bond_probe"]
                pis, seed = pair["pos_is"], pair["pos_ts_seed"]
                self.assertAlmostEqual(d(seed, si0, si1), 1.10 * d(pis, si0, si1), delta=1e-6)
                self.assertAlmostEqual(d(seed, si0, x), 1.15 * d(pis, si1, x), delta=1e-6)
                self.assertAlmostEqual(d(seed, si1, x), 1.15 * d(pis, si1, x), delta=1e-6)

    def test_cpzr_channel_b_separates_cyclopentadiene(self) -> None:
        # Channel B: the transferred H goes to a Cp carbon and C5H6 leaves; relaxed as one system, 15 A apart.
        if self.calc is None:
            self.skipTest("SevenNet nano model unavailable")
        import networkx as nx

        with open(mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG), "r", encoding="utf-8") as fh:
            rxn = {r["spec"]["reaction_id"]: r for r in json.load(fh)["reactions"]}["CpZr_NMe2_betaH_elim"]
        de, prod = nb.cpzr_channel_b_de_sep(rxn, self.calc, steps=20)
        self.assertTrue(np.isfinite(de))
        comps = ["".join(sorted(prod.get_chemical_symbols()[i] for i in c))
                 for c in nx.connected_components(nb.covalent_graph(prod))]
        self.assertIn("CCCCCHHHHHH", comps)
        self.assertEqual(len(comps), 2)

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
        with open(mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        self.assertIn("path_resolution", data["settings"])
        self.assertLess(data["summary"]["mae_ea_path_kcal_mol"], 5.0)
        traj_dir = mlip.data_path("neb_traj", mlip.NEB_TAG)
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


class TestBandForceCache(unittest.TestCase):
    """ASE optimizers ask for the NEB forces three times per step (step, log, convergence), twice at unchanged
    positions: the moving images must be evaluated once per band geometry, with unchanged results."""

    @staticmethod
    def _emt(pos_list):
        from ase.calculators.emt import EMT

        out_e, out_f = [], []
        for p in pos_list:
            at = Atoms("Cu3", positions=p)
            at.calc = EMT()
            out_e.append(float(at.get_potential_energy()))
            out_f.append(at.get_forces().copy())
        return out_e, out_f

    def _band(self):
        """Cu3 triangle flipped through the linear geometry (one barrier); ends carry their EMT energies."""
        a = np.array([[0.0, 0.0, 0.0], [2.5, 0.0, 0.0], [1.25, 2.1, 0.0]])
        b = a * np.array([1.0, -1.0, 1.0])
        images = []
        for t in np.linspace(0.0, 1.0, 7):
            images.append(Atoms("Cu3", positions=(1.0 - t) * a + t * b))
        for im in (images[0], images[-1]):
            (e,), (f,) = self._emt([im.get_positions()])
            im.calc = SinglePointCalculator(im, energy=e, forces=f)
        return images

    def _reference_forces(self, images, climb):
        """Plain ASE NEB forces of the same band, springs from the current energies (no wrapper)."""
        from ase.mep import NEB

        ref = [im.copy() for im in images]
        e_list, f_list = self._emt([im.get_positions() for im in ref])
        for im, e, f in zip(ref, e_list, f_list):
            im.calc = SinglePointCalculator(im, energy=e, forces=f)
        neb = NEB(ref, k=nb.energy_weighted_springs(e_list, 0.1, 1.0), climb=climb, method="improvedtangent")
        return neb.get_forces()

    def test_batched_neb_evaluates_each_band_geometry_once(self) -> None:
        calls = []

        def fake_batch_eval(calc, symbols, pos_list):
            calls.append(len(pos_list))
            return self._emt(pos_list)

        old = nb.batch_eval
        nb.batch_eval = fake_batch_eval
        try:
            images = self._band()
            neb = nb.make_batched_neb(images, None, 0.1, 1.0)
            res = nb.optimize_batched_neb(neb, fmax=0.01, steps=15)
            n_plain = len(calls)
            np.testing.assert_allclose(neb.get_forces(), self._reference_forces(images, climb=False), atol=1e-10)
            neb.climb = True  # same positions, other forces: must not come from the cache
            np.testing.assert_allclose(neb.get_forces(), self._reference_forces(images, climb=True), atol=1e-10)
        finally:
            nb.batch_eval = old
        self.assertEqual(n_plain, res["steps"])  # one evaluation per yielded band geometry
        self.assertEqual(len(calls), n_plain)  # final reads and the climb toggle reuse the image results


if __name__ == "__main__":
    unittest.main()
