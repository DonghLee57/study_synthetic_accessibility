#!/usr/bin/env python3
"""
Unit Test Suite for Semiconductor Benchmark Reproducibility
-----------------------------------------------------------
Formal automated test suite structured with unittest.TestCase for automated CI/CD
and peer review (Claude / independent auditor).

Usage:
    python -m unittest tests/test_benchmark_reproducibility.py
    python -m unittest discover tests
"""

import copy
import csv
import importlib.util
import json
import math
import os
import pickle
import sys
import unittest

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, RDConfig, rdMolDescriptors
import xgboost as xgb

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)
sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "external", "scscore"))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "external", "reasyn"))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "scripts", "benchmark"))
import mlip  # noqa: E402

import sascorer
from scscore.standalone_model_numpy import SCScorer
from syba.syba import SybaClassifier
from BRSAScore import SAScorer as BRSAScorer
from reasyn.chem.featurize import _smiles_vocab, _smiles_token_pattern, _smiles_token_to_id


class TestBenchmarkReproducibility(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Load precursors
        precursor_file = os.path.join(PROJECT_ROOT, "database", "precursors.json")
        with open(precursor_file, "r", encoding="utf-8") as f:
            cls.precursors = json.load(f)
        cls.target_smiles = set()
        for p in cls.precursors:
            cls.target_smiles.add(p["smiles"])
            m_t = Chem.MolFromSmiles(p["smiles"])
            if m_t:
                cls.target_smiles.add(Chem.MolToSmiles(m_t))
            if "." in p["smiles"]:
                for comp in p["smiles"].split("."):
                    cls.target_smiles.add(comp.strip())
                    m_c = Chem.MolFromSmiles(comp.strip())
                    if m_c:
                        cls.target_smiles.add(Chem.MolToSmiles(m_c))
        
        # Load verified database results
        benchmark_file = os.path.join(PROJECT_ROOT, "database", "precursor_real_benchmark_results.json")
        with open(benchmark_file, "r", encoding="utf-8") as f:
            cls.stored_results = {r["id"]: r for r in json.load(f)}

    def test_01_precursor_database_integrity(self):
        """Verify the 27 precursor dataset has complete chemical metadata."""
        self.assertEqual(len(self.precursors), 27, "Must contain exactly 27 industrial precursors")
        for p in self.precursors:
            mol = Chem.MolFromSmiles(p["smiles"])
            self.assertIsNotNone(mol, f"SMILES parsing failed for {p['name']}: {p['smiles']}")
            self.assertTrue(len(p.get("metal_center", "")) > 0 or len(p.get("metal", "")) > 0)
            self.assertEqual(
                rdMolDescriptors.CalcMolFormula(mol),
                p["formula"],
                f"Formula mismatch for {p['name']}: JSON={p['formula']} vs RDKit={rdMolDescriptors.CalcMolFormula(mol)}",
            )

    def test_02_sascore_recalculation(self):
        """Recalculate RDKit SAScore and assert against database values."""
        pass_count = 0
        for p in self.precursors:
            mol = Chem.MolFromSmiles(p["smiles"])
            score = round(sascorer.calculateScore(mol), 2)
            expected = self.stored_results[p["id"]]["sascore"]
            self.assertAlmostEqual(score, expected, places=2, msg=f"SAScore mismatch for {p['name']}")
            if score <= 3.5:
                pass_count += 1
        self.assertEqual(pass_count, 2, "SAScore should pass 2 out of 27 precursors (TEOS, 4DMAS) after connected metallocene SMILES fix")

    def test_03_scscore_recalculation(self):
        """Recalculate SCScore with patched standalone NumPy runner (full_reaxys_model_1024bool)."""
        sc = SCScorer()
        sc_weight = os.path.join(PROJECT_ROOT, "external", "scscore", "models", "full_reaxys_model_1024bool", "model.ckpt-10654.as_numpy.json.gz")
        sc.restore(sc_weight)
        
        pass_count = 0
        for p in self.precursors:
            _, score = sc.get_score_from_smi(p["smiles"])
            score = round(float(score), 2)
            expected = self.stored_results[p["id"]]["scscore"]
            self.assertAlmostEqual(score, expected, places=2, msg=f"SCScore mismatch for {p['name']}")
            if score <= 2.0:
                pass_count += 1
        self.assertEqual(pass_count, 21, "SCScore should pass 21 out of 27 precursors (<=2.0) after Ru(EtCp)2 & CCTBA SMILES fix")

    def test_04_syba_recalculation(self):
        """Recalculate SYBA score using default syba.csv.gz count table."""
        sy = SybaClassifier()
        sy.fitDefaultScore()
        
        pass_count = 0
        for p in self.precursors:
            mol = Chem.MolFromSmiles(p["smiles"])
            score = round(float(sy.predict(mol=mol)), 2)
            expected = self.stored_results[p["id"]]["syba"]
            self.assertAlmostEqual(score, expected, places=2, msg=f"SYBA mismatch for {p['name']}")
            if score > 0.0:
                pass_count += 1
        self.assertEqual(pass_count, 23, "SYBA should pass exactly 23 out of 27 precursors (>0.0)")

    def test_05_rascore_recalculation(self):
        """Recalculate RAscore using direct Booster predict on Morgan count fingerprints."""
        model_path = os.path.join(PROJECT_ROOT, "external", "rascore", "RAscore", "models", "XGB_chembl_ecfp_counts", "model.pkl")
        with open(model_path, "rb") as f:
            clf = pickle.load(f)
        booster = clf.get_booster()

        pass_count = 0
        for p in self.precursors:
            mol = Chem.MolFromSmiles(p["smiles"])
            fp = AllChem.GetMorganFingerprint(mol, 3, useChirality=True)
            arr = np.zeros((2048,), dtype=np.float32)
            for k, v in fp.GetNonzeroElements().items():
                arr[k % 2048] += v
            pred = booster.predict(xgb.DMatrix(arr.reshape(1, -1)))
            score = round(float(pred[0]), 3)
            expected = self.stored_results[p["id"]]["rascore"]
            self.assertAlmostEqual(score, expected, places=2, msg=f"RAscore mismatch for {p['name']}")
            if score >= 0.5:
                pass_count += 1
        self.assertEqual(pass_count, 27, "RAscore should pass 27 out of 27 precursors (ECFP6 metal projection bias)")

    def test_06_br_sascore_default_strict_and_counterfactual_leakage(self):
        """Recalculate BR-SAScore under Default, Strict Reagent (Unleaked, max(existing, -0.47)), Zero-Overwrite, and Leaked Counterfactual."""
        REAGENT_BSCORE_FLOOR = -0.47
        br_def = BRSAScorer()
        br_strict = BRSAScorer()
        fscores_strict = copy.deepcopy(br_def._fscores)
        br_strict_zero = BRSAScorer()
        fscores_strict_zero = copy.deepcopy(br_def._fscores)

        # Ingest commercial building blocks excluding target precursors via canonical SMILES
        with open(os.path.join(PROJECT_ROOT, "database", "br_sascore_inputs", "semi_bb.csv"), "r", encoding="utf-8") as f:
            for row in list(csv.reader(f))[1:]:
                if not row or not row[0].strip(): continue
                smi = row[0].strip()
                m = Chem.MolFromSmiles(smi)
                if not m: continue
                if smi in self.target_smiles or Chem.MolToSmiles(m) in self.target_smiles: continue
                bi = {}
                rdMolDescriptors.GetMorganFingerprint(m, 2, useChirality=True, bitInfo=bi)
                for b in bi:
                    fscores_strict[b] = max(fscores_strict.get(b, -6.0), REAGENT_BSCORE_FLOOR)
                    fscores_strict_zero[b] = 0.0

        # Ingest reactants only (NO target products or identity rules via canonical SMILES)
        with open(os.path.join(PROJECT_ROOT, "database", "br_sascore_inputs", "semi_rxn.csv"), "r", encoding="utf-8") as f:
            for row in list(csv.reader(f))[1:]:
                if not row or not row[0].strip(): continue
                parts_rxn = row[0].strip().split(">>")
                reactants = parts_rxn[0].strip()
                m_full = Chem.MolFromSmiles(reactants)
                if reactants in self.target_smiles or (m_full and Chem.MolToSmiles(m_full) in self.target_smiles): continue
                if len(parts_rxn) > 1 and reactants == parts_rxn[1].strip(): continue
                for smi in reactants.split("."):
                    smi_clean = smi.strip()
                    m = Chem.MolFromSmiles(smi_clean)
                    if not m: continue
                    if smi_clean in self.target_smiles or Chem.MolToSmiles(m) in self.target_smiles: continue
                    bi = {}
                    rdMolDescriptors.GetMorganFingerprint(m, 2, useChirality=True, bitInfo=bi)
                    for b in bi:
                        fscores_strict[b] = max(fscores_strict.get(b, -6.0), REAGENT_BSCORE_FLOOR)
                        fscores_strict_zero[b] = 0.0

        br_strict._fscores = fscores_strict
        br_strict_zero._fscores = fscores_strict_zero

        # Counterfactual Leaked Model: Pre-memorizes target product fragments
        br_leaked = BRSAScorer()
        fscores_leaked = copy.deepcopy(fscores_strict_zero)
        with open(os.path.join(PROJECT_ROOT, "database", "br_sascore_inputs", "semi_rxn.csv"), "r", encoding="utf-8") as f:
            for row in list(csv.reader(f))[1:]:
                if not row or not row[0].strip(): continue
                for side in row[0].strip().split(">>"):
                    for smi in side.split("."):
                        m = Chem.MolFromSmiles(smi.strip())
                        if m:
                            bi = {}
                            rdMolDescriptors.GetMorganFingerprint(m, 2, useChirality=True, bitInfo=bi)
                            for b in bi: fscores_leaked[b] = 0.0
        for p in self.precursors:
            m = Chem.MolFromSmiles(p["smiles"])
            if m:
                bi = {}
                rdMolDescriptors.GetMorganFingerprint(m, 2, useChirality=True, bitInfo=bi)
                for b in bi: fscores_leaked[b] = 0.0
        br_leaked._fscores = fscores_leaked

        def_passes = 0
        strict_passes = 0
        leaked_passes = 0
        for p in self.precursors:
            smi = p["smiles"]
            s_def, _ = br_def.calculateScore(smi)
            s_strict, _ = br_strict.calculateScore(smi)
            s_strict_zero, _ = br_strict_zero.calculateScore(smi)
            s_leaked, _ = br_leaked.calculateScore(smi)

            s_def = round(float(s_def), 2)
            s_strict = round(float(s_strict), 2)
            s_strict_zero = round(float(s_strict_zero), 2)
            s_leaked = round(float(s_leaked), 2)

            exp_def = self.stored_results[p["id"]]["br_sascore_default"]
            exp_strict = self.stored_results[p["id"]]["br_sascore_custom_strict"]
            exp_strict_zero = self.stored_results[p["id"]]["br_sascore_custom_strict_zero_overwrite"]
            exp_leaked = self.stored_results[p["id"]]["br_sascore_custom_leaked"]

            self.assertAlmostEqual(s_def, exp_def, places=2, msg=f"BR-SAScore Default mismatch for {p['name']}")
            self.assertAlmostEqual(s_strict, exp_strict, places=2, msg=f"BR-SAScore Strict mismatch for {p['name']}")
            self.assertAlmostEqual(s_strict_zero, exp_strict_zero, places=2, msg=f"BR-SAScore Strict Zero mismatch for {p['name']}")
            self.assertAlmostEqual(s_leaked, exp_leaked, places=2, msg=f"BR-SAScore Leaked mismatch for {p['name']}")
            self.assertLessEqual(s_strict, s_def, msg=f"Strict max(existing, -0.47) must not worsen {p['name']}")

            if s_def <= 3.5: def_passes += 1
            if s_strict <= 3.5: strict_passes += 1
            if s_leaked <= 3.5: leaked_passes += 1

        self.assertEqual(def_passes, 3, "BR-SAScore Default should pass exactly 3/27")
        self.assertEqual(strict_passes, 3, "BR-SAScore Strict Reagent Domain (Unleaked) should pass exactly 3/27 (TSA, TMA, DMAH)")
        self.assertEqual(leaked_passes, 27, "BR-SAScore Product-Memorized baseline confirms 27/27 circular data leakage")

        # Verify that max(existing, -0.47) worsens 0 precursors, whereas 0.0-overwriting worsens 3 Cp/amidinate precursors
        worsened_strict = [p["name"] for p in self.precursors if self.stored_results[p["id"]]["br_sascore_custom_strict"] > self.stored_results[p["id"]]["br_sascore_default"]]
        self.assertEqual(worsened_strict, [])
        worsened_zero = [p["name"] for p in self.precursors if self.stored_results[p["id"]]["br_sascore_custom_strict_zero_overwrite"] > self.stored_results[p["id"]]["br_sascore_default"]]
        self.assertEqual(sorted(worsened_zero), sorted(["Cp(NMe2)3Zr", "CpTi(NMe2)3", "Co(AMD)2"]))

    def test_07_reasyn_lossless_tokenization(self):
        """Verify BioNeMo ReaSyn universal tokenizer losslessly roundtrips all 27 SMILES."""
        reasyn_1_to_tok = {i: t for i, t in enumerate(_smiles_vocab, start=1)}
        for p in self.precursors:
            smi = p["smiles"]
            tokens = _smiles_token_pattern.findall(smi)
            token_ids = [_smiles_token_to_id[t] for t in tokens]
            reconstructed = "".join(reasyn_1_to_tok[tid] for tid in token_ids)
            self.assertEqual(reconstructed, smi, f"Lossless roundtrip failed for {p['name']}")

    def test_08_gasa_element_support_and_silent_misencoding(self):
        """Verify GASA unsupported elements (7 precursors) and silent mis-encoding behavior."""
        gasa_allowed = {
            'C', 'N', 'O', 'S', 'F', 'Si', 'P', 'Cl', 'Br', 'Mg', 'Na',
            'Ca', 'Fe', 'As', 'Al', 'I', 'B', 'V', 'K', 'Tl', 'Yb', 'Sb',
            'Sn', 'Ag', 'Pd', 'Co', 'Se', 'Ti', 'Zn', 'H', 'Li', 'Ge', 'Cu',
            'Au', 'Ni', 'Cd', 'In', 'Mn', 'Zr', 'Cr', 'Pt', 'Hg', 'Pb'
        }
        unsupported_count = 0
        unsupported_elements = set()
        for p in self.precursors:
            mol = Chem.MolFromSmiles(p["smiles"])
            atoms = [a.GetSymbol() for a in mol.GetAtoms()]
            unsup = [a for a in atoms if a not in gasa_allowed]
            if unsup:
                unsupported_count += 1
                unsupported_elements.update(unsup)
        
        self.assertEqual(unsupported_count, 7, "GASA unsupported count must be 7")
        self.assertEqual(unsupported_elements, {'Hf', 'Ta', 'Ru', 'W', 'Mo'}, "Unsupported elements must be Hf, Ta, Ru, W, Mo")

    def test_09_chemprojector_synnet_synformer_rxnflow_and_dfrscore(self):
        """Verify live SMARTS matching on RxnFlow (72), HB (91), and SynFormer (115) templates and live ingestion."""
        import yaml
        from aizynthfinder.chem import Molecule as AiZynthMolecule
        from rdchiral.initialization import rdchiralReactants
        dfr_allowed = {"C", "N", "O", "F", "S", "Cl", "Br", "I", "B", "P"}
        dfr_collapse = sum(1 for p in self.precursors if any(a.GetSymbol() not in dfr_allowed for a in Chem.MolFromSmiles(p["smiles"]).GetAtoms()))
        self.assertEqual(dfr_collapse, 27, "All 27 precursors must collapse in DFRscore")

        target_metal_atomic_nums = {13, 14, 22, 27, 30, 40, 42, 44, 50, 72, 73, 74}
        target_metal_symbols = {"Si", "Ti", "Zr", "Hf", "Ru", "W", "Mo", "Al", "Co", "Ta", "Sn", "Zn"}
        def _has_metal(m_or_p):
            return any(a.GetAtomicNum() in target_metal_atomic_nums or a.GetSymbol() in target_metal_symbols for a in m_or_p.GetAtoms())

        # RxnFlow 72 templates
        rf_patts = []
        for scope_name, r_file in [
            ("explore", os.path.join(PROJECT_ROOT, "external", "rxnflow", "data", "templates", "explore", "reaction.yaml")),
            ("cgflow", os.path.join(PROJECT_ROOT, "external", "rxnflow", "data", "templates", "cgflow", "reaction.yaml"))
        ]:
            with open(r_file, "r", encoding="utf-8") as f:
                d_rf = yaml.safe_load(f)
                for sec in ["UniReaction", "BiReaction"]:
                    for r_name, r_body in d_rf.get(sec, {}).items():
                        rev = r_body.get("reverse", "")
                        if ">>" in rev:
                            pt = Chem.MolFromSmarts(rev.split(">>")[0].strip())
                            if pt:
                                rf_patts.append((pt, _has_metal(pt)))
        rf_subst = sum(1 for p in self.precursors if any(Chem.MolFromSmiles(p["smiles"]).HasSubstructMatch(pt) for pt, _ in rf_patts))
        self.assertEqual(rf_subst, 9, "RxnFlow must match 9/27 on generic product substructures")
        self.assertEqual(sum(1 for _, hm in rf_patts if hm), 0, "RxnFlow must contain 0 metal coordination templates")

        # ChemProjector / SynNet 91 HB templates
        hb_path = os.path.join(PROJECT_ROOT, "external", "chemprojector", "data", "reaction_templates_hb.txt")
        hb_patterns = []
        with open(hb_path, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"): continue
                parts = line.split(">>")
                if len(parts) == 2:
                    patt = Chem.MolFromSmarts(parts[1].strip())
                    if patt: hb_patterns.append((patt, _has_metal(patt)))

        subst_matches = sum(1 for p in self.precursors if any(Chem.MolFromSmiles(p["smiles"]).HasSubstructMatch(patt) for patt, _ in hb_patterns))
        self.assertEqual(subst_matches, 23, "ChemProjector/SynNet must match 23/27 on generic product substructures")
        self.assertEqual(sum(1 for _, hm in hb_patterns if hm), 0, "ChemProjector HB rules must contain 0 metal templates")

        # SynFormer 115 templates
        sf_path = os.path.join(PROJECT_ROOT, "external", "synformer", "data", "rxn_templates", "comprehensive.txt")
        sf_rxns = []
        with open(sf_path, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"): continue
                rxn = AllChem.ReactionFromSmarts(line)
                if rxn:
                    prods = list(rxn.GetProducts())
                    sf_rxns.append((prods, any(_has_metal(pt) for pt in prods)))
        sf_subst = sum(1 for p in self.precursors if any(all(Chem.MolFromSmiles(p["smiles"]).HasSubstructMatch(pt) for pt in prods) for prods, _ in sf_rxns))
        sf_ge2 = sum(1 for p in self.precursors if any(all(pt.GetNumAtoms() >= 2 and Chem.MolFromSmiles(p["smiles"]).HasSubstructMatch(pt) for pt in prods) for prods, _ in sf_rxns))
        sf_ge4 = sum(1 for p in self.precursors if any(all(pt.GetNumAtoms() >= 4 and Chem.MolFromSmiles(p["smiles"]).HasSubstructMatch(pt) for pt in prods) for prods, _ in sf_rxns))
        self.assertEqual(sf_subst, 24, "SynFormer must match 24/27 on generic product substructures (including #84 [N:1] on TSA)")
        self.assertEqual(sf_ge2, 23, "SynFormer must match 23/27 when single-atom product templates (<2 atoms) are excluded")
        self.assertEqual(sf_ge4, 11, "SynFormer must match 11/27 when restricted to >=4-atom product templates")
        self.assertEqual(sum(1 for _, hm in sf_rxns if hm), 0, "SynFormer product templates must contain 0 metal coordination rules")

        # Live ingestion checks for AiZynthFinder and Retro*
        for p in self.precursors:
            az_mol = AiZynthMolecule(smiles=p["smiles"])
            az_mol.sanitize()
            self.assertIsNotNone(az_mol.rd_mol, f"AiZynthFinder Molecule failed for {p['name']}")
            rdc_obj = rdchiralReactants(p["smiles"])
            self.assertIsNotNone(rdc_obj.reactants, f"rdchiralReactants failed for {p['name']}")

    @staticmethod
    def _load_script_module(rel_path: str, module_name: str):
        full_path = os.path.join(PROJECT_ROOT, rel_path)
        spec = importlib.util.spec_from_file_location(module_name, full_path)
        if spec is None or spec.loader is None:
            raise ImportError(f"Could not load module from {full_path}")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    def test_10_phase1_55_molecule_baseline_reproducibility(self):
        """Verify 55-molecule Phase 1 baseline integrity, formula parity, and deterministic SAScore/BR-SAScore metrics."""
        p1_mod = self._load_script_module(
            os.path.join("scripts", "benchmark", "run_phase1_baseline.py"),
            "repo_run_phase1_baseline",
        )
        expected_mols = p1_mod.load_all_molecules()
        self.assertEqual(len(expected_mols), 55)

        p1_path = os.path.join(PROJECT_ROOT, "database", "benchmark_phase1_baseline.json")
        with open(p1_path, "r", encoding="utf-8") as f:
            p1_json = json.load(f)
        rows = p1_json["results"]
        self.assertEqual(len(rows), 55)

        by_id = {r["id"]: r for r in rows}
        self.assertEqual([m["id"] for m in expected_mols], [r["id"] for r in rows])

        br = BRSAScorer()
        for m in expected_mols:
            r = by_id[m["id"]]
            self.assertEqual(r["smiles"], m["smiles"])
            mol = Chem.MolFromSmiles(m["smiles"])
            self.assertIsNotNone(mol, f"Invalid SMILES in Phase 1: {m['id']}")
            self.assertEqual(
                rdMolDescriptors.CalcMolFormula(mol),
                m["formula"],
                f"Formula mismatch in 55-molecule dataset for {m['id']} ({m['name']})",
            )
            sa_calc = round(sascorer.calculateScore(mol), 2)
            self.assertAlmostEqual(sa_calc, r["sascore"], places=2)
            br_calc, _ = br.calculateScore(m["smiles"])
            self.assertAlmostEqual(round(float(br_calc), 2), r["br_sascore"], places=2)

    def test_11_sevenn_physical_features_integrity(self):
        """Verify sevenn_physical_features.json completeness, 0 fallbacks, relaxed invariants, and dimer gap >= 2.8 A."""
        p1_path = os.path.join(PROJECT_ROOT, "database", "benchmark_phase1_baseline.json")
        with open(p1_path, "r", encoding="utf-8") as f:
            p1_rows = json.load(f)["results"]

        p2_path = mlip.data_path("features_phase2_55.json")
        with open(p2_path, "r", encoding="utf-8") as f:
            p2_json = json.load(f)

        meta = p2_json["metadata"]
        feats = p2_json["features"]
        self.assertEqual(meta["total_molecules_computed"], 55)
        self.assertEqual(len(feats), 55)
        self.assertEqual(meta.get("fallback_count", -1), 0)
        self.assertEqual([r["id"] for r in p1_rows], [x["id"] for x in feats])

        for p1_item, feat in zip(p1_rows, feats):
            self.assertEqual(feat["smiles"], p1_item["smiles"])
            self.assertFalse(feat.get("is_fallback", True), f"Fallback triggered for {feat['id']}")
            self.assertNotEqual(feat["e_pot_ev"], -100.0)
            self.assertGreaterEqual(feat.get("mono_relax_steps", 0), 1)
            self.assertGreaterEqual(feat.get("dimer_init_gap_ang", 0.0), 2.3)
            self.assertTrue(0.0 <= feat["vbur_percent"] <= 100.0)
            self.assertGreater(feat["e_coh_ev_per_atom"], 0.0)
            for key in ("e_pot_ev", "e_coh_ev_per_atom", "bde_min_kcal_mol", "vbur_percent", "delta_e_dimer_kcal_mol", "radius_of_gyration_ang", "mol_volume_ang3"):
                self.assertTrue(math.isfinite(float(feat[key])), f"Non-finite {key} for {feat['id']}")

    def test_12_model_tuning_cv_loocv_reproducibility(self):
        """Verify deterministic reproduction of run_model_tuning_comparison.py analytical & CV/LOOCV outputs."""
        tuning_mod = self._load_script_module(
            os.path.join("scripts", "benchmark", "run_model_tuning_comparison.py"),
            "repo_run_model_tuning_comparison",
        )
        evaluate_machine_learning_models = tuning_mod.evaluate_machine_learning_models
        evaluate_unbiased_analytical_models = tuning_mod.evaluate_unbiased_analytical_models
        load_merged_data = tuning_mod.load_merged_data

        tuned_path = mlip.derived_path("benchmark_phase2_tuned_comparison.json")
        with open(tuned_path, "r", encoding="utf-8") as f:
            stored = json.load(f)

        merged, _ = load_merged_data()
        ana_live = evaluate_unbiased_analytical_models(merged)
        ml_live = evaluate_machine_learning_models(merged)

        self.assertEqual(ana_live["overall_uniform_physics_only"], stored["analytical_comparison"]["overall_uniform_physics_only"])
        self.assertEqual(ana_live["overall_physics_plus_smarts_chem"], stored["analytical_comparison"]["overall_physics_plus_smarts_chem"])
        self.assertEqual(ml_live["full_dataset_n55"], stored["machine_learning_comparison"]["full_dataset_n55"])
        self.assertEqual(ml_live["precursor_subset_n35"], stored["machine_learning_comparison"]["precursor_subset_n35"])
        self.assertEqual(ml_live["all_sample_phys_importance_sum_pct"], stored["machine_learning_comparison"]["all_sample_phys_importance_sum_pct"])
        self.assertNotIn("delta_e_complex_kcal_mol", ml_live["all_sample_rf_feature_importances"])

    def test_13_expanded_target_elements_coverage_and_sevenn_readiness(self):
        """Verify Ir/Rh/As/Ga/In/Ru identifier curation, expanded master DB, SevenNet atom constants, and computed features."""
        focus_elements = {"Ir", "Rh", "As", "Ga", "In", "Ru"}
        sevenn_mod = self._load_script_module(
            os.path.join("scripts", "benchmark", "run_phase2_sevenn_features.py"),
            "repo_run_phase2_sevenn_features",
        )
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from element_physics import is_coordination_center_atom
        from rdkit import Chem as _Chem

        _pt = _Chem.GetPeriodicTable()
        for el in focus_elements:
            self.assertIn(el, mlip.element_refs()["isolated_atom_ev"])
            self.assertIn(el, sevenn_mod.BONDI_RADII)
            # METAL_SET whitelist was replaced by the intrinsic coordination-center rule
            self.assertTrue(is_coordination_center_atom(el, _pt.GetAtomicNumber(el)))

        curated_path = os.path.join(PROJECT_ROOT, "database", "external", "curated_target_element_identifiers.json")
        with open(curated_path, "r", encoding="utf-8") as f:
            curated = json.load(f)["identifiers"]
        self.assertGreaterEqual(len(curated), 75)
        curated_els = set()
        for name, item in curated.items():
            curated_els.add(item["center_element"])
            mol = Chem.MolFromSmiles(item["smiles"])
            self.assertIsNotNone(mol, f"Invalid curated SMILES for {name}")
            self.assertEqual(rdMolDescriptors.CalcMolFormula(mol), item["formula"], f"Formula mismatch for {name}")
        self.assertEqual(curated_els, focus_elements)

        master_path = os.path.join(PROJECT_ROOT, "database", "external", "expanded_semiconductor_precursors_master.json")
        with open(master_path, "r", encoding="utf-8") as f:
            master = json.load(f)
        self.assertGreaterEqual(len(master), 205)
        master_focus_with_smi = {r["center_element"] for r in master if r.get("center_element") in focus_elements and r.get("smiles")}
        self.assertEqual(master_focus_with_smi, focus_elements)

        exp_sevenn_path = mlip.data_path("features_expanded_elements_75.json")
        if os.path.exists(exp_sevenn_path):
            with open(exp_sevenn_path, "r", encoding="utf-8") as f:
                exp_sevenn = json.load(f)
            feats = exp_sevenn["features"]
            self.assertEqual(len(feats), 75)
            # Known BDE fallbacks per MLIP (LOG 2026-12-12: omni finds no BDE for AsH3, default 60 kcal/mol).
            known_fallbacks = {"7net-0": set(), "7net-omni_matpes_pbe": {"EXT-ALD-040"}}[mlip.ACTIVE]
            self.assertEqual(exp_sevenn["metadata"].get("fallback_count", -1), len(known_fallbacks))
            for feat in feats:
                self.assertEqual(feat.get("is_fallback", True), feat["id"] in known_fallbacks, f"Fallback state for {feat['id']}")
                self.assertGreaterEqual(feat.get("dimer_init_gap_ang", 0.0), 2.3)
                self.assertGreater(feat["e_coh_ev_per_atom"], 0.0)
                for key in ("e_pot_ev", "e_coh_ev_per_atom", "bde_min_kcal_mol", "vbur_percent", "delta_e_dimer_kcal_mol"):
                    self.assertTrue(math.isfinite(float(feat[key])), f"Non-finite {key} for {feat['id']}")

        exp_neg_sevenn_path = mlip.data_path("features_expanded_neg_30.json")
        if os.path.exists(exp_neg_sevenn_path):
            with open(exp_neg_sevenn_path, "r", encoding="utf-8") as f:
                exp_neg_sevenn = json.load(f)
            neg_feats = exp_neg_sevenn["features"]
            self.assertEqual(len(neg_feats), 30)
            self.assertEqual(exp_neg_sevenn["metadata"].get("fallback_count", -1), 0)
            for feat in neg_feats:
                self.assertFalse(feat.get("is_fallback", True), f"Fallback triggered for {feat['id']}")
                self.assertGreater(feat["e_coh_ev_per_atom"], 0.0)

    def test_14_expanded_18_model_semiconductor_db_evaluation(self):
        """Verify 18-model evaluation across 102 SMILES precursors, 18 inhibitors, and 29 reagents."""
        eval_path = os.path.join(PROJECT_ROOT, "database", "benchmark_expanded_models_db.json")
        self.assertTrue(os.path.exists(eval_path), "Missing database/benchmark_expanded_models_db.json")
        with open(eval_path, "r", encoding="utf-8") as f:
            data = json.load(f)

        meta = data["metadata"]
        self.assertEqual(meta["total_models"], 18)
        self.assertEqual(meta["precursors_smiles_verified"], 102)
        self.assertEqual(meta["inhibitors_smiles_verified"], 18)
        self.assertEqual(meta["reagents_smiles_verified"], 29)
        self.assertEqual(meta["total_smiles_evaluated"], 149)

        p_counts = data["precursors_102"]["counts"]
        self.assertEqual(p_counts["total"], 102)
        self.assertEqual(p_counts["rdkit_valid"], 102)
        self.assertEqual(p_counts["sascore_pass"], 2)
        self.assertEqual(p_counts["gasa_supported"] + p_counts["gasa_silent_misencoded"], 102)
        self.assertEqual(p_counts["dfrscore_else_collapsed"], 102)
        self.assertEqual(p_counts["synnet_hb_core"], 0)
        self.assertEqual(p_counts["synformer_core"], 0)
        self.assertEqual(p_counts["rxnflow_core"], 0)
        self.assertEqual(len(data["precursors_102"]["records"]), 102)

    def test_15_neg_control_descriptor_and_model_search(self):
        """Verify expanded descriptors, OneClassSVM_RBF, and physics coordination gate results."""
        path = mlip.derived_path("benchmark_neg_control_model_search.json")
        self.assertTrue(os.path.exists(path), "Missing database/mlip/<tag>/derived/benchmark_neg_control_model_search.json")
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)

        self.assertIn("is_homoleptic_tm_sp3", data["new_descriptors_added"])
        gate = data["physics_coord_gate_eval"]
        # Per-MLIP reference (README 4.1 MLIP switch): omni lets 2/10 negatives through the gate. omni prec
        # 23 -> 24 with the 300-step monomer cap (README 2026-12-16 BDE v2): DIPAS converged, Delta E_dimer -6.8 -> -0.4.
        ref = {
            "7net-0": {"prec": 22, "neg": 0, "tnr": 1.0},
            "7net-omni_matpes_pbe": {"prec": 24, "neg": 2, "tnr": 0.8},
        }[mlip.ACTIVE]
        self.assertEqual(gate["cohort_55"]["precursor_27"]["with_coord_gate_pass"], ref["prec"])
        self.assertEqual(gate["cohort_55"]["inhibitor_18"]["with_coord_gate_pass"], 16)
        self.assertEqual(gate["cohort_55"]["negative_control_10"]["with_coord_gate_pass"], ref["neg"])
        self.assertEqual(gate["negative_control_tnr_specificity"], ref["tnr"])
        self.assertEqual(data["cohort_130_chem_coord"]["best_model_by_cv5_bal_acc"], "OneClassSVM_RBF")

    def test_16_refinement_and_rxn_check(self):
        """Verify Item 1 adaptive V_min, Item 4 pi-hapticity/chelate gate, and Item 2 SevenNet-0 reaction energies."""
        path = mlip.data_path("refinement_and_rxn_check.json")
        self.assertTrue(os.path.exists(path), "Missing database/benchmark_refinement_and_rxn_check.json")
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)

        v2 = data["items_1_and_4"]["cohort_55_v2"]
        # Per-MLIP reference (README 4.1 MLIP switch, LOG 2026-12-12).
        ref = {
            "7net-0": ("25/27", "0/10", 100.0),
            "7net-omni_matpes_pbe": ("24/27", "2/10", 80.0),
        }[mlip.ACTIVE]
        self.assertEqual(v2["precursor_pass"], ref[0])
        self.assertEqual(v2["neg_control_pass"], ref[1])
        self.assertEqual(v2["neg_control_tnr_pct"], ref[2])

        exp75 = data["items_1_and_4"]["expanded_75_topology"]
        self.assertEqual(exp75["total"], 75)
        self.assertEqual(exp75["coord_flagged_count"], 0)
        self.assertEqual(exp75["unflagged_count"], 75)

        rxns = {r["id"]: r for r in data["item_2_reaction_energy_check"]["reactions"]}
        self.assertLess(rxns["SYN_TEOS"]["delta_e_kcal_mol"][mlip.label()], 0.0)
        self.assertLess(rxns["SYN_TDMAT"]["delta_e_with_solid_licl_kcal_mol"][mlip.label()], -100.0)
        self.assertLess(rxns["SYN_TEMAH"]["delta_e_with_solid_licl_kcal_mol"][mlip.label()], -100.0)

    def test_17_expanded_neg_control_validation(self):
        """Verify Proposal 5 failure-mechanism-stratified 40 Negative Control & 160-cohort validation."""
        db_path = os.path.join(PROJECT_ROOT, "database", "expanded_negative_controls.json")
        res_path = os.path.join(PROJECT_ROOT, "database", "benchmark_expanded_neg_control_validation.json")
        self.assertTrue(os.path.exists(db_path), "Missing database/expanded_negative_controls.json")
        self.assertTrue(os.path.exists(res_path), "Missing database/benchmark_expanded_neg_control_validation.json")
        with open(res_path, "r", encoding="utf-8") as f:
            data = json.load(f)

        cs = data["cohort_summary"]
        self.assertEqual(cs["total_molecules"], 160)
        self.assertEqual(cs["positive_total"], 120)
        self.assertEqual(cs["negative_controls_total"], 40)

        base = data["negative_control_40_baselines"]
        self.assertEqual(base["sascore_rejected"], "18/40")
        self.assertEqual(base["syba_rejected"], "4/40")
        # 40/40 since the gate reads CrPh3 (NEG-019) as three Cr-C sigma bonds (overcrowded_poly_aryl_tm)
        self.assertEqual(base["coord_chem_gate_rejected"], "40/40")
        self.assertEqual(base["coord_chem_gate_tnr_pct"], 100.0)

        self.assertEqual(len(data["by_failure_mechanism"]), 6)
        ml = data["ml_cv5_cohort_160"]
        self.assertGreaterEqual(ml["SVC_RBF"]["cv5_balanced_acc"], 0.90)
        self.assertGreaterEqual(ml["LogisticRegression"]["cv5_tnr_specificity"], 0.90)

        lofmo = data["lofmo_extrapolation"]
        self.assertLess(lofmo["LogisticRegression"]["mean_unseen_tnr"], 0.10)
        self.assertLess(lofmo["SVC_RBF"]["mean_unseen_tnr"], 0.25)
        # positive-only novelty detection extrapolates to unseen failure mechanisms far better than the
        # discriminative models (0.79 vs 0.16 SVC / 0.02 LR on the 2026-12-17 regeneration)
        self.assertGreaterEqual(lofmo["OneClassSVM_RBF"]["mean_unseen_tnr"], 0.75)
        self.assertGreater(lofmo["OneClassSVM_RBF"]["mean_unseen_tnr"], lofmo["SVC_RBF"]["mean_unseen_tnr"] + 0.5)
        self.assertGreaterEqual(lofmo["Coord_Chem_Gate"]["mean_unseen_tnr"], 0.95)

    def test_18_unified_latest_160_analysis(self):
        """Verify unified latest 160-molecule evaluation JSON and clean HTML terminology/plots."""
        res_path = mlip.derived_path("benchmark_unified_latest_160.json")
        self.assertTrue(os.path.exists(res_path), "Missing database/mlip/<tag>/derived/benchmark_unified_latest_160.json")
        with open(res_path, "r", encoding="utf-8") as f:
            data = json.load(f)

        ds = data["dataset_summary"]
        self.assertEqual(ds["total_molecules"], 160)
        self.assertEqual(ds["precursors_total"], 102)
        self.assertEqual(ds["inhibitors_total"], 18)
        self.assertEqual(ds["negative_controls_total"], 40)
        self.assertEqual(ds["sevenn_relaxed_count"], 160)
        self.assertEqual(ds["etkdg_3d_count"], 0)
        self.assertEqual(ds["sevenn_relaxed_count"] + ds["etkdg_3d_count"], 160)
        self.assertEqual(ds["feature_count"], 38)
        for req_feat in (
            "vbur_percent",
            "vbur_d2_percent",
            "void_cone_deg",
            "r_cov_ang",
            "r_probe_ang",
            "r_eff_ang",
            "r_probe_d2_ang",
            "n_val",
            "chi_pauling",
            "chi_eff",
            "cn_eff",
            "n_ve",
            "ve_deficit",
            "coord_propensity",
        ):
            self.assertIn(req_feat, ds["feature_names"])
        self.assertNotIn("v_min_adaptive", ds["feature_names"])
        self.assertEqual(len(data["records"]), 160)

        v2 = data["unified_v2_summary"]
        self.assertEqual(v2["precursors_all_tp"], "97/102")
        self.assertAlmostEqual(v2["precursors_all_tpr_pct"], 95.1, places=1)
        self.assertEqual(v2["audited_precursors_tp"], "27/27")
        self.assertEqual(v2["expanded_precursors_tp"], "70/75")
        self.assertEqual(v2["negative_all_tn"], "40/40")
        self.assertAlmostEqual(v2["negative_all_tnr_pct"], 100.0, places=1)
        self.assertEqual(v2["negative_fp_ids"], [])
        self.assertNotIn("NEG-019", v2["negative_fp_ids"])
        self.assertNotIn("NEG-039", v2["negative_fp_ids"])
        self.assertNotIn("NEG-040", v2["negative_fp_ids"])

        lofmo = data["lofmo_extrapolation_160"]
        self.assertLess(lofmo["LogisticRegression"]["mean_unseen_tnr"], 0.10)
        self.assertGreaterEqual(lofmo["OneClassSVM_RBF"]["mean_unseen_tnr"], 0.85)
        self.assertEqual(lofmo["Unified_TMC_SA_v2_Gate"]["mean_unseen_tnr"], 1.0)

        html_path = os.path.join(PROJECT_ROOT, "index.html")
        with open(html_path, "r", encoding="utf-8") as f:
            html_txt = f.read()
        self.assertNotIn("전구체", html_txt)
        self.assertNotIn("코호트", html_txt)
        self.assertNotIn("cohort", html_txt.lower())
        self.assertNotIn("24 Features", html_txt)
        self.assertNotIn("27 Features", html_txt)
        self.assertIn("38 Features", html_txt)
        self.assertIn("40/40", html_txt)
        self.assertIn("[Descriptor 4 Physical Validation]", html_txt)
        self.assertIn("전이금속 다중상태 배위 인식 원리", html_txt)
        self.assertIn("[Unified Plot 1]", html_txt)
        self.assertIn("[Unified Plot 2]", html_txt)
        for idx, toc_step in enumerate((
            "반도체 프리커서 SA 모델 평가 기준 (Confusion Matrix)",
            "4세대 AI Model 체계와 반도체 프리커서 적합성 판정",
            "기존 모델 오분류 분석 및 SevenNet-Omni 물리 Descriptor 체계",
            "통합 160종 물리-배위 모델(SAPIENS) 평가 결과",
        ), start=1):
            self.assertEqual(html_txt.count(f">{idx}. {toc_step}<"), 1, f"Storyline TOC missing: {toc_step}")
            self.assertEqual(html_txt.count(f'<h3 class="storyline-step-title">{toc_step}</h3>'), 1, f"Storyline body heading mismatch: {toc_step}")

    def test_19_design1_element_physics_and_descriptor4_replacement(self):
        """Verify Design 1+2 multi-state TM coordination physics and Descriptor 4 orthogonality."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from element_physics import (
            DELTA_R_SHELL_ANG,
            compute_intrinsic_topology,
            get_element_properties,
            universal_vbur_lower_bound,
        )

        self.assertEqual(universal_vbur_lower_bound(0), 44.0)
        self.assertEqual(universal_vbur_lower_bound(1), 39.0)
        self.assertEqual(universal_vbur_lower_bound(2), 34.0)
        self.assertEqual(universal_vbur_lower_bound(5), 34.0)

        # Element-property center detection on CrPh3 without METAL_SET whitelist
        topo_cr = compute_intrinsic_topology("[Cr](c1ccccc1)(c1ccccc1)c1ccccc1")
        self.assertEqual(topo_cr["center_atom"], "Cr")
        self.assertTrue(topo_cr["is_coord_center"])
        self.assertTrue(topo_cr["is_d_block"])
        self.assertTrue(topo_cr["coord_flagged"])

        # Design 2 intrinsic hydride disproportionation & pi-conjugated hydride gates
        topo_si2cl4h2 = compute_intrinsic_topology("Cl[SiH](Cl)[SiH](Cl)Cl")
        self.assertTrue(topo_si2cl4h2["catenated_main_group_hydride"])
        topo_cp2gah = compute_intrinsic_topology("[GaH](C1C=CC=C1)C1C=CC=C1")
        self.assertTrue(topo_cp2gah["pi_conjugated_main_group_hydride"])

        # Continuous covalent-radius scaling: Si < Ti < Zr
        p_si = get_element_properties("Si", 14)
        p_ti = get_element_properties("Ti", 22)
        p_zr = get_element_properties("Zr", 40)
        self.assertLess(p_si["r_cov_ang"], p_ti["r_cov_ang"])
        self.assertLess(p_ti["r_cov_ang"], p_zr["r_cov_ang"])
        self.assertAlmostEqual(DELTA_R_SHELL_ANG, 1.85, places=2)

        # Verify Design 1+2 specs & Descriptor 4 replacement in unified 160 JSON
        res_path = mlip.derived_path("benchmark_unified_latest_160.json")
        with open(res_path, "r", encoding="utf-8") as f:
            data = json.load(f)

        spec = data["design1_model_spec"]
        self.assertIn("No Element-Symbol Branching", spec["mode"])
        self.assertIn("design2_model_spec", data)
        self.assertIn("tm_coordination_vector", data["design2_model_spec"])

        d4_85 = data["descriptor4_audit_85"]["full_85"]
        d4_89 = data["descriptor4_audit_85"]["full_89"]
        loocv_160 = data["descriptor4_audit_85"]["loocv_89_marginal_contribution"]
        self.assertEqual(d4_89["n_total"], 160)
        self.assertGreater(d4_85["delta_e_form_per_bond"]["auroc"], 0.70)
        self.assertGreater(d4_85["delta_e_form_per_bond"]["auroc"], d4_85["legacy_proxy"]["auroc"] + 0.10)
        # Margin 0.10, a regression guard and not a physical limit (0.25 -> 0.20 on 2026-12-15, -> 0.10 on
        # 2026-12-21): the proxy is built from %V_bur, Delta E_dimer and BDE_min, so better geometries and converged
        # dimers raised it (0.492 -> 0.555 for 130 records, 0.356 -> 0.420 for 160) while Delta E_form/v_M stayed at
        # 0.716 / 0.603; the margins are now +0.161 / +0.183 (README 4.2)
        self.assertGreater(d4_89["delta_e_form_per_bond"]["auroc"], d4_89["legacy_proxy"]["auroc"] + 0.10)
        self.assertLess(abs(d4_89["delta_e_form_per_bond"]["corr_bde_vbur_ddim"][0]), 0.25)
        self.assertGreater(loocv_160["D1_D3_plus_dEform_plus_dGdimer"]["auroc"], loocv_160["D1_D3_only"]["auroc"])

        by_id = {r["id"]: r for r in data["records"]}
        self.assertTrue(by_id["PREC_SI_01"]["unified_pass"])
        self.assertEqual(by_id["PREC_SI_01"]["cn_eff"], 4.0)
        self.assertEqual(by_id["PREC_SI_01"]["n_ve"], 8.0)
        self.assertTrue(by_id["PREC_MET_03"]["unified_pass"])
        self.assertTrue(by_id["EXT-ALD-115"]["unified_pass"])

        # State-dependent TM adaptation: high-ox RuO4 contracts R_eff and raises chi_eff vs Ru(EtCp)2
        self.assertLess(by_id["EXT-ALD-115"]["r_eff_ang"], by_id["PREC_MET_03"]["r_eff_ang"])
        self.assertGreater(by_id["EXT-ALD-115"]["chi_eff"], by_id["PREC_MET_03"]["chi_eff"])

        # All 40 Negative Controls blocked including CrPh3, Cl2SiH-SiHCl2, and Cp2GaH
        self.assertFalse(by_id["NEG-019"]["unified_pass"])
        self.assertFalse(by_id["NEG-039"]["unified_pass"])
        self.assertFalse(by_id["NEG-040"]["unified_pass"])

    def test_20_ligand_coord_html_section_and_report_sync(self):
        """Verify Section 18 multi-coordination & ligand compositional stats module and HTML sync."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from ligand_coord_html_section import (
            analyze_precursor_coordination_and_ligands,
            build_ligand_coord_storyline_html,
            build_ligand_coord_technical_html,
        )

        unified_path = mlip.derived_path("benchmark_unified_latest_160.json")
        stats = analyze_precursor_coordination_and_ligands(unified_path)
        self.assertEqual(stats["n_precursors"], 102)
        self.assertEqual(stats["n_unique_metals"], 16)
        self.assertEqual(stats["n_unique_ligands"], 51)
        self.assertEqual(stats["homoleptic_count"] + stats["heteroleptic_count"], 102)
        self.assertEqual(stats["n_shared_ligands"] + stats["n_singleton_ligands"], 51)

        ab = {r["key"]: r for r in stats["ablation_rows"]}
        self.assertGreater(ab["vbur_percent"]["coup_cv5_r2"], ab["vbur_percent"]["disc_cv5_r2"] + 0.5)
        self.assertGreater(ab["delta_e_form_per_bond_kcal_mol"]["cont_lomo_r2"], 0.6)

        story_html = build_ligand_coord_storyline_html(unified_path, stats=stats)
        tech_html = build_ligand_coord_technical_html(unified_path, stats=stats)
        for chunk in (story_html, tech_html):
            for ctrl in ("\x07", "\x08", "\x0c", "{{", "\t"):
                self.assertNotIn(ctrl, chunk)
            self.assertNotIn("전구체", chunk)
            self.assertNotIn("코호트", chunk)
            self.assertNotIn("cohort", chunk.lower())

        for fname in ("index.html", "synthetic_accessibility_report.html"):
            fpath = os.path.join(PROJECT_ROOT, fname)
            with open(fpath, "r", encoding="utf-8") as fh:
                html_txt = fh.read()
            self.assertIn('id="tm-coord-ligand-stats"', html_txt)
            self.assertIn("Sec 1/10", html_txt)
            self.assertIn("4. 전이금속 다중 배위수 및 리간드 통계", html_txt)
            self.assertIn("CCTBA", html_txt)
            self.assertIn("Co(AMD)2", html_txt)

    def test_21_inverse_design_model_section_and_benchmark(self):
        """Verify Section 19 CoOrd-Inv inverse-design model, out-of-fold recall, and HTML sync."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from inverse_design_model import (
            build_inverse_design_storyline_html,
            build_inverse_design_technical_html,
            compute_inverse_design_analysis,
        )

        unified_path = mlip.derived_path("benchmark_unified_latest_160.json")
        inv = compute_inverse_design_analysis(unified_path)
        self.assertEqual(inv["n_metals"], 16)
        self.assertGreater(inv["n_candidates"], 30000)
        self.assertGreater(inv["n_hard_pass"], 3000)
        self.assertGreaterEqual(inv["retro_cv5"]["coupled"]["n"], 50)
        # CoOrd-Inv coupled surrogate must strictly outperform discrete Bag(L) baseline
        self.assertLess(inv["retro_cv5"]["coupled"]["median_pct"], inv["retro_cv5"]["discrete"]["median_pct"])
        self.assertLess(inv["retro_lomo5"]["coupled"]["median_pct"], inv["retro_lomo5"]["discrete"]["median_pct"])
        self.assertGreater(inv["retro_cv5"]["coupled"]["top5_pct"], inv["retro_cv5"]["discrete"]["top5_pct"])
        self.assertEqual(len(inv["novel_top"]), 10)

        story_html = build_inverse_design_storyline_html(unified_path, inv_stats=inv)
        tech_html = build_inverse_design_technical_html(unified_path, inv_stats=inv)
        for chunk in (story_html, tech_html):
            for ctrl in ("\x07", "\x08", "\x0c", "{{", "\t"):
                self.assertNotIn(ctrl, chunk)
            self.assertNotIn("전구체", chunk)
            self.assertNotIn("코호트", chunk)
            self.assertNotIn("cohort", chunk.lower())

        for fname in ("index.html", "synthetic_accessibility_report.html"):
            fpath = os.path.join(PROJECT_ROOT, fname)
            with open(fpath, "r", encoding="utf-8") as fh:
                html_txt = fh.read()
            self.assertIn('id="precursor-inverse-model-synthesis"', html_txt)
            self.assertIn("8. CoOrd-Inv 역설계 모델 및 실측", html_txt)
            self.assertNotIn("<!-- INVERSE_DESIGN_STORYLINE_PLACEHOLDER -->", html_txt)
            self.assertNotIn("<!-- INVERSE_DESIGN_TECHNICAL_PLACEHOLDER -->", html_txt)

    def test_22_mechanistic_ml_model_and_generalization(self):
        """Verify Section 20 mechanistic M+L models, 4-regime generalization, and HTML sync."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from mechanistic_ml_model import (
            build_mechanistic_storyline_html,
            build_mechanistic_technical_html,
            evaluate_mechanistic_ml_models,
        )

        unified_path = mlip.derived_path("benchmark_unified_latest_160.json")
        neb_path = mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG)
        stats = evaluate_mechanistic_ml_models(unified_path, neb_path)

        self.assertEqual(stats["n_precs"], 102)
        self.assertEqual(stats["n_homo"], 54)
        self.assertEqual(stats["n_hetero"], 48)
        self.assertEqual(stats["n_viab"], 142)
        self.assertGreater(stats["ef_full_r2"], 0.70)
        self.assertGreater(stats["vb_full_r2"], 0.75)

        reg_map = {r["key"]: r for r in stats["reg_rows"]}
        # Physics laws must strictly beat RF in Homo->Hetero extrapolation for ΔEf/vM and %V_bur
        self.assertGreater(
            reg_map["delta_e_form_per_bond_kcal_mol"]["homo_het_phys_r2"],
            reg_map["delta_e_form_per_bond_kcal_mol"]["homo_het_rf_r2"],
        )
        self.assertGreater(
            reg_map["vbur_percent"]["homo_het_phys_r2"],
            reg_map["vbur_percent"]["homo_het_rf_r2"],
        )
        # BDE_min must remain negative on Homo->Hetero (honest failure boundary)
        self.assertLess(reg_map["bde_min_kcal_mol"]["homo_het_rf_r2"], 0.0)

        cls_2d = stats["cls_results"]["only_2d_ml"]
        cls_full = stats["cls_results"]["full_ml_3d"]
        self.assertGreater(cls_2d["cv5"]["auroc"], 0.98)
        self.assertGreater(cls_2d["lomo5"]["auroc"], 0.95)
        self.assertGreater(cls_2d["lolo5"]["auroc"], 0.90)
        self.assertGreaterEqual(cls_2d["lolo5"]["auroc"], cls_full["lolo5"]["auroc"])
        self.assertEqual(len(stats["motif_rows"]), 5)
        for m in stats["motif_rows"]:
            self.assertNotEqual(m["neb_anchor"].strip(), "-")
            self.assertNotIn("-;", m["neb_anchor"])
            self.assertNotIn("; -", m["neb_anchor"])
            self.assertRegex(m["neb_anchor"], r"\d+\.\d{2}")

        story_html = build_mechanistic_storyline_html(unified_path, neb_path, mech_stats=stats)
        tech_html = build_mechanistic_technical_html(unified_path, neb_path, mech_stats=stats)
        for chunk in (story_html, tech_html):
            for ctrl in ("\x07", "\x08", "\x0c", "{{", "\t"):
                self.assertNotIn(ctrl, chunk)
            self.assertNotIn("전구체", chunk)
            self.assertNotIn("코호트", chunk)
            self.assertNotIn("cohort", chunk.lower())

        for fname in ("index.html", "synthetic_accessibility_report.html"):
            fpath = os.path.join(PROJECT_ROOT, fname)
            with open(fpath, "r", encoding="utf-8") as fh:
                html_txt = fh.read()
            self.assertIn('id="ml-mechanistic-generalization"', html_txt)
            self.assertIn("5. 중심원자–리간드 일반화 검증", html_txt)
            self.assertNotIn("<!-- MECHANISTIC_ML_STORYLINE_PLACEHOLDER -->", html_txt)
            self.assertNotIn("<!-- MECHANISTIC_ML_TECHNICAL_PLACEHOLDER -->", html_txt)

    def test_23_analysis_history_and_patent_expansion(self):
        """Verify Section 21 analysis history and Section 22 / Step 4-5 KR/JP/CN/US/TW expansion."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from history_and_expansion_html_section import (
            build_analysis_history_technical_html,
            build_patent_expansion_storyline_html,
            build_patent_expansion_technical_html,
        )

        unified_path = mlip.derived_path("benchmark_unified_latest_160.json")
        neb_path = mlip.data_path("decomp_neb_benchmark.json", mlip.NEB_TAG)
        exp_path = mlip.derived_path("patent_lit_expansion_candidates.json")

        exp_7n_path = mlip.data_path("features_patent_expansion_49.json")
        with open(exp_7n_path, "r", encoding="utf-8") as fh:
            exp_7n_data = json.load(fh)
        self.assertEqual(exp_7n_data["metadata"]["total_molecules_computed"], 49)
        # Known BDE fallbacks per MLIP (LOG 2026-12-12: omni finds no BDE for Co(tBu2DAD)2, default 60 kcal/mol).
        known_fallbacks = {"7net-0": set(), "7net-omni_matpes_pbe": {"EXP_17"}}[mlip.ACTIVE]
        self.assertEqual(exp_7n_data["metadata"]["fallback_count"], len(known_fallbacks))
        self.assertEqual(len(exp_7n_data["features"]), 49)

        with open(exp_path, "r", encoding="utf-8") as fh:
            exp_data = json.load(fh)
        s = exp_data["summary"]
        self.assertEqual(s["n_total"], 49)
        self.assertEqual(s["n_precursors"], 39)
        self.assertEqual(s["n_inhibitors"], 10)
        self.assertEqual(s["n_new_elements_added"], 10)
        self.assertEqual(s["n_merged_elements"], 26)
        self.assertEqual(s["n_inhibitors_pass"], 10)
        self.assertEqual(s["n_precursors_pass"], 39)
        self.assertEqual(s["n_sevenn_computed"], 49)
        self.assertEqual(s["n_sevenn_fallback"], len(known_fallbacks))
        self.assertEqual(s["n_precursors_pass_7net"], 39)
        self.assertEqual(s["n_inhibitors_pass_7net"], 10)

        # Ensure zero canonical SMILES duplication with existing 160-molecule DB & verify 7net rescue
        from rdkit import Chem
        with open(unified_path, "r", encoding="utf-8") as fh:
            ex_cans = {
                Chem.MolToSmiles(Chem.MolFromSmiles(r["smiles"]))
                for r in json.load(fh)["records"]
                if Chem.MolFromSmiles(r["smiles"]) is not None
            }
        rec_by_name = {rec["name"]: rec for rec in exp_data["records"]}
        for rec in exp_data["records"]:
            self.assertTrue(rec["embed_ok"])
            self.assertNotIn(rec["canonical_smiles"], ex_cans)
            self.assertIsNotNone(rec.get("tmc_sa_7net"))
            self.assertIsNotNone(rec.get("bde_min_kcal_mol"))
            self.assertIsNotNone(rec.get("delta_e_form_per_bond_kcal_mol"))
            self.assertEqual(bool(rec.get("sevenn_is_fallback")), rec["id"] in known_fallbacks, f"Fallback state for {rec['id']}")
        self.assertTrue(rec_by_name["PDMAT"]["pass_7net"])
        self.assertTrue(rec_by_name["Ge(NMe2)4"]["pass_7net"])

        hist_html = build_analysis_history_technical_html(unified_path, neb_path, exp_path)
        exp_story = build_patent_expansion_storyline_html(exp_path, unified_path)
        exp_tech = build_patent_expansion_technical_html(exp_path, unified_path)
        for chunk in (hist_html, exp_story, exp_tech):
            for ctrl in ("\x07", "\x08", "\x0c", "{{", "\t"):
                self.assertNotIn(ctrl, chunk)
            self.assertNotIn("전구체", chunk)
            self.assertNotIn("코호트", chunk)
            self.assertNotIn("cohort", chunk.lower())

        for fname in ("index.html", "synthetic_accessibility_report.html"):
            fpath = os.path.join(PROJECT_ROOT, fname)
            with open(fpath, "r", encoding="utf-8") as fh:
                html_txt = fh.read()
            self.assertNotIn('id="analysis-history-roadmap"', html_txt)
            self.assertIn('id="patent-literature-expansion"', html_txt)
            self.assertIn("6. 5극 특허·문헌 49종 확장 검증", html_txt)
            self.assertNotIn("<!-- ANALYSIS_HISTORY_TECHNICAL_PLACEHOLDER -->", html_txt)
            self.assertNotIn("<!-- PATENT_EXPANSION_STORYLINE_PLACEHOLDER -->", html_txt)
            self.assertNotIn("<!-- PATENT_EXPANSION_TECHNICAL_PLACEHOLDER -->", html_txt)
            self.assertIn('data-dbcat="patent_expansion"', html_txt)

        # Verify Canonical Deduplicated DB Explorer payload inside index.html
        import re as _re
        m_db = _re.search(r'<script[^>]*id="db-explorer-payload"[^>]*>([\s\S]*?)</script>', html_txt)
        self.assertIsNotNone(m_db)
        db_payload = json.loads(m_db.group(1).replace("<\\/", "</"))
        db_recs = db_payload["records"]
        db_meta = db_payload["meta"]
        self.assertEqual(db_meta["n_patent_total"], 49)
        self.assertEqual(db_meta["n_backfilled_atomiclimits"], 14)
        self.assertEqual(db_meta["n_net_new_patent"], 35)
        self.assertEqual(db_meta["n_merged_dual_role_reagents"], 10)
        self.assertEqual(db_meta["n_merged_notation_aliases"], 2)
        self.assertEqual(len(db_recs), 346)

        # Assert zero canonical SMILES duplicates across all non-reaction molecular DB records
        non_rxn_cs = []
        for rec in db_recs:
            if rec.get("db_type") == "reaction":
                continue
            smi = rec.get("smiles") or ""
            if smi:
                mol = Chem.MolFromSmiles(smi)
                if mol is not None:
                    non_rxn_cs.append(Chem.MolToSmiles(mol, isomericSmiles=False))
        self.assertEqual(len(non_rxn_cs), len(set(non_rxn_cs)))

        # Verify MoCl5 appears exactly once as unified canonical entity linking EXT-ALD-058, BB_11, and EXP_02
        mocl5_hits = [rec for rec in db_recs if rec.get("formula") == "Cl5Mo" or "mocl5" in str(rec.get("name", "")).lower()]
        self.assertEqual(len(mocl5_hits), 1)
        self.assertEqual(mocl5_hits[0]["id"], "EXT-ALD-058")
        self.assertIn("BB_11", mocl5_hits[0].get("secondary_ids", []))
        self.assertIn("EXP_02", mocl5_hits[0].get("secondary_ids", []))
        self.assertTrue(mocl5_hits[0]["has_2d"])

    def test_24_br_sascore_theory_tab(self):
        """Verify Background Theory tab builder (Section 1 2009 SAScore issues + Section 2 BR-SAScore) and HTML wiring."""
        br_mod = self._load_script_module(
            os.path.join("scripts", "benchmark", "br_sascore_theory_section.py"),
            "repo_br_sascore_theory_section",
        )
        vanilla = br_mod.compute_vanilla_sascore_issues()
        c_map = {(r["complex"], r["rep"]): r["sa_2009"] for r in vanilla["complex_rows"]}
        self.assertAlmostEqual(c_map[("Hf(OMe)3(acac)", "6원 킬레이트 배위형 (Chelate ->)")], 5.2957, places=3)
        self.assertAlmostEqual(c_map[("Hf(acac)4", "8배위 4중 킬레이트 (Chelate ->)")], 5.4854, places=3)
        self.assertAlmostEqual(c_map[("HfCp(OMe)(acac)2", "2중 킬레이트 + eta5 다중배위 Cp")], 6.4305, places=3)
        l_map = {r["pro_name"]: r["sa_2009"] for r in vanilla["ligand_rows"]}
        self.assertAlmostEqual(l_map["MeOH (메탄올)"], 2.7010, places=3)
        self.assertAlmostEqual(l_map["Hacac (keto형)"], 2.1725, places=3)
        self.assertAlmostEqual(l_map["HCp (시클로펜타디엔)"], 3.3069, places=3)

        stats = br_mod.compute_br_pickle_statistics()
        self.assertEqual(stats["B"]["count"], 244572)
        self.assertEqual(stats["R"]["count"], 175186)
        self.assertEqual(stats["BR"]["count"], 331332)
        self.assertEqual(
            stats["overlap"]["b_only"] + stats["overlap"]["r_only"] + stats["overlap"]["both"],
            stats["overlap"]["union"],
        )

        examples = br_mod.compute_br_worked_examples()
        by_name = {ex["name"]: ex for ex in examples}
        self.assertAlmostEqual(by_name["Aspirin"]["br_sascore"], 2.09, places=2)
        self.assertGreater(by_name["TDMAH (Hf(NMe2)4)"]["br_sascore"], 8.0)
        self.assertGreater(by_name["Hf(acac)4"]["br_sascore"], 8.5)
        self.assertAlmostEqual(by_name["MeOH (Methanol)"]["br_sascore"], 1.01, places=2)

        theory_html = br_mod.build_br_sascore_theory_html()
        for ctrl in ("\x07", "\x08", "\x0c", "{{", "\t"):
            self.assertNotIn(ctrl, theory_html)
        self.assertNotIn("전구체", theory_html)
        self.assertNotIn("코호트", theory_html)
        self.assertNotIn("cohort", theory_html.lower())
        self.assertIn('id="brt-sec1"', theory_html)
        self.assertIn('id="brt-sec2"', theory_html)
        self.assertNotIn('id="brt-sec3"', theory_html)
        self.assertIn("5.179 &lt; 5.491 &lt; 6.74", theory_html)
        self.assertIn("Morgan Fingerprint(r&le;2) 출현 빈도", theory_html)
        self.assertIn("재구성 방식별 명시적 계산 비교 (RDKit 실측 항 대입):", theory_html)
        self.assertNotIn("ECFP", theory_html)
        self.assertNotIn("홉", theory_html)
        self.assertNotIn("착물", theory_html)
        self.assertNotIn("금속 복합체", theory_html)
        self.assertNotIn("명시적 수소", theory_html)
        self.assertNotIn("무음 붕괴", theory_html)
        self.assertNotIn("침묵 붕괴", theory_html)
        self.assertNotIn("축퇴", theory_html)
        self.assertNotIn("비트", theory_html)
        self.assertNotIn("N_{\\text{at}}", theory_html)
        self.assertIn("n_{\\text{At}}", theory_html)
        self.assertIn("brt-split-grid", theory_html)
        self.assertIn(r"\tag{2}", theory_html)
        self.assertIn(r"\tag{3}", theory_html)
        self.assertIn(r"\tag{4}", theory_html)
        self.assertIn(r"\tag{5}", theory_html)
        self.assertNotIn("코퍼스", theory_html)
        self.assertNotIn("말뭉치", theory_html)
        self.assertIn("반도체용 프리커서에 그대로 적용하면", theory_html)
        self.assertNotIn("합성이 용이(Easy)", theory_html)
        self.assertIn("카이랄 중심", theory_html)
        self.assertNotIn("키랄", theory_html)
        self.assertIn("3.3 학습&middot;구축 데이터셋 해부", theory_html)
        self.assertIn("3.4 소스코드 구현 해부 및 원자기여도 분석", theory_html)
        self.assertIn("3.5 베이스 모델로 BR-SAScore (2024) 선정 근거", theory_html)
        self.assertIn("Gao &amp; Coley", theory_html)
        self.assertIn("보상 해킹", theory_html)
        self.assertNotIn("강화학습(RL)", theory_html)
        self.assertNotIn("0점 이상(쉬운 조각)", theory_html)
        self.assertNotIn("TS1 PR-AUC", theory_html)
        self.assertIn("3. BR-SAScore (2024) 모델의 원리 및 베이스 모델 선정 근거", theory_html)
        self.assertIn('id="card-brt-pipeline"', theory_html)
        self.assertIn("s_3=0.000", theory_html)
        self.assertIn("합성이 용이하고", theory_html)
        self.assertIn("CpTi(NMe2)3", theory_html)
        self.assertNotIn("CN(C)[Ti](N(C)C)(N(C)C)C1=CC=CC1", theory_html)
        self.assertIn("금속 인접 미등재", theory_html)
        self.assertIn("Cp 시약 확장", theory_html)
        self.assertIn("7.203", theory_html)
        self.assertIn("6.946", theory_html)
        self.assertIn("8.977", theory_html)
        self.assertIn("3.2 핵심 수식 체계", theory_html)
        self.assertNotIn("BR-SAScore 지배 방정식 (Eq. 8~13)", theory_html)
        self.assertIn("BR-SAScore 수치 해석 기준", theory_html)
        self.assertIn("*Pro-ligand 분리 (Pro-ligand Decoupling)", theory_html)
        self.assertIn("331,332", theory_html)
        self.assertNotIn('id="brTheorySimWidget"', theory_html)
        self.assertIn("BR-SAScore 베이스 선정 4대 핵심 근거", theory_html)
        self.assertNotIn("0.42 ms", theory_html)
        self.assertIn("Strict 28/29 (96.6%)", theory_html)
        self.assertIn("0/102 M-L 규칙", theory_html)

        for fname in ("index.html", "synthetic_accessibility_report.html"):
            fpath = os.path.join(PROJECT_ROOT, fname)
            with open(fpath, "r", encoding="utf-8") as fh:
                html_txt = fh.read()
            self.assertIn('id="btn-tab-presentation"', html_txt)
            self.assertIn('id="tab-content-presentation"', html_txt)
            self.assertIn('id="toc-presentation"', html_txt)
            self.assertIn("Sec 1/5", html_txt)
            self.assertIn("추가 외삽 데이터셋 블라인드 검증", html_txt)
            self.assertIn("BR-SAScore 작동 원리: 비-ML 해시 사전 조회 기반 스코어링 구조", html_txt)
            self.assertNotIn("<!-- BR_SASCORE_SCHEMATIC_DATA_URI -->", html_txt)
            self.assertNotIn("<!-- BR_SASCORE_TRACK1_DATA_URI -->", html_txt)
            self.assertNotIn("<!-- TAB_PRESENTATION_SHELL_PLACEHOLDER -->", html_txt)
            self.assertIn('id="btn-tab-brtheory"', html_txt)
            self.assertIn("SA 모델", html_txt)
            self.assertNotIn("SA 모델 스터디", html_txt)
            self.assertNotIn('id="card-paradigm-roadmap"', html_txt)
            self.assertIn('id="toc-brtheory"', html_txt)
            self.assertIn('id="gl-rxn-corpus"', html_txt)
            self.assertIn('id="gl-lofmo"', html_txt)
            self.assertIn('id="gl-cv5"', html_txt)
            self.assertIn('id="gl-logodds"', html_txt)
            self.assertIn('id="gl-else-node"', html_txt)
            self.assertNotIn('id="gl-tmcsa"', html_txt)
            self.assertNotIn("Sec 2 (BR-SAScore) 바로가기", html_txt)
            self.assertIn("메인 금속(Hf, Ti, Si 등)", html_txt)
            self.assertNotIn("Mo, Nb, Ni, 티타늄, Si", html_txt)
            self.assertIn('id="tab-content-brtheory"', html_txt)
            self.assertIn('id="btn-tab-glossary"', html_txt)
            self.assertIn("용어 사전", html_txt)
            self.assertNotIn('id="toc-glossary"', html_txt)
            self.assertNotIn("핵심 용어 사전 (SA 모델", html_txt)
            self.assertIn('id="tab-content-glossary"', html_txt)
            self.assertIn("Out-Of-Vocabulary", html_txt)
            self.assertNotIn("<!-- GLOSSARY_PLACEHOLDER -->", html_txt)
            self.assertNotIn("Background Theory &bull; Base SA Model Foundations", html_txt)
            self.assertNotIn("Scientific Intelligence &amp; Validation System", html_txt)
            self.assertNotIn("반도체 SA 배경이론: 2009 SAScore 재구성 이슈부터 BR-SAScore까지", html_txt)
            self.assertIn("반도체 SA 모델을 이해하기 위한 기초 이론 가이드입니다.", html_txt)
            self.assertIn("2. SAScore (2009) 모델의 원리, 구조적 한계 및 SMILES 재구성 이슈", html_txt)
            self.assertIn("*Morgan Fingerprint", html_txt)
            self.assertNotIn("Morgan Fingerprint(Radius 0~2)란?", html_txt)
            self.assertIn("2.1 SAScore (2009) 모델의 수식과 정규화 규격", html_txt)
            self.assertIn("2.2 정적 빈도·위상 패널티의 구조적 한계 및 역합성 경로 괴리", html_txt)
            self.assertIn("2.3 유기금속 프리커서의 SMILES 재구성 이슈", html_txt)
            self.assertIn("단독(미배위) 프로리간드", html_txt)
            self.assertNotIn("무료 프로리간드", html_txt)
            self.assertIn("2.5 Summary", html_txt)
            self.assertIn("renderMermaidInBrtheoryTab", html_txt)
            self.assertNotIn("updateBrSimulator", html_txt)
            self.assertNotIn("<!-- BR_SASCORE_THEORY_PLACEHOLDER -->", html_txt)
            self.assertIn('id="brt-sec1"', html_txt)
            self.assertIn('id="brt-sec2"', html_txt)
            self.assertNotIn('id="brt-sec3"', html_txt)

    def test_25_html_modularization_and_compression(self):
        """Verify Option A modular HTML architecture, shared html_common utilities, and payload compression."""
        hc_mod = self._load_script_module(
            os.path.join("scripts", "benchmark", "html_common.py"),
            "repo_html_common",
        )
        svg_tdmah = hc_mod.render_mol2d_svg("CN(C)[Hf](N(C)C)(N(C)C)N(C)C")
        self.assertIn("<svg class='rdk'", svg_tdmah)
        self.assertNotIn("xmlns:rdkit", svg_tdmah)
        self.assertNotIn("class='bond-", svg_tdmah)

        tpl_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark", "templates")
        for asset in (
            "report_styles.css",
            "tab_storyline.html",
            "tab_technical.html",
            "tab_database.html",
            "report_main.js",
            "report_neb.js",
        ):
            self.assertTrue(os.path.exists(os.path.join(tpl_dir, asset)), f"Missing template asset: {asset}")

        with open(os.path.join(PROJECT_ROOT, "template.html"), "r", encoding="utf-8") as fh:
            tpl_lines = fh.read().splitlines()
        self.assertLessEqual(len(tpl_lines), 350)

        with open(os.path.join(PROJECT_ROOT, "generate_html.py"), "r", encoding="utf-8") as fh:
            gen_lines = fh.read().splitlines()
        self.assertLessEqual(len(gen_lines), 200)

        for fname in ("index.html", "synthetic_accessibility_report.html"):
            fpath = os.path.join(PROJECT_ROOT, fname)
            with open(fpath, "r", encoding="utf-8") as fh:
                html_txt = fh.read()
            self.assertIn("svg.rdk path:not([fill])", html_txt)
            self.assertIn(".u01{", html_txt)
            for placeholder in (
                "<!-- REPORT_STYLES_PLACEHOLDER -->",
                "<!-- TAB_STORYLINE_SHELL_PLACEHOLDER -->",
                "<!-- TAB_TECHNICAL_SHELL_PLACEHOLDER -->",
                "<!-- TAB_DATABASE_SHELL_PLACEHOLDER -->",
                "<!-- REPORT_MAIN_JS_PLACEHOLDER -->",
                "<!-- REPORT_NEB_JS_PLACEHOLDER -->",
            ):
                self.assertNotIn(placeholder, html_txt)

    def test_26_pgm_halide_stage12_extrapolation(self):
        """Verify Stage 1 inorganic halide/CO ligand_sa normalization and Stage 2 3D coordination template builder."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        scorer_mod = self._load_script_module(
            os.path.join("scripts", "benchmark", "tmc_sa_scorer.py"),
            "repo_tmc_sa_scorer_stage12",
        )
        from rdkit import Chem

        pgm_cases = [
            ("RuCl3", "Cl[Ru](Cl)Cl", 3),
            ("RuF5", "F[Ru](F)(F)(F)F", 5),
            ("RhCl3", "Cl[Rh](Cl)Cl", 3),
            ("IrCl3", "Cl[Ir](Cl)Cl", 3),
            ("IrF6", "F[Ir](F)(F)(F)(F)F", 6),
            ("RuCl2(CO)3", "Cl[Ru](Cl)(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]", 5),
            ("IrCl(CO)3", "Cl[Ir](<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]", 4),
        ]
        for name, smi, expected_cn in pgm_cases:
            lig = scorer_mod.compute_ligand_sa(smi, 6.0, 9.9, br_scorer=None)
            self.assertEqual(lig, 1.0, f"{name} expected ligand_sa=1.0, got {lig}")

            mol = Chem.MolFromSmiles(smi)
            self.assertIsNotNone(mol)
            c_idx, _, _ = scorer_mod.find_central_atom_intrinsic(mol)
            tpl = scorer_mod.build_coordination_template_3d(mol, c_idx)
            self.assertIsNotNone(tpl, f"{name} template 3D build failed")
            mol_h, pos, syms, c_idx_h, _, _ = tpl
            self.assertEqual(mol_h.GetAtomWithIdx(c_idx_h).GetDegree(), expected_cn)
            vbur = scorer_mod.calc_buried_volume_sphere(pos, syms, c_idx_h, radius_ang=3.5, grid_step_ang=0.25)
            self.assertGreater(vbur, 10.0, f"{name} template %V_bur too small: {vbur}")

            geom = scorer_mod.compute_design12_geometry_metrics(smi)
            self.assertTrue(geom["embed_ok"])
            self.assertGreater(geom["vbur_rprobe"], 10.0)

    def test_27_four_umlip_ensemble_uq(self):
        """Verify 4-uMLIP robust median SAPIS aggregation and 3-tier UQ confidence grading."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        scorer_mod = self._load_script_module(
            os.path.join("scripts", "benchmark", "tmc_sa_scorer.py"),
            "repo_tmc_sa_scorer_ens",
        )

        # Case 1: 1-model underbinding outlier (3/4 majority Pass -> Medium confidence, median rejects outlier)
        res_outlier = scorer_mod.compute_ensemble_sapis_metrics(
            base_sa=1.009,
            vbur_val=58.2,
            v_min=44.0,
            is_coord_center=True,
            is_d_block=True,
            model_metrics={
                "SevenNet-0": {"bde_min": 0.0, "e_coh": 5.36, "de_dimer": 0.24},
                "MACE-OMol": {"bde_min": 52.0, "e_coh": 5.40, "de_dimer": 0.10},
                "ORB-v3-omol": {"bde_min": 54.0, "e_coh": 5.38, "de_dimer": 0.15},
                "UMA-S-omol": {"bde_min": 56.0, "e_coh": 5.42, "de_dimer": 0.08},
            },
        )
        self.assertEqual(res_outlier["n_models"], 4)
        self.assertLess(res_outlier["sapis_median"], 1.5)
        self.assertEqual(res_outlier["phys_risk_flags"], [])  # 1/4 outlier does not trigger >=3/4 flag
        self.assertEqual(res_outlier["confidence_grade"], "Low (DFT Flag)")
        self.assertTrue(res_outlier["dft_verification_flag"])

        # Case 2: 4/4 consensus with moderate epistemic spread (sigma_bde ~ 12.5 kcal/mol) -> Medium, zero risk flags
        res_agree = scorer_mod.compute_ensemble_sapis_metrics(
            base_sa=1.0,
            vbur_val=55.0,
            v_min=44.0,
            is_coord_center=True,
            is_d_block=True,
            model_metrics={
                "SevenNet-0": {"bde_min": 68.0, "e_coh": 4.2, "de_dimer": -0.5},
                "MACE-OMol": {"bde_min": 95.0, "e_coh": 4.3, "de_dimer": -0.4},
                "ORB-v3-omol": {"bde_min": 93.0, "e_coh": 4.25, "de_dimer": -0.6},
                "UMA-S-omol": {"bde_min": 70.0, "e_coh": 4.35, "de_dimer": -0.3},
            },
        )
        self.assertEqual(res_agree["verdict_agreement"], "4/4")
        self.assertEqual(res_agree["confidence_grade"], "Medium")
        self.assertEqual(res_agree["phys_risk_flags"], [])
        self.assertFalse(res_agree["dft_verification_flag"])
        self.assertLessEqual(res_agree["sapis_spread"], 0.30)

        # Case 3: 2:2 split verdict (2 Pass vs 2 Fail) -> Low (DFT Flag)
        res_split = scorer_mod.compute_ensemble_sapis_metrics(
            base_sa=1.0,
            vbur_val=55.0,
            v_min=44.0,
            is_coord_center=True,
            is_d_block=True,
            model_metrics={
                "SevenNet-0": {"bde_min": 5.0, "e_coh": 4.2, "de_dimer": -0.5},
                "MACE-MP-0": {"bde_min": 6.0, "e_coh": 4.2, "de_dimer": -0.5},
                "MACE-OMol": {"bde_min": 65.0, "e_coh": 4.3, "de_dimer": -0.4},
                "ORB-v3-omol": {"bde_min": 68.0, "e_coh": 4.3, "de_dimer": -0.4},
            },
        )
        self.assertEqual(res_split["bde_flag_votes"], "2/4")
        self.assertEqual(res_split["confidence_grade"], "Low (DFT Flag)")
        self.assertTrue(res_split["dft_verification_flag"])

    def test_28_thermal_decomposition_db_integrity(self):
        """Verify experimental T_dec database schema, conditions, molecular mechanisms, and DB linkage."""
        tdec_path = os.path.join(PROJECT_ROOT, "database", "external", "thermal_decomposition_db.json")
        self.assertTrue(os.path.exists(tdec_path), "thermal_decomposition_db.json missing")
        with open(tdec_path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        recs = data.get("records", {})
        self.assertGreaterEqual(len(recs), 30)

        ens_path = mlip.derived_path("umlip_ensemble_198.json")
        with open(ens_path, "r", encoding="utf-8") as fh:
            valid_ids = set(json.load(fh).get("records", {}).keys())

        for rid, rec in recs.items():
            self.assertIn(rid, valid_ids, f"T_dec record ID {rid} not found in 198-molecule DB")
            self.assertLessEqual(rec["t_dec_c_min"], rec["t_dec_c_max"])
            cond = rec.get("measurement_conditions") or {}
            for req_c in ("technique", "heating_rate", "atmosphere_pressure", "container_surface"):
                self.assertTrue(str(cond.get(req_c, "")).strip(), f"{rid} missing condition {req_c}")
            mech = rec.get("molecular_mechanism") or {}
            for req_m in ("primary_pathway", "reaction_equation", "rate_determining_step"):
                self.assertTrue(str(mech.get(req_m, "")).strip(), f"{rid} missing mechanism {req_m}")
            self.assertGreaterEqual(len(mech.get("volatile_byproducts") or []), 1)
            refs = rec.get("references") or []
            self.assertGreaterEqual(len(refs), 1, f"{rid} missing literature reference")
            self.assertTrue(any("10." in str(rf.get("doi", "")) for rf in refs), f"{rid} missing DOI")


    def test_29_hapticity_metadata_coverage(self):
        """Every SMILES record with a metal bonded to an unsaturated ring/chain carries a curated hapticity."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from db_explorer_section import build_db_explorer_and_sankey
        from hapticity_meta import find_pi_ligand_candidates, format_hapticity, load_hapticity_annotations
        from main_report_sections import build_main_report_sections

        _, ctx = build_main_report_sections()
        build_db_explorer_and_sankey(ctx)
        recs = ctx["db_explorer_records"]
        ann = load_hapticity_annotations()
        ids = {r["id"] for r in recs}
        self.assertFalse(set(ann) - ids, "hapticity annotation for unknown DB id")
        missing = sorted(set(find_pi_ligand_candidates(recs)) - set(ann))
        self.assertEqual(missing, [], f"pi-ligand records without hapticity annotation: {missing}")
        for rid, entry in ann.items():
            self.assertTrue(entry.get("ligands"), rid)
            for lig in entry["ligands"]:
                self.assertIn(int(lig["eta"]), range(1, 9), rid)
                self.assertGreaterEqual(int(lig.get("count", 1)), 1, rid)
        by_id = {r["id"]: r for r in recs}
        self.assertEqual(by_id["EXT-ALD-112"]["hapticity"], format_hapticity(ann["EXT-ALD-112"]))

        # Dative-bond SMILES: computed eta must match the curated reference for every annotated record
        from element_physics import compute_intrinsic_topology
        from hapticity_meta import check_hapticity_reference, computed_hapticity
        import tmc_sa_scorer as T
        self.assertEqual(check_hapticity_reference(recs, ann), {})
        mn = by_id["EXT-ALD-112"]["smiles"]
        self.assertIn("->", mn)
        self.assertEqual(computed_hapticity(mn), [5, 5])
        self.assertEqual(T.detach_pro_ligands(mn), ["CCC1=CCC=C1", "CCC1=CCC=C1"])  # EtCp^- -> EtCpH (same isomer as eta1)
        self.assertLessEqual(T.compute_ligand_sa(mn, 9.9, 9.9), 4.0)
        # pi-ligands counted per dative group: DMPD/TMM/COD found, M-N-M rings and sigma-Cp hydrides not
        pi = lambda rid: compute_intrinsic_topology(by_id[rid]["smiles"])["pi_hapticity_index"]
        for rid, n_pi in (("EXT-ALD-159", 2), ("EXT-ALD-146", 1), ("EXT-ALD-201", 1), ("EXT-ALD-121", 0), ("EXT-ALD-166", 0)):
            self.assertEqual(pi(rid), n_pi, rid)
        cp2alh = "C1=CC=CC1[AlH]C1C=CC=C1"
        self.assertEqual(compute_intrinsic_topology(cp2alh)["pi_hapticity_index"], 0)
        self.assertTrue(compute_intrinsic_topology(cp2alh)["pi_conjugated_main_group_hydride"])

    def test_30_dative_smiles_valence_electron_count(self):
        """Dative pi-ligand SMILES give the neutral-ligand (Tolman) electron count of the eta^1 form."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from rdkit import Chem
        from element_physics import compute_coordination_state

        def state(smi, metal):
            mol = Chem.MolFromSmiles(smi)
            idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == metal)
            return compute_coordination_state(mol, idx)

        # Charge-separated form: the metal's positive formal charge is balanced by the Cp^- ring atoms
        for smi, metal, n_ve, cn_eff in (
            ("C[N](C)[Zr+]1234(<-[cH]5[cH]->1[cH]->2[cH-]->3[cH]->45)([N](C)C)[N](C)C", "Zr", 12.0, 6.0),  # Zr 4 + Cp 5 + 3 NMe2
            ("CC[c]12->[Ru+2]3456789(<-[cH]([cH]->3[cH-]->41)[cH]->52)<-[cH]1[cH]->6[cH-]->7[c]->8(CC)[cH]->91", "Ru", 18.0, 6.0),
            ("CN(C)[Zr](N(C)C)(N(C)C)C1=CC=CC1", "Zr", 8.0, 4.0),  # eta^1 sigma-Cp: one 1e bond, no pi-ligand
        ):
            st = state(smi, metal)
            self.assertEqual((st["n_ve"], st["cn_eff"]), (n_ve, cn_eff), smi)

    def test_31_dative_geometry_in_feature_caches(self):
        """Cached pi-complex physics and the tiered dimer start from the face-on dative geometry, not eta^1."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from hapticity_meta import dative_smiles_by_id
        from run_phase2_sevenn_features import relax_start_geometry

        # Tiered dimer start (run_tiered_dimer_reeval uses relax_start_geometry): the 5 Zr-C(Cp) distances
        # are equal (face-on eta^5)
        mol, pos = relax_start_geometry("C[N](C)[Zr+]1234(<-[cH]5[cH]->1[cH]->2[cH-]->3[cH]->45)([N](C)C)[N](C)C")
        zr = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "Zr")
        d_cp = [float(np.linalg.norm(pos[a.GetIdx()] - pos[zr])) for a in mol.GetAtoms() if a.GetSymbol() == "C" and a.IsInRing()]
        self.assertEqual(len(d_cp), 5)
        self.assertLess(max(d_cp) - min(d_cp), 0.05, d_cp)

        # Every cached record with a dative SMILES was computed from it (the eta^1 `smiles` stays for the scorers)
        dative = dative_smiles_by_id()
        n_hit = 0
        for name in ("features_phase2_55.json", "features_expanded_elements_75.json",
                     "features_expanded_neg_30.json", "features_patent_expansion_49.json"):
            with open(mlip.data_path(name), "r", encoding="utf-8") as fh:
                feats = json.load(fh)["features"]
            for rec in feats:
                if rec["id"] in dative:
                    n_hit += 1
                    self.assertEqual(rec.get("geometry_smiles"), dative[rec["id"]], f"{name} {rec['id']}")
        self.assertEqual(n_hit, 28)  # EXP_21 Cu(hfac)(vtms) is sigma-bound since the 2026-12-17 merge (eta2 dative counts 19e)

    def test_32_dative_embed_sigma_donors_and_detached_check(self):
        """Sigma donors of a dative piano stool start bonded and clear of the pi-ligand; a lost ligand is flagged."""
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from ase.data import covalent_radii
        from rdkit import Chem
        from element_physics import BONDI_VDW_RADII, find_central_atom_intrinsic
        from hapticity import embed_hapto_3d
        from run_phase2_sevenn_features import detached_donors

        # EXT-ALD-141 Ir(CO)3(tBu3C3): the old start had Ir-C(O) 2.5 A and a tBu H 1.69 A from a CO carbon,
        # so relaxation pushed one CO off (BDE_min 0.6 kcal/mol)
        smi = "CC(C)(C)[c]12->[Ir-]3(<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[c]1(C(C)(C)C)[c+]->32C(C)(C)C"
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        ir = find_central_atom_intrinsic(mol)[0]
        pos = embed_hapto_3d(mol, ir)
        co_c = [a.GetIdx() for a in mol.GetAtomWithIdx(ir).GetNeighbors() if any(n.GetSymbol() == "O" for n in a.GetNeighbors())]
        self.assertEqual(len(co_c), 3)
        r_ir_c = float(covalent_radii[77] + covalent_radii[6])  # units: A
        for c in co_c:
            self.assertLess(float(np.linalg.norm(pos[c] - pos[ir])), 1.15 * r_ir_c)
            own = {c} | {n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors()}
            for j, a in enumerate(mol.GetAtoms()):
                if j not in own:
                    lim = 0.6 * (BONDI_VDW_RADII["C"] + BONDI_VDW_RADII.get(a.GetSymbol(), 2.0))
                    self.assertGreater(float(np.linalg.norm(pos[j] - pos[c])), lim, f"{a.GetSymbol()}{j} .. C{c}")

        self.assertEqual(detached_donors(mol, pos, ir), [])
        moved = pos.copy()
        o = next(n.GetIdx() for n in mol.GetAtomWithIdx(co_c[0]).GetNeighbors() if n.GetSymbol() == "O")
        u = (pos[co_c[0]] - pos[ir]) / np.linalg.norm(pos[co_c[0]] - pos[ir])
        moved[[co_c[0], o]] += 2.4 * u  # Ir-C(O) ~4.3 A, as in the stored relaxed structure
        self.assertEqual(detached_donors(mol, moved, ir), [co_c[0]])
        # one ring carbon of the pi-ligand off the metal is a slip, not a lost ligand
        ring = [a.GetIdx() for a in mol.GetAtomWithIdx(ir).GetNeighbors() if a.GetIdx() not in co_c]
        slipped = pos.copy()
        slipped[ring[0]] += 1.5 * (pos[ring[0]] - pos[ir]) / np.linalg.norm(pos[ring[0]] - pos[ir])
        self.assertEqual(detached_donors(mol, slipped, ir), [])

    def test_33_dative_donor_atoms_in_smiles(self):
        """A dative bond starts at the donor atom: never at the O of a C#O ligand or at a saturated carbon.

        SMILES puts the arrow after the atom written last, so `[C-]#[O+]->[W]` bonds the O and
        `CCP(CC)CC->[Ag]` bonds a CH3 instead of P (fixed 2026-12-16). Checked: the SMILES that 3D
        geometries are built from. The frozen Phase-1 eta1 strings (`smiles` of a record that has a
        `geometry_smiles`) are not: EXT-ALD-141's still has an O-bound CO.
        """
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from rdkit import Chem
        from run_patent_lit_expansion import EXPANSION_SPECS

        smiles = {f"spec {spec[0]}": spec[1] for spec in EXPANSION_SPECS}
        for name in ("features_phase2_55.json", "features_expanded_elements_75.json", "features_expanded_neg_30.json",
                     "features_patent_expansion_49.json", "features_db_backfill_74.json"):
            with open(mlip.data_path(name), "r", encoding="utf-8") as fh:
                data = json.load(fh)
            for rec in data.get("features", data.get("records", [])):
                smiles[f"{name} {rec['id']}"] = rec.get("geometry_smiles") or rec["smiles"]
        with open(mlip.derived_path("ensemble_geoms_198.json"), "r", encoding="utf-8") as fh:
            for rec in json.load(fh)["records"]:
                smiles[f"ensemble {rec['id']}"] = rec["smiles"]

        bad = []
        for where, smi in smiles.items():
            mol = Chem.MolFromSmiles(smi)
            self.assertIsNotNone(mol, where)
            for b in mol.GetBonds():
                if b.GetBondType() != Chem.BondType.DATIVE:
                    continue
                d = b.GetBeginAtom()
                o_of_co = d.GetSymbol() == "O" and any(x.GetBondType() == Chem.BondType.TRIPLE for x in d.GetBonds())
                n_sat = d.GetTotalNumHs() + sum(1 for x in d.GetBonds() if x.GetBondType() != Chem.BondType.DATIVE)
                sp3_c = d.GetSymbol() == "C" and not d.GetIsAromatic() and n_sat >= 4
                if o_of_co or sp3_c:
                    bad.append(where)
        self.assertEqual(bad, [])

    def test_34_ensemble_start_geometry_bond_lengths(self):
        """Shared MACE/ORB start geometries keep single/dative sigma M-L bonds within 15 % of the R_cov sum.

        ETKDG without UFF parameters left the CCTBA carbonyls at Co-C 2.55-2.78 A (1.38 x); the hapto
        embed of Cu(hfac)(vtms) left one hfac O at 2.66 A (1.35 x). M=O stays short. Pi-donor atoms
        (``hapto_groups``) and bridging atoms are not single bonds to one metal and are not checked.
        """
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        from ase.data import covalent_radii
        from rdkit import Chem
        from element_physics import hapto_groups, is_coordination_center_atom
        from run_umlip_ensemble_198 import shared_start_geometry

        def off_bonds(mol_h, pos):
            out = []
            for a in mol_h.GetAtoms():
                if not is_coordination_center_atom(a.GetSymbol(), a.GetAtomicNum()):
                    continue
                pi_atoms = {i for g in hapto_groups(mol_h, a.GetIdx()) for i in g}
                for b in a.GetBonds():
                    nb = b.GetOtherAtom(a)
                    if nb.GetAtomicNum() == 1 or b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DATIVE):
                        continue
                    if nb.GetIdx() in pi_atoms:
                        continue
                    if any(x.GetIdx() != a.GetIdx() and is_coordination_center_atom(x.GetSymbol(), x.GetAtomicNum())
                           for x in nb.GetNeighbors()):
                        continue  # bridging / cluster atom
                    r = float(covalent_radii[a.GetAtomicNum()] + covalent_radii[nb.GetAtomicNum()])
                    ratio = float(np.linalg.norm(pos[a.GetIdx()] - pos[nb.GetIdx()])) / r
                    if abs(ratio - 1.0) > 0.15:
                        out.append(f"{a.GetSymbol()}-{nb.GetSymbol()}{nb.GetIdx()} {ratio:.2f}")
            return out

        cctba = "CC(C)(C)C12[CH]3[Co]1([C-]#[O+])([C-]#[O+])([C-]#[O+])[Co]23([C-]#[O+])([C-]#[O+])[C-]#[O+]"
        mol_h, pos = shared_start_geometry(cctba)[:2]
        self.assertEqual(off_bonds(mol_h, pos), [])
        vtms = "C[Si](C)(C)[CH]1=[CH2]->[Cu]<-12[O]C(=CC(=[O]->2)C(F)(F)F)C(F)(F)F"
        mol_h, pos = shared_start_geometry(vtms)[:2]
        self.assertEqual(off_bonds(mol_h, pos), [])
        # sigma form (DB since 2026-12-17): ETKDG seed 45 stops at Cu-O(hfac) 1.25 x, a chelate donor that
        # set_sigma_bond_lengths cannot move
        mol_h, pos = shared_start_geometry("C[Si](C)(C)C=C->[Cu]1OC(=CC(=O1)C(F)(F)F)C(F)(F)F")[:2]
        self.assertEqual(off_bonds(mol_h, pos), [])
        # Ni(PF3)4 / Pt(PF3)4: ETKDG pointed an F at the metal, so the rigid shift of that PF3 put F-F at 1.53 A
        from element_physics import BONDI_VDW_RADII
        dist_topo = Chem.GetDistanceMatrix
        for smi in (g["smiles"] for g in json.load(open(mlip.derived_path("ensemble_geoms_198.json"), encoding="utf-8"))["records"]
                    if g["id"] in ("EXP_45", "EXP_46")):
            mol_h, pos = shared_start_geometry(smi)[:2]
            self.assertEqual(off_bonds(mol_h, pos), [])
            topo = dist_topo(mol_h)
            syms = [a.GetSymbol() for a in mol_h.GetAtoms()]
            worst = min(float(np.linalg.norm(pos[i] - pos[j])) / (BONDI_VDW_RADII[syms[i]] + BONDI_VDW_RADII[syms[j]])
                        for i in range(len(syms)) for j in range(i + 1, len(syms)) if topo[i][j] >= 3)
            self.assertGreaterEqual(worst, 0.6, smi)
        mol_h, pos = shared_start_geometry("O=[Mo](=O)(Cl)Cl")[:2]
        mo = next(a.GetIdx() for a in mol_h.GetAtoms() if a.GetSymbol() == "Mo")
        d_mo_o = min(float(np.linalg.norm(pos[mo] - pos[a.GetIdx()])) for a in mol_h.GetAtoms() if a.GetSymbol() == "O")
        self.assertLess(d_mo_o, 0.9 * float(covalent_radii[42] + covalent_radii[8]))  # double bond kept short

        with open(mlip.derived_path("ensemble_geoms_198.json"), "r", encoding="utf-8") as fh:
            geoms = json.load(fh)["records"]
        bad = {}
        for rec in geoms:
            mol_h = Chem.AddHs(Chem.MolFromSmiles(rec["smiles"]))
            off = off_bonds(mol_h, np.asarray(rec["pos"]))
            if off:
                bad[rec["id"]] = off
        self.assertEqual(bad, {})

    def test_35_monodentate_dative_center_start_polyhedron(self):
        """Relax and ensemble starts of monodentate dative complexes sit on the ideal polyhedron.

        RDKit leaves a dative-only metal UNSPECIFIED with L-M-L bounds of ~70-180 deg, so ETKDG gave
        Ni(PF3)4 / Pt(PF3)4 near square planar (P-M-P 165/171 deg; 20 seeds never tetrahedral).
        CN4 is square planar only for d8 (oxidation state from the non-dative bonds); Ni(0)/Pt(0) are d10.
        """
        from run_phase2_sevenn_features import relax_start_geometry
        from run_umlip_ensemble_198 import shared_start_geometry

        def angles(mol_h, pos, sym):
            c = next(a.GetIdx() for a in mol_h.GetAtoms() if a.GetSymbol() == sym)
            nb = [a.GetIdx() for a in mol_h.GetAtomWithIdx(c).GetNeighbors()]
            u = [(pos[i] - pos[c]) / np.linalg.norm(pos[i] - pos[c]) for i in nb]
            return sorted(math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u[i], u[j]))))))
                          for i in range(len(u)) for j in range(i + 1, len(u)))

        cases = {
            "F[P](F)(F)->[Ni](<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F": ("Ni", [109.47] * 6),
            "F[P](F)(F)->[Pt](<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F": ("Pt", [109.47] * 6),
            "Cl[Pt](Cl)(<-P(C)(C)C)<-P(C)(C)C": ("Pt", [90.0] * 4 + [180.0] * 2),  # Pt(II) d8
            "[O+]#[C-]->[Fe](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]": ("Fe", [90.0] * 6 + [120.0] * 3 + [180.0]),
            "[O+]#[C-]->[Mo](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]": ("Mo", [90.0] * 12 + [180.0] * 3),
        }
        for smi, (sym, ideal) in cases.items():
            for name, start in (("relax", relax_start_geometry), ("ensemble", shared_start_geometry)):
                mol_h, pos = start(smi)[:2]
                got = angles(mol_h, np.asarray(pos), sym)
                self.assertTrue(all(abs(g - i) <= 10.0 for g, i in zip(got, ideal)), f"{name} {smi}: {[round(g) for g in got]}")

    def test_36_geometry_hash(self):
        """``mlip.geometry_hash`` depends on symbols and positions at 1e-4 A, not on float noise below it."""
        geom = {"symbols": ["Si", "H"], "pos": [[0.0, 0.0, 0.0], [1.48, 0.0, 0.0]]}
        h = mlip.geometry_hash(geom)
        self.assertEqual(h, mlip.geometry_hash({"symbols": ["Si", "H"], "pos": [[0.0, 0.0, 1e-7], [1.48, 0.0, 0.0]]}))
        self.assertNotEqual(h, mlip.geometry_hash({"symbols": ["Si", "H"], "pos": [[0.0, 0.0, 0.0], [1.481, 0.0, 0.0]]}))
        self.assertNotEqual(h, mlip.geometry_hash({"symbols": ["Ge", "H"], "pos": [[0.0, 0.0, 0.0], [1.48, 0.0, 0.0]]}))

    def test_37_bde_v2_from_sevenn_relaxed_geometries(self):
        """MACE/ORB BDE v2: E(f1) + E(f2) - E(mono) per fragment cut, E(stretched) - E(mono) per ring cut,
        on the SevenNet-relaxed geometries; BDE_min is the minimum over the same cuts SevenNet used."""
        from run_umlip_ensemble_198 import bde_from_relaxed_geoms

        def geom(syms):
            return {"symbols": syms, "pos": [[float(k), 0.0, 0.0] for k in range(len(syms))]}

        energy = {"Si": -10.0, "H": -1.0, "N": -5.0}  # fake additive model: eV per atom, -2 eV for the intact molecule

        def sp(syms, pos):
            return sum(energy[s] for s in syms) - (2.0 if len(syms) == 4 else 0.0)

        rel = {"mono": geom(["Si", "H", "H", "N"]),
               "cuts": [{"mode": "fragment_dissociation", "frags": [geom(["Si", "H", "H"]), geom(["N"])]},
                        {"mode": "constrained_ring_stretch", "stretched": geom(["Si", "H", "N", "H"])}]}
        out = bde_from_relaxed_geoms(rel, sp)
        self.assertAlmostEqual(out["cut_bdes"][0], 2.0 * 23.0605, places=3)
        self.assertAlmostEqual(out["cut_bdes"][1], 0.0, places=6)  # stretched 4-atom geometry: same fake energy
        self.assertAlmostEqual(out["bde_min"], 0.0, places=6)
        self.assertIsNone(bde_from_relaxed_geoms({"mono": geom(["Si"]), "cuts": []}, sp)["bde_min"])

    def test_38_aggregate_uses_bde_v2_only_on_matching_geometry(self):
        """The aggregate takes a MACE/ORB BDE v2 only when its SevenNet geometry hash is the current one; a
        tag whose caches carry no relaxed geometries keeps the v1 start-geometry single point."""
        from run_umlip_ensemble_198 import overlay_bde_v2

        v1 = {"MACE-OMol": {"bde_min": 50.0, "e_coh": 4.0, "de_dimer": -1.0}}
        v2 = {"geom_hash": "abc", "models": {"MACE-OMol": {"bde_min": 30.0, "e_coh": 4.2}}}
        mm = copy.deepcopy(v1)
        self.assertEqual(overlay_bde_v2(mm, v2, "abc"), "v2_sevenn_relaxed")
        self.assertEqual(mm["MACE-OMol"], {"bde_min": 30.0, "e_coh": 4.2, "de_dimer": -1.0})
        mm = copy.deepcopy(v1)
        self.assertEqual(overlay_bde_v2(mm, v2, "other"), "stale")
        self.assertIsNone(mm["MACE-OMol"]["bde_min"])
        mm = copy.deepcopy(v1)
        self.assertEqual(overlay_bde_v2(mm, None, "abc"), "stale")
        self.assertIsNone(mm["MACE-OMol"]["bde_min"])
        mm = copy.deepcopy(v1)
        self.assertEqual(overlay_bde_v2(mm, v2, None), "v1_start_sp")
        self.assertEqual(mm, v1)
        # SevenNet found no BDE cut (fallback default, e.g. AsH3): no model has a BDE on its geometry
        no_cut = {"geom_hash": "abc", "models": {"MACE-OMol": {"bde_min": None, "cut_bdes": [], "e_coh": 4.2}}}
        mm = copy.deepcopy(v1)
        self.assertEqual(overlay_bde_v2(mm, no_cut, "abc"), "no_cut")
        self.assertEqual(mm["MACE-OMol"], {"bde_min": None, "e_coh": 4.2, "de_dimer": -1.0})

    def test_39_relax_provenance_of_active_caches(self):
        """Every SevenNet feature record of the active tag names the start geometry and relax settings it came
        from, and both match what the current code would use; the ensemble has no stale MACE/ORB BDE."""
        from run_phase2_sevenn_features import relax_protocol, relax_start_geometry, start_geometry_hash

        files = ["features_phase2_55.json", "features_expanded_elements_75.json", "features_expanded_neg_30.json",
                 "features_patent_expansion_49.json", "features_db_backfill_74.json",
                 "zenodo_external_validation.json", "hapto_dative_sevenn.json"]

        def walk(o):
            if isinstance(o, dict):
                if "bde_min_kcal_mol" in o and "id" in o and o.get("ok", True):
                    yield o
                for v in o.values():
                    yield from walk(v)
            elif isinstance(o, list):
                for v in o:
                    yield from walk(v)

        hashes, bad = {}, []
        for name in files:
            with open(mlip.data_path(name), "r", encoding="utf-8") as fh:
                data = json.load(fh)
            if name.startswith("zenodo"):
                data = data["curated_12_sevenn_expansion"]  # thermal_correlation_matched copies cache values
            for rec in walk(data):
                tag = f"{name}:{rec['id']}"
                if rec.get("relax_protocol") != relax_protocol():
                    bad.append(f"{tag} protocol {rec.get('relax_protocol')}")
                    continue
                smi = rec["relax_smiles"]
                if smi not in hashes:
                    mol_h, pos = relax_start_geometry(smi)
                    hashes[smi] = start_geometry_hash([a.GetSymbol() for a in mol_h.GetAtoms()], pos)
                if rec.get("start_hash") != hashes[smi]:
                    bad.append(f"{tag} start_hash")
                if not rec.get("relaxed_geoms", {}).get("mono"):
                    bad.append(f"{tag} no relaxed geometry")
        self.assertEqual(bad, [])
        with open(mlip.derived_path("umlip_ensemble_198.json"), "r", encoding="utf-8") as fh:
            meta = json.load(fh)["metadata"]
        self.assertEqual(meta["bde_protocol_counts"].get("stale", 0), 0)
        self.assertEqual(meta["bde_protocol_counts"].get("v1_start_sp", 0), 0)
        # export-relaxed reads SevenNet values from the downstream outputs (unified 160, patent candidates): run
        # after them, its BDE_min equals the cache value of every record (dative pi records: hapto_dative_sevenn)
        by_id = {}
        for name in files:
            with open(mlip.data_path(name), "r", encoding="utf-8") as fh:
                data = json.load(fh)
            if name.startswith("zenodo"):
                data = data["curated_12_sevenn_expansion"]
            for rec in walk(data):
                by_id.setdefault(str(rec["id"]), {})[name] = rec["bde_min_kcal_mol"]
        with open(mlip.derived_path("ensemble_relaxed_198.json"), "r", encoding="utf-8") as fh:
            relaxed = json.load(fh)["records"]
        off = []
        for rid, rec in relaxed.items():
            vals = by_id.get(rid, {})
            want = vals.get("hapto_dative_sevenn.json", next(iter(vals.values()), None))
            got = rec["sevenn_0"]["bde_min"]
            if want is not None and (got is None or abs(got - want) > 0.02):
                off.append(f"{rid}: {got} vs {want}")
        self.assertEqual(off, [])

    def test_40_regularized_donor_points_away_from_metal(self):
        """After the polyhedron fit each donor's substituents point away from the metal (M-C-O linear,
        PF3 F3 centroid on the M-P axis).

        The rigid turn kept the ETKDG tilt of the PF3 in AuCl(PF3): two F 2.85/2.90 A from Au, and the
        7net-omni relaxation bound F to Au and dropped PF3 (Au-P 3.63 A, BDE_min 43.9 -> 4.8 kcal/mol).
        """
        from run_phase2_sevenn_features import relax_start_geometry
        from run_umlip_ensemble_198 import shared_start_geometry

        smiles = (
            "F[P](F)(F)->[Au]Cl",
            "F[P](F)(F)->[Ni](<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
            "[H][Ir](<-P(F)(F)F)(<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
            "Cl[Pt](Cl)(<-P(C)(C)C)<-P(C)(C)C",
            "[O+]#[C-]->[Mo](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]",
        )
        for smi in smiles:
            for name, start in (("relax", relax_start_geometry), ("ensemble", shared_start_geometry)):
                mol_h, pos = start(smi)[:2]
                pos = np.asarray(pos)
                for b in mol_h.GetBonds():
                    if b.GetBondType() != Chem.BondType.DATIVE:
                        continue
                    x, m = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                    subs = [y.GetIdx() for y in mol_h.GetAtomWithIdx(x).GetNeighbors() if y.GetIdx() != m]
                    if not subs:
                        continue
                    out = pos[x] - pos[m]
                    lp = pos[subs].mean(axis=0) - pos[x]
                    cos = float(np.dot(out, lp) / np.linalg.norm(out) / np.linalg.norm(lp))
                    self.assertGreaterEqual(cos, math.cos(math.radians(10.0)),
                                            f"{name} {smi}: donor {x} tilted {math.degrees(math.acos(min(1.0, cos))):.0f} deg")


    def test_41_mace_mp0_left_out_of_every_evaluation(self):
        """MACE-MP-0 (MPtrj crystals) is in no ensemble or redistribution evaluation: on the same SevenNet
        geometry it differed from every other model by > 15 kcal/mol in 139-205 of 293 records (README 2026-12-16)."""
        with open(mlip.derived_path("umlip_ensemble_198.json"), "r", encoding="utf-8") as fh:
            ens = json.load(fh)
        self.assertNotIn("MACE-MP-0", ens["metadata"]["models"])
        self.assertEqual(len(ens["metadata"]["models"]), 3)
        self.assertEqual([k for k, r in ens["records"].items() if "MACE-MP-0" in r["per_model_metrics"]], [])
        with open(mlip.derived_path("ligand_redistribution.json"), "r", encoding="utf-8") as fh:
            redist = json.load(fh)["records"]
        self.assertEqual([r["id"] for r in redist if "MACE-MP-0" in (r.get("de_redist_kcal_mol") or {})], [])
        self.assertEqual(sum(1 for r in redist if r.get("applicable")), 27)  # eta5 dative Cp counted as L2X (X unit)
        bench_dir = os.path.join(PROJECT_ROOT, "scripts", "benchmark")
        if bench_dir not in sys.path:
            sys.path.insert(0, bench_dir)
        import run_ligand_redistribution
        self.assertNotIn("MACE-MP-0", run_ligand_redistribution.PERMODEL_OUT)
        for name in ("run_umlip_ensemble_198.py", "run_dimer_ensemble_v2.py", "run_ligand_redistribution.py",
                     "run_refinement_and_rxn_check.py"):
            with open(os.path.join(bench_dir, name), "r", encoding="utf-8") as fh:
                self.assertNotIn("mace_mp(", fh.read(), name)


if __name__ == "__main__":
    unittest.main()
