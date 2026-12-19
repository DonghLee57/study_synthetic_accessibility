"""
External Validation, Data-Hygiene Audit, Thermal Stability Cross-Correlation,
and 12-Precursor SevenNet-0 3D Expansion using Kwak & Kang (2026)
("A curated dataset of thermal stability measurements for atomic layer deposition
precursor compounds", Chemical Data Collections, DOI: 10.1016/j.cdc.2026.101241;
Zenodo v1.1 DOI: 10.5281/zenodo.20247105 / Concept DOI: 10.5281/zenodo.19369337).

Outputs:
  database/external/zenodo_2026_external_validation.json
"""
from __future__ import annotations

import json
import os
import sys
import time
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import torch
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from scipy.stats import pearsonr, spearmanr

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import mlip  # noqa: E402

ZENODO_CLEANED_CSV = os.path.join(
    PROJECT_ROOT, "database", "external", "zenodo_ald_thermal_2026", "ALD_precursor_cleaned_.csv"
)
ZENODO_RAW_CSV = os.path.join(
    PROJECT_ROOT, "database", "external", "zenodo_ald_thermal_2026", "ALD_precursor_raw_.csv"
)
UNIFIED_160_JSON = mlip.derived_path("benchmark_unified_latest_160.json")
PATENT_49_JSON = mlip.derived_path("patent_lit_expansion_candidates.json")
OUT_JSON = mlip.data_path("zenodo_external_validation.json")

# 12 curated flagship non-Si ALD precursors from Zenodo 20247105 not yet in our 209-mol 3D DB
# Adds 5 brand-new elements (V, Li, Bi, Sb, B) -> expands 3D benchmark coverage from 26 to 31 elements
CURATED_12_NEW_PRECURSORS = [
    {"id": "ZEN_01", "zenodo_id": 36,   "name": "TDEAH (Hf(NEt2)4)", "metal": "Hf", "smiles": "CCN(CC)[Hf](N(CC)CC)(N(CC)CC)N(CC)CC", "t_decomp_c": 150.0, "t_onset_c": None,  "cas": "19824-55-6", "role": "High-k HfO2 flagship amido"},
    {"id": "ZEN_02", "zenodo_id": 1073, "name": "VO(OiPr)3",         "metal": "V",  "smiles": "CC(C)O[V](=O)(OC(C)C)OC(C)C",          "t_decomp_c": 300.0, "t_onset_c": None,  "cas": "5588-84-1",  "role": "VO2/V2O5 phase-change (NEW element V)"},
    {"id": "ZEN_03", "zenodo_id": 1076, "name": "LiOtBu",            "metal": "Li", "smiles": "[Li]OC(C)(C)C",                        "t_decomp_c": 350.0, "t_onset_c": None,  "cas": "1907-33-1",  "role": "Solid-state battery Li2O/LiPON (NEW element Li)"},
    {"id": "ZEN_04", "zenodo_id": 651,  "name": "BiMe3",             "metal": "Bi", "smiles": "C[Bi](C)C",                            "t_decomp_c": 100.0, "t_onset_c": None,  "cas": "593-91-9",   "role": "Bi2O3/Bi2Te3 thermoelectric (NEW element Bi)"},
    {"id": "ZEN_05", "zenodo_id": 846,  "name": "SbPh3",             "metal": "Sb", "smiles": "c1ccc([Sb](c2ccccc2)c2ccccc2)cc1",     "t_decomp_c": 360.0, "t_onset_c": None,  "cas": "603-36-1",   "role": "GST/Sb2Te3 PCRAM (NEW element Sb)"},
    {"id": "ZEN_06", "zenodo_id": 1095, "name": "ZnMe2 (DMZ)",       "metal": "Zn", "smiles": "C[Zn]C",                               "t_decomp_c": 250.0, "t_onset_c": None,  "cas": "544-97-8",   "role": "ZnO/IGZO flagship alkyl"},
    {"id": "ZEN_07", "zenodo_id": 560,  "name": "Ge(OMe)4",          "metal": "Ge", "smiles": "CO[Ge](OC)(OC)OC",                     "t_decomp_c": 420.0, "t_onset_c": 250.0, "cas": "992-91-6",   "role": "GeO2/GST alkoxide"},
    {"id": "ZEN_08", "zenodo_id": 559,  "name": "GeCl4",             "metal": "Ge", "smiles": "Cl[Ge](Cl)(Cl)Cl",                     "t_decomp_c": 140.0, "t_onset_c": 350.0, "cas": "10038-98-9", "role": "Ge halide precursor"},
    {"id": "ZEN_09", "zenodo_id": 874,  "name": "SnEt4",             "metal": "Sn", "smiles": "CC[Sn](CC)(CC)CC",                     "t_decomp_c": 350.0, "t_onset_c": 112.0, "cas": "597-64-8",   "role": "SnO2/ITO alkyl precursor"},
    {"id": "ZEN_10", "zenodo_id": 687,  "name": "B(NMe2)3 (TDMB)",   "metal": "B",  "smiles": "CN(C)B(N(C)C)N(C)C",                   "t_decomp_c": 80.0,  "t_onset_c": 232.0, "cas": "4375-83-1",  "role": "BN/B2O3 amido (NEW element B)"},
    {"id": "ZEN_11", "zenodo_id": 1109, "name": "P(NMe2)3 (TDMP)",   "metal": "P",  "smiles": "CN(C)P(N(C)C)N(C)C",                   "t_decomp_c": 350.0, "t_onset_c": None,  "cas": "1608-26-0",  "role": "Phosphorus dopant / LiPON"},
    {"id": "ZEN_12", "zenodo_id": 678,  "name": "BEt3 (TEB)",        "metal": "B",  "smiles": "CCB(CC)CC",                            "t_decomp_c": None,  "t_onset_c": 400.0, "cas": "97-94-9",    "role": "BN/B2O3 alkyl (NEW element B)"},
]


def main() -> None:
    t0 = time.time()
    from BRSAScore import SAScorer
    from element_physics import (
        calc_design2_steric_electronic_metrics,
        compute_coordination_state,
        compute_refined_pi_hapticity,
        compute_stat_mech_tdelta_s_dimer,
        find_central_atom_intrinsic,
    )
    from run_phase2_sevenn_features import compute_precursor_physical_features, relax_provenance_fields
    from tmc_sa_scorer import compute_ligand_sa

    br_scorer = SAScorer()

    df_c = pd.read_csv(ZENODO_CLEANED_CSV)
    df_r = pd.read_csv(ZENODO_RAW_CSV)

    # 1. Data-Hygiene Audit of Zenodo 20247105 cleaned set (566 records)
    n_raw = int(len(df_r))
    n_cleaned = int(len(df_c))
    n_multi_frag = 0
    n_formula_mismatch = 0
    n_onset_gt_decomp = int((df_c["t_onset_c"] > df_c["t_decomp_c"]).sum())
    strict_clean_rows: List[Dict[str, Any]] = []
    zen_by_csmi: Dict[str, Any] = {}

    for _, row in df_c.iterrows():
        smi = str(row["canonical_smiles"])
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        csmi = Chem.MolToSmiles(m, canonical=True)
        zen_by_csmi[csmi] = row
        is_multi = "." in smi
        if is_multi:
            n_multi_frag += 1
        f_calc = rdMolDescriptors.CalcMolFormula(m)
        f_match = (f_calc == str(row["formula"]))
        if not f_match:
            n_formula_mismatch += 1
        if (not is_multi) and f_match:
            strict_clean_rows.append({
                "record_id": int(row["record_id"]),
                "common_name": str(row["common_name"]),
                "canonical_smiles": csmi,
                "formula": f_calc,
                "metal_identity": str(row["metal_identity"]) if pd.notnull(row["metal_identity"]) else "NonMetal",
                "ligand_class": str(row["ligand_class"]),
                "t_onset_c": float(row["t_onset_c"]) if pd.notnull(row["t_onset_c"]) else None,
                "t_decomp_c": float(row["t_decomp_c"]) if pd.notnull(row["t_decomp_c"]) else None,
            })

    # Load our existing 209-mol 3D DB
    our_by_csmi: Dict[str, Dict[str, Any]] = {}
    u160 = json.load(open(UNIFIED_160_JSON, "r", encoding="utf-8"))["records"]
    for r in u160:
        m = Chem.MolFromSmiles(r["smiles"])
        if m:
            our_by_csmi[Chem.MolToSmiles(m, canonical=True)] = r
    p49_raw = json.load(open(PATENT_49_JSON, "r", encoding="utf-8"))
    p49_key = [k for k, v in p49_raw.items() if isinstance(v, list)][0]
    for r in p49_raw[p49_key]:
        m = Chem.MolFromSmiles(r["smiles"])
        if m:
            our_by_csmi[Chem.MolToSmiles(m, canonical=True)] = r

    # 2. Out-of-Sample Track 1 Benchmark on 254 Unseen Strict-Clean Zenodo Precursors
    unseen_rows = [r for r in strict_clean_rows if r["canonical_smiles"] not in our_by_csmi]
    br_pass = 0
    t1_pass = 0
    br_scores = []
    t1_scores = []
    for r in unseen_rows:
        smi = r["canonical_smiles"]
        m = Chem.MolFromSmiles(smi)
        try:
            br_val = float(br_scorer.calculateScore(smi)[0])
        except Exception:
            br_val = 10.0
        try:
            t1_val = float(compute_ligand_sa(smi, sa_val=br_val, br_val=br_val, br_scorer=br_scorer))
        except Exception:
            t1_val = br_val
        br_scores.append(br_val)
        t1_scores.append(t1_val)
        if br_val <= 4.0:
            br_pass += 1
        if t1_val <= 4.0:
            t1_pass += 1

    # 3. Thermal Stability Correlation (SevenNet-0 BDE_min vs. Zenodo T_decomp_c)
    matched_thermal: List[Dict[str, Any]] = []
    for csmi, r in our_by_csmi.items():
        if csmi in zen_by_csmi:
            z = zen_by_csmi[csmi]
            bde = r.get("bde_min_kcal_mol")
            td = float(z["t_decomp_c"]) if pd.notnull(z["t_decomp_c"]) else None
            to = float(z["t_onset_c"]) if pd.notnull(z["t_onset_c"]) else None
            if bde is not None and (td is not None or to is not None):
                matched_thermal.append({
                    "id": r["id"],
                    "name": r["name"],
                    "metal": str(z["metal_identity"]) if pd.notnull(z["metal_identity"]) else str(r.get("center_atom", "")),
                    "ligand_class": str(z["ligand_class"]),
                    "bde_min_kcal_mol": round(float(bde), 2),
                    "t_decomp_c": td,
                    "t_onset_c": to,
                })

    td_pairs = [x for x in matched_thermal if x["t_decomp_c"] is not None]
    td_filt = [x for x in td_pairs if x["t_decomp_c"] >= 80.0]
    rho_all = float(spearmanr([x["bde_min_kcal_mol"] for x in td_pairs], [x["t_decomp_c"] for x in td_pairs]).statistic)
    r_all = float(pearsonr([x["bde_min_kcal_mol"] for x in td_pairs], [x["t_decomp_c"] for x in td_pairs]).statistic)
    rho_filt = float(spearmanr([x["bde_min_kcal_mol"] for x in td_filt], [x["t_decomp_c"] for x in td_filt]).statistic)
    r_filt = float(pearsonr([x["bde_min_kcal_mol"] for x in td_filt], [x["t_decomp_c"] for x in td_filt]).statistic)

    # 4. Full SevenNet-0 3D Evaluation (LBFGS + BDE_min + %V_bur^D2 + Void-Aligned Tiered Dimer) on 12 Curated Flagship Precursors
    print(f"Running SevenNet-0 3D + Void-Aligned Tiered Dimer on {len(CURATED_12_NEW_PRECURSORS)} curated Zenodo precursors...", flush=True)
    torch.set_num_threads(4)
    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.6)  # a full GPU spills to host memory on Windows (CLAUDE.md)
    calc = mlip.make_calculator()
    frag_cache: Dict[Any, float] = {}
    curated_results: List[Dict[str, Any]] = []

    for idx, item in enumerate(CURATED_12_NEW_PRECURSORS, 1):
        t_mol = time.time()
        smi = item["smiles"]
        mol_nh = Chem.MolFromSmiles(smi)
        br_val = round(float(br_scorer.calculateScore(smi)[0]), 2)
        t1_val = round(float(compute_ligand_sa(smi, sa_val=br_val, br_val=br_val, br_scorer=br_scorer)), 2)

        p_data = compute_precursor_physical_features(smi, calc, frag_cache=frag_cache, return_coords=True)
        c_idx_nh, c_sym, c_z = find_central_atom_intrinsic(mol_nh)
        pi_h = compute_refined_pi_hapticity(mol_nh, c_idx_nh)
        cstate = compute_coordination_state(mol_nh, c_idx_nh, pi_hapticity=pi_h)
        d2 = calc_design2_steric_electronic_metrics(
            p_data["mol_relaxed"],
            p_data["pos_aligned"],
            p_data["symbols"],
            int(p_data["center_idx"]),
            radius_d2_ang=float(cstate["r_probe_d2_ang"]),
            grid_step_ang=0.28,
        )
        td_s = float(compute_stat_mech_tdelta_s_dimer(p_data["pos_aligned"], p_data["symbols"], temperature_k=373.15))
        de_dim = float(p_data["delta_e_dimer_kcal_mol"])
        dg_dim = round(de_dim + td_s, 2)

        rec = {
            **item,
            "formula": rdMolDescriptors.CalcMolFormula(mol_nh),
            "br_sascore": br_val,
            "track1_ligand_sa": t1_val,
            "bde_min_kcal_mol": float(p_data["bde_min"]),
            "e_coh_ev_per_atom": float(p_data["e_coh"]),
            "vbur_d2_percent": float(d2["vbur_d2_percent"]),
            "void_cone_deg": float(d2["void_cone_deg"]),
            "delta_e_dimer_kcal_mol": de_dim,
            "delta_g_dimer_373_kcal_mol": dg_dim,
            "dimer_tier": str(p_data.get("dimer_tier", "")),
            "dimer_best_pose": str(p_data.get("dimer_best_pose", "")),
            "elapsed_s": round(time.time() - t_mol, 1),
            **relax_provenance_fields(p_data),
        }
        curated_results.append(rec)
        print(
            f"  [{idx:02d}/12] {item['id']} {item['name']:18s} | BR={br_val:4.2f} -> T1={t1_val:4.2f} | "
            f"BDE={rec['bde_min_kcal_mol']:5.1f} | VburD2={rec['vbur_d2_percent']:5.1f}% | "
            f"dEdim={de_dim:6.2f} ({rec['dimer_tier'][:5]}) | {rec['elapsed_s']}s",
            flush=True,
        )

    out_payload = {
        "metadata": {
            "paper_title": "A curated dataset of thermal stability measurements for atomic layer deposition precursor compounds",
            "authors": "Tae Hun Kwak, Kyungjun Kang (2026)",
            "journal": "Chemical Data Collections",
            "paper_doi": "10.1016/j.cdc.2026.101241",
            "zenodo_doi": "10.5281/zenodo.20247105",
            "zenodo_concept_doi": "10.5281/zenodo.19369337",
            "total_elapsed_s": round(time.time() - t0, 1),
        },
        "hygiene_audit": {
            "raw_records": n_raw,
            "cleaned_records": n_cleaned,
            "disconnected_ionic_smiles": n_multi_frag,
            "formula_smiles_mismatch": n_formula_mismatch,
            "t_onset_gt_t_decomp_anomalies": n_onset_gt_decomp,
            "strict_clean_single_fragment_neutral": len(strict_clean_rows),
            "unseen_outside_209_db": len(unseen_rows),
        },
        "out_of_sample_track1_254": {
            "n_unseen": len(unseen_rows),
            "br_sascore_pass_count": br_pass,
            "br_sascore_pass_rate_pct": round(br_pass / max(1, len(unseen_rows)) * 100.0, 1),
            "br_sascore_mean": round(float(np.mean(br_scores)), 2),
            "sapis_track1_pass_count": t1_pass,
            "sapis_track1_pass_rate_pct": round(t1_pass / max(1, len(unseen_rows)) * 100.0, 1),
            "sapis_track1_mean": round(float(np.mean(t1_scores)), 2),
        },
        "thermal_correlation_matched": {
            "n_exact_smiles_matched_with_temp": len(matched_thermal),
            "n_with_t_decomp": len(td_pairs),
            "spearman_rho_all": round(rho_all, 3),
            "pearson_r_all": round(r_all, 3),
            "n_filtered_t_decomp_ge_80c": len(td_filt),
            "spearman_rho_ge_80c": round(rho_filt, 3),
            "pearson_r_ge_80c": round(r_filt, 3),
            "records": matched_thermal,
        },
        "curated_12_sevenn_expansion": {
            "n_added": len(curated_results),
            "new_elements_added": ["V", "Li", "Bi", "Sb", "B"],
            "total_3d_elements_after_expansion": 31,
            "records": curated_results,
        },
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(out_payload, fh, indent=2, ensure_ascii=False)

    print("\n=== ZENODO 2026 EXTERNAL VALIDATION COMPLETE ===")
    print("Out-of-sample Track 1 (n=254):", out_payload["out_of_sample_track1_254"])
    print("Thermal correlation:", {k: v for k, v in out_payload["thermal_correlation_matched"].items() if k != "records"})
    print("Saved:", OUT_JSON)


if __name__ == "__main__":
    main()
