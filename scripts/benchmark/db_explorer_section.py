"""Domain DB Explorer (Tab 3) & Dataset Architecture Sankey SVG builder.

Extracted from ``generate_html.py`` to modularize the 304-entity canonical
deduplicated database payload, RDKit 2D structure dictionary, and proportional
Sankey diagram generation.
"""

from __future__ import annotations

import json
import os
import re
from typing import Any, Dict

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from dataset_tiers import build_dataset_tiers_html, compute_dataset_tiers
from track1_ablation_section import build_track1_ablation_html
from hapticity_meta import attach_hapticity
from html_common import (
    canon_smi as _canon_smi,
    norm_chem_key as _norm_chem_key,
    norm_elem as _norm_elem,
    render_mol2d_svg as _render_mol2d_svg,
)


def build_db_explorer_and_sankey(shared_ctx: Dict[str, Any]) -> Dict[str, str]:
    """Build ``DB_EXPLORER_DATA_PLACEHOLDER`` and ``DATASET_SANKEY_PLACEHOLDER``.

    Physics/Algorithm:
        Normalizes and deduplicates 353 curated precursor, inhibitor, reagent,
        reaction, negative-control, and patent-expansion records into 304 unique
        chemical entities with minified RDKit 2D SVGs.

    Args:
        shared_ctx: Context dictionary returned by ``build_main_report_sections()``.

    Returns:
        Dictionary mapping placeholder tokens to rendered strings.
    """
    prec_db = shared_ctx["prec_db"]
    bb_db = shared_ctx["bb_db"]
    rxn_db = shared_ctx["rxn_db"]
    benchmarks = shared_ctx["benchmarks"]
    expanded_prec_db = shared_ctx["expanded_prec_db"]
    exp_sevenn_by_id = shared_ctx["exp_sevenn_by_id"]
    inhib_list = shared_ctx["inhib_list"]
    mol_by_id = shared_ctx["mol_by_id"]
    prec_map = shared_ctx["prec_map"]
    molecules_eval = shared_ctx["molecules_eval"]
    _u_ds = shared_ctx["_u_ds"]
    _u_by_id = shared_ctx["_u_by_id"]

    expanded_by_id = {x.get("id"): x for x in expanded_prec_db}
    bench_by_id = {b["id"]: b for b in benchmarks}
    svg_dict = {}



    def _ensure_svg(smi: str) -> bool:
        if not smi:
            return False
        if smi not in svg_dict:
            rendered = _render_mol2d_svg(smi)
            if rendered:
                svg_dict[smi] = rendered
        return smi in svg_dict


    expansion_cand_path = os.path.join("database", "external", "patent_lit_expansion_candidates.json")
    with open(expansion_cand_path, "r", encoding="utf-8") as f:
        patent_exp_payload = json.load(f)
    patent_exp_records = patent_exp_payload.get("records", [])

    db_records = []
    rec_by_id = {}
    rec_by_csmi = {}
    rec_by_norm_key = {}




    def _register_db_rec(rec: dict) -> None:
        rec.setdefault("alt_db_types", [])
        rec.setdefault("aliases", [])
        rec.setdefault("secondary_ids", [])
        rec.setdefault("role_badges", [])
        db_records.append(rec)
        rec_by_id[rec["id"]] = rec
        cs = _canon_smi(rec.get("smiles", ""))
        if cs and rec.get("db_type") != "reaction" and cs not in rec_by_csmi:
            rec_by_csmi[cs] = rec
        if rec.get("db_type") in {"precursor", "expanded"}:
            for k_raw in (rec.get("name"), rec.get("formula"), rec.get("atomiclimits_name")):
                nk = _norm_chem_key(k_raw)
                if nk and nk not in rec_by_norm_key:
                    rec_by_norm_key[nk] = rec


    # 1. Baseline 27 Precursors (enriched with AtomicLimits, SA, and SevenNet-0 physics)
    for p in prec_db:
        pid = p["id"]
        exp = expanded_by_id.get(pid, {})
        # SAPIENS SMILES come from the expanded master (dative pi-ligands); precursors.json keeps the
        # eta1 strings the Phase-1 prior-art baselines (SAScore/SCScore/SYBA/RAscore) were scored on
        smi = exp.get("smiles") or p.get("smiles") or ""
        _ensure_svg(smi)
        ev = mol_by_id.get(pid, {})
        bm = bench_by_id.get(pid, {})
        props = p.get("physical_properties", {})
        synth = p.get("synthesis_info", {})
        _register_db_rec({
            "id": pid,
            "db_type": "precursor",
            "db_label": "Baseline Precursor",
            "is_expanded_master": True,
            "name": p["name"],
            "chemical_name": p.get("chemical_name", "-"),
            "formula": p.get("formula", "-"),
            "mw": p.get("molecular_weight"),
            "cas": p.get("cas_number", "-"),
            "element": p.get("metal_center", "-"),
            "category": p.get("category", "-"),
            "smiles": smi,
            "has_2d": bool(smi and smi in svg_dict),
            "target_films": p.get("target_films", "-"),
            "process_type": p.get("process_type", "-"),
            "vapor_pressure": props.get("vapor_pressure_torr", "-"),
            "t_decomp_c": props.get("thermal_decomposition_temp_c"),
            "state_at_rt": props.get("state_at_rt", "-"),
            "bp_c": props.get("boiling_point_c"),
            "mp_c": props.get("melting_point_c"),
            "starting_materials": synth.get("starting_materials", []),
            "reaction_type": synth.get("reaction_type", "-"),
            "yield_pct": synth.get("typical_yield_pct"),
            "byproduct": synth.get("byproduct", "-"),
            "vendors": p.get("commercial_vendors", []),
            "doi": p.get("reference_doi", ""),
            "atomiclimits_name": exp.get("atomiclimits_name", ""),
            "atomiclimits_process_count": exp.get("atomiclimits_process_count", 0),
            "atomiclimits_materials": exp.get("atomiclimits_materials", []),
            "atomiclimits_co_reactants": exp.get("atomiclimits_co_reactants", []),
            "atomiclimits_doi_count": exp.get("atomiclimits_unique_doi_count", 0),
            "sascore": ev.get("sascore"),
            "scscore": ev.get("scscore"),
            "syba": ev.get("syba"),
            "rascore": ev.get("rascore"),
            "br_sascore": ev.get("br_sascore"),
            "ligand_sa": ev.get("ligand_sa"),
            "rxnflow_match": bm.get("rxnflow_match"),
            "rxnflow_rules": bm.get("rxnflow_templates", []),
            "reasyn_in_vocab": bm.get("reasyn_in_vocab"),
            "bde_min": ev.get("bde_min_kcal_mol"),
            "vbur": ev.get("vbur_percent"),
            "de_dimer": ev.get("delta_e_dimer_kcal_mol"),
            "e_coh": ev.get("e_coh_ev_per_atom"),
            "tmc_sa_phys": ev.get("tmc_sa_phys"),
            "phase2_pass": ev.get("tuned_with_chem_pass"),
            "domain_flag": ev.get("chemical_domain_flag", "-"),
        })

    # 2. Expanded AtomicLimits Precursors (deduplicating pure notation-alias pairs inside master)
    NOTATION_ALIAS_TARGET = {
        "EXT-ALD-133": "EXT-ALD-121",  # [Ga(NMe2)3]2 == Ga2(NMe2)6
        "EXT-ALD-179": "EXT-ALD-178",  # GaMe3[MeO(CH2)2NHtBu] == GaMe3(CH3OCH2CH2NHtBu)
    }
    pending_notation_aliases = []

    for idx, exp in enumerate(expanded_prec_db, 1):
        pid = exp.get("id", f"EXP-{idx:03d}")
        if pid in prec_map:
            continue
        if pid in NOTATION_ALIAS_TARGET:
            pending_notation_aliases.append((pid, exp))
            continue
        smi = exp.get("smiles") or ""
        _ensure_svg(smi)
        ev7 = exp_sevenn_by_id.get(pid, {})
        is_lit_exp = (exp.get("atomiclimits_process_count", 0) == 0 and "Literature/Patent" in str(exp.get("origin") or ""))
        lit_refs_parts = [f"DOI:{d}" for d in (exp.get("sample_dois") or []) if d]
        if is_lit_exp and exp.get("property_source"):
            lit_refs_parts.append(str(exp.get("property_source")))
        lit_refs_str = "; ".join(lit_refs_parts) if is_lit_exp else ""
        lit_has_pat = bool(re.search(r"\b(?:US|WO|EP|KR|JP|CN|CA|TW)\d{6,}", lit_refs_str))
        _register_db_rec({
            "id": pid,
            "db_type": "expanded",
            "db_label": ("Patent + Literature" if lit_has_pat else "Literature") if is_lit_exp else "AtomicLimits ALD",
            "is_expanded_master": True,
            "name": exp.get("name", "-"),
            "chemical_name": exp.get("chemical_name") or exp.get("atomiclimits_name") or "-",
            "formula": exp.get("formula") or "-",
            "mw": exp.get("molecular_weight"),
            "cas": exp.get("cas_number") or "-",
            "element": exp.get("center_element") or "-",
            "category": exp.get("category") or exp.get("origin", "AtomicLimits ALD Database"),
            "smiles": smi,
            "has_2d": bool(smi and smi in svg_dict),
            "target_films": ", ".join(exp.get("atomiclimits_materials", [])) or "-",
            "process_type": ("High-T CVD (>700 °C) Only" if "High-T CVD" in str(exp.get("category") or "") else ("CVD / ALD" if is_lit_exp else "ALD")),
            "patent_references": lit_refs_str,
            "usage_note": exp.get("usage_note", ""),
            "atomiclimits_name": exp.get("atomiclimits_name", ""),
            "atomiclimits_process_count": exp.get("atomiclimits_process_count", 0),
            "atomiclimits_materials": exp.get("atomiclimits_materials", []),
            "atomiclimits_co_reactants": exp.get("atomiclimits_co_reactants", []),
            "atomiclimits_doi_count": 0 if is_lit_exp else exp.get("atomiclimits_unique_doi_count", 0),
            "bde_min": ev7.get("bde_min_kcal_mol"),
            "vbur": ev7.get("vbur_percent"),
            "de_dimer": ev7.get("delta_e_dimer_kcal_mol"),
            "e_coh": ev7.get("e_coh_ev_per_atom"),
        })

    for alias_id, exp in pending_notation_aliases:
        target = rec_by_id.get(NOTATION_ALIAS_TARGET[alias_id])
        if target:
            aname = exp.get("name") or exp.get("atomiclimits_name") or ""
            if aname and aname not in target["aliases"] and aname != target["name"]:
                target["aliases"].append(aname)
            if alias_id not in target["secondary_ids"]:
                target["secondary_ids"].append(alias_id)
            for mat in exp.get("atomiclimits_materials", []):
                if mat not in target["atomiclimits_materials"]:
                    target["atomiclimits_materials"].append(mat)
            target["atomiclimits_process_count"] = (target.get("atomiclimits_process_count") or 0) + (exp.get("atomiclimits_process_count") or 0)

    # 3. AS-ALD Inhibitors (18 entries)
    for inh in inhib_list:
        iid = inh.get("id", "-")
        smi = inh.get("smiles") or ""
        _ensure_svg(smi)
        ev = mol_by_id.get(iid, {})
        lit = inh.get("literature_reference", {})
        m_obj = Chem.MolFromSmiles(smi) if smi else None
        calc_elem = "Si" if (m_obj and any(a.GetSymbol() == "Si" for a in m_obj.GetAtoms())) else "Organic"
        _register_db_rec({
            "id": iid,
            "db_type": "inhibitor",
            "db_label": "AS-ALD Inhibitor",
            "is_expanded_master": False,
            "name": inh.get("abbreviation", "-"),
            "chemical_name": inh.get("name", "-"),
            "formula": inh.get("formula", "-"),
            "mw": inh.get("molecular_weight"),
            "cas": inh.get("cas_number", "-"),
            "element": _norm_elem(ev.get("center_atom") or calc_elem),
            "category": inh.get("chemical_family", "-"),
            "smiles": smi,
            "has_2d": bool(smi and smi in svg_dict),
            "selectivity_type": inh.get("selectivity_type", "-"),
            "target_surface": inh.get("target_passivation_surface", "-"),
            "growth_surface": inh.get("growth_surface", "-"),
            "passivation_mechanism": inh.get("passivation_mechanism", "-"),
            "surface_bond": inh.get("surface_bond_type", "-"),
            "delivery_phase": inh.get("delivery_phase", "-"),
            "removal_method": inh.get("removal_method", "-"),
            "logp": inh.get("logp"),
            "doi": lit.get("doi", ""),
            "authors": f"{lit.get('authors', '-')} ({lit.get('year', '-')})",
            "sascore": ev.get("sascore"),
            "scscore": ev.get("scscore"),
            "syba": ev.get("syba"),
            "rascore": ev.get("rascore"),
            "br_sascore": ev.get("br_sascore"),
            "ligand_sa": ev.get("ligand_sa"),
            "bde_min": ev.get("bde_min_kcal_mol"),
            "vbur": ev.get("vbur_percent"),
            "de_dimer": ev.get("delta_e_dimer_kcal_mol"),
            "e_coh": ev.get("e_coh_ev_per_atom"),
            "tmc_sa_phys": ev.get("tmc_sa_phys"),
            "phase2_pass": ev.get("tuned_with_chem_pass"),
            "domain_flag": ev.get("chemical_domain_flag", "-"),
        })

    # 4. Building Blocks / Commercial Reagents (29 entries; merge 10 dual-role reagents into canonical precursor records)
    DUAL_ROLE_BB_EXPLICIT = {
        "BB_02": "EXT-ALD-117",  # Dichlorosilane (SiH2Cl2 == SiCl2H2)
    }
    n_merged_dual_role = 0
    for bb in bb_db:
        smi = bb.get("smiles") or ""
        _ensure_svg(smi)
        m_obj = Chem.MolFromSmiles(smi) if smi else None
        mw_val = round(Descriptors.MolWt(m_obj), 2) if m_obj else None
        cs = _canon_smi(smi)
        target = None
        if bb["id"] in DUAL_ROLE_BB_EXPLICIT:
            target = rec_by_id.get(DUAL_ROLE_BB_EXPLICIT[bb["id"]])
        if not target and cs:
            target = rec_by_csmi.get(cs)
        if not target:
            target = rec_by_norm_key.get(_norm_chem_key(bb.get("formula"))) or rec_by_norm_key.get(_norm_chem_key(bb.get("name")))

        if target:
            n_merged_dual_role += 1
            if "reagent" not in target["alt_db_types"]:
                target["alt_db_types"].append("reagent")
            if "Dual-Role: Reagent" not in target["role_badges"]:
                target["role_badges"].append("Dual-Role: Reagent")
            if bb["id"] not in target["secondary_ids"]:
                target["secondary_ids"].append(bb["id"])
            if bb["name"] not in target["aliases"] and bb["name"] != target["name"]:
                target["aliases"].append(bb["name"])
            if (not target.get("smiles")) and smi:
                target["smiles"] = smi
                target["has_2d"] = bool(smi in svg_dict)
                if cs and cs not in rec_by_csmi:
                    rec_by_csmi[cs] = target
            if (not target.get("formula") or target.get("formula") == "-") and bb.get("formula"):
                target["formula"] = bb["formula"]
            if target.get("mw") is None and mw_val is not None:
                target["mw"] = mw_val
            if (not target.get("cas") or target.get("cas") == "-") and bb.get("cas"):
                target["cas"] = bb["cas"]
            if not target.get("purity"):
                target["purity"] = bb.get("purity", "-")
            if not target.get("handling"):
                target["handling"] = bb.get("handling", "-")
            if (not target.get("usage_note")) and bb.get("usage_note"):
                target["usage_note"] = bb.get("usage_note")
            continue

        elem = "-"
        if m_obj:
            metals = [a.GetSymbol() for a in m_obj.GetAtoms() if a.GetSymbol() not in {"C", "H", "N", "O", "F", "Cl", "Br", "I", "S", "P", "B"}]
            elem = metals[0] if metals else "Organic"
        default_bb_note = "프리커서 합성용 상용 출발 시약 (증착 챔버 직접 기화 대상 아님)"
        _register_db_rec({
            "id": bb["id"],
            "db_type": "reagent",
            "db_label": "Reagent / BB",
            "is_expanded_master": False,
            "name": bb["name"],
            "chemical_name": bb["name"],
            "formula": bb.get("formula", "-"),
            "mw": mw_val,
            "cas": bb.get("cas", "-"),
            "element": elem,
            "category": bb.get("role", "-"),
            "smiles": smi,
            "has_2d": bool(smi and smi in svg_dict),
            "purity": bb.get("purity", "-"),
            "handling": bb.get("handling", "-"),
            "usage_note": bb.get("usage_note") or default_bb_note,
        })

    # 5. Accredited Synthesis Reactions (12 entries)
    for r in rxn_db:
        reactants = r.get("reactants", [])
        products = r.get("products", [])
        for s in reactants + products:
            _ensure_svg(s)
        elem = "-"
        for s in products:
            m_obj = Chem.MolFromSmiles(s)
            if m_obj:
                metals = [a.GetSymbol() for a in m_obj.GetAtoms() if a.GetSymbol() not in {"C", "H", "N", "O", "F", "Cl", "Br", "I", "S", "P", "B"}]
                if metals:
                    elem = metals[0]
                    break
        _register_db_rec({
            "id": r["id"],
            "db_type": "reaction",
            "db_label": "Reaction Template",
            "is_expanded_master": False,
            "name": r["name"],
            "chemical_name": r.get("reaction_type", "-"),
            "formula": " + ".join(reactants) + " -> " + " + ".join(products),
            "mw": None,
            "cas": "-",
            "element": elem,
            "category": r.get("reaction_type", "-"),
            "smiles": r.get("reaction_smarts", ""),
            "reactants": reactants,
            "products": products,
            "byproduct": r.get("byproduct", "-"),
            "solvent": r.get("solvent", "-"),
            "conditions": r.get("conditions", "-"),
            "dg_kcal_mol": r.get("thermodynamics_dG_kcal_mol"),
            "has_2d": any(s in svg_dict for s in reactants + products),
        })

    # 6. Negative Controls (40 entries: 10 audited baseline + 30 failure-mechanism-stratified expanded)
    for ev in molecules_eval:
        if not ev["id"].startswith("NEG-"):
            continue
        smi = ev.get("smiles") or ""
        _ensure_svg(smi)
        _register_db_rec({
            "id": ev["id"],
            "db_type": "negative",
            "db_label": "Negative Control",
            "is_expanded_master": False,
            "name": ev["name"],
            "chemical_name": ev.get("domain", "Negative Control"),
            "formula": ev.get("formula", "-"),
            "mw": ev.get("mw"),
            "cas": "-",
            "element": _norm_elem(ev.get("center_atom", "-")),
            "category": ev.get("domain", "-"),
            "smiles": smi,
            "has_2d": bool(smi and smi in svg_dict),
            "sascore": ev.get("sascore"),
            "scscore": ev.get("scscore"),
            "syba": ev.get("syba"),
            "rascore": ev.get("rascore"),
            "br_sascore": ev.get("br_sascore"),
            "ligand_sa": ev.get("ligand_sa"),
            "bde_min": ev.get("bde_min_kcal_mol"),
            "vbur": ev.get("vbur_percent"),
            "de_dimer": ev.get("delta_e_dimer_kcal_mol"),
            "e_coh": ev.get("e_coh_ev_per_atom"),
            "tmc_sa_phys": ev.get("tmc_sa_phys"),
            "phase2_pass": ev.get("tuned_with_chem_pass"),
            "domain_flag": ev.get("chemical_domain_flag", "-"),
            "phys_penalty_detail": ev.get("phys_penalty_detail", ""),
        })

    neg_exp_path = os.path.join("database", "expanded_negative_controls.json")
    neg_val_path = os.path.join("database", "benchmark_expanded_neg_control_validation.json")
    with open(neg_exp_path, "r", encoding="utf-8") as f_ne:
        neg_exp_recs = json.load(f_ne).get("records", [])
    with open(neg_val_path, "r", encoding="utf-8") as f_nv:
        neg_val_by_id = {r["id"]: r for r in json.load(f_nv).get("records", []) if r.get("id")}

    for nr in neg_exp_recs:
        nid = nr.get("id", "")
        if not nid or nid in rec_by_id:
            continue
        smi = nr.get("smiles") or ""
        cs = _canon_smi(smi)
        if cs and cs in rec_by_csmi:
            continue
        _ensure_svg(smi)
        vr = neg_val_by_id.get(nid, {})
        ur = _u_by_id.get(nid, {})
        mol_n = Chem.MolFromSmiles(smi) if smi else None
        elem_n = "-"
        if mol_n is not None:
            metals = [a.GetSymbol() for a in mol_n.GetAtoms() if a.GetSymbol() not in {"C", "H", "N", "O", "F", "Cl", "Br", "I", "S", "P"}]
            elem_n = _norm_elem(metals[0] if metals else "Organic")
        mech = nr.get("failure_mechanism", "Negative Control")
        _register_db_rec({
            "id": nid,
            "db_type": "negative",
            "db_label": "Negative Control",
            "is_expanded_master": False,
            "name": nr.get("name", nid),
            "chemical_name": mech,
            "formula": vr.get("formula") or (rdMolDescriptors.CalcMolFormula(mol_n) if mol_n is not None else "-"),
            "mw": round(vr.get("descriptors", {}).get("mw") or (Descriptors.MolWt(mol_n) if mol_n is not None else 0.0), 2),
            "cas": "-",
            "element": elem_n,
            "category": mech,
            "smiles": smi,
            "has_2d": bool(smi and smi in svg_dict),
            "sascore": vr.get("sascore"),
            "scscore": ur.get("scscore"),
            "syba": vr.get("syba"),
            "rascore": ur.get("rascore"),
            "br_sascore": ur.get("br_sascore"),
            "ligand_sa": ur.get("ligand_sa"),
            "bde_min": ur.get("bde_min_kcal_mol"),
            "vbur": ur.get("vbur_percent"),
            "de_dimer": ur.get("delta_e_dimer_kcal_mol"),
            "e_coh": None,
            "tmc_sa_phys": ur.get("tmc_sa_phys"),
            "phase2_pass": False,
            "domain_flag": ", ".join(vr.get("gate_reasons", [])) or mech,
            "phys_penalty_detail": nr.get("rationale", ""),
        })

    # 7. KR/JP/CN/US/TW Patent & Metal-Centered Literature Expansion (38 entries: backfill 14 AtomicLimits stubs + add 24 net-new)
    PATENT_BACKFILL_TARGET = {
        "EXP_02": "EXT-ALD-058",  # MoCl5
        "EXP_03": "EXT-ALD-066",  # Mo(CO)6
        "EXP_07": "EXT-ALD-045",  # Nb(OEt)5
        "EXP_08": "EXT-ALD-113",  # TBTDEN == Nb(NtBu)(NEt2)3
        "EXP_10": "EXT-ALD-120",  # PDMAT == Ta(NMe2)5
        "EXP_11": "EXT-ALD-055",  # TaCl5
        "EXP_14": "EXT-ALD-041",  # HfCl4
        "EXP_15": "EXT-ALD-029",  # TiCl4
        "EXP_20": "EXT-ALD-072",  # Cu(dmap)2
        "EXP_22": "EXT-ALD-067",  # MeCpPtMe3 == Pt(CpMe)Me3
        "EXP_24": "EXT-ALD-081",  # Y(MeCp)3 == Y(CpMe)3
        "EXP_25": "EXT-ALD-028",  # ZnEt2 (DEZ)
        "EXP_26": "EXT-ALD-085",  # Ge(NMe2)4
        "EXP_27": "EXT-ALD-031",  # Sn(NMe2)4 (TDMASn)
    }
    n_backfilled_al = 0
    n_net_new_patent = 0

    for exp_rec in patent_exp_records:
        eid = exp_rec["id"]
        smi = exp_rec.get("smiles") or ""
        _ensure_svg(smi)
        cs = _canon_smi(smi)
        m_obj = Chem.MolFromSmiles(smi) if smi else None
        formula_str = rdMolDescriptors.CalcMolFormula(m_obj) if m_obj else "-"
        mw_val = round(Descriptors.MolWt(m_obj), 2) if m_obj else None
        elem = _norm_elem(exp_rec.get("center_atom", "-"))
        diag_note = exp_rec.get("boundary_flag") or (
            f"All SevenNet-0 & SAPIENS physical/chemical gates passed (BDE={exp_rec.get('bde_min_kcal_mol')} kcal/mol, TMC={exp_rec.get('tmc_sa_7net')})"
            if exp_rec.get("pass_7net")
            else ("All ETKDG SAPIENS physical & chemical gates passed" if exp_rec.get("unified_pass") else "")
        )
        has_7n = exp_rec.get("tmc_sa_7net") is not None
        vbur_best = exp_rec.get("vbur_rprobe_7net") if has_7n else exp_rec.get("vbur_d2_percent")
        tmc_best = exp_rec.get("tmc_sa_7net") if has_7n else exp_rec.get("tmc_sa_no3d")
        pass_best = exp_rec.get("pass_7net") if has_7n else exp_rec.get("unified_pass")

        target = rec_by_id.get(PATENT_BACKFILL_TARGET.get(eid, ""))
        if not target and cs:
            target = rec_by_csmi.get(cs)

        if target:
            n_backfilled_al += 1
            if "patent_expansion" not in target["alt_db_types"]:
                target["alt_db_types"].append("patent_expansion")
            if "Patent/Lit Backfilled" not in target["role_badges"]:
                target["role_badges"].append("Patent/Lit Backfilled")
            if has_7n and "SevenNet-0 3D" not in target["role_badges"]:
                target["role_badges"].append("SevenNet-0 3D")
            if eid not in target["secondary_ids"]:
                target["secondary_ids"].append(eid)
            if exp_rec["name"] not in target["aliases"] and exp_rec["name"] != target["name"]:
                target["aliases"].append(exp_rec["name"])
            if (not target.get("smiles")) and smi:
                target["smiles"] = smi
                target["has_2d"] = bool(smi in svg_dict)
                if cs and cs not in rec_by_csmi:
                    rec_by_csmi[cs] = target
            if (not target.get("formula") or target.get("formula") == "-") and formula_str != "-":
                target["formula"] = formula_str
            if target.get("mw") is None and mw_val is not None:
                target["mw"] = mw_val
            if (not target.get("element") or target.get("element") == "-") and elem:
                target["element"] = elem
            if not target.get("target_films") or target.get("target_films") == "-":
                target["target_films"] = exp_rec.get("application", "-")
            else:
                target["target_films"] = f"{target['target_films']} | {exp_rec.get('application', '')}".strip(" |")
            target["sascore"] = target.get("sascore") if target.get("sascore") is not None else exp_rec.get("sascore")
            target["br_sascore"] = target.get("br_sascore") if target.get("br_sascore") is not None else exp_rec.get("br_sascore")
            target["ligand_sa"] = target.get("ligand_sa") if target.get("ligand_sa") is not None else exp_rec.get("ligand_sa")
            target["vbur"] = vbur_best if vbur_best is not None else target.get("vbur")
            target["vbur_d2_7net"] = exp_rec.get("vbur_d2_7net")
            target["vbur_etkdg"] = exp_rec.get("vbur_d2_percent")
            target["bde_min"] = exp_rec.get("bde_min_kcal_mol") if target.get("bde_min") is None else target.get("bde_min")
            target["e_coh"] = exp_rec.get("e_coh_ev_per_atom") if target.get("e_coh") is None else target.get("e_coh")
            target["de_dimer"] = exp_rec.get("delta_e_dimer_kcal_mol") if target.get("de_dimer") is None else target.get("de_dimer")
            target["dg_dimer_373"] = exp_rec.get("delta_g_dimer_373_kcal_mol")
            target["de_form_bond"] = exp_rec.get("delta_e_form_per_bond_kcal_mol")
            target["tmc_sa_no3d"] = exp_rec.get("tmc_sa_no3d")
            target["tmc_sa_phys"] = tmc_best if tmc_best is not None else target.get("tmc_sa_phys")
            target["phase2_pass"] = pass_best if pass_best is not None else target.get("phase2_pass")
            target["coord_number"] = exp_rec.get("cn_eff")
            target["valence_electrons"] = exp_rec.get("n_ve")
            target["jurisdictions"] = exp_rec.get("jurisdictions", "")
            target["patent_references"] = exp_rec.get("references", "")
            target["mechanism_note"] = exp_rec.get("mechanism_note", "")
            target["diag_note"] = diag_note
            continue

        n_net_new_patent += 1
        is_inh = exp_rec.get("target_type") == "inhibitor"
        ref_txt = str(exp_rec.get("references", ""))
        has_pat_num = bool(re.search(r"\b(?:US|WO|EP|KR|JP|CN|CA|TW)\d{6,}", ref_txt))
        badges = ["Net-New Expansion"]
        if has_7n:
            badges.append("SevenNet-0 3D")
        _register_db_rec({
            "id": eid,
            "db_type": "patent_expansion",
            "db_label": (
                ("Patent/Lit Inhibitor" if is_inh else "Patent/Lit Precursor")
                if has_pat_num
                else ("Literature Inhibitor" if is_inh else "Literature Precursor")
            ),
            "is_expanded_master": False,
            "alt_db_types": ["inhibitor"] if is_inh else [],
            "role_badges": badges,
            "name": exp_rec["name"],
            "chemical_name": f"{exp_rec.get('family_class', '-')} ({exp_rec.get('element_group', '-')})",
            "formula": formula_str,
            "mw": mw_val,
            "cas": "-",
            "element": elem,
            "category": f"{exp_rec.get('element_group', '-')} | {exp_rec.get('family_class', '-')}",
            "smiles": smi,
            "has_2d": bool(smi and smi in svg_dict),
            "target_films": "-" if is_inh else exp_rec.get("application", "-"),
            "target_surface": exp_rec.get("application", "-") if is_inh else "",
            "process_type": (
                "AS-ALD / SAM Passivation"
                if is_inh
                else ("ALD / CVD (Patent & Lit)" if has_pat_num else "ALD / CVD (Literature)")
            ),
            "jurisdictions": exp_rec.get("jurisdictions", ""),
            "patent_references": exp_rec.get("references", ""),
            "mechanism_note": exp_rec.get("mechanism_note", ""),
            "diag_note": diag_note,
            "coord_number": exp_rec.get("cn_eff"),
            "valence_electrons": exp_rec.get("n_ve"),
            "sascore": exp_rec.get("sascore"),
            "br_sascore": exp_rec.get("br_sascore"),
            "ligand_sa": exp_rec.get("ligand_sa"),
            "vbur": vbur_best,
            "vbur_d2_7net": exp_rec.get("vbur_d2_7net"),
            "vbur_etkdg": exp_rec.get("vbur_d2_percent"),
            "bde_min": exp_rec.get("bde_min_kcal_mol"),
            "e_coh": exp_rec.get("e_coh_ev_per_atom"),
            "de_dimer": exp_rec.get("delta_e_dimer_kcal_mol"),
            "dg_dimer_373": exp_rec.get("delta_g_dimer_373_kcal_mol"),
            "de_form_bond": exp_rec.get("delta_e_form_per_bond_kcal_mol"),
            "tmc_sa_no3d": exp_rec.get("tmc_sa_no3d"),
            "tmc_sa_phys": tmc_best,
            "phase2_pass": pass_best,
            "domain_flag": "boundary_diagnostic" if exp_rec.get("boundary_flag") else "patent_lit_pass",
        })

    # Integrate curated 12 non-Si Zenodo 2026 ALD precursors (Kwak & Kang, 2026; 26 -> 31 elements)
    zen_path = os.path.join("database", "external", "zenodo_2026_external_validation.json")
    zen_id_alias: Dict[str, str] = {}
    if os.path.exists(zen_path):
        with open(zen_path, "r", encoding="utf-8") as fh:
            zen_payload = json.load(fh)
        for zrec in zen_payload.get("curated_12_sevenn_expansion", {}).get("records", []):
            zid = str(zrec["id"])
            smi = str(zrec.get("smiles", "")).strip()
            mol_z = Chem.MolFromSmiles(smi) if smi else None
            mw_z = round(float(Descriptors.MolWt(mol_z)), 2) if mol_z is not None else None
            if smi and smi not in svg_dict:
                svg_z = _render_mol2d_svg(smi)
                if svg_z:
                    svg_dict[smi] = svg_z
            td_str = f"T_dec={zrec['t_decomp_c']:.0f}°C" if zrec.get("t_decomp_c") is not None else (
                f"T_onset={zrec['t_onset_c']:.0f}°C" if zrec.get("t_onset_c") is not None else "T_dec N/A"
            )
            z_diag = f"Zenodo 2026 (10.5281/zenodo.20247105) | {td_str} | {zrec.get('dimer_tier', '')} ({zrec.get('dimer_best_pose', '')})"
            canon_z = Chem.MolToSmiles(mol_z, canonical=True) if mol_z is not None else ""
            raw_zname = str(zrec["name"]).strip()
            short_name = raw_zname.split(" (")[0].strip().lower()
            name_variants = {raw_zname.lower(), short_name}
            if "(" in raw_zname and ")" in raw_zname:
                inner_alias = raw_zname.split("(", 1)[1].rsplit(")", 1)[0].strip().lower()
                if inner_alias:
                    name_variants.add(inner_alias)
            existing_target = rec_by_csmi.get(canon_z) if canon_z else None
            if existing_target is None:
                for cand in db_records:
                    if str(cand.get("name", "")).strip().lower() in name_variants:
                        existing_target = cand
                        break
            if existing_target is not None:
                zen_id_alias[str(existing_target["id"])] = zid
                for b in ("Zenodo 2026 Thermal", "SevenNet-0 3D", "uMLIP Ensemble"):
                    if b not in existing_target.setdefault("role_badges", []):
                        existing_target["role_badges"].append(b)
                if not existing_target.get("smiles") and smi:
                    existing_target["smiles"] = smi
                    existing_target["has_2d"] = bool(smi in svg_dict)
                if not existing_target.get("cas") or existing_target.get("cas") == "-":
                    existing_target["cas"] = zrec.get("cas", "-")
                existing_target["br_sascore"] = zrec.get("br_sascore") if existing_target.get("br_sascore") is None else existing_target["br_sascore"]
                existing_target["ligand_sa"] = zrec.get("track1_ligand_sa") if existing_target.get("ligand_sa") is None else existing_target["ligand_sa"]
                existing_target["vbur"] = zrec.get("vbur_d2_percent") if existing_target.get("vbur") is None else existing_target["vbur"]
                existing_target["vbur_d2_7net"] = zrec.get("vbur_d2_percent")
                existing_target["bde_min"] = zrec.get("bde_min_kcal_mol")
                existing_target["e_coh"] = zrec.get("e_coh_ev_per_atom")
                existing_target["de_dimer"] = zrec.get("delta_e_dimer_kcal_mol")
                existing_target["dg_dimer_373"] = zrec.get("delta_g_dimer_373_kcal_mol")
                existing_target["tmc_sa_phys"] = zrec.get("track1_ligand_sa") if existing_target.get("tmc_sa_phys") is None else existing_target["tmc_sa_phys"]
                existing_target["phase2_pass"] = bool(zrec.get("track1_ligand_sa", 10.0) <= 4.0)
                existing_target["diag_note"] = z_diag
                continue

            _register_db_rec({
                "id": zid,
                "db_type": "patent_expansion",
                "db_label": "Zenodo 2026 Precursor",
                "is_expanded_master": False,
                "alt_db_types": [],
                "role_badges": ["Zenodo 2026 Thermal", "SevenNet-0 3D", "uMLIP Ensemble"],
                "name": zrec["name"],
                "chemical_name": zrec.get("role", "ALD Precursor (Zenodo 2026)"),
                "formula": zrec.get("formula", "-"),
                "mw": mw_z,
                "cas": zrec.get("cas", "-"),
                "element": zrec.get("metal", "-"),
                "category": f"Zenodo 2026 Thermal ({zrec.get('metal', '-')})",
                "smiles": smi,
                "has_2d": bool(smi and smi in svg_dict),
                "target_films": zrec.get("role", "-"),
                "target_surface": "",
                "process_type": "ALD (Zenodo 2026 Thermal DB)",
                "jurisdictions": "Zenodo 20247105",
                "patent_references": "Kwak & Kang (2026), Chem. Data Collect., DOI: 10.1016/j.cdc.2026.101241",
                "mechanism_note": zrec.get("role", ""),
                "diag_note": z_diag,
                "sascore": zrec.get("track1_ligand_sa"),
                "br_sascore": zrec.get("br_sascore"),
                "ligand_sa": zrec.get("track1_ligand_sa"),
                "vbur": zrec.get("vbur_d2_percent"),
                "vbur_d2_7net": zrec.get("vbur_d2_percent"),
                "bde_min": zrec.get("bde_min_kcal_mol"),
                "e_coh": zrec.get("e_coh_ev_per_atom"),
                "de_dimer": zrec.get("delta_e_dimer_kcal_mol"),
                "dg_dimer_373": zrec.get("delta_g_dimer_373_kcal_mol"),
                "tmc_sa_phys": zrec.get("track1_ligand_sa"),
                "phase2_pass": bool(zrec.get("track1_ligand_sa", 10.0) <= 4.0),
                "domain_flag": "zenodo_2026_expansion",
            })

    # Attach SevenNet-0 3D + Tiered Dimer backfill for all 74 previously uncomputed SMILES-bearing precursors
    bf74_path = os.path.join("database", "external", "db_explorer_backfill_74_sevenn.json")
    if os.path.exists(bf74_path):
        with open(bf74_path, "r", encoding="utf-8") as fh:
            bf74_recs = json.load(fh).get("records", [])
        bf74_by_id = {str(x["id"]): x for x in bf74_recs}
        # dative pi-ligand SMILES re-evaluated by run_hapto_dative_sevenn.py supersede eta1-era SevenNet-0 values
        hd_path = os.path.join("database", "external", "hapto_dative_sevenn.json")
        if os.path.exists(hd_path):
            with open(hd_path, "r", encoding="utf-8") as fh:
                bf74_by_id.update({str(x["id"]): x for x in json.load(fh).get("records", []) if x.get("ok")})
        for rec in db_records:
            b7 = bf74_by_id.get(str(rec["id"]))
            if b7 is None:
                continue
            for badge in ("SevenNet-0 3D", "uMLIP Ensemble"):
                if badge not in rec.setdefault("role_badges", []):
                    rec["role_badges"].append(badge)
            rec["br_sascore"] = b7.get("br_sascore") if rec.get("br_sascore") is None else rec["br_sascore"]
            rec["ligand_sa"] = b7.get("track1_ligand_sa") if rec.get("ligand_sa") is None else rec["ligand_sa"]
            rec["vbur"] = b7.get("vbur_d2_percent") if rec.get("vbur") is None else rec["vbur"]
            rec["vbur_d2_7net"] = b7.get("vbur_d2_percent")
            rec["bde_min"] = b7.get("bde_min_kcal_mol")
            rec["e_coh"] = b7.get("e_coh_ev_per_atom")
            rec["de_dimer"] = b7.get("delta_e_dimer_kcal_mol")
            rec["dg_dimer_373"] = b7.get("delta_g_dimer_373_kcal_mol")
            rec["tmc_sa_phys"] = b7.get("track1_ligand_sa") if rec.get("tmc_sa_phys") is None else rec["tmc_sa_phys"]
            rec["phase2_pass"] = bool(b7.get("track1_ligand_sa", 10.0) <= 4.0)
            if not rec.get("diag_note"):
                rec["diag_note"] = f"SevenNet-0 3D + uMLIP Backfill | {b7.get('dimer_tier', '')} ({b7.get('dimer_best_pose', '')})"

    _THD = "O/C(=C/C(=O)C(C)(C)C)C(C)(C)C"
    _ACAC = "O/C(C)=C\\C(C)=O"
    _HFAC = "O/C(C(F)(F)F)=C\\C(=O)C(F)(F)F"
    _FOD = "O/C(C(C)(C)C)=C\\C(=O)C(F)(F)C(F)(F)C(F)(F)F"
    _OD = "O/C(CC)=C\\C(=O)CC"
    _DMAMP = "OC(C)(C)CN(C)C"
    _DMAMB = "OC(C)(CC)CN(C)C"
    # pi-ligand complexes use RDKit dative bonds from every coordinated atom (eta5-Cp^- / pyrrolyl^-,
    # eta4-COD): see docs/HAPTICITY_MIGRATION.md and database/external/hapticity_annotations.json
    _CURATED_DISPLAY_2D_SMILES: Dict[str, str] = {
        "LiOtBu": "[Li]OC(C)(C)C",
        "La(thd)3": f"[La]({_THD})({_THD}){_THD}",
        "Ta(OEt)5": "CCO[Ta](OCC)(OCC)(OCC)OCC",
        "Te(SiMe3)2": "C[Si](C)(C)[Te][Si](C)(C)C",
        "Mn(thd)3": f"[Mn]({_THD})({_THD}){_THD}",
        "Hf(NEt2)4": "CCN(CC)[Hf](N(CC)CC)(N(CC)CC)N(CC)CC",
        "LiN(SiMe3)2": "[Li]N([Si](C)(C)C)[Si](C)(C)C",
        "FeCp2": "[cH]12->[Fe+2]3456789(<-[cH]1[cH]->3[cH-]->4[cH]->52)<-[cH]1[cH]->6[cH]->7[cH-]->8[cH]->91",
        "Sn(dmamp)2": f"[Sn]({_DMAMP}){_DMAMP}",
        "Ca(thd)2": f"[Ca]({_THD}){_THD}",
        "Sr(thd)2": f"[Sr]({_THD}){_THD}",
        "WF6": "F[W](F)(F)(F)(F)F",
        "Y(thd)3": f"[Y]({_THD})({_THD}){_THD}",
        "Ag(fod)(PEt3)": f"CCP(CC)CC->[Ag]{_FOD}",
        "Si2H6": "[SiH3][SiH3]",
        "Te(OEt)4": "CCO[Te](OCC)(OCC)OCC",
        "CoCp2": "[cH]12->[Co+2]3456789(<-[cH]1[cH]->3[cH-]->4[cH]->52)<-[cH]1[cH]->6[cH]->7[cH-]->8[cH]->91",
        "Ni(acac)2": f"[Ni]({_ACAC}){_ACAC}",
        "NiCp2": "[cH]12->[Ni+2]3456789(<-[cH]1[cH]->3[cH-]->4[cH]->52)<-[cH]1[cH]->6[cH]->7[cH-]->8[cH]->91",
        "Yb(thd)3": f"[Yb]({_THD})({_THD}){_THD}",
        "Cu(acac)2": f"[Cu]({_ACAC}){_ACAC}",
        "NaOtBu": "[Na]OC(C)(C)C",
        "Te(SiEt3)2": "CC[Si](CC)(CC)[Te][Si](CC)(CC)CC",
        "Er(thd)3": f"[Er]({_THD})({_THD}){_THD}",
        "Se(SiMe3)2": "C[Si](C)(C)[Se][Si](C)(C)C",
        "SnCl4": "Cl[Sn](Cl)(Cl)Cl",
        "Sr(CpiPr3)2": "CC(C)[c]12->[Sr+2]3456789(<-[cH]1[c]->3(C(C)C)[c]->4(C(C)C)[cH-]->52)<-[cH]1[c]->6(C(C)C)[cH-]->7[c]->8(C(C)C)[c]->91C(C)C",
        "TiF4": "F[Ti](F)(F)F",
        "Fe(thd)3": f"[Fe]({_THD})({_THD}){_THD}",
        "Pb(N(SiMe3)2)2": "C[Si](C)(C)N([Si](C)(C)C)[Pb]N([Si](C)(C)C)[Si](C)(C)C",
        "Sb(OEt)3": "CCO[Sb](OCC)OCC",
        "Sc(thd)3": f"[Sc]({_THD})({_THD}){_THD}",
        "SnI4": "I[Sn](I)(I)I",
        "Ti(OMe)4": "CO[Ti](OC)(OC)OC",
        "V(NEtMe)4": "CCN(C)[V](N(C)CC)(N(C)CC)N(C)CC",
        "ZnMe2": "C[Zn]C",
        "[Cu(sBuAMD)]2": "CCC(C)N=C(C)N(C(C)CC)[Cu]",
        "Co(thd)2": f"[Co]({_THD}){_THD}",
        "KOtBu": "[K]OC(C)(C)C",
        "Ni(dmamb)2": f"[Ni]({_DMAMB}){_DMAMB}",
        "Ni(tBu2AMD)2": "CC(=NC(C)(C)C)N(C(C)(C)C)[Ni]N(C(C)(C)C)C(C)=NC(C)(C)C",
        "Si(OtBu)3OH": "CC(C)(C)O[Si](O)(OC(C)(C)C)OC(C)(C)C",
        "TaF5": "F[Ta](F)(F)(F)F",
        "BH3(NHMe2)": "C[NH+](C)[BH3-]",
        "CdMe2": "C[Cd]C",
        "Cu(hfac)2": f"[Cu]({_HFAC}){_HFAC}",
        "La(iPrFMD)3": "CC(C)N=CN(C(C)C)[La](N(C(C)C)C=NC(C)C)N(C(C)C)C=NC(C)C",
        "Mg(thd)2": f"[Mg]({_THD}){_THD}",
        "Pb(dmamp)2": f"[Pb]({_DMAMP}){_DMAMP}",
        "Pb(thd)2": f"[Pb]({_THD}){_THD}",
        "Pd(hfac)2": f"[Pd]({_HFAC}){_HFAC}",
        "Sb(NMe2)3": "CN(C)[Sb](N(C)C)N(C)C",
        "Se(SiEt3)2": "CC[Si](CC)(CC)[Se][Si](CC)(CC)CC",
        "VO(OiPr)3": "CC(C)O[V](=O)(OC(C)C)OC(C)C",
        "ZnCl2": "Cl[Zn]Cl",
        "Zr(OtBu)4": "CC(C)(C)O[Zr](OC(C)(C)C)(OC(C)(C)C)OC(C)(C)C",
        "Cu(thd)2": f"[Cu]({_THD}){_THD}",
        "Gd(thd)3": f"[Gd]({_THD})({_THD}){_THD}",
        "Ge(OEt)4": "CCO[Ge](OCC)(OCC)OCC",
        "La(CpiPr)3": "CC(C)[c]12->[La+3]3456789%10%11%12%13(<-[cH]([cH]->31)[cH-]->4[cH]->52)(<-[cH]1[cH]->6[c]->7(C(C)C)[cH]->8[cH-]->91)<-[cH]1[cH]->%10[c]->%11(C(C)C)[cH]->%12[cH-]->%131",
        "Mg(EtCp)2": "CC[c]12->[Mg+2]3456789(<-[cH]([cH]->31)[cH-]->4[cH]->52)<-[cH]1[cH]->6[c]->7(CC)[cH]->8[cH-]->91",
        "Mn(EtCp)2": "CC[c]12->[Mn+2]3456789(<-[cH]([cH]->31)[cH-]->4[cH]->52)<-[cH]1[cH]->6[c]->7(CC)[cH]->8[cH-]->91",
        "SbCl3": "Cl[Sb](Cl)Cl",
        "SnEt4": "CC[Sn](CC)(CC)CC",
        "GaNp3": "CC(C)(C)C[Ga](CC(C)(C)C)CC(C)(C)C",
        "In(triaz)3": "CN=NN(C)[In](N(C)N=NC)N(C)N=NC",
        "Ga(triaz)3": "CN=NN(C)[Ga](N(C)N=NC)N(C)N=NC",
        "In(dpguan)3": "CN(C)C(=NC(C)C)N(C(C)C)[In](N(C(C)C)C(=NC(C)C)N(C)C)N(C(C)C)C(=NC(C)C)N(C)C",
        "InMe2(NtBu(CH2)2(CH3)2OMe)": "C[In](C)N(C(C)(C)C)CC(C)(C)OC",
        "Ru(CpEtMe)2": "CC[c]12->[Ru+2]3456789(<-[cH]([cH]->3[c]->41C)[cH-]->52)<-[cH]1[cH]->6[c]->7(C)[c]->8(CC)[cH-]->91",
        "Ru(Me2pyr)2": "C[c]12->[Ru+2]3456789(<-[cH]1[cH]->3[c]->4(C)[n-]->52)<-[cH]1[cH]->6[c]->7(C)[n-]->8[c]->91C",
        "Ru(od)3": f"[Ru]({_OD})({_OD}){_OD}",
        "Ru(thd)2(cod)": "CC(C)(C)C(=O)/C=C(/[O][Ru]123([O]/C(=C/C(=O)C(C)(C)C)C(C)(C)C)<-[CH]4=[CH]->1CC[CH]->2=[CH]->3CC4)C(C)(C)C",
        "RuCp(CO)2((CH2)3N(CH3)2)": "CN(C)CC[CH2][Ru+]1234(<-[C-]#[O+])(<-[C-]#[O+])<-[cH]5[cH]->1[cH]->2[cH-]->3[cH]->45",
        "RuCp(CpCH(Me)(NMe2))": "CC(N(C)C)[c]12->[Ru+2]3456789(<-[cH]%10[cH]->3[cH]->4[cH-]->5[cH]->6%10)<-[cH]([cH]->7[cH-]->81)[cH]->92",
    }

    gate_reason_labels: Dict[str, str] = {
        "sa_gt_4": "합성 난이도 초과 (>4.0)",
        "homoleptic_tm_sp3": "불안정 금속 알킬 (β-H 제거/열분해)",
        "overcrowded_poly_aryl_tm": "다중 아릴 입체 과밀",
        "poly_hydroxide": "다중 수산화기·응집 위험",
        "carboxylic_acid": "카복실산 부반응·비휘발",
        "inert_alkane": "비활성 알케인 (배위 불가)",
        "strained_si_ring": "고리 변형 실란 불안정",
        "pi_conjugated_main_group_hydride": "공액 하이드라이드 불안정",
        "catenated_main_group_hydride": "연쇄 하이드라이드 불안정",
    }

    ens_by_id: Dict[str, Dict[str, Any]] = {}
    ens_path = os.path.join("database", "external", "umlip_ensemble_198.json")
    if os.path.exists(ens_path):
        with open(ens_path, "r", encoding="utf-8") as fh:
            ens_by_id = json.load(fh).get("records", {})
    for orig_id, zen_id in zen_id_alias.items():
        if orig_id not in ens_by_id and zen_id in ens_by_id:
            ens_by_id[orig_id] = ens_by_id[zen_id]

    tdec_by_id: Dict[str, Dict[str, Any]] = {}
    tdec_path = os.path.join("database", "external", "thermal_decomposition_db.json")
    if os.path.exists(tdec_path):
        with open(tdec_path, "r", encoding="utf-8") as fh:
            tdec_by_id = json.load(fh).get("records", {})

    for rec in db_records:
        # Backfill display-only 2D RDKit structure for known AtomicLimits precursors
        if not rec.get("has_2d"):
            disp_smi = _CURATED_DISPLAY_2D_SMILES.get(rec.get("name", ""))
            if disp_smi and _ensure_svg(disp_smi):
                rec["smiles"] = disp_smi
                rec["has_2d"] = True
                m_disp = Chem.MolFromSmiles(disp_smi)
                if m_disp is not None:
                    if not rec.get("formula") or rec.get("formula") == "-":
                        rec["formula"] = rdMolDescriptors.CalcMolFormula(m_disp)
                    if rec.get("mw") is None:
                        rec["mw"] = round(Descriptors.MolWt(m_disp), 2)

        u_rec = _u_by_id.get(rec.get("id"))
        if u_rec is not None:
            if u_rec.get("tmc_sa_v2") is not None:
                rec["tmc_sa_phys"] = round(float(u_rec["tmc_sa_v2"]), 2)
            if u_rec.get("unified_pass") is not None:
                rec["phase2_pass"] = bool(u_rec["unified_pass"])
            rec["gate_reasons"] = list(u_rec.get("gate_reasons") or [])

        sapis_val = rec.get("tmc_sa_phys")
        if sapis_val is None:
            sapis_val = rec.get("tmc_sa_no3d")
        rec["sapis_score"] = round(float(sapis_val), 2) if sapis_val is not None else None
        rec["sapis_pass"] = rec.get("phase2_pass")

        # Attach uMLIP robust ensemble results when available
        ens_rec = ens_by_id.get(rec.get("id"))
        if ens_rec is None:
            for sid in rec.get("secondary_ids") or []:
                if sid in ens_by_id:
                    ens_rec = ens_by_id[sid]
                    break
        if ens_rec is not None and ens_rec.get("n_models", 0) >= 2:
            rec["ens_sapis"] = round(float(ens_rec["sapis_median"]), 2)
            rec["ens_min"] = round(float(ens_rec["sapis_min"]), 2)
            rec["ens_max"] = round(float(ens_rec["sapis_max"]), 2)
            rec["ens_sigma_bde"] = round(float(ens_rec["sigma_bde_kcal_mol"]), 1)
            rec["ens_iqr_bde"] = round(float(ens_rec["iqr_bde_kcal_mol"]), 1)
            rec["ens_grade"] = str(ens_rec["confidence_grade"])
            rec["ens_dft_flag"] = bool(ens_rec["dft_verification_flag"])
            rec["ens_agree"] = str(ens_rec.get("verdict_agreement") or "")
            rec["ens_spread"] = round(float(ens_rec.get("sapis_spread", float(ens_rec["sapis_max"]) - float(ens_rec["sapis_min"]))), 2)
            rec["ens_per_model"] = ens_rec.get("per_model_sapis") or {}
            rec["ens_bde_med"] = ens_rec.get("bde_min_median_kcal_mol")
            rec["ens_n_models"] = int(ens_rec["n_models"])
            # Use robust uMLIP median as the primary displayed SAPIENS score
            rec["sapis_score"] = rec["ens_sapis"]

        # Attach experimental thermal decomposition temperature (T_dec) & molecular mechanism when available
        tdec_rec = tdec_by_id.get(rec.get("id"))
        if tdec_rec is None:
            for sid in rec.get("secondary_ids") or []:
                if sid in tdec_by_id:
                    tdec_rec = tdec_by_id[sid]
                    break
        if tdec_rec is not None:
            rec["t_dec"] = {
                "min_c": tdec_rec.get("t_dec_c_min"),
                "max_c": tdec_rec.get("t_dec_c_max"),
                "display": tdec_rec.get("t_dec_display"),
                "metric": tdec_rec.get("t_dec_metric"),
                "data_type": tdec_rec.get("data_type"),
                "cond": tdec_rec.get("measurement_conditions") or {},
                "ea": tdec_rec.get("activation_energy") or {},
                "mech": tdec_rec.get("molecular_mechanism") or {},
                "refs": tdec_rec.get("references") or [],
            }

        # Uniform concise source label
        doi_str = (rec.get("doi") or "").strip()
        pat_str = (rec.get("patent_references") or "").strip()
        al_cnt = rec.get("atomiclimits_process_count") or 0
        dt = rec.get("db_type")
        if doi_str and al_cnt:
            rec["card_source"] = "DOI · AtomicLimits"
        elif doi_str:
            rec["card_source"] = "DOI 문헌"
        elif pat_str:
            rec["card_source"] = "특허 · DOI" if "DOI:" in pat_str.upper() else "특허 문헌"
        elif al_cnt:
            rec["card_source"] = f"AtomicLimits ({al_cnt}건)"
        elif dt == "inhibitor":
            rec["card_source"] = "AS-ALD 문헌"
        elif dt == "reagent":
            rec["card_source"] = "상용 시약 DB"
        elif dt == "reaction":
            rec["card_source"] = "공인 합성 반응"
        elif dt == "negative":
            rec["card_source"] = "Negative Control"
        else:
            rec["card_source"] = rec.get("db_label") or "-"

        # Detailed risk / rejection reason label
        g_reasons = rec.get("gate_reasons") or []
        diag_note_str = (rec.get("diag_note") or "").strip()
        bde_v = rec.get("bde_min")
        lig_v = rec.get("ligand_sa")
        if u_rec is not None:
            if bde_v is None:
                bde_v = u_rec.get("bde_min_kcal_mol")
            if lig_v is None:
                lig_v = u_rec.get("ligand_sa")

        if rec.get("sapis_pass") is False:
            if diag_note_str:
                rec["card_risk"] = diag_note_str
            elif g_reasons:
                parts = []
                for g in g_reasons[:2]:
                    if g == "sa_gt_4" and rec["sapis_score"] is not None:
                        parts.append(f"합성 난이도 초과 (SAPIENS {rec['sapis_score']:.2f} > 4.0)")
                    else:
                        parts.append(gate_reason_labels.get(g, g))
                rec["card_risk"] = ", ".join(parts)
            elif bde_v is not None and float(bde_v) < 20.0 and (lig_v is None or float(lig_v) <= 3.5):
                rec["card_risk"] = f"7net 저결합 해리 페널티 (BDE={float(bde_v):.1f} kcal/mol, ligand_sa={float(lig_v):.2f})"
            elif dt == "inhibitor" and rec["sapis_score"] is not None and lig_v is not None and float(rec["sapis_score"]) > float(lig_v) + 0.5:
                rec["card_risk"] = f"BR-SAScore 사전 미등재 조각 패널티 (BR={rec['sapis_score']:.2f}, ligand_sa={float(lig_v):.2f})"
            elif rec["sapis_score"] is not None and rec["sapis_score"] > 4.0:
                rec["card_risk"] = f"합성·물리 점수 초과 (SAPIENS {rec['sapis_score']:.2f} > 4.0)"
            else:
                rec["card_risk"] = "합성·물리 판정 기준 차단"
        elif rec.get("sapis_pass") is True:
            rec["card_risk"] = "낮음 (판정 기준 통과)"
        elif dt == "reagent":
            rec["card_risk"] = rec.get("handling") or "일반 취급"
        elif dt == "reaction":
            rec["card_risk"] = f"ΔG {rec['dg_kcal_mol']} kcal/mol" if rec.get("dg_kcal_mol") is not None else "-"
        else:
            rec["card_risk"] = "미평가 (문헌 참고용)"

    db_meta_summary = {
        "n_unique_entities": len(db_records),
        "n_merged_dual_role_reagents": n_merged_dual_role,
        "n_merged_notation_aliases": len(pending_notation_aliases),
        "n_backfilled_atomiclimits": n_backfilled_al,
        "n_net_new_patent": n_net_new_patent,
        "n_patent_total": len(patent_exp_records),
    }
    # Pi-ligand hapticity label from the curated reference (eta is also computed from the dative SMILES; test_29).
    attach_hapticity(db_records)
    # Exposed for figure builders that need the merged per-entity values (e.g. %V_bur in Sec 4 Fig 4).
    shared_ctx["db_explorer_records"] = db_records
    # Exposed for dataset_tiers.py (single source of truth for dataset sizes in the report).
    shared_ctx["db_explorer_meta"] = dict(
        db_meta_summary,
        by_type={t: sum(1 for r in db_records if r.get("db_type") == t) for t in sorted({r.get("db_type") for r in db_records})},
        smiles_prec_inhib=sum(1 for r in db_records if r.get("smiles") and r.get("db_type") in ("precursor", "expanded", "patent_expansion", "inhibitor")),
    )

    db_explorer_payload_json = json.dumps(
        {"svgs": svg_dict, "records": db_records, "meta": db_meta_summary},
        ensure_ascii=False,
        separators=(",", ":"),
    ).replace("</", "<\\/")


    def _build_dataset_sankey_svg() -> str:
        """Build a proportional-width SVG Sankey diagram integrating 365 raw -> 295 3D ensemble (267 precursor eval + 28 inhibitor DB)."""
        n_prec_cat = len(expanded_prec_db)
        n_inhib = int(_u_ds["inhibitors_total"])
        n_neg = int(_u_ds["negative_controls_total"])
        n_reag_rxn = len(bb_db) + len(rxn_db)

        pat_s = patent_exp_payload.get("summary", {})
        n_pat_tot = int(pat_s.get("n_total", len(patent_exp_records)))
        n_pat_prec = int(pat_s.get("n_precursors", 0))
        n_pat_inh = int(pat_s.get("n_inhibitors", 0))

        ens_path = os.path.join("database", "external", "umlip_ensemble_198.json")
        with open(ens_path, "r", encoding="utf-8") as f_ens:
            ens_records = json.load(f_ens).get("records", {})
        n_zen_tot = sum(1 for v in ens_records.values() if v.get("source_set") == "zenodo_2026_12")
        n_ens_total = len(ens_records)
        n_inh_all = n_inhib + n_pat_inh
        n_prec_3d = n_ens_total - n_inh_all - n_neg
        n_prec_cat_3d = n_prec_3d - n_pat_prec - n_zen_tot
        n_prec_ref = n_prec_cat - n_prec_cat_3d
        # Split the non-3D catalog stubs: AtomicLimits stubs merged into patent records (computed in 3D there),
        # SMILES-less Ru metadata, and the remaining catalog-only entries.
        _non3d = [r for r in expanded_prec_db if r.get("id") not in ens_records]
        _merged_ids = set(PATENT_BACKFILL_TARGET.values())
        n_ref_merged = sum(1 for r in _non3d if r.get("id") in _merged_ids)
        n_ref_ru = sum(1 for r in _non3d if r.get("id") not in _merged_ids and r.get("center_element") == "Ru")
        n_ref_other = len(_non3d) - n_ref_merged - n_ref_ru
        n_ref_total = n_prec_ref + n_reag_rxn
        n_total_curated = n_prec_cat + n_inhib + n_neg + n_reag_rxn + n_pat_tot + n_zen_tot
        n_prec_eval_all = n_prec_3d + n_neg

        scale = 0.66
        bar_w = 14.0
        x0, x1, x2, x3 = 195.0, 405.0, 605.0, 775.0

        def _layout(items, y_start=54.0, gap=12.0):
            pos = {}
            y = y_start
            for key, val, color, title in items:
                h = max(14.0, val * scale)
                pos[key] = {"x": 0.0, "y": y, "h": h, "val": val, "color": color, "title": title, "in_off": y, "out_off": y}
                y += h + gap
            return pos

        c0 = _layout([
            ("cat_prec", n_prec_cat, "#06b6d4", "프리커서 카탈로그"),
            ("cat_pat", n_pat_tot, "#f59e0b", "특허·문헌 확장"),
            ("cat_zen", n_zen_tot, "#10b981", "Zenodo 2026 확장"),
            ("cat_neg", n_neg, "#ef4444", "합성 불가 대조군"),
            ("cat_rr", n_reag_rxn, "#64748b", "출발 시약·반응 사전"),
            ("cat_inh", n_inhib, "#0284c7", "AS-ALD 인히비터"),
        ], y_start=54.0, gap=11.0)
        for d in c0.values():
            d["x"] = x0

        c1 = _layout([
            ("sel_prec", n_prec_3d, "#0f766e", "프리커서 3D 대상"),
            ("sel_neg", n_neg, "#dc2626", "합성 불가 대조군"),
            ("sel_ref", n_ref_total, "#94a3b8", "병합·사전·메타 제외"),
            ("sel_inh", n_inh_all, "#0284c7", "인히비터 별도 DB"),
        ], y_start=54.0, gap=22.0)
        for d in c1.values():
            d["x"] = x1

        c2 = _layout([
            ("uml_prec", n_prec_3d, "#0d9488", "프리커서 uMLIP"),
            ("uml_neg", n_neg, "#dc2626", "대조군 uMLIP"),
            ("uml_inh", n_inh_all, "#0369a1", "인히비터 uMLIP"),
        ], y_start=54.0, gap=26.0)
        for d in c2.values():
            d["x"] = x2

        c3 = _layout([
            ("fin_prec", n_prec_eval_all, "#16a34a", "프리커서 검증 DB"),
            ("fin_inh", n_inh_all, "#0284c7", "인히비터 별도 DB"),
        ], y_start=54.0, gap=36.0)
        for d in c3.values():
            d["x"] = x3

        flows = [
            (c0["cat_prec"], c1["sel_prec"], n_prec_cat_3d, "#06b6d4", f"프리커서 카탈로그 → 프리커서 3D 대상: {n_prec_cat_3d}건"),
            (c0["cat_pat"], c1["sel_prec"], n_pat_prec, "#f59e0b", f"특허·문헌 확장 → 프리커서 3D 대상: {n_pat_prec}건"),
            (c0["cat_zen"], c1["sel_prec"], n_zen_tot, "#10b981", f"Zenodo 2026 확장 → 프리커서 3D 대상: {n_zen_tot}건"),
            (c0["cat_neg"], c1["sel_neg"], n_neg, "#ef4444", f"합성 불가 대조군 → 3D 대상: {n_neg}건"),
            (c0["cat_inh"], c1["sel_inh"], n_inhib, "#0284c7", f"AS-ALD 인히비터 → 인히비터 별도 DB: {n_inhib}건"),
            (c0["cat_pat"], c1["sel_inh"], n_pat_inh, "#38bdf8", f"특허 확장 인히비터 → 인히비터 별도 DB: {n_pat_inh}건"),
            (c0["cat_prec"], c1["sel_ref"], n_ref_merged, "#94a3b8", f"특허 SMILES 병합 스텁(3D는 특허 레코드로 계산) → 병합·사전 제외: {n_ref_merged}건"),
            (c0["cat_prec"], c1["sel_ref"], n_ref_ru, "#94a3b8", f"SMILES 미보유 Ru 메타 → 병합·사전 제외: {n_ref_ru}건"),
            (c0["cat_prec"], c1["sel_ref"], n_ref_other, "#94a3b8", f"SMILES 미보유 카탈로그 전용 → 병합·사전 제외: {n_ref_other}건"),
            (c0["cat_rr"], c1["sel_ref"], n_reag_rxn, "#64748b", f"출발 시약(29)·합성 반응(12) → 사전·메타 제외: {n_reag_rxn}건"),
            (c1["sel_prec"], c2["uml_prec"], n_prec_3d, "#0d9488", f"프리커서 3D 대상 → uMLIP 3D 물리 앙상블: {n_prec_3d}건"),
            (c1["sel_neg"], c2["uml_neg"], n_neg, "#dc2626", f"합성 불가 대조군 → uMLIP 3D 물리 앙상블: {n_neg}건"),
            (c1["sel_inh"], c2["uml_inh"], n_inh_all, "#0369a1", f"인히비터 별도 DB → uMLIP 3D 물리 앙상블: {n_inh_all}건"),
            (c2["uml_prec"], c3["fin_prec"], n_prec_3d, "#16a34a", f"프리커서 uMLIP → 프리커서 검증 DB: {n_prec_3d}건"),
            (c2["uml_neg"], c3["fin_prec"], n_neg, "#ef4444", f"대조군 uMLIP → 프리커서 검증 DB: {n_neg}건 (합계 {n_prec_eval_all}건)"),
            (c2["uml_inh"], c3["fin_inh"], n_inh_all, "#0284c7", f"인히비터 uMLIP → 인히비터 별도 DB: {n_inh_all}건"),
        ]

        ribbon_svg = []
        for src, dst, val, color, tip in flows:
            dy = val * scale
            y0a = src["out_off"]
            y0b = y0a + dy
            y1a = dst["in_off"]
            y1b = y1a + dy
            src["out_off"] = y0b
            dst["in_off"] = y1b
            sx = src["x"] + bar_w
            dx = dst["x"]
            mx = 0.5 * (sx + dx)
            d_path = (
                f"M {sx:.1f},{y0a:.1f} "
                f"C {mx:.1f},{y0a:.1f} {mx:.1f},{y1a:.1f} {dx:.1f},{y1a:.1f} "
                f"L {dx:.1f},{y1b:.1f} "
                f"C {mx:.1f},{y1b:.1f} {mx:.1f},{y0b:.1f} {sx:.1f},{y0b:.1f} Z"
            )
            ribbon_svg.append(
                f'<path d="{d_path}" fill="{color}" class="sankey-flow"><title>{tip}</title></path>'
            )

        nodes_svg = []
        for d in c0.values():
            ym = d["y"] + d["h"] * 0.5
            nodes_svg.append(
                f'<rect x="{d["x"]:.1f}" y="{d["y"]:.1f}" width="{bar_w}" height="{d["h"]:.1f}" rx="2" fill="{d["color"]}"><title>{d["title"]} ({d["val"]}건)</title></rect>'
                f'<text x="{d["x"] - 10:.1f}" y="{ym + 4:.1f}" text-anchor="end" font-size="11.0" font-weight="700" fill="#0f172a">{d["title"]} ({d["val"]})</text>'
            )

        for k, d in c1.items():
            ym = d["y"] + d["h"] * 0.5
            nodes_svg.append(
                f'<rect x="{d["x"]:.1f}" y="{d["y"]:.1f}" width="{bar_w}" height="{d["h"]:.1f}" rx="2" fill="{d["color"]}"><title>{d["title"]} ({d["val"]}건)</title></rect>'
            )
            bw = 148
            bx = d["x"] + 7 - bw * 0.5
            tcol = "#475569" if k == "sel_ref" else ("#b91c1c" if k == "sel_neg" else ("#0369a1" if k == "sel_inh" else "#0f766e"))
            nodes_svg.append(
                f'<rect x="{bx:.1f}" y="{ym - 12:.1f}" width="{bw}" height="24" rx="5" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" stroke-width="0.9" />'
                f'<text x="{d["x"] + 7:.1f}" y="{ym + 4:.1f}" text-anchor="middle" font-size="10.6" font-weight="700" fill="{tcol}">{d["title"]} ({d["val"]})</text>'
            )

        for d in c2.values():
            ym = d["y"] + d["h"] * 0.5
            bw = 144
            bx = d["x"] + 7 - bw * 0.5
            nodes_svg.append(
                f'<rect x="{d["x"]:.1f}" y="{d["y"]:.1f}" width="{bar_w}" height="{d["h"]:.1f}" rx="2" fill="{d["color"]}"><title>{d["title"]} ({d["val"]}종)</title></rect>'
                f'<rect x="{bx:.1f}" y="{ym - 12:.1f}" width="{bw}" height="24" rx="5" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" stroke-width="0.9" />'
                f'<text x="{d["x"] + 7:.1f}" y="{ym + 4:.1f}" text-anchor="middle" font-size="10.6" font-weight="700" fill="#0f172a">{d["title"]} ({d["val"]})</text>'
            )

        for d in c3.values():
            ym = d["y"] + d["h"] * 0.5
            nodes_svg.append(
                f'<rect x="{d["x"]:.1f}" y="{d["y"]:.1f}" width="{bar_w}" height="{d["h"]:.1f}" rx="2" fill="{d["color"]}"><title>{d["title"]} ({d["val"]}종)</title></rect>'
                f'<text x="{d["x"] + bar_w + 10:.1f}" y="{ym + 4:.1f}" text-anchor="start" font-size="11.2" font-weight="700" fill="#0f172a">{d["title"]} ({d["val"]})</text>'
            )

        headers_svg = (
            f'<text x="{x0 + 7:.1f}" y="25" text-anchor="middle" font-size="11.5" font-weight="800" fill="#0369a1">1. 원본 데이터 수집 ({n_total_curated})</text>'
            f'<text x="{x1 + 7:.1f}" y="25" text-anchor="middle" font-size="11.5" font-weight="800" fill="#0f766e">2. 역할 분리 · 3D 선별 ({n_total_curated})</text>'
            f'<text x="{x2 + 7:.1f}" y="25" text-anchor="middle" font-size="11.5" font-weight="800" fill="#059669">3. uMLIP 3D 앙상블 ({n_ens_total})</text>'
            f'<text x="{x3 + 7:.1f}" y="25" text-anchor="middle" font-size="11.5" font-weight="800" fill="#15803d">4. 최종 검증 ({n_prec_eval_all} + {n_inh_all})</text>'
            f'<line x1="18" y1="38" x2="942" y2="38" stroke="#e2e8f0" stroke-width="1" />'
        )

        return f"""
              <div style="margin-bottom:14px;">
                <style>.sankey-flow {{ fill-opacity: 0.42; transition: fill-opacity 0.15s ease; cursor: pointer; }} .sankey-flow:hover {{ fill-opacity: 0.72; }}</style>
                <svg viewBox="0 0 960 368" style="width:100%; height:auto; display:block; background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px;">
                  {headers_svg}
                  {''.join(ribbon_svg)}
                  {''.join(nodes_svg)}
                </svg>
              </div>"""


    dataset_sankey_html = _build_dataset_sankey_svg()

    def _build_umlip_ensemble_sankey_svg() -> str:
        """Build 3-column proportional Sankey SVG + per-class summary table for uMLIP ensemble (198)."""
        ens_path = os.path.join("database", "external", "umlip_ensemble_198.json")
        if not os.path.exists(ens_path):
            return ""
        with open(ens_path, "r", encoding="utf-8") as fh:
            ens_records = json.load(fh).get("records", {})

        pat_ids = {str(r.get("id")) for r in patent_exp_records}
        src_counts = {
            "src_core": 0,
            "src_al": 0,
            "src_inh": 0,
            "src_pat": 0,
            "src_neg": 0,
        }
        cls_conf = {
            "cls_prec": {"High": 0, "Medium": 0, "Low (DFT Flag)": 0},
            "cls_inh": {"High": 0, "Medium": 0, "Low (DFT Flag)": 0},
            "cls_pat": {"High": 0, "Medium": 0, "Low (DFT Flag)": 0},
            "cls_neg": {"High": 0, "Medium": 0, "Low (DFT Flag)": 0},
        }

        for mid, er in ens_records.items():
            conf = er.get("confidence_grade", "Medium")
            if conf not in ("High", "Medium", "Low (DFT Flag)"):
                conf = "Medium"
            if mid in _u_by_id:
                ur = _u_by_id[mid]
                grp = str(ur.get("group", ""))
                lbl = ur.get("label")
                if lbl == 0:
                    src_counts["src_neg"] += 1
                    cls_conf["cls_neg"][conf] += 1
                elif "Inhibitor" in grp or str(ur.get("target_type", "")) == "Inhibitor":
                    src_counts["src_inh"] += 1
                    cls_conf["cls_inh"][conf] += 1
                elif "Audited" in grp:
                    src_counts["src_core"] += 1
                    cls_conf["cls_prec"][conf] += 1
                else:
                    src_counts["src_al"] += 1
                    cls_conf["cls_prec"][conf] += 1
            elif mid in pat_ids or er.get("source_set") == "patent_38":
                src_counts["src_pat"] += 1
                cls_conf["cls_pat"][conf] += 1

        n_tot = sum(src_counts.values())
        if n_tot == 0:
            return ""

        n_prec = sum(cls_conf["cls_prec"].values())
        n_inh = sum(cls_conf["cls_inh"].values())
        n_pat = sum(cls_conf["cls_pat"].values())
        n_neg = sum(cls_conf["cls_neg"].values())

        n_high = sum(v["High"] for v in cls_conf.values())
        n_med = sum(v["Medium"] for v in cls_conf.values())
        n_low = sum(v["Low (DFT Flag)"] for v in cls_conf.values())

        scale = 1.22
        bar_w = 14.0
        x0, x1, x2 = 218.0, 476.0, 728.0

        def _layout_col(items, x_pos, y_start=58.0, gap=14.0):
            pos = {}
            y = y_start
            for key, val, color, title in items:
                h = max(14.0, val * scale)
                pos[key] = {
                    "x": x_pos,
                    "y": y,
                    "h": h,
                    "val": val,
                    "color": color,
                    "title": title,
                    "in_off": y,
                    "out_off": y,
                }
                y += h + gap
            return pos

        c0 = _layout_col(
            [
                ("src_core", src_counts["src_core"], "#0284c7", "핵심 양산 문헌 DB"),
                ("src_al", src_counts["src_al"], "#06b6d4", "AtomicLimits 오픈 DB"),
                ("src_inh", src_counts["src_inh"], "#3b82f6", "AS-ALD 인히비터 DB"),
                ("src_pat", src_counts["src_pat"], "#f59e0b", "5극 특허·문헌 확장 DB"),
                ("src_neg", src_counts["src_neg"], "#ef4444", "6대 실패 대조군 DB"),
            ],
            x0,
            y_start=58.0,
            gap=14.0,
        )
        c1 = _layout_col(
            [
                ("cls_prec", n_prec, "#0f766e", "반도체 프리커서"),
                ("cls_inh", n_inh, "#2563eb", "선택적 증착 인히비터"),
                ("cls_pat", n_pat, "#d97706", "특허·문헌 확장 후보"),
                ("cls_neg", n_neg, "#dc2626", "합성 불가 대조군"),
            ],
            x1,
            y_start=62.0,
            gap=18.0,
        )
        c2 = _layout_col(
            [
                ("out_high", n_high, "#16a34a", f"High · 즉시 확정 ({n_high}종, {n_high / n_tot * 100:.1f}%)"),
                ("out_med", n_med, "#d97706", f"Medium · 선택 검토 ({n_med}종, {n_med / n_tot * 100:.1f}%)"),
                ("out_low", n_low, "#dc2626", f"Low · 정밀 DFT ({n_low}종, {n_low / n_tot * 100:.1f}%)"),
            ],
            x2,
            y_start=72.0,
            gap=26.0,
        )

        flows = [
            (c0["src_core"], c1["cls_prec"], src_counts["src_core"], "#0284c7", f"핵심 양산 문헌 DB → 반도체 프리커서: {src_counts['src_core']}종"),
            (c0["src_al"], c1["cls_prec"], src_counts["src_al"], "#06b6d4", f"AtomicLimits 오픈 DB → 반도체 프리커서: {src_counts['src_al']}종"),
            (c0["src_inh"], c1["cls_inh"], src_counts["src_inh"], "#3b82f6", f"AS-ALD 인히비터 DB → 선택적 증착 인히비터: {src_counts['src_inh']}종"),
            (c0["src_pat"], c1["cls_pat"], src_counts["src_pat"], "#f59e0b", f"5극 특허·문헌 확장 DB → 특허·문헌 확장 후보: {src_counts['src_pat']}종"),
            (c0["src_neg"], c1["cls_neg"], src_counts["src_neg"], "#ef4444", f"6대 실패 대조군 DB → 합성 불가 대조군: {src_counts['src_neg']}종"),
        ]

        class_meta = [
            ("cls_prec", "반도체 프리커서"),
            ("cls_inh", "선택적 증착 인히비터"),
            ("cls_pat", "특허·문헌 확장 후보"),
            ("cls_neg", "합성 불가 대조군"),
        ]
        conf_meta = [
            ("High", "out_high", "#16a34a", "High (즉시 확정)"),
            ("Medium", "out_med", "#d97706", "Medium (선택 검토)"),
            ("Low (DFT Flag)", "out_low", "#dc2626", "Low (정밀 DFT 연계)"),
        ]
        for ck, cname in class_meta:
            for conf_key, out_key, col_hex, clabel in conf_meta:
                v = cls_conf[ck][conf_key]
                if v > 0:
                    flows.append(
                        (c1[ck], c2[out_key], v, col_hex, f"{cname} → {clabel}: {v}종")
                    )

        ribbon_svg = []
        for src, dst, val, color, tip in flows:
            dy = val * scale
            y0a = src["out_off"]
            y0b = y0a + dy
            y1a = dst["in_off"]
            y1b = y1a + dy
            src["out_off"] = y0b
            dst["in_off"] = y1b
            sx = src["x"] + bar_w
            dx = dst["x"]
            mx = 0.5 * (sx + dx)
            d_path = (
                f"M {sx:.1f},{y0a:.1f} "
                f"C {mx:.1f},{y0a:.1f} {mx:.1f},{y1a:.1f} {dx:.1f},{y1a:.1f} "
                f"L {dx:.1f},{y1b:.1f} "
                f"C {mx:.1f},{y1b:.1f} {mx:.1f},{y0b:.1f} {sx:.1f},{y0b:.1f} Z"
            )
            ribbon_svg.append(
                f'<path d="{d_path}" fill="{color}" class="sankey-flow"><title>{tip}</title></path>'
            )
            # Show numeric count label in strictly non-overlapping zones:
            # Col 1->2 has no crossings (center at mx); Col 2->3 places count cleanly near destination bar (dx - 16)
            if dy >= 11.0:
                if abs(src["x"] - x0) < 1.0:
                    lx = mx
                    ly = 0.25 * (y0a + y0b + y1a + y1b) + 3.5
                    anchor = "middle"
                else:
                    lx = dx - 14.0
                    ly = 0.5 * (y1a + y1b) + 3.5
                    anchor = "end"
                ribbon_svg.append(
                    f'<text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" font-size="10.0" font-weight="800" fill="#0f172a" style="pointer-events:none;">{val}</text>'
                )

        nodes_svg = []
        for d in c0.values():
            ym = d["y"] + d["h"] * 0.5
            nodes_svg.append(
                f'<rect x="{d["x"]:.1f}" y="{d["y"]:.1f}" width="{bar_w}" height="{d["h"]:.1f}" rx="2" fill="{d["color"]}"><title>{d["title"]} ({d["val"]}종)</title></rect>'
                f'<text x="{d["x"] - 10:.1f}" y="{ym + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="700" fill="#0f172a">{d["title"]} ({d["val"]})</text>'
            )

        for d in c1.values():
            ym = d["y"] + d["h"] * 0.5
            bw = 152
            bx = d["x"] + 7 - bw * 0.5
            nodes_svg.append(
                f'<rect x="{d["x"]:.1f}" y="{d["y"]:.1f}" width="{bar_w}" height="{d["h"]:.1f}" rx="2" fill="{d["color"]}"><title>{d["title"]} ({d["val"]}종)</title></rect>'
                f'<rect x="{bx:.1f}" y="{ym - 12:.1f}" width="{bw}" height="24" rx="5" fill="#ffffff" fill-opacity="0.96" stroke="#cbd5e1" stroke-width="1" />'
                f'<text x="{d["x"] + 7:.1f}" y="{ym + 4:.1f}" text-anchor="middle" font-size="10.8" font-weight="800" fill="#0f172a">{d["title"]} ({d["val"]})</text>'
            )

        for d in c2.values():
            ym = d["y"] + d["h"] * 0.5
            nodes_svg.append(
                f'<rect x="{d["x"]:.1f}" y="{d["y"]:.1f}" width="{bar_w}" height="{d["h"]:.1f}" rx="2" fill="{d["color"]}"><title>{d["title"]}</title></rect>'
                f'<text x="{d["x"] + bar_w + 10:.1f}" y="{ym + 4:.1f}" text-anchor="start" font-size="11.2" font-weight="800" fill="#0f172a">{d["title"]}</text>'
            )

        headers_svg = (
            f'<text x="{x0 + 7:.1f}" y="25" text-anchor="middle" font-size="11.5" font-weight="800" fill="#0369a1">1. 사용된 원본 DB ({n_tot}종)</text>'
            f'<text x="{x1 + 7:.1f}" y="25" text-anchor="middle" font-size="11.5" font-weight="800" fill="#0f766e">2. 최종 DB 클래스 ({n_tot}종)</text>'
            f'<text x="{x2 + 7:.1f}" y="25" text-anchor="middle" font-size="11.5" font-weight="800" fill="#7c3aed">3. uMLIP 앙상블 결과 ({n_tot}종)</text>'
            f'<line x1="18" y1="38" x2="942" y2="38" stroke="#e2e8f0" stroke-width="1" />'
        )

        # Compact per-class summary table beneath the Sankey
        rows_html = []
        for ck, cname in class_meta:
            tot_c = sum(cls_conf[ck].values())
            hi = cls_conf[ck]["High"]
            md = cls_conf[ck]["Medium"]
            lo = cls_conf[ck]["Low (DFT Flag)"]
            rows_html.append(
                f'<tr>'
                f'<td><strong>{cname}</strong></td>'
                f'<td style="text-align:center; font-weight:700;">{tot_c}종</td>'
                f'<td style="text-align:center; color:#15803d; font-weight:700;">{hi}종 ({hi / tot_c * 100:.1f}%)</td>'
                f'<td style="text-align:center; color:#b45309; font-weight:700;">{md}종 ({md / tot_c * 100:.1f}%)</td>'
                f'<td style="text-align:center; color:#b91c1c; font-weight:700;">{lo}종 ({lo / tot_c * 100:.1f}%)</td>'
                f'</tr>'
            )
        rows_html.append(
            f'<tr style="background:#f8fafc; font-weight:800;">'
            f'<td>전체 합계</td>'
            f'<td style="text-align:center;">{n_tot}종</td>'
            f'<td style="text-align:center; color:#15803d;">{n_high}종 ({n_high / n_tot * 100:.1f}%)</td>'
            f'<td style="text-align:center; color:#b45309;">{n_med}종 ({n_med / n_tot * 100:.1f}%)</td>'
            f'<td style="text-align:center; color:#b91c1c;">{n_low}종 ({n_low / n_tot * 100:.1f}%)</td>'
            f'</tr>'
        )

        return f"""
              <div style="margin-bottom:14px;">
                <svg viewBox="0 0 960 390" style="width:100%; height:auto; display:block; background:#f8fafc; border:1px solid #e2e8f0; border-radius:8px;">
                  {headers_svg}
                  {''.join(ribbon_svg)}
                  {''.join(nodes_svg)}
                </svg>
              </div>
              <div class="table-responsive">
                <table style="font-size:0.83rem;">
                  <thead>
                    <tr style="background:#f1f5f9;">
                      <th style="width:28%;">최종 DB 클래스</th>
                      <th style="width:14%; text-align:center;">총 수량</th>
                      <th style="width:19%; text-align:center;">High (즉시 확정)</th>
                      <th style="width:19%; text-align:center;">Medium (선택 검토)</th>
                      <th style="width:20%; text-align:center;">Low (정밀 DFT 연계)</th>
                    </tr>
                  </thead>
                  <tbody>
                    {''.join(rows_html)}
                  </tbody>
                </table>
              </div>"""

    umlip_ensemble_sankey_html = _build_umlip_ensemble_sankey_svg()

    return {
        "<!-- DB_EXPLORER_DATA_PLACEHOLDER -->": db_explorer_payload_json,
        "<!-- DATASET_SANKEY_PLACEHOLDER -->": dataset_sankey_html,
        "<!-- UMLIP_ENSEMBLE_SANKEY_PLACEHOLDER -->": umlip_ensemble_sankey_html,
        "<!-- DATASET_TIERS_PLACEHOLDER -->": build_dataset_tiers_html(compute_dataset_tiers(shared_ctx)),
        "<!-- TRACK1_ABLATION_PLACEHOLDER -->": build_track1_ablation_html(),
    }
