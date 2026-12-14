"""
Generate and screen a curated, non-overlapping semiconductor precursor and ASD
inhibitor expansion candidate set sourced from KR/JP/CN/US/TW patents and
metal-centered peer-reviewed literature.
"""

from __future__ import annotations

import json
import os
import sys
from collections import Counter
from typing import Any, Dict, List

from rdkit import Chem

CURRENT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(os.path.dirname(CURRENT_DIR))
EXTERNAL_DIR = os.path.join(PROJECT_ROOT, "external")
for p in (CURRENT_DIR, os.path.join(EXTERNAL_DIR, "br_sascore")):
    if p not in sys.path:
        sys.path.insert(0, p)

from element_physics import (  # noqa: E402
    MAIN_NONMETALS,
    compute_intrinsic_topology,
    universal_vbur_lower_bound,
)
from tmc_sa_scorer import (  # noqa: E402
    compute_chemical_coord_descriptors,
    compute_design12_geometry_metrics,
    compute_ligand_sa,
    compute_tmc_sa_score,
    evaluate_coord_chem_gate,
    sascorer,
)

try:
    from BRSAScore import SAScorer as BRSAScorer  # type: ignore
except Exception:
    BRSAScorer = None


# (name, smiles, group_label, family_class, target_application, jurisdictions, refs, mechanism_note)
EXPANSION_SPECS: List[tuple] = [
    # --- Group 6 (Mo, W) ---
    (
        "MoO2Cl2",
        "O=[Mo](=O)(Cl)Cl",
        "Group 6 (Mo/W)",
        "Oxohalide",
        "F-free Mo word-line / DRAM contact ALD",
        "US, KR, EP, JP",
        "US20250250673A1; US20240239684A1; KR20230088807A; EP4019470A1; DOI:10.1039/D6TC00454G",
        "Volatile Mo(VI) oxochloride replacing WF6 to suppress F-induced SiO2 damage; solid delivery via Subleem/Chemguard.",
    ),
    (
        "MoCl5",
        "Cl[Mo](Cl)(Cl)(Cl)Cl",
        "Group 6 (Mo/W)",
        "Pentahalide",
        "Mo / MoCx / TMD ALD & self-etching AS-ALD",
        "US, CN, KR",
        "Merck/EMD; Entegris; CN11... MoCl5+DHP; DOI:10.1021/acs.chemmater.6b00248",
        "Lowers O-impurity vs MoO2Cl2 when paired with H2 or cyclohexadiene/dihydropyrazine reductants; shows selective oxide self-etching.",
    ),
    (
        "Mo(CO)6",
        "[C-]#[O+]->[Mo](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]",
        "Group 6 (Mo/W)",
        "Zero-valent Carbonyl",
        "Low-T Mo / MoN / MoS2 ALD & PEALD",
        "US, KR, JP",
        "PatSnap Mo ALD review; DOI:10.1021/cr900056b",
        "18-electron octahedral Mo(0) complex enabling halide-free ligand dissociation below 200 C.",
    ),
    (
        "MoO2(thd)2",
        "CC(C)(C)C(=O)C=C(C(C)(C)C)O[Mo](=O)(=O)OC(=CC(=O)C(C)(C)C)C(C)(C)C",
        "Group 6 (Mo/W)",
        "Oxo-beta-diketonate",
        "MoOx / Mo-doped oxide ALD",
        "US, EP",
        "DOI:10.1021/acs.chemmater.6b00248",
        "Halide-free hexavalent Mo(VI) chelate with bulky tBu groups suppressing dimerization.",
    ),
    (
        "WCl5",
        "Cl[W](Cl)(Cl)(Cl)Cl",
        "Group 6 (Mo/W)",
        "Pentahalide",
        "F-free W contact & gate-fill ALD",
        "US, KR, TW",
        "US12077858B2; US12002679B2; DOI:10.1016/j.apsusc.2021.150373",
        "Fluorine-free tungsten halide for high-aspect-ratio gap fill without WF6 fluorine diffusion.",
    ),
    (
        "W(CO)6",
        "[C-]#[O+]->[W](<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]",
        "Group 6 (Mo/W)",
        "Zero-valent Carbonyl",
        "Low-T W / WN / WCx ALD",
        "US, JP",
        "DOI:10.1021/cr900056b",
        "18-electron octahedral W(0) carbonyl benchmark for halide-free low-T seed deposition.",
    ),
    # --- Group 5 (Nb, Ta) ---
    (
        "Nb(OEt)5",
        "CCO[Nb](OCC)(OCC)(OCC)OCC",
        "Group 5 (Nb/Ta)",
        "Alkoxide",
        "Nb2O5 / LiNbO3 / high-k capacitor ALD",
        "US, JP, KR",
        "DOI:10.1021/la902289h",
        "Liquid Nb(V) ethoxide with clean beta-H/hydrolysis reactivity for conformal Nb2O5.",
    ),
    (
        "TBTDEN",
        "CCN(CC)[Nb](=NC(C)(C)C)(N(CC)CC)N(CC)CC",
        "Group 5 (Nb/Ta)",
        "Imido-Amide",
        "Superconducting NbCN & NbN barrier ALD",
        "US, JP",
        "DOI:10.1021/acs.chemmater.5c01456",
        "Nb analogue of TBTDET combining a strong Nb=NtBu anchor with labile NEt2 ligands.",
    ),
    (
        "NbCl5",
        "Cl[Nb](Cl)(Cl)(Cl)Cl",
        "Group 5 (Nb/Ta)",
        "Pentahalide",
        "NbN / Nb2O5 / ferroelectric doping ALD",
        "US, CN",
        "DOI:10.1021/cr900056b; DOI:10.1021/acs.chemmater.8b03082",
        "Carbon-free inorganic Nb halide delivering high thermal stability in >350 C ALD.",
    ),
    (
        "PDMAT",
        "CN(C)[Ta](N(C)C)(N(C)C)(N(C)C)N(C)C",
        "Group 5 (Nb/Ta)",
        "Alkylamide",
        "Ta2O5 / TaN barrier ALD",
        "US, KR, JP",
        "DOI:10.1116/1.2345205",
        "Pentakis(dimethylamido)tantalum(V); small Ta-N radius yields %Vbur^D2 = 93.5% (high steric crowding boundary).",
    ),
    (
        "TaCl5",
        "Cl[Ta](Cl)(Cl)(Cl)Cl",
        "Group 5 (Nb/Ta)",
        "Pentahalide",
        "High-T TaN / Ta2O5 ALD",
        "US, KR",
        "DOI:10.1021/cr900056b",
        "Classic carbon-free Ta(V) halide standard.",
    ),
    # --- Group 4 (Hf, Ti) ---
    (
        "CpHf(NMe2)3 (HyALD)",
        "C[N](C)[Hf+]1234(<-[cH]5[cH]->1[cH]->2[cH-]->3[cH]->45)([N](C)C)[N](C)C",
        "Group 4 (Hf/Ti)",
        "Cp-Alkylamide Heteroleptic",
        "HZO ferroelectric & DRAM high-k HfO2 ALD",
        "JP, KR, US, CN",
        "JP6948159B2; JP6954776B2; JP5128289B2; US8003814B2; DOI:10.1116/1.4972210",
        "ADEKA/SK Trichem benchmark; fills the missing Hf analogue of CpZr(NMe2)3 (ZAC) and CpTi(NMe2)3.",
    ),
    (
        "MeCpHf(NMe2)3",
        "C[N](C)[Hf+]1234(<-[cH]5[cH]->1[cH-]->2[c]->3(C)[cH]->45)([N](C)C)[N](C)C",
        "Group 4 (Hf/Ti)",
        "Alkyl-Cp Heteroleptic",
        "Low-melting liquid DRAM HfO2 ALD",
        "CN, KR, JP, US",
        "CN113423862A; CN101310037B; SK Trichem / ADEKA JP7847142B2 family",
        "Methyl substitution on Cp depresses melting point while keeping %Vbur^D2 = 81.2% within pass band.",
    ),
    (
        "HfCl4",
        "Cl[Hf](Cl)(Cl)Cl",
        "Group 4 (Hf/Ti)",
        "Tetrahalide",
        "Carbon-free HKMG HfO2 ALD",
        "US, KR, TW",
        "DOI:10.1021/cr900056b",
        "Inorganic HKMG benchmark offering zero carbon incorporation.",
    ),
    (
        "TiCl4",
        "Cl[Ti](Cl)(Cl)Cl",
        "Group 4 (Hf/Ti)",
        "Tetrahalide",
        "TiN / TiO2 high-aspect-ratio ALD",
        "US, KR, TW, JP",
        "DOI:10.1021/cr900056b",
        "Industry workhorse for ultra-conformal TiN contact barriers.",
    ),
    # --- Interconnect & Noble Metals (Co, Ni, Cu, Pt) ---
    (
        "CpCo(CO)2",
        "[O+]#[C-]->[Co+]1234(<-[C-]#[O+])<-[cH]5[cH]->1[cH]->2[cH-]->3[cH]->45",
        "Interconnect/Noble (Co/Ni/Cu/Pt)",
        "Half-sandwich Carbonyl",
        "Low-T Co cap & CoSi2 contact ALD",
        "US, JP, KR",
        "DOI:10.1021/cr900056b; Gelest Co interconnect line",
        "18-electron liquid Co(I) precursor bridging CCTBA and Co(AMD)2.",
    ),
    (
        "Co(tBu2DAD)2",
        "CC(C)(C)N1=CC=N(C(C)(C)C)[Co]12N(C(C)(C)C)=CC=N2C(C)(C)C",
        "Interconnect/Noble (Co/Ni/Cu/Pt)",
        "Diazadienyl (DAD)",
        "Area-selective Co interconnect ALD",
        "KR, US",
        "KR101719526B1; DOI:10.1021/acsami.1c09819",
        "Redox-active 1,4-diazadiene chelate reacting cleanly with HCOOH or tBuNH2.",
    ),
    (
        "Ni(dmamp)2",
        "CC(C)(CN(C)C)O[Ni]OC(C)(C)CN(C)C",
        "Interconnect/Noble (Co/Ni/Cu/Pt)",
        "Aminoalkoxide Chelate",
        "Ni / NiO / NiSi contact ALD",
        "KR, US, JP",
        "DOI:10.1116/1.1875172",
        "First Ni precursor in repo; bidentate aminoalkoxide suppresses oligomerization.",
    ),
    (
        "Ni(iPr-AMD)2",
        "CC(C)N=C(C)N(C(C)C)[Ni]N(C(C)C)C(C)=NC(C)C",
        "Interconnect/Noble (Co/Ni/Cu/Pt)",
        "Amidinate",
        "Ni metal / Ni3N / RRAM ALD",
        "US, KR, CN",
        "US7557229B2; WO2004046417",
        "Gordon-type volatile Ni(II) amidinate benchmark.",
    ),
    (
        "Cu(dmap)2",
        "CC(O[Cu]OC(C)CN(C)C)CN(C)C",
        "Interconnect/Noble (Co/Ni/Cu/Pt)",
        "Aminoalkoxide Chelate",
        "Low-T low-resistivity Cu interconnect ALD",
        "KR, US",
        "DOI:10.1021/acs.chemmater.7b01710; DOI:10.1063/1.4932057",
        "First Cu precursor in repo; reduces cleanly with tBuNHNH2 or Et2Zn.",
    ),
    (
        "Cu(hfac)(vtms)",
        "C=C[Si](C)(C)C->[Cu]1OC(=CC(=O1)C(F)(F)F)C(F)(F)F",
        "Interconnect/Noble (Co/Ni/Cu/Pt)",
        "Beta-diketonate Pi-Adduct",
        "Cu seed CVD / selective inhibitor CVD",
        "US, KR, TW, JP",
        "US20160148839A1; DOI:10.1021/acs.chemmater.0c04771",
        "CupraSelect liquid Cu(I) disproportionation precursor.",
    ),
    (
        "MeCpPtMe3",
        "C[c]12->[Pt+]345([CH3])([CH3])([CH3])<-[cH]([cH]->3[cH-]->41)[cH]->52",
        "Interconnect/Noble (Co/Ni/Cu/Pt)",
        "Cp-Alkyl Mixed",
        "Pt electrode & selective catalytic seed ALD",
        "US, JP, KR",
        "DOI:10.1016/j.apsusc.2022.152750; DOI:10.1116/6.0001352",
        "18-electron mixed Cp-methyl Pt(IV) standard; demonstrates that Me ligands + Cp stabilize Pt against homoleptic alkane failure.",
    ),
    # --- Rare-Earth & Group 12-14 (La, Y, Zn, Ge, Sn, Al) ---
    (
        "La(iPrAMD)3",
        "CC(C)N=C(C)N(C(C)C)[La](N(C(C)C)C(C)=NC(C)C)N(C(C)C)C(C)=NC(C)C",
        "Rare-Earth / Main-Group",
        "Tris-Amidinate",
        "La2O3 / LaSiOx HKMG dipole V_th tuning ALD",
        "US, KR, TW",
        "US9099301B1; DOI:10.1021/cm050756v",
        "First f-block lanthanide in repo for GAA/HKMG dipole threshold voltage control.",
    ),
    (
        "Y(MeCp)3",
        "C[c]12->[Y+3]3456789%10%11%12%13(<-[cH]([cH]->3[cH-]->41)[cH]->52)(<-[cH]1[cH]->6[cH]->7[c-]->8(C)[cH]->91)<-[cH]1[cH]->%10[cH]->%11[c-]->%12(C)[cH]->%131",
        "Rare-Earth / Main-Group",
        "Tris-AlkylCp",
        "Y2O3 / Y-doped HfO2 ferroelectric ALD",
        "WO, US, KR",
        "WO2024050202A1; DOI:10.1021/cm050756v",
        "First Group 3 rare-earth Cp precursor for ferroelectric HZO stabilization.",
    ),
    (
        "ZnEt2 (DEZ)",
        "CC[Zn]CC",
        "Rare-Earth / Main-Group",
        "Dialkyl d10",
        "ZnO / IGZO / AZO channel ALD",
        "US, KR, TW, CN",
        "US20210228302A1; DOI:10.1021/cr900056b",
        "Standard IGZO/ZnO precursor; exposes d10 closed-shell refinement need in homoleptic_tm_sp3 gate.",
    ),
    (
        "Ge(NMe2)4",
        "CN(C)[Ge](N(C)C)(N(C)C)N(C)C",
        "Rare-Earth / Main-Group",
        "Tetra-Alkylamide",
        "GeO2 / GST phase-change / SiGe ALD",
        "US, KR, JP",
        "DOI:10.1116/1.3653424",
        "First Ge precursor in repo; small Ge covalent radius causes %Vbur^D2 = 90.5% steric gate boundary.",
    ),
    (
        "Sn(NMe2)4 (TDMASn)",
        "CN(C)[Sn](N(C)C)(N(C)C)N(C)C",
        "Rare-Earth / Main-Group",
        "Tetra-Alkylamide",
        "SnO2 / EUV resist / OS semiconductor ALD",
        "US, KR, TW",
        "DOI:10.1116/1.2835087",
        "Pairs with Ge(NMe2)4 to map Group 14 ionic-radius relaxation (%Vbur^D2 = 79.2%, Clean PASS).",
    ),
    (
        "TiBA (Al(iBu)3)",
        "CC(C)C[Al](CC(C)C)CC(C)C",
        "Rare-Earth / Main-Group",
        "Trialkyl Al",
        "Low-O Al metal / AlN / AlOx ALD",
        "US, JP",
        "DOI:10.1021/cr900056b",
        "Beta-H-bearing Al precursor complementing TMA by enabling cleaner low-carbon Al metal CVD/ALD.",
    ),
    # --- Patented ASD Inhibitors (10) ---
    (
        "TMSDEA",
        "CCN(CC)[Si](C)(C)C",
        "AS-ALD Inhibitor",
        "Bulky Aminosilane SMI",
        "Dielectric-OH silylation blocking",
        "JP, KR, US, TW",
        "Tokyo Electron / KAIST; KR20200140432A family",
        "Bulkier NEt2 leaving group than DMATMS; tunes kinetic steric coverage on SiO2.",
    ),
    (
        "MSTFA",
        "CN(C(=O)C(F)(F)F)[Si](C)(C)C",
        "AS-ALD Inhibitor",
        "Fluoroacetamide Silane SMI",
        "Rapid low-T OH-group silylation",
        "US, KR, TW",
        "Silylation SMI literature; Applied Materials/Lam ASD context",
        "Electron-withdrawing CF3CO leaves fast at low substrate temperature.",
    ),
    (
        "BSTFA",
        "FC(F)(F)C(=N[Si](C)(C)C)O[Si](C)(C)C",
        "AS-ALD Inhibitor",
        "Dual-TMS Trifluoroacetamide",
        "Ultra-fast oxide passivation SMI",
        "US, JP",
        "Vapor silylation SMI review",
        "Delivers two TMS capping units per reagent with volatile neutral byproduct.",
    ),
    (
        "TBDMSCl",
        "CC(C)(C)[Si](C)(C)Cl",
        "AS-ALD Inhibitor",
        "Bulky Chlorosilane SMI",
        "Hydrophobic bulky SiO2 cap",
        "US, KR",
        "US9564312B2 / US10804099B2 aminosilane/chlorosilane context",
        "tBuMe2Si umbrella provides stronger nucleation delay than Me3SiCl (TMSCl).",
    ),
    (
        "HMDSO",
        "C[Si](C)(C)O[Si](C)(C)C",
        "AS-ALD Inhibitor",
        "Disiloxane Passivant",
        "Amine/Cl-free plasma/vapor SiO2 passivation",
        "US, KR, TW",
        "Clean vapor-phase Si-CH3 passivant",
        "Eliminates HCl and HNMe2 corrosive byproducts during in-situ chamber passivation.",
    ),
    (
        "PPA",
        "O=P(O)(O)c1ccccc1",
        "AS-ALD Inhibitor",
        "Aromatic Phosphonic Acid",
        "Dielectric-on-Dielectric (TiN/Al2O3 vs SiO2) SAM",
        "US, TW, KR, JP",
        "IMEC / TSMC DoD PA SAM family",
        "Pi-stacking phenyl ring increases lateral packing density over alkyl PA.",
    ),
    (
        "MPA",
        "CP(=O)(O)O",
        "AS-ALD Inhibitor",
        "Vapor Alkylphosphonic Acid",
        "All-dry vapor-dosed metal-oxide blocker",
        "US, KR, JP",
        "TEL / Applied Materials CVT PA passivation",
        "Low MW enables dry vapor-phase pulsing in standard ALD manifolds without solvent dips.",
    ),
    (
        "Hhfac",
        "O=C(CC(=O)C(F)(F)F)C(F)(F)F",
        "AS-ALD Inhibitor",
        "Fluorinated Beta-Diketone",
        "Selective blocking & hybrid AS-ALD/ALE",
        "US, JP, TW",
        "Merck / Colorado ALE-ASD hybrid",
        "Chelates and volatilizes stray metal nuclei via volatile M(hfac)x byproducts.",
    ),
    (
        "2-MBI",
        "Sc1nc2ccccc2[nH]1",
        "AS-ALD Inhibitor",
        "Mercapto-Azole SAM",
        "Cu / Co / Ru BEOL FSAV selective blocking",
        "TW, US, KR",
        "TSMC US20250323146A1 / US11854940B2 BEOL FSAV context",
        "Combines thiol-metal anchor + benzimidazole pi-ring for dense Cu/Ru barrier passivation.",
    ),
    (
        "PFDT",
        "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)CCS",
        "AS-ALD Inhibitor",
        "Perfluoroalkanethiol SAM",
        "Superhydrophobic Cu/Co metal-vs-oxide blocker",
        "TW, US, JP, KR",
        "TSMC US20250323146A1 / SKKU fluorothiol SAM",
        "Perfluoroalkyl chain maximizes water contact angle and steric precursor repulsion.",
    ),
    # --- Carbon-Free PGM (Ir / Rh / Ru) Fluoride & PF3-Halide Precursors (6) ---
    (
        "IrF6",
        "F[Ir](F)(F)(F)(F)F",
        "Group 8-9 (PGM Carbon-Free)",
        "Hexafluoride (Carbon-Free)",
        "Low-T carbon-free Ir metal ALD/CVD",
        "US, EP, JP",
        "DOI:10.1039/c1jm12245b",
        "Volatile octahedral monomer (mp 44 C, bp 53.6 C) enabling C-free Ir ALD; requires F2 handling and substrate etch control.",
    ),
    (
        "[IrCl(PF3)2]2",
        "F[P](F)(F)->[Ir]1(<-P(F)(F)F)Cl[Ir](<-P(F)(F)F)(<-P(F)(F)F)Cl1",
        "Group 8-9 (PGM Carbon-Free)",
        "Fluorophosphine Halide (Carbon-Free)",
        "Carbon/oxygen-free Ir metal CVD/ALD",
        "US, EP, JP",
        "DOI:10.1039/DT9850001295",
        "Strong pi-acceptor PF3 caps Ir(I) mu-Cl dimer, preventing 3D polymeric bridging while eliminating all C and O atoms.",
    ),
    (
        "Ir(PF3)4H",
        "[H][Ir](<-P(F)(F)F)(<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
        "Group 8-9 (PGM Carbon-Free)",
        "Fluorophosphine Hydride (Carbon-Free)",
        "Carbon/halogen-free Ir metal CVD/ALD",
        "US, EP, JP",
        "DOI:10.1016/j.ccr.2021.213851",
        "Volatile monomeric 18e Ir(I) hydride-PF3 complex eliminating both carbon and chlorine contamination pathways.",
    ),
    (
        "[RhCl(PF3)2]2",
        "F[P](F)(F)->[Rh]1(<-P(F)(F)F)Cl[Rh](<-P(F)(F)F)(<-P(F)(F)F)Cl1",
        "Group 8-9 (PGM Carbon-Free)",
        "Fluorophosphine Halide (Carbon-Free)",
        "Carbon/oxygen-free Rh interconnect CVD/ALD",
        "US, EP, JP",
        "DOI:10.1039/dt9720001044",
        "PF3-capped Rh(I) mu-Cl dimer avoids polymeric RhCl3 lattice formation and sublimes cleanly as a discrete molecular species.",
    ),
    (
        "Rh(PF3)4H",
        "[H][Rh](<-P(F)(F)F)(<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
        "Group 8-9 (PGM Carbon-Free)",
        "Fluorophosphine Hydride (Carbon-Free)",
        "Carbon/chlorine-free Rh metal CVD/ALD",
        "US, EP, JP",
        "DOI:10.1039/dt9720001044",
        "Monomeric C/O/Cl-free Rh(I) fluorophosphine hydride releasing volatile PF3(g) upon thermal reduction.",
    ),
    (
        "Ru(PF3)5",
        "F[P](F)(F)->[Ru](<-P(F)(F)F)(<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
        "Group 8-9 (PGM Carbon-Free)",
        "Fluorophosphine (Carbon-Free)",
        "Carbon/oxygen-free Ru interconnect CVD/ALD",
        "US, EP, JP",
        "DOI:10.1016/j.ccr.2021.213851",
        "Volatile 18e trigonal-bipyramidal Ru(0) fluorophosphine monomer; completely carbon- and halogen-free alternative to polymeric RuCl3.",
    ),
    # --- Additional Carbon-Free PF3 Metal Precursors (Pt / Ni / Au / Fe / Mo, 5) ---
    (
        "Pt(PF3)4",
        "F[P](F)(F)->[Pt](<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
        "Group 10-11 (PF3 Carbon-Free)",
        "Fluorophosphine (Carbon-Free)",
        "Carbon-free low-resistivity Pt CVD/ALD & FEBID",
        "US, EP, JP",
        "Strem Catalog (CAS 19529-53-4); DOI:10.1007/s00339-008-4851-1",
        "Commercially supplied volatile liquid (Strem); 18e tetrahedral Pt(0) complex enabling near-bulk-purity C/O-free Pt deposition.",
    ),
    (
        "Ni(PF3)4",
        "F[P](F)(F)->[Ni](<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
        "Group 10-11 (PF3 Carbon-Free)",
        "Fluorophosphine (Carbon-Free)",
        "Low-T Ni / NiSi / Ni-Pt contact CVD/ALD",
        "US, JP, KR",
        "Tri Chemical Lab (CAS 13859-65-9); Applied Materials Ni ALD/CVD patents",
        "High-vapor-pressure RT liquid (~215 Torr @ 30 C); carbon-free volatile analog of Ni(CO)4 for NiSi and Ni-Pt metallization.",
    ),
    (
        "AuCl(PF3)",
        "F[P](F)(F)->[Au]Cl",
        "Group 10-11 (PF3 Carbon-Free)",
        "Fluorophosphine Halide (Carbon-Free)",
        "Low-T (~110 C) carbon-free Au CVD & FEBID",
        "US, EP, JP",
        "CAS 141845-34-3; DOI:10.1016/j.ccr.2021.213851",
        "Linear 2-coordinate Au(I) monomer delivering ~100 at% pure Au films via H2 reduction without carbon incorporation.",
    ),
    (
        "Fe(PF3)5",
        "F[P](F)(F)->[Fe](<-P(F)(F)F)(<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
        "Group 6-8 (PF3 Carbon-Free)",
        "Fluorophosphine (Carbon-Free)",
        "Carbon/oxygen-free Fe thin-film CVD",
        "US, EP, JP",
        "DOI:10.1016/j.ccr.2021.213851",
        "Volatile 18e Fe(0) analog of Fe(CO)5 eliminating carbon and oxygen impurities in magnetic/metallic Fe deposition.",
    ),
    (
        "Mo(PF3)6",
        "F[P](F)(F)->[Mo](<-P(F)(F)F)(<-P(F)(F)F)(<-P(F)(F)F)(<-P(F)(F)F)<-P(F)(F)F",
        "Group 6-8 (PF3 Carbon-Free)",
        "Fluorophosphine (Carbon-Free)",
        "Carbon/oxygen-free Mo interconnect CVD/ALD",
        "US, EP, JP",
        "DOI:10.1016/j.ccr.2021.213851",
        "Octahedral 18e Mo(0) analog of Mo(CO)6 providing a strictly carbon- and oxygen-free volatile Mo precursor.",
    ),
]


def _ligand_sa_score(
    smi: str,
    target_type: str,
    sa_val: float,
    br_val: float,
    br_scorer: Any,
) -> float:
    """Apply uniform repo SA scoring rule: ligand fragmentation for complexes, BR-SA for small-Si SMIs."""
    mol = Chem.MolFromSmiles(smi)
    if target_type == "inhibitor":
        # Non-metal/silicon-organic inhibitors use min(BR-SA, SA) consistent with DB records (DMATMS/HMDS)
        cand = [sa_val]
        if br_scorer is not None:
            try:
                bs, _ = br_scorer.calculateScore(smi)
                cand.append(float(bs))
            except Exception:
                pass
        return round(min(cand), 3)
    return compute_ligand_sa(smi, sa_val, br_val, br_scorer=br_scorer)


def build_expansion_dataset(
    unified_json_path: str,
    output_json_path: str,
) -> Dict[str, Any]:
    """Validate, screen, deduplicate, and save patent/literature expansion candidates."""
    with open(unified_json_path, "r", encoding="utf-8") as f:
        existing_recs = json.load(f)["records"]

    ex_cans = set()
    ex_names = set()
    ex_prec_el = Counter()
    for r in existing_recs:
        ex_names.add(str(r.get("name", "")).lower())
        m = Chem.MolFromSmiles(r["smiles"])
        if m:
            ex_cans.add(Chem.MolToSmiles(m))
        if r.get("group") in {"Audited Precursor (27)", "Expanded Precursor (75)"}:
            c_el = r.get("center_atom")
            if c_el:
                ex_prec_el[c_el] += 1

    br_scorer = BRSAScorer() if BRSAScorer is not None else None
    sevenn_path = os.path.join(PROJECT_ROOT, "database", "external", "patent_expansion_sevenn_features.json")
    sevenn_by_id: Dict[str, Dict[str, Any]] = {}
    if os.path.exists(sevenn_path):
        with open(sevenn_path, "r", encoding="utf-8") as fh:
            for srec in json.load(fh).get("features", []):
                if srec.get("id"):
                    sevenn_by_id[srec["id"]] = srec

    records: List[Dict[str, Any]] = []

    for idx, spec in enumerate(EXPANSION_SPECS, start=1):
        name, smi, grp_lbl, fam_cls, app, juris, refs, note = spec
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES in expansion spec: {name} -> {smi}"
        can = Chem.MolToSmiles(mol)
        assert can not in ex_cans and name.lower() not in ex_names, f"Duplicate candidate: {name}"

        eid = f"EXP_{idx:02d}"
        ttype = "inhibitor" if grp_lbl == "AS-ALD Inhibitor" else "precursor"
        sa_val = round(float(sascorer.calculateScore(mol)), 3)
        br_val = round(float(br_scorer.calculateScore(smi)[0]), 3) if br_scorer is not None else sa_val
        lig_sa = _ligand_sa_score(smi, ttype, sa_val, br_val, br_scorer)

        topo = compute_intrinsic_topology(smi)
        g = compute_design12_geometry_metrics(smi)
        desc = compute_chemical_coord_descriptors(smi)
        vbur_d2 = float(g["vbur_d2_percent"])
        v_min = universal_vbur_lower_bound(int(topo["pi_hapticity_index"]))
        center_h = mol.GetAtomWithIdx(int(topo["center_idx"])).GetTotalNumHs()

        tmc_sa = compute_tmc_sa_score(
            lig_sa,
            vbur_d2,
            v_min,
            bool(topo["is_coord_center"]),
            is_d_block=bool(topo["is_d_block"]),
            ve_deficit=float(g["ve_deficit"]),
            chi_pauling=float(g["chi_pauling"]),
            center_h=int(center_h),
        )
        gate = evaluate_coord_chem_gate(smi, lig_sa, desc, topo, include_design2=True)
        unified_pass = bool(gate["passed"] and tmc_sa <= 4.0)

        # Merge SevenNet-0 3D LBFGS physical descriptors when available
        s7 = sevenn_by_id.get(eid)
        if s7 is not None:
            bde_val = float(s7["bde_min_kcal_mol"])
            ecoh_val = float(s7["e_coh_ev_per_atom"])
            ddim_val = float(s7["delta_e_dimer_kcal_mol"])
            dg_dim_val = float(s7["delta_g_dimer_373_kcal_mol"])
            de_form_atom = float(s7["delta_e_form_ev_per_atom"])
            de_form_bond = float(s7["delta_e_form_per_bond_kcal_mol"])
            vbur_35_7n = float(s7["vbur_percent"])
            vbur_rp_7n = float(s7["vbur_rprobe_7net"])
            vbur_d2_7n = float(s7["vbur_d2_7net"])
            void_7n = float(s7["void_cone_deg_7net"])
            tmc_sa_7net = compute_tmc_sa_score(
                lig_sa,
                vbur_rp_7n,
                v_min,
                bool(topo["is_coord_center"]),
                bde_val=bde_val,
                ecoh_val=ecoh_val,
                ddim_val=ddim_val,
            )
            pass_7net = bool(gate["passed"] and tmc_sa_7net <= 4.0)
        else:
            bde_val = ecoh_val = ddim_val = dg_dim_val = de_form_atom = de_form_bond = None
            vbur_35_7n = vbur_rp_7n = vbur_d2_7n = void_7n = None
            tmc_sa_7net = None
            pass_7net = None

        # Boundary / refinement note for honest diagnosis (ETKDGv3 + SevenNet-0 comparison)
        boundary_flag = ""
        if topo["center_atom"] == "Zn" and "homoleptic_tm_sp3" in gate["reasons"]:
            boundary_flag = "Zn(II) d10 폐각 착물 — 현 SMARTS 판정 기준 정교화 대상 (7net 물리 안정)"
        elif vbur_d2 > 83.5 and ttype == "precursor":
            if pass_7net is True:
                boundary_flag = f"ETKDG 입체과밀(%Vbur={vbur_d2:.1f}%) -> 7net LBFGS 이완 후 통과({vbur_rp_7n:.1f}%, TMC={tmc_sa_7net:.2f})"
            else:
                boundary_flag = f"소형 중심원자 사면체/5배위 입체밀집 (%Vbur: ETKDG {vbur_d2:.1f}% / 7net D2 {vbur_d2_7n:.1f}%)"
        elif s7 is not None and not pass_7net:
            if "[C-]#[O+]" in smi or "C=C[Si]" in smi:
                boundary_flag = f"중성 CO/올레핀 해리 7net 과소결합 편차 (BDE={bde_val:.1f} kcal/mol)"
            elif ecoh_val < 3.10:
                boundary_flag = f"고체 이합체/할로겐화물 격자응집 경계 (ecoh={ecoh_val:.2f} eV/atom, dEdim={ddim_val:.1f})"
            elif ddim_val < -1.5 and vbur_rp_7n < v_min:
                boundary_flag = f"저배위 회합 경향 (Vbur={vbur_rp_7n:.1f}%, dEdim={ddim_val:.1f} kcal/mol)"
            elif bde_val < 45.0:
                boundary_flag = f"저온 ALD 고반응성 결합 해리창 (BDE={bde_val:.1f} < 45.0 kcal/mol)"
            elif vbur_rp_7n > 83.5 or vbur_d2_7n > 83.5:
                boundary_flag = f"소형 중심원자 입체밀집 (7net Rprobe={vbur_rp_7n:.1f}%, D2={vbur_d2_7n:.1f}%)"

        records.append(
            {
                "id": eid,
                "name": name,
                "smiles": smi,
                "canonical_smiles": can,
                "target_type": ttype,
                "element_group": grp_lbl,
                "family_class": fam_cls,
                "application": app,
                "jurisdictions": juris,
                "references": refs,
                "mechanism_note": note,
                "center_atom": str(topo["center_atom"]),
                "is_d_block": bool(topo["is_d_block"]),
                "cn_eff": round(float(g["cn_eff"]), 1),
                "n_ve": round(float(g["n_ve"]), 1),
                "pi_hapticity": int(topo["pi_hapticity_index"]),
                "chelate_rings": int(topo["chelate_ring_count"]),
                "embed_ok": bool(g["embed_ok"]),
                "vbur_d2_percent": round(vbur_d2, 2),
                "vbur_35_7net": vbur_35_7n,
                "vbur_rprobe_7net": vbur_rp_7n,
                "vbur_d2_7net": vbur_d2_7n,
                "void_cone_deg_7net": void_7n,
                "sascore": sa_val,
                "br_sascore": br_val,
                "ligand_sa": lig_sa,
                "tmc_sa_no3d": tmc_sa,
                "tmc_sa_7net": tmc_sa_7net,
                "e_pot_ev": float(s7["e_pot_ev"]) if s7 is not None else None,
                "e_coh_ev_per_atom": ecoh_val,
                "bde_min_kcal_mol": bde_val,
                "bde_mode": s7["bde_mode"] if s7 is not None else None,
                "delta_e_dimer_kcal_mol": ddim_val,
                "delta_g_dimer_373_kcal_mol": dg_dim_val,
                "delta_e_form_ev_per_atom": de_form_atom,
                "delta_e_form_per_bond_kcal_mol": de_form_bond,
                "sevenn_is_fallback": bool(s7["is_fallback"]) if s7 is not None else None,
                "gate_passed": bool(gate["passed"]),
                "gate_reasons": gate["reasons"],
                "unified_pass": unified_pass,
                "pass_7net": pass_7net,
                "boundary_flag": boundary_flag,
            }
        )

    base_prec_el = Counter(ex_prec_el)
    exp_prec_el = Counter(r["center_atom"] for r in records if r["target_type"] == "precursor")
    all_els = sorted(set(base_prec_el.keys()) | set(exp_prec_el.keys()))
    coverage_table = [
        {
            "element": el,
            "current_102": int(base_prec_el.get(el, 0)),
            "added_28": int(exp_prec_el.get(el, 0)),
            "merged_130": int(base_prec_el.get(el, 0) + exp_prec_el.get(el, 0)),
        }
        for el in sorted(all_els, key=lambda e: (-(base_prec_el.get(e, 0) + exp_prec_el.get(e, 0)), e))
    ]

    summary = {
        "n_total": len(records),
        "n_precursors": sum(1 for r in records if r["target_type"] == "precursor"),
        "n_inhibitors": sum(1 for r in records if r["target_type"] == "inhibitor"),
        "n_precursors_pass": sum(1 for r in records if r["target_type"] == "precursor" and r["unified_pass"]),
        "n_inhibitors_pass": sum(1 for r in records if r["target_type"] == "inhibitor" and r["unified_pass"]),
        "n_sevenn_computed": sum(1 for r in records if r["tmc_sa_7net"] is not None),
        "n_sevenn_fallback": sum(1 for r in records if r["sevenn_is_fallback"] is True),
        "n_precursors_pass_7net": sum(1 for r in records if r["target_type"] == "precursor" and r["pass_7net"] is True),
        "n_inhibitors_pass_7net": sum(1 for r in records if r["target_type"] == "inhibitor" and r["pass_7net"] is True),
        "n_new_elements_added": sum(1 for el in exp_prec_el if base_prec_el.get(el, 0) == 0),
        "new_elements": sorted(el for el in exp_prec_el if base_prec_el.get(el, 0) == 0),
        "n_merged_elements": len(all_els),
        "coverage_table": coverage_table,
    }

    payload = {"summary": summary, "records": records}
    os.makedirs(os.path.dirname(output_json_path), exist_ok=True)
    with open(output_json_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)
    return payload


if __name__ == "__main__":
    u_path = os.path.join(PROJECT_ROOT, "database", "benchmark_unified_latest_160.json")
    o_path = os.path.join(PROJECT_ROOT, "database", "external", "patent_lit_expansion_candidates.json")
    res = build_expansion_dataset(u_path, o_path)
    print("SUMMARY:", json.dumps(res["summary"], ensure_ascii=False))
    for r in res["records"]:
        print(
            f"{r['id']} | {r['target_type']:9s} | {r['name']:20s} | c={r['center_atom']:2s} | "
            f"CN={r['cn_eff']:4.1f} | ve={r['n_ve']:4.1f} | Vbur={r['vbur_d2_percent']:5.1f} | "
            f"ligSA={r['ligand_sa']:4.2f} | TMC={r['tmc_sa_no3d']:4.2f} | pass={r['unified_pass']} | {r['boundary_flag']}"
        )
