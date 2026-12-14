"""Append pure-vector SVG builders for Sections 3 and 4 to generate_pres_svgs.py."""
from __future__ import annotations

import os
from typing import Dict, List, Tuple

import mlip
from generate_pres_svgs import FONT_SANS, OUT_DIR, _rdkit_mol_svg_inner


def build_sec03_fig01_svg() -> str:
    """Section 3 Fig 1: Ligand decomposition statistics across the 227-precursor 3D cohort."""
    bars: List[Tuple[str, int, str, str]] = [
        ("Alkyl (Me, Et, tBu)", 161, "22.9%", "#0284c7"),
        ("Amide / Amine (NR2)", 156, "22.2%", "#0d9488"),
        ("Alkoxide (OR)", 113, "16.1%", "#06b6d4"),
        ("Halide (Cl, F, Br, I)", 110, "15.6%", "#14b8a6"),
        ("Cp / Olefin / Arene", 64, "9.1%", "#f59e0b"),
        ("&#946;-Diketonate", 52, "7.4%", "#3b82f6"),
        ("Carbonyl (CO)", 37, "5.3%", "#64748b"),
        ("Amidinate / DAD", 10, "1.4%", "#8b5cf6"),
    ]
    bar_rows = []
    for i, (lbl, cnt, pct, col) in enumerate(bars):
        y = 88 + i * 49
        w = cnt * (560.0 / 200.0)
        bar_rows.append(
            f'<text x="234" y="{y+23}" font-size="16.5" font-weight="600" fill="#1e293b" text-anchor="end">{lbl}</text>'
            f'<rect x="248" y="{y+2}" width="{w:.1f}" height="32" rx="4" fill="{col}"/>'
            f'<text x="{256+w:.1f}" y="{y+23}" font-size="15.5" font-weight="700" fill="#0f172a">{cnt} ({pct})</text>'
        )
    grid_lines = "".join(
        f'<line x1="{248 + v*(560.0/200.0):.1f}" y1="78" x2="{248 + v*(560.0/200.0):.1f}" y2="492" stroke="#e2e8f0" stroke-dasharray="3,3"/>'
        f'<text x="{248 + v*(560.0/200.0):.1f}" y="514" font-size="15" font-weight="600" fill="#475569" text-anchor="middle">{v}</text>'
        for v in (0, 25, 50, 75, 100, 125, 150, 175, 200)
    )
    failed_items = [
        ("In/Ga(triaz)3 (2) &#8594; Me2N3H", "CN=NNC", "SA 4.48 · N=N-N Chain", "#dc2626"),
        ("In/GaMe3(Amine) (3) &#8594; Amine+", "COCC[NH+]C(C)(C)C", "SA 4.19 · [NH+] Adduct", "#d97706"),
        ("InMe3(NMe2Bu) (1) &#8594; NMe2Bu+", "CCCC[N+](C)C", "SA 4.78 · [N+] Adduct", "#d97706"),
        ("InMe3(THF) (1) &#8594; THF+", "C1CC[O+]C1", "SA 6.12 · [O+] Adduct", "#d97706"),
        ("P(NMe2)3 (1, Intact)", "CN(C)P(N(C)C)N(C)C", "SA 8.72 · P-Center Unsplit", "#7c3aed"),
    ]
    fail_cards = []
    for idx, (title, smi, note, col) in enumerate(failed_items):
        cx = 40 + idx * 298
        mol_svg = _rdkit_mol_svg_inner(smi, 224, 92)
        fail_cards.append(
            f'<rect x="{cx}" y="628" width="282" height="174" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.6"/>'
            f'<text x="{cx + 141}" y="654" font-size="14.5" font-weight="800" fill="#0f172a" text-anchor="middle">{title}</text>'
            f'<g transform="translate({cx + 29}, 664)">{mol_svg}</g>'
            f'<rect x="{cx + 22}" y="764" width="238" height="28" rx="14" fill="#f8fafc" stroke="{col}" stroke-width="1.4"/>'
            f'<text x="{cx + 141}" y="783" font-size="14" font-weight="700" fill="{col}" text-anchor="middle">{note}</text>'
        )
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1560 824" width="1560" height="824" style="font-family:{FONT_SANS};">
  <rect width="1560" height="824" fill="#ffffff"/>
  <text x="530" y="42" font-size="21.5" font-weight="700" fill="#0f172a" text-anchor="middle">A. Ligand Family Distribution (227 Evaluated Precursors)</text>
  {grid_lines}
  <line x1="248" y1="78" x2="248" y2="492" stroke="#475569" stroke-width="1.8"/>
  <line x1="248" y1="492" x2="825" y2="492" stroke="#475569" stroke-width="1.8"/>
  {''.join(bar_rows)}
  <text x="530" y="552" font-size="16.5" font-weight="700" fill="#334155" text-anchor="middle">Ligand Occurrence Frequency (703 Instances / 77 Unique Ligands)</text>

  <text x="1220" y="42" font-size="21.5" font-weight="700" fill="#0f172a" text-anchor="middle">B. Coordination Mode &amp; Pro-Ligand Split Effect</text>
  <rect x="920" y="78" width="600" height="196" rx="14" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.8"/>
  <text x="1220" y="116" font-size="18" font-weight="700" fill="#0f172a" text-anchor="middle">Homoleptic vs. Heteroleptic Coordination (n = 227)</text>
  <rect x="954" y="144" width="372" height="52" rx="8" fill="#0284c7"/>
  <text x="1140" y="176" font-size="16.5" font-weight="700" fill="#ffffff" text-anchor="middle">Homoleptic 161 (70.9%)</text>
  <rect x="1336" y="144" width="150" height="52" rx="8" fill="#0d9488"/>
  <text x="1411" y="176" font-size="15.5" font-weight="700" fill="#ffffff" text-anchor="middle">Hetero 66 (29.1%)</text>
  <text x="1220" y="242" font-size="16" font-weight="700" fill="#0369a1" text-anchor="middle">29.1% Heteroleptic &#8594; 3D Physical Stability Check Required</text>

  <rect x="920" y="298" width="600" height="198" rx="14" fill="#f0fdf4" stroke="#4ade80" stroke-width="1.8"/>
  <text x="1220" y="336" font-size="18" font-weight="700" fill="#0f172a" text-anchor="middle">BR-SAScore &#8804; 4.0 Pass Rate: Intact Precursor vs. Pro-Ligand</text>
  <text x="954" y="384" font-size="16" font-weight="700" fill="#b91c1c">Intact Precursor</text>
  <rect x="1104" y="360" width="382" height="34" rx="6" fill="#e2e8f0"/>
  <rect x="1104" y="360" width="76" height="34" rx="6" fill="#ef4444"/>
  <text x="1478" y="383" font-size="16" font-weight="700" fill="#b91c1c" text-anchor="end">19.8% (45/227)</text>

  <text x="954" y="436" font-size="16" font-weight="700" fill="#047857">Pro-Ligand Split</text>
  <rect x="1104" y="412" width="382" height="34" rx="6" fill="#e2e8f0"/>
  <rect x="1104" y="412" width="369" height="34" rx="6" fill="#10b981"/>
  <text x="1289" y="435" font-size="16.5" font-weight="700" fill="#ffffff" text-anchor="middle">96.5% (219/227)</text>
  <text x="1220" y="476" font-size="16" font-weight="700" fill="#047857" text-anchor="middle">96.5% Within Organic SA Domain &#8594; Track 1 Ready</text>

  <line x1="40" y1="576" x2="1520" y2="576" stroke="#cbd5e1" stroke-width="1.5"/>
  <text x="780" y="610" font-size="19.5" font-weight="700" fill="#991b1b" text-anchor="middle">C. 8 Exceptions Exceeding SA &gt; 4.0 After Pro-Ligand Split (3.5%, 5 Ligand Classes)</text>
  {''.join(fail_cards)}
</svg>
"""


def build_sec03_fig02_svg() -> str:
    """Section 3 Fig 2: Why BR-SAScore was selected (4-card summary)."""
    mol_c2 = _rdkit_mol_svg_inner("CC(C)(C)c1ccc(NC(=O)C(=O)C)cc1", 290, 128, align_para_x=True)
    mol_ex = _rdkit_mol_svg_inner("CC(=O)CC(=O)C", 280, 150)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 800" width="1600" height="800" style="font-family:{FONT_SANS};">
  <defs>
    <clipPath id="s32c1"><rect x="16" y="16" width="772" height="372" rx="14"/></clipPath>
    <clipPath id="s32c2"><rect x="812" y="16" width="772" height="372" rx="14"/></clipPath>
    <clipPath id="s32c3"><rect x="16" y="412" width="772" height="372" rx="14"/></clipPath>
    <clipPath id="s32c4"><rect x="812" y="412" width="772" height="372" rx="14"/></clipPath>
  </defs>
  <rect width="1600" height="800" fill="#f8fafc"/>

  <!-- Card 1 -->
  <rect x="16" y="16" width="772" height="372" rx="14" fill="#ffffff" stroke="#cbd5e1" stroke-width="2"/>
  <g clip-path="url(#s32c1)"><rect x="16" y="16" width="772" height="58" fill="#1d4ed8"/></g>
  <text x="40" y="53" font-size="22" font-weight="700" fill="#ffffff">1. Commercial Reagent (B) &amp; Reaction (R) Separation</text>
  <rect x="44" y="106" width="174" height="86" rx="12" fill="#eff6ff" stroke="#2563eb" stroke-width="2.2"/>
  <text x="131" y="142" font-size="20" font-weight="700" fill="#1e3a8a" text-anchor="middle">B: Block</text>
  <text x="131" y="172" font-size="16.5" font-weight="600" fill="#1d4ed8" text-anchor="middle">eMolecules 231M</text>
  <rect x="44" y="226" width="174" height="86" rx="12" fill="#fef3c7" stroke="#d97706" stroke-width="2.2"/>
  <text x="131" y="262" font-size="20" font-weight="700" fill="#92400e" text-anchor="middle">R: Reaction</text>
  <text x="131" y="292" font-size="16.5" font-weight="600" fill="#b45309" text-anchor="middle">USPTO ~1M</text>
  <line x1="258" y1="106" x2="258" y2="338" stroke="#0f172a" stroke-width="2.5"/>
  <text x="278" y="142" font-size="19" font-weight="700" fill="#334155">SAScore (Single DB): 31.0% (9/29)</text>
  <rect x="278" y="156" width="144" height="38" rx="4" fill="#94a3b8"/>
  <text x="278" y="254" font-size="19" font-weight="700" fill="#1d4ed8">BR-SAScore (B+R Split): 96.6% (28/29)</text>
  <rect x="278" y="268" width="448" height="44" rx="4" fill="#2563eb"/>

  <!-- Card 2: Tightly aligned molecular fragment highlight -->
  <rect x="812" y="16" width="772" height="372" rx="14" fill="#ffffff" stroke="#cbd5e1" stroke-width="2"/>
  <g clip-path="url(#s32c2)"><rect x="812" y="16" width="772" height="58" fill="#0f766e"/></g>
  <text x="836" y="53" font-size="22" font-weight="700" fill="#ffffff">2. Bottleneck-Only Mean (No Alkyl Dilution)</text>
  <rect x="836" y="92" width="286" height="46" rx="10" fill="#ecfdf5" stroke="#059669" stroke-width="2"/>
  <text x="979" y="122" font-size="20" font-weight="700" fill="#065f46" text-anchor="middle">Common &#8805; 0: Excluded</text>
  <rect x="1264" y="92" width="296" height="46" rx="10" fill="#fef2f2" stroke="#dc2626" stroke-width="2"/>
  <text x="1412" y="122" font-size="20" font-weight="700" fill="#991b1b" text-anchor="middle">Bottleneck &lt; 0: Evaluated</text>
  <rect x="1034" y="162" width="150" height="106" rx="12" fill="#bbf7d0" fill-opacity="0.4" stroke="#16a34a" stroke-width="2" stroke-dasharray="5,3"/>
  <rect x="1190" y="186" width="118" height="106" rx="12" fill="#fecaca" fill-opacity="0.45" stroke="#dc2626" stroke-width="2" stroke-dasharray="5,3"/>
  <g transform="translate(1020, 166)">{mol_c2}</g>
  <line x1="1030" y1="138" x2="1080" y2="162" stroke="#059669" stroke-width="2.2"/>
  <line x1="1352" y1="138" x2="1272" y2="186" stroke="#dc2626" stroke-width="2.2"/>
  <text x="1198" y="346" font-size="22" font-weight="700" fill="#1e293b" text-anchor="middle">Prevents bulky alkyl groups from diluting rare core difficulty</text>

  <!-- Card 3 -->
  <rect x="16" y="412" width="772" height="372" rx="14" fill="#ffffff" stroke="#cbd5e1" stroke-width="2"/>
  <g clip-path="url(#s32c3)"><rect x="16" y="412" width="772" height="58" fill="#6d28d9"/></g>
  <text x="40" y="449" font-size="22" font-weight="700" fill="#ffffff">3. Element Integrity &amp; Retraining-Free Expansion</text>
  <rect x="46" y="496" width="250" height="248" rx="12" fill="#e2e8f0" stroke="#cbd5e1" stroke-width="1.5"/>
  <line x1="100" y1="528" x2="242" y2="650" stroke="#ef4444" stroke-width="7"/>
  <line x1="242" y1="528" x2="100" y2="650" stroke="#ef4444" stroke-width="7"/>
  <text x="171" y="688" font-size="19" font-weight="700" fill="#1e293b" text-anchor="middle">GNNs: Zero-Vector</text>
  <text x="171" y="716" font-size="19" font-weight="700" fill="#1e293b" text-anchor="middle">/ ELSE Loss</text>
  <rect x="348" y="514" width="96" height="126" rx="10" fill="#f5f3ff" stroke="#7c3aed" stroke-width="2.5"/>
  <text x="396" y="544" font-size="18.5" font-weight="700" fill="#5b21b6" text-anchor="middle">Hash</text>
  <line x1="348" y1="556" x2="444" y2="556" stroke="#7c3aed" stroke-width="2"/>
  <line x1="348" y1="598" x2="444" y2="598" stroke="#7c3aed" stroke-width="1.6"/>
  <line x1="396" y1="556" x2="396" y2="640" stroke="#7c3aed" stroke-width="1.6"/>
  <text x="466" y="544" font-size="23" font-weight="800" fill="#0f172a">Hash Table</text>
  <text x="466" y="582" font-size="21" font-weight="600" fill="#334155">+29 Reagents &#8594;</text>
  <text x="466" y="618" font-size="21" font-weight="700" fill="#5b21b6">max(existing, -0.47)</text>
  <rect x="330" y="692" width="420" height="50" rx="25" fill="#dcfce7" stroke="#16a34a" stroke-width="1.8"/>
  <text x="540" y="724" font-size="21.5" font-weight="700" fill="#15803d" text-anchor="middle">&#10004; 0 Worsened / No Retraining</text>

  <!-- Card 4: Real Hacac per-atom B/R diagnosis + tautomer complement -->
  <rect x="812" y="412" width="772" height="372" rx="14" fill="#ffffff" stroke="#cbd5e1" stroke-width="2"/>
  <g clip-path="url(#s32c4)"><rect x="812" y="412" width="772" height="58" fill="#b45309"/></g>
  <text x="836" y="449" font-size="22" font-weight="700" fill="#ffffff">4. Per-Atom B/R Attribution &amp; Tautomer Complement</text>
  <rect x="1011" y="514" width="52" height="96" rx="10" fill="#fef3c7" fill-opacity="0.65" stroke="#d97706" stroke-width="2.2" stroke-dasharray="5,3"/>
  <circle cx="978" cy="628" r="22" fill="#fee2e2" fill-opacity="0.65" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="5,3"/>
  <g transform="translate(838, 496)">{mol_ex}</g>
  <text x="978" y="676" font-size="15.5" font-weight="800" fill="#0f172a" text-anchor="middle">Hacac (keto)</text>
  <rect x="1015" y="488" width="44" height="22" rx="6" fill="#d97706"/>
  <text x="1037" y="504" font-size="13.5" font-weight="800" fill="#ffffff" text-anchor="middle">B / R</text>
  <line x1="1063" y1="536" x2="1146" y2="536" stroke="#d97706" stroke-width="2.2"/>
  <line x1="1000" y1="628" x2="1146" y2="628" stroke="#dc2626" stroke-width="2.2"/>
  <rect x="1146" y="502" width="408" height="64" rx="10" fill="#fffbeb" stroke="#d97706" stroke-width="2"/>
  <text x="1350" y="528" font-size="17.5" font-weight="800" fill="#92400e" text-anchor="middle">C=O: R Rescues B (max = -0.40)</text>
  <text x="1350" y="553" font-size="15" font-weight="600" fill="#78350f" text-anchor="middle">B = -1.47 (eMolecules) | R = -0.40 (USPTO)</text>
  <rect x="1146" y="594" width="408" height="64" rx="10" fill="#fef2f2" stroke="#dc2626" stroke-width="2"/>
  <text x="1350" y="620" font-size="17.5" font-weight="800" fill="#991b1b" text-anchor="middle">-CH2-: Unseen in B &amp; R (-6.0)</text>
  <text x="1350" y="645" font-size="15" font-weight="600" fill="#7f1d1d" text-anchor="middle">Tautomer bias &#8594; BR-SAScore 5.20</text>
  <rect x="866" y="692" width="664" height="48" rx="24" fill="#f1f5f9" stroke="#94a3b8" stroke-width="1.8"/>
  <text x="1198" y="723" font-size="20" font-weight="700" fill="#0f172a" text-anchor="middle">min(BR-SAScore 5.20, SAScore 2.17) &#8594; 2.17 (Hacac)</text>
</svg>
"""


def build_sec03_fig03_svg() -> str:
    """Section 3 Fig 3: BR-SAScore 5-stage scoring & dictionary workflow (enlarged & clear Step 1-4)."""
    aspirin = _rdkit_mol_svg_inner("CC(=O)Oc1ccccc1C(=O)O", 250, 220, align_down_ester=True)
    frag_aco = _rdkit_mol_svg_inner("CC(=O)OC", 98, 68)
    frag_aryl = _rdkit_mol_svg_inner("c1ccccc1", 98, 68)
    frag_cooh = _rdkit_mol_svg_inner("CC(=O)O", 98, 68)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 880" width="1600" height="880" style="font-family:{FONT_SANS};">
  <defs>
    <marker id="arrDark" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">
      <path d="M0,0 L8,4 L0,8 Z" fill="#1e293b"/>
    </marker>
  </defs>
  <rect width="1600" height="880" fill="#ffffff"/>

  <!-- Top Offline Dictionary Construction -->
  <rect x="20" y="18" width="1560" height="340" rx="16" fill="#f1f5f9" stroke="#64748b" stroke-width="2"/>
  <text x="800" y="64" font-size="27" font-weight="800" fill="#0f172a" text-anchor="middle">
    0. OFFLINE DICTIONARY CONSTRUCTION <tspan font-weight="500">(No Neural Network)</tspan>
  </text>
  <rect x="52" y="94" width="340" height="84" rx="42" fill="#0284c7"/>
  <text x="222" y="130" font-size="23" font-weight="700" fill="#ffffff" text-anchor="middle">eMolecules</text>
  <text x="222" y="160" font-size="19" fill="#e0f2fe" text-anchor="middle">(231M Building Blocks)</text>
  <line x1="392" y1="136" x2="438" y2="136" stroke="#1e293b" stroke-width="2.6" marker-end="url(#arrDark)"/>
  <rect x="444" y="94" width="326" height="84" rx="42" fill="#0369a1"/>
  <text x="607" y="130" font-size="23" font-weight="700" fill="#ffffff" text-anchor="middle">B-Score Table</text>
  <text x="607" y="160" font-size="19" fill="#e0f2fe" text-anchor="middle">(244,572 keys)</text>

  <rect x="830" y="94" width="326" height="84" rx="42" fill="#b45309"/>
  <text x="993" y="130" font-size="23" font-weight="700" fill="#ffffff" text-anchor="middle">R-Score Table</text>
  <text x="993" y="160" font-size="19" fill="#fef3c7" text-anchor="middle">(175,186 keys)</text>
  <line x1="1208" y1="136" x2="1162" y2="136" stroke="#1e293b" stroke-width="2.6" marker-end="url(#arrDark)"/>
  <rect x="1208" y="94" width="340" height="84" rx="42" fill="#d97706"/>
  <text x="1378" y="130" font-size="23" font-weight="700" fill="#ffffff" text-anchor="middle">USPTO</text>
  <text x="1378" y="160" font-size="19" fill="#fef3c7" text-anchor="middle">(~1M Patent Reactions)</text>

  <path d="M607,178 L607,218 L993,218 L993,178" fill="none" stroke="#1e293b" stroke-width="2.6"/>
  <line x1="800" y1="218" x2="800" y2="246" stroke="#1e293b" stroke-width="2.6" marker-end="url(#arrDark)"/>
  <rect x="480" y="250" width="640" height="86" rx="43" fill="#0f766e"/>
  <text x="800" y="286" font-size="23.5" font-weight="700" fill="#ffffff" text-anchor="middle">Merged BR Hash Table (331,332 keys):</text>
  <text x="800" y="318" font-size="20" fill="#ccfbf1" text-anchor="middle">Score = max(B, R), Unseen = -6.0</text>
  <line x1="800" y1="336" x2="800" y2="412" stroke="#0f766e" stroke-width="2.6" stroke-dasharray="6,4" marker-end="url(#arrDark)"/>

  <!-- 5 Bottom Pipeline Cards -->
  <g stroke="#64748b" stroke-width="2" fill="#ffffff">
    <rect x="20" y="420" width="286" height="432" rx="14"/>
    <rect x="338" y="420" width="286" height="432" rx="14"/>
    <rect x="656" y="420" width="288" height="432" rx="14"/>
    <rect x="976" y="420" width="286" height="432" rx="14"/>
    <rect x="1294" y="420" width="286" height="432" rx="14"/>
  </g>
  <line x1="306" y1="636" x2="334" y2="636" stroke="#1e293b" stroke-width="2.5" marker-end="url(#arrDark)"/>
  <line x1="624" y1="636" x2="652" y2="636" stroke="#1e293b" stroke-width="2.5" marker-end="url(#arrDark)"/>
  <line x1="944" y1="636" x2="972" y2="636" stroke="#1e293b" stroke-width="2.5" marker-end="url(#arrDark)"/>
  <line x1="1262" y1="636" x2="1290" y2="636" stroke="#1e293b" stroke-width="2.5" marker-end="url(#arrDark)"/>

  <!-- Step 1 -->
  <text x="163" y="466" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">1. Input Molecule</text>
  <text x="163" y="496" font-size="20" fill="#475569" text-anchor="middle">(Aspirin)</text>
  <g transform="translate(38, 534)">{aspirin}</g>

  <!-- Step 2 -->
  <text x="481" y="466" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">2. Morgan</text>
  <text x="481" y="496" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">Fragments</text>
  <rect x="366" y="524" width="118" height="80" rx="10" fill="#fff7ed" stroke="#d97706" stroke-width="2"/>
  <g transform="translate(376, 530)">{frag_aco}</g>
  <text x="546" y="573" font-size="27" font-weight="700" fill="#0f172a" text-anchor="middle">-0.23</text>
  <rect x="366" y="618" width="118" height="80" rx="10" fill="#fef2f2" stroke="#dc2626" stroke-width="2"/>
  <g transform="translate(376, 624)">{frag_aryl}</g>
  <text x="546" y="667" font-size="27" font-weight="700" fill="#0f172a" text-anchor="middle">-0.98</text>
  <rect x="366" y="712" width="118" height="80" rx="10" fill="#eff6ff" stroke="#2563eb" stroke-width="2"/>
  <g transform="translate(376, 718)">{frag_cooh}</g>
  <text x="546" y="761" font-size="27" font-weight="700" fill="#0f172a" text-anchor="middle">-0.82</text>

  <!-- Step 3 -->
  <text x="800" y="466" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">3. Hash Table</text>
  <text x="800" y="496" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">Lookup</text>
  <rect x="678" y="526" width="244" height="74" rx="37" fill="#bbf7d0"/>
  <text x="800" y="558" font-size="19" font-weight="700" fill="#14532d" text-anchor="middle">Common (&#8805; 0):</text>
  <text x="800" y="584" font-size="19" font-weight="600" fill="#14532d" text-anchor="middle">Excluded</text>
  <rect x="678" y="620" width="244" height="76" rx="38" fill="#fed7aa"/>
  <text x="800" y="652" font-size="19" font-weight="700" fill="#7c2d12" text-anchor="middle">Bottleneck (&lt; 0):</text>
  <text x="800" y="678" font-size="18" font-weight="700" fill="#7c2d12" text-anchor="middle">-0.23, -0.98, -0.82</text>
  <rect x="678" y="716" width="244" height="100" rx="42" fill="#fecaca"/>
  <text x="800" y="748" font-size="19" font-weight="800" fill="#991b1b" text-anchor="middle">&#9888; Unseen &#9888;</text>
  <text x="800" y="775" font-size="17" font-weight="600" fill="#7f1d1d" text-anchor="middle">(e.g. Metal&#8211;Ligand):</text>
  <text x="800" y="802" font-size="21" font-weight="800" fill="#7f1d1d" text-anchor="middle">-6.0</text>

  <!-- Step 4 -->
  <text x="1119" y="466" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">4. Bottleneck</text>
  <text x="1119" y="496" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">Mean &amp; Complexity</text>
  <rect x="996" y="526" width="246" height="76" rx="12" fill="#fff7ed" stroke="#d97706" stroke-width="2"/>
  <text x="1119" y="558" font-size="19.5" font-weight="800" fill="#9a3412" text-anchor="middle">Mean(Score &lt; 0)</text>
  <text x="1119" y="586" font-size="17.5" font-weight="700" fill="#7c2d12" text-anchor="middle">(-0.23, -0.98, -0.82) = -0.68</text>
  <circle cx="1119" cy="624" r="16" fill="#0f172a"/>
  <text x="1119" y="631" font-size="24" font-weight="800" fill="#ffffff" text-anchor="middle">&#8722;</text>
  <rect x="996" y="646" width="246" height="80" rx="12" fill="#f1f5f9" stroke="#475569" stroke-width="2"/>
  <text x="1119" y="678" font-size="19.5" font-weight="800" fill="#0f172a" text-anchor="middle">Complexity Penalty</text>
  <text x="1119" y="706" font-size="16" font-weight="600" fill="#475569" text-anchor="middle">(Size, Rings, Chiral)</text>
  <rect x="1008" y="756" width="222" height="44" rx="22" fill="#e0f2fe" stroke="#0284c7" stroke-width="1.8"/>
  <text x="1119" y="784" font-size="17.5" font-weight="800" fill="#0369a1" text-anchor="middle">&#8594; Normalize [1 &#8211; 10]</text>

  <!-- Step 5 -->
  <text x="1437" y="466" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">5. Final SA Score</text>
  <text x="1437" y="496" font-size="22.5" font-weight="700" fill="#0f172a" text-anchor="middle">[1 - 10]</text>
  <text x="1437" y="582" font-size="25" font-weight="800" fill="#0f172a" text-anchor="middle">2.09 (Easy / Pass)</text>
  <defs>
    <linearGradient id="saGrad" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#16a34a"/>
      <stop offset="50%" stop-color="#eab308"/>
      <stop offset="100%" stop-color="#dc2626"/>
    </linearGradient>
  </defs>
  <polygon points="1352,616 1364,616 1358,632" fill="#0f172a"/>
  <rect x="1316" y="636" width="242" height="26" rx="13" fill="url(#saGrad)"/>
  <text x="1330" y="690" font-size="18" font-weight="700" fill="#0f172a">1.0</text>
  <text x="1330" y="714" font-size="17.5" fill="#475569">Easy</text>
  <text x="1437" y="690" font-size="18" font-weight="700" fill="#0f172a" text-anchor="middle">5.0</text>
  <text x="1544" y="690" font-size="18" font-weight="700" fill="#0f172a" text-anchor="end">10.0</text>
  <text x="1544" y="714" font-size="17.5" fill="#475569" text-anchor="end">Hard</text>
</svg>
"""


def build_sec04_fig01_svg() -> str:
    """Section 4 Fig 1: Vanilla BR-SAScore vs SAPIENS v3 Decoupled comparison (n=267 Precursors + Neg)."""
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1520 520" width="1520" height="520" style="font-family:{FONT_SANS};">
  <defs>
    <clipPath id="s41L"><rect x="16" y="16" width="584" height="488" rx="16"/></clipPath>
    <clipPath id="s41R"><rect x="920" y="16" width="584" height="488" rx="16"/></clipPath>
    <marker id="arrTeal" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">
      <path d="M0,0 L8,4 L0,8 Z" fill="#0f766e"/>
    </marker>
  </defs>
  <rect width="1520" height="520" fill="#ffffff"/>

  <!-- Left Card: Vanilla BR-SAScore -->
  <rect x="16" y="16" width="584" height="488" rx="16" fill="#ffffff" stroke="#dc2626" stroke-width="2.4"/>
  <g clip-path="url(#s41L)"><rect x="16" y="16" width="584" height="68" fill="#dc2626"/></g>
  <text x="48" y="59" font-size="22" font-weight="700" fill="#ffffff">기존 BR-SAScore 단독 (267건)</text>

  <text x="48" y="138" font-size="19.5" font-weight="700" fill="#0f172a">프리커서 227건 통과율</text>
  <text x="568" y="138" font-size="19.5" font-weight="700" fill="#b91c1c" text-anchor="end">19.8% (45/227)</text>
  <rect x="48" y="156" width="520" height="30" rx="15" fill="#e2e8f0"/>
  <rect x="48" y="156" width="103" height="30" rx="15" fill="#ef4444"/>

  <text x="48" y="236" font-size="19.5" font-weight="700" fill="#0f172a">합성 불가 대조군 40건 차단율</text>
  <text x="568" y="236" font-size="19.5" font-weight="700" fill="#b91c1c" text-anchor="end">50.0% (20/40)</text>
  <rect x="48" y="254" width="520" height="30" rx="15" fill="#e2e8f0"/>
  <rect x="48" y="254" width="260" height="30" rx="15" fill="#dc2626"/>

  <rect x="48" y="328" width="520" height="146" rx="12" fill="#fff5f5" stroke="#fecaca" stroke-width="1.8"/>
  <text x="72" y="368" font-size="19" font-weight="800" fill="#b91c1c">핵심 한계: 금속 결합 미등록 일괄 감점 (-6.0)</text>
  <text x="72" y="408" font-size="17" fill="#334155">전체 프리커서 227건 중 19.8%(45/227)만 통과하며,</text>
  <text x="72" y="438" font-size="17" fill="#334155">대조군 40건의 절반(20건)을 합성 가능으로 False Positive.</text>

  <!-- Center 3-Axis Connector: 1st Synthetic Filter + Chem/Coord Rules + 2nd Physical Filter -->
  <rect x="624" y="24" width="272" height="114" rx="13" fill="#eff6ff" stroke="#2563eb" stroke-width="2.2"/>
  <text x="760" y="57" font-size="18" font-weight="800" fill="#1d4ed8" text-anchor="middle">1차 합성 필터 (SA)</text>
  <text x="760" y="88" font-size="16" font-weight="700" fill="#0f172a" text-anchor="middle">금속 분리 + 프로리간드 SA</text>
  <text x="760" y="118" font-size="14.5" fill="#475569" text-anchor="middle">Threshold Score &lt; 4.0</text>
  <text x="760" y="162" font-size="24" font-weight="800" fill="#0f172a" text-anchor="middle">+</text>
  <rect x="624" y="172" width="272" height="114" rx="13" fill="#eef2ff" stroke="#4f46e5" stroke-width="2.2"/>
  <text x="760" y="205" font-size="18" font-weight="800" fill="#4338ca" text-anchor="middle">화학&#183;배위 규칙 게이트</text>
  <text x="760" y="236" font-size="16" font-weight="700" fill="#0f172a" text-anchor="middle">6대 실패 구조 SMARTS 필터</text>
  <text x="760" y="266" font-size="14" fill="#475569" text-anchor="middle">대조군 40/40 차단 (in-sample)</text>
  <text x="760" y="310" font-size="24" font-weight="800" fill="#0f172a" text-anchor="middle">+</text>
  <rect x="624" y="320" width="272" height="114" rx="13" fill="#f0fdfa" stroke="#0d9488" stroke-width="2.2"/>
  <text x="760" y="353" font-size="18" font-weight="800" fill="#0f766e" text-anchor="middle">2차 물리 필터 (경고)</text>
  <text x="760" y="384" font-size="16" font-weight="700" fill="#0f172a" text-anchor="middle">uMLIP 앙상블 물성 평가</text>
  <text x="760" y="414" font-size="14.5" fill="#475569" text-anchor="middle">BDE &#183; %V<tspan dy="3" font-size="10.5">bur</tspan><tspan dy="-3"> &#183; </tspan>&#916;E<tspan dy="3" font-size="10.5">dimer</tspan></text>
  <line x1="654" y1="472" x2="860" y2="472" stroke="#0f766e" stroke-width="3.2" marker-end="url(#arrTeal)"/>

  <!-- Right Card: SAPIENS v3 -->
  <rect x="920" y="16" width="584" height="488" rx="16" fill="#ffffff" stroke="#059669" stroke-width="2.4"/>
  <g clip-path="url(#s41R)"><rect x="920" y="16" width="584" height="68" fill="#059669"/></g>
  <text x="952" y="59" font-size="21" font-weight="700" fill="#ffffff">SAPIENS 3축 분리 구조 (267건)</text>

  <text x="952" y="138" font-size="19.5" font-weight="700" fill="#0f172a">프리커서 227건 통과율</text>
  <text x="1472" y="138" font-size="19.5" font-weight="700" fill="#047857" text-anchor="end">96.5% (219/227)</text>
  <rect x="952" y="156" width="520" height="30" rx="15" fill="#e2e8f0"/>
  <rect x="952" y="156" width="502" height="30" rx="15" fill="#10b981"/>

  <text x="952" y="236" font-size="19.5" font-weight="700" fill="#0f172a">합성 불가 대조군 40건 차단율</text>
  <text x="1472" y="236" font-size="19.5" font-weight="700" fill="#065f46" text-anchor="end">100.0% (40/40)</text>
  <rect x="952" y="254" width="520" height="30" rx="15" fill="#e2e8f0"/>
  <rect x="952" y="254" width="520" height="30" rx="15" fill="#047857"/>

  <rect x="952" y="328" width="520" height="146" rx="12" fill="#f0fdf4" stroke="#86efac" stroke-width="1.8"/>
  <text x="976" y="368" font-size="18.5" font-weight="800" fill="#047857">개선 효과: 통과율 19.8% &#8594; 96.5% &#183; 차단율 50% &#8594; 100%</text>
  <text x="976" y="408" font-size="16.5" fill="#334155">1차 SA 필터(리간드 분리) 통과 + 화학 규칙으로 대조군 차단.</text>
  <text x="976" y="438" font-size="16.5" fill="#334155">2차 물리 필터(uMLIP 앙상블)는 독립 리스크 경고로 분리.</text>
</svg>
"""


def _morse_path(x_re: float, y_min: float, y_asym: float, a: float, x_start: float, x_end: float) -> str:
    """Generate a physically valid Morse potential polyline converging monotonically to y_asym."""
    import math
    de = y_min - y_asym
    pts = []
    for i in range(60):
        x = x_start + (x_end - x_start) * i / 59.0
        term = 1.0 - math.exp(-a * (x - x_re))
        y = y_asym + de * (1.0 - term * term)
        if y >= 118.0:
            pts.append(f"{x:.1f},{y:.1f}")
    return "M" + " L".join(pts)


def build_sec04_fig02_svg() -> str:
    """Section 4 Fig 2: Track 2 3D physical descriptors (BDE_min, %V_bur, Delta E_dim)."""
    morse_green = _morse_path(168.0, 366.0, 184.0, 0.020, 106.0, 444.0)
    morse_red = _morse_path(206.0, 264.0, 184.0, 0.017, 102.0, 444.0)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1560 580" width="1560" height="580" style="font-family:{FONT_SANS};">
  <defs>
    <clipPath id="s42c1"><rect x="14" y="14" width="496" height="552" rx="14"/></clipPath>
    <clipPath id="s42c2"><rect x="532" y="14" width="496" height="552" rx="14"/></clipPath>
    <clipPath id="s42c3"><rect x="1050" y="14" width="496" height="552" rx="14"/></clipPath>
  </defs>
  <rect width="1560" height="580" fill="#ffffff"/>

  <!-- Card 1: BDE_min -->
  <rect x="14" y="14" width="496" height="552" rx="14" fill="#f0fdfa" stroke="#0f766e" stroke-width="2.2"/>
  <g clip-path="url(#s42c1)"><rect x="14" y="14" width="496" height="64" fill="#0f766e"/></g>
  <text x="262" y="54" font-size="22" font-weight="700" fill="#ffffff" text-anchor="middle">1. BDE<tspan dy="4" font-size="15">min</tspan><tspan dy="-4"> (열안정성)</tspan></text>
  <rect x="34" y="96" width="456" height="350" rx="12" fill="#ffffff" stroke="#99f6e4" stroke-width="1.4"/>
  <line x1="88" y1="406" x2="454" y2="406" stroke="#334155" stroke-width="2.4"/>
  <line x1="88" y1="406" x2="88" y2="124" stroke="#334155" stroke-width="2.4"/>
  <line x1="88" y1="184" x2="444" y2="184" stroke="#94a3b8" stroke-width="1.8" stroke-dasharray="6,4"/>
  <path d="{morse_green}" fill="none" stroke="#15803d" stroke-width="3.6"/>
  <path d="{morse_red}" fill="none" stroke="#dc2626" stroke-width="3.2" stroke-dasharray="9,5"/>
  <line x1="168" y1="184" x2="168" y2="366" stroke="#15803d" stroke-width="2.4"/>
  <circle cx="168" cy="366" r="4" fill="#15803d"/>
  <line x1="206" y1="184" x2="206" y2="264" stroke="#dc2626" stroke-width="2.4"/>
  <circle cx="206" cy="264" r="4" fill="#dc2626"/>
  <text x="380" y="156" font-size="17" font-weight="700" fill="#475569">결합 해리</text>
  <rect x="272" y="218" width="128" height="56" rx="8" fill="#fef2f2" stroke="#dc2626" stroke-width="1.6"/>
  <text x="336" y="242" font-size="15.5" font-weight="700" fill="#b91c1c" text-anchor="middle">분해 (&lt; 35)</text>
  <text x="336" y="264" font-size="15" font-weight="700" fill="#b91c1c" text-anchor="middle">TiEt<tspan dy="2" font-size="11">4</tspan><tspan dy="-2"> &#183; ZrMe</tspan><tspan dy="2" font-size="11">4</tspan></text>
  <rect x="276" y="324" width="122" height="56" rx="8" fill="#f0fdf4" stroke="#16a34a" stroke-width="1.6"/>
  <text x="337" y="348" font-size="15.5" font-weight="700" fill="#15803d" text-anchor="middle">안정 (&gt; 55)</text>
  <text x="337" y="370" font-size="15" font-weight="700" fill="#15803d" text-anchor="middle">TDMAH</text>
  <text x="271" y="434" font-size="17" font-weight="700" fill="#0f172a" text-anchor="middle">M&#8211;L 결합 거리</text>
  <text x="68" y="266" font-size="17" font-weight="700" fill="#0f172a" transform="rotate(-90 68 266)" text-anchor="middle">E(r)</text>
  <rect x="34" y="464" width="456" height="82" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.4"/>
  <text x="262" y="498" font-size="17" font-weight="700" fill="#0f766e" text-anchor="middle">최소 M&#8211;L 결합 절단 에너지</text>
  <text x="262" y="528" font-size="17" font-weight="700" fill="#0f766e" text-anchor="middle">조기 열분해 차단 (kcal/mol)</text>

  <!-- Card 2: %V_bur -->
  <rect x="532" y="14" width="496" height="552" rx="14" fill="#f0f9ff" stroke="#0369a1" stroke-width="2.2"/>
  <g clip-path="url(#s42c2)"><rect x="532" y="14" width="496" height="64" fill="#0369a1"/></g>
  <text x="780" y="54" font-size="22" font-weight="700" fill="#ffffff" text-anchor="middle">2. %V<tspan dy="4" font-size="15">bur</tspan><tspan dy="-4"> (입체 차폐)</tspan></text>
  <rect x="552" y="96" width="456" height="350" rx="12" fill="#ffffff" stroke="#bae6fd" stroke-width="1.4"/>
  <line x1="780" y1="118" x2="780" y2="424" stroke="#cbd5e1" stroke-width="2" stroke-dasharray="4,4"/>
  <text x="664" y="142" font-size="18" font-weight="700" fill="#b91c1c" text-anchor="middle">저차폐 (&lt; 45%)</text>
  <circle cx="664" cy="264" r="94" fill="#fee2e2" fill-opacity="0.4" stroke="#f87171" stroke-width="2" stroke-dasharray="6,4"/>
  <path d="M664,264 L744,218 A94,94 0 0,1 744,310 Z" fill="#fca5a5" fill-opacity="0.65"/>
  <line x1="664" y1="264" x2="614" y2="204" stroke="#475569" stroke-width="3.2"/>
  <line x1="664" y1="264" x2="614" y2="324" stroke="#475569" stroke-width="3.2"/>
  <circle cx="664" cy="264" r="24" fill="#b91c1c"/><text x="664" y="271" font-size="17" font-weight="800" fill="#ffffff" text-anchor="middle">M</text>
  <circle cx="614" cy="204" r="20" fill="#cbd5e1" stroke="#475569" stroke-width="1.8"/><text x="614" y="210" font-size="15" font-weight="700" fill="#0f172a" text-anchor="middle">L</text>
  <circle cx="614" cy="324" r="20" fill="#cbd5e1" stroke="#475569" stroke-width="1.8"/><text x="614" y="330" font-size="15" font-weight="700" fill="#0f172a" text-anchor="middle">L</text>
  <text x="664" y="408" font-size="18" font-weight="700" fill="#b91c1c" text-anchor="middle">노출 &#8594; 회합</text>

  <text x="896" y="142" font-size="18" font-weight="700" fill="#047857" text-anchor="middle">적정 (55~80%)</text>
  <circle cx="896" cy="264" r="94" fill="#dcfce7" fill-opacity="0.45" stroke="#16a34a" stroke-width="2" stroke-dasharray="6,4"/>
  <line x1="896" y1="264" x2="848" y2="214" stroke="#0369a1" stroke-width="3.2"/>
  <line x1="896" y1="264" x2="944" y2="214" stroke="#0369a1" stroke-width="3.2"/>
  <line x1="896" y1="264" x2="848" y2="314" stroke="#0369a1" stroke-width="3.2"/>
  <line x1="896" y1="264" x2="944" y2="314" stroke="#0369a1" stroke-width="3.2"/>
  <circle cx="896" cy="264" r="24" fill="#0369a1"/><text x="896" y="271" font-size="17" font-weight="800" fill="#ffffff" text-anchor="middle">M</text>
  <g fill="#7dd3fc" stroke="#0369a1" stroke-width="1.8">
    <circle cx="848" cy="214" r="22"/><circle cx="944" cy="214" r="22"/>
    <circle cx="848" cy="314" r="22"/><circle cx="944" cy="314" r="22"/>
  </g>
  <g font-size="15" font-weight="700" fill="#0c4a6e" text-anchor="middle">
    <text x="848" y="220">L</text><text x="944" y="220">L</text>
    <text x="848" y="320">L</text><text x="944" y="320">L</text>
  </g>
  <text x="896" y="408" font-size="18" font-weight="700" fill="#047857" text-anchor="middle">보호 &#8594; 단량체</text>
  <rect x="552" y="464" width="456" height="82" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.4"/>
  <text x="780" y="498" font-size="17" font-weight="700" fill="#0369a1" text-anchor="middle">금속 주변 구형 리간드 점유율</text>
  <text x="780" y="528" font-size="17" font-weight="700" fill="#0369a1" text-anchor="middle">배위 불포화 &#183; 고분자화 방지</text>

  <!-- Card 3: Delta E_dim -->
  <rect x="1050" y="14" width="496" height="552" rx="14" fill="#faf5ff" stroke="#6d28d9" stroke-width="2.2"/>
  <g clip-path="url(#s42c3)"><rect x="1050" y="14" width="496" height="64" fill="#6d28d9"/></g>
  <text x="1298" y="54" font-size="22" font-weight="700" fill="#ffffff" text-anchor="middle">3. &#916;E<tspan dy="4" font-size="15">dim</tspan><tspan dy="-4"> &#183; </tspan>&#916;G<tspan dy="4" font-size="15">dim</tspan><tspan dy="-4"> (휘발성)</tspan></text>
  <rect x="1070" y="96" width="456" height="350" rx="12" fill="#ffffff" stroke="#ddd6fe" stroke-width="1.4"/>
  <line x1="1096" y1="262" x2="1220" y2="262" stroke="#1e293b" stroke-width="3.6"/>
  <text x="1158" y="242" font-size="18" font-weight="700" fill="#0f172a" text-anchor="middle">2 &#215; 단량체</text>
  <text x="1158" y="294" font-size="16" fill="#475569" text-anchor="middle">(기준 = 0)</text>
  <line x1="1220" y1="262" x2="1320" y2="176" stroke="#16a34a" stroke-width="2.4" stroke-dasharray="6,4"/>
  <line x1="1220" y1="262" x2="1320" y2="294" stroke="#d97706" stroke-width="2.4" stroke-dasharray="6,4"/>
  <line x1="1220" y1="262" x2="1320" y2="404" stroke="#dc2626" stroke-width="2.4" stroke-dasharray="6,4"/>
  <line x1="1320" y1="176" x2="1508" y2="176" stroke="#16a34a" stroke-width="3.6"/>
  <text x="1414" y="158" font-size="17" font-weight="700" fill="#15803d" text-anchor="middle">단량체 기화 (TiCl<tspan dy="2" font-size="11">4</tspan><tspan dy="-2">, IrF</tspan><tspan dy="2" font-size="11">6</tspan><tspan dy="-2">)</tspan></text>
  <text x="1414" y="206" font-size="15.5" font-weight="700" fill="#15803d" text-anchor="middle">&#916;E<tspan dy="2" font-size="11">dim</tspan><tspan dy="-2"> ~ 0 &#8594; 통과</tspan></text>
  <line x1="1320" y1="294" x2="1508" y2="294" stroke="#d97706" stroke-width="3.6"/>
  <text x="1414" y="276" font-size="17" font-weight="700" fill="#b45309" text-anchor="middle">이합체 종결 (GaCl<tspan dy="2" font-size="11">3</tspan><tspan dy="-2">)</tspan></text>
  <text x="1414" y="324" font-size="15.5" font-weight="700" fill="#b45309" text-anchor="middle">&#916;E(2&#8594;4) ~ 0 &#8594; 통과</text>
  <line x1="1320" y1="404" x2="1508" y2="404" stroke="#dc2626" stroke-width="3.6"/>
  <text x="1414" y="386" font-size="17" font-weight="700" fill="#b91c1c" text-anchor="middle">가교 고분자 (RuCl<tspan dy="2" font-size="11">3</tspan><tspan dy="-2">, IrCl</tspan><tspan dy="2" font-size="11">3</tspan><tspan dy="-2">)</tspan></text>
  <text x="1414" y="432" font-size="15.5" font-weight="700" fill="#b91c1c" text-anchor="middle">&#916;E &#8810; -25 &#8594; Flag</text>
  <rect x="1070" y="464" width="456" height="82" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.4"/>
  <text x="1298" y="498" font-size="17" font-weight="700" fill="#5b21b6" text-anchor="middle">분자 간 회합 &#183; 가교 결합 세기</text>
  <text x="1298" y="528" font-size="17" font-weight="700" fill="#5b21b6" text-anchor="middle">기상 단량체 &#183; 이합체 기화 판별</text>
</svg>
"""


def _flag_breakdown(recs: List[dict]) -> str:
    """Short label of consensus flag counts, e.g. 'low_bde 17 &#183; dimer 21' (# a record can carry both)."""
    names = {"low_bde_thermal_risk": "low_bde", "dimer_association_risk": "dimer", "steric_overcrowded_risk": "steric"}
    counts: Dict[str, int] = {}
    for r in recs:
        for f in r.get("phys_risk_flags") or []:
            counts[names.get(f, f)] = counts.get(names.get(f, f), 0) + 1
    return " &#183; ".join(f"{k} {v}" for k, v in counts.items()) or "0"


def build_sec04_fig03_svg() -> str:
    """Section 4 Fig 3 (Option A): 1st Synthetic Filter (Score) vs 2nd Physical Filter (Risk Flag Grouping)."""
    import json
    ens = json.load(open(mlip.derived_path("umlip_ensemble_198.json"), encoding="utf-8"))["records"]
    pat = json.load(open(mlip.derived_path("patent_lit_expansion_candidates.json"), encoding="utf-8"))["records"]
    inh_pat = {r["id"] for r in pat if r.get("target_type") == "inhibitor"}
    cohort = [v for k, v in ens.items() if not k.startswith("INH") and k not in inh_pat]
    pos = sorted([v for v in cohort if not v["id"].startswith("NEG-")], key=lambda r: float(r.get("sapis_median") or 0.0))
    neg = sorted([v for v in cohort if v["id"].startswith("NEG-")], key=lambda r: float(r.get("sapis_median") or 0.0))

    pos_no_flag = [r for r in pos if not r.get("phys_risk_flags")]
    pos_flagged = [r for r in pos if r.get("phys_risk_flags")]
    n_le4_no = sum(1 for r in pos_no_flag if float(r.get("sapis_median") or 0.0) <= 4.0)
    n_le4_fl = sum(1 for r in pos_flagged if float(r.get("sapis_median") or 0.0) <= 4.0)
    n_gt4 = sum(1 for r in pos if float(r.get("sapis_median") or 0.0) > 4.0)

    x0, x1, y_top, y_mid, y_bot = 150.0, 1180.0, 82.0, 310.0, 480.0
    gx0, gx1 = 1220.0, 1460.0

    def sx(val: float) -> float:
        return x0 + (min(9.0, max(0.8, val)) - 0.8) / (9.2 - 0.8) * (x1 - x0)

    x_gate = sx(4.0)
    grid_x = "".join(
        f'<line x1="{sx(v):.1f}" y1="{y_top}" x2="{sx(v):.1f}" y2="{y_bot}" stroke="#e2e8f0" stroke-width="1"/>'
        f'<text x="{sx(v):.1f}" y="{y_bot + 24}" font-size="14" font-weight="600" fill="#475569" text-anchor="middle">{v}</text>'
        for v in range(1, 10)
    )
    # Deterministic y positions inside each risk-flag band so points spread cleanly
    pts_no_flag = "".join(
        f'<circle cx="{sx(float(r.get("sapis_median") or 1.0)):.1f}" '
        f'cy="{y_top + 46 + ((i * 37) % 156):.1f}" r="4.6" fill="#0284c7" fill-opacity="0.72" stroke="#0369a1" stroke-width="1"/>'
        for i, r in enumerate(pos_no_flag)
    )
    pts_flagged = "".join(
        f'<path d="M{sx(float(r.get("sapis_median") or 1.0)):.1f},{y_mid + 44 + ((i * 29) % 104) - 5.5:.1f} '
        f'l5.5,11 l-11,0 Z" fill="#d97706" fill-opacity="0.9" stroke="#92400e" stroke-width="1"/>'
        for i, r in enumerate(pos_flagged)
    )
    pts_neg = "".join(
        f'<path d="M{gx0 + 24 + (i % 8) * 26 - 4.5:.1f},{y_top + 68 + (i // 8) * 76 - 4.5:.1f} l9,9 m0,-9 l-9,9" stroke="#dc2626" stroke-width="2.2"/>'
        for i, _ in enumerate(neg)
    )
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1520 560" width="1520" height="560" style="font-family:{FONT_SANS};">
  <rect width="1520" height="560" fill="#ffffff"/>
  <text x="760" y="38" font-size="20.5" font-weight="800" fill="#0f172a" text-anchor="middle">전체 프리커서에 대한 SAPIENS 검증 ({len(cohort)}건): 1차 합성 필터 vs. 2차 물리 리스크 플래그 판정 (방안 A)</text>
  <rect x="{x0}" y="{y_top}" width="{x_gate - x0:.1f}" height="{y_mid - y_top:.1f}" fill="#ecfdf5" fill-opacity="0.78"/>
  <rect x="{x0}" y="{y_mid}" width="{x_gate - x0:.1f}" height="{y_bot - y_mid:.1f}" fill="#fef3c7" fill-opacity="0.88"/>
  <rect x="{x_gate:.1f}" y="{y_top}" width="{x1 - x_gate:.1f}" height="{y_bot - y_top:.1f}" fill="#fef2f2" fill-opacity="0.72"/>
  <rect x="{gx0}" y="{y_top}" width="{gx1 - gx0}" height="{y_bot - y_top:.1f}" fill="#fef2f2" fill-opacity="0.85"/>
  {grid_x}
  <line x1="{x_gate:.1f}" y1="{y_top}" x2="{x_gate:.1f}" y2="{y_bot}" stroke="#0f766e" stroke-width="2.4" stroke-dasharray="7,4"/>
  <line x1="{x0}" y1="{y_mid}" x2="{x1}" y2="{y_mid}" stroke="#d97706" stroke-width="2.0" stroke-dasharray="6,4"/>
  <rect x="{x0}" y="{y_top}" width="{x1 - x0}" height="{y_bot - y_top}" fill="none" stroke="#475569" stroke-width="1.8"/>
  <rect x="{gx0}" y="{y_top}" width="{gx1 - gx0}" height="{y_bot - y_top}" fill="none" stroke="#b91c1c" stroke-width="1.8"/>
  {pts_no_flag}{pts_flagged}{pts_neg}
  <text x="{(x0 + x_gate)/2:.1f}" y="110" font-size="15.5" font-weight="800" fill="#065f46" text-anchor="middle">최종 통과 &#183; 리스크 없음 ({n_le4_no}건)</text>
  <text x="{(x0 + x_gate)/2:.1f}" y="{y_mid + 26:.1f}" font-size="14.5" font-weight="800" fill="#92400e" text-anchor="middle">2차 물리 경고 플래그 ({n_le4_fl}건: {_flag_breakdown([r for r in pos_flagged if float(r.get("sapis_median") or 0.0) <= 4.0])})</text>
  <text x="{(x_gate + x1)/2:.1f}" y="110" font-size="15" font-weight="800" fill="#991b1b" text-anchor="middle">1차 합성 필터 기각 (Score &gt; 4.0, {n_gt4}건)</text>
  <text x="{(gx0 + gx1)/2:.1f}" y="110" font-size="15" font-weight="800" fill="#991b1b" text-anchor="middle">1차 합성 필터</text>
  <text x="{(gx0 + gx1)/2:.1f}" y="132" font-size="14.5" font-weight="800" fill="#991b1b" text-anchor="middle">화학&#183;배위 규칙 차단 (40/40)</text>
  <text x="{x0 - 14}" y="{(y_top + y_mid)/2 - 8:.1f}" font-size="14.5" font-weight="800" fill="#065f46" text-anchor="end">리스크 없음</text>
  <text x="{x0 - 14}" y="{(y_top + y_mid)/2 + 12:.1f}" font-size="12.5" fill="#475569" text-anchor="end">(0 Flags)</text>
  <text x="{x0 - 14}" y="{(y_mid + y_bot)/2 - 8:.1f}" font-size="14.5" font-weight="800" fill="#92400e" text-anchor="end">물리 경고</text>
  <text x="{x0 - 14}" y="{(y_mid + y_bot)/2 + 12:.1f}" font-size="12.5" fill="#475569" text-anchor="end">(3/4 합의)</text>
  <text x="{(x0 + x1)/2:.1f}" y="538" font-size="16.5" font-weight="700" fill="#0f172a" text-anchor="middle">1차 합성 필터: SAPIENS Score (오름차순 정렬: 1.0 &#8594; 9.0, 임계선 4.0)</text>
  <text x="{(gx0 + gx1)/2:.1f}" y="504" font-size="14" font-weight="700" fill="#991b1b" text-anchor="middle">대조군 100% 차단</text>
  <text x="30" y="{(y_top + y_bot)/2:.1f}" font-size="16" font-weight="700" fill="#0f172a" transform="rotate(-90 30 {(y_top + y_bot)/2:.1f})" text-anchor="middle">2차 물리 필터 (리스크 플래그 판정)</text>
  <rect x="756" y="138" width="404" height="92" rx="10" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" stroke-width="1.5"/>
  <circle cx="780" cy="160" r="5.5" fill="#0284c7"/><text x="796" y="166" font-size="14" font-weight="700" fill="#0f172a">물리 리스크 없음 ({len(pos_no_flag)}건: BDE&#183;&#916;E&#183;%Vbur 정상)</text>
  <path d="M780,180.5 l5.5,11 l-11,0 Z" fill="#d97706" stroke="#92400e" stroke-width="1"/><text x="796" y="192" font-size="14" font-weight="700" fill="#92400e">물리 리스크 경고 ({len(pos_flagged)}건: {_flag_breakdown(pos_flagged)})</text>
  <path d="M775.5,210.5 l9,9 m0,-9 l-9,9" stroke="#dc2626" stroke-width="2.4"/><text x="796" y="218" font-size="14" font-weight="700" fill="#991b1b">합성 불가 대조군 ({len(neg)}건, 1차 규칙 100% 차단)</text>
</svg>
"""


def _sec04_fig04_cohort() -> List[dict]:
    """267-entry precursor validation cohort (227 precursors + 40 negatives) with merged %V_bur attached."""
    import json
    import sys

    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    from db_explorer_section import build_db_explorer_and_sankey
    from main_report_sections import build_main_report_sections

    _, ctx = build_main_report_sections()
    build_db_explorer_and_sankey(ctx)
    vbur = {}
    for rec in ctx["db_explorer_records"]:
        if rec.get("vbur") is None:
            continue
        for key in [rec.get("id")] + list(rec.get("secondary_ids") or []):
            vbur[key] = float(rec["vbur"])
    zen = json.load(open(mlip.data_path("zenodo_external_validation.json"), encoding="utf-8"))
    zen12 = zen.get("curated_12_sevenn_expansion") or []
    if isinstance(zen12, dict):
        zen12 = zen12.get("records") or []
    for zrec in zen12:
        if isinstance(zrec, dict) and zrec.get("vbur_d2_percent") is not None:
            vbur.setdefault(zrec["id"], float(zrec["vbur_d2_percent"]))

    ens = json.load(open(mlip.derived_path("umlip_ensemble_198.json"), encoding="utf-8"))["records"]
    pat = json.load(open(mlip.derived_path("patent_lit_expansion_candidates.json"), encoding="utf-8"))["records"]
    inh_pat = {r["id"] for r in pat if r.get("target_type") == "inhibitor"}
    cohort = []
    for key, rec in ens.items():
        if key.startswith("INH") or key in inh_pat:
            continue
        is_neg = key.startswith("NEG-")
        cohort.append({
            "id": key,
            "kind": "neg" if is_neg else ("flag" if rec.get("phys_risk_flags") else "ok"),
            "phys_risk_flags": list(rec.get("phys_risk_flags") or []),
            "score": float(rec.get("sapis_median") or 1.0),
            "bde": float(rec["bde_min_median_kcal_mol"]),
            "dim": None if rec.get("de_dimer_median_kcal_mol") is None else float(rec["de_dimer_median_kcal_mol"]),
            "vbur": vbur.get(key),
        })
    return cohort


def build_sec04_fig04_svg() -> str:
    """Section 4 Fig 4: 2x2 decision-space panels for 227 precursors + 40 negatives on one shared x-axis.

    x is always the 1st synthetic filter (SAPIENS Score, gate 4.0). y is, in turn, the 2nd physical
    filter verdict (risk-flag band), BDE_min, %V_bur and Delta E_dimer.
    """
    cohort = _sec04_fig04_cohort()
    pos = [r for r in cohort if r["kind"] != "neg"]
    neg = [r for r in cohort if r["kind"] == "neg"]
    n_pass = sum(1 for r in pos if r["score"] <= 4.0)

    pw, ph = 600.0, 320.0
    origins = {"tl": (120.0, 128.0), "tr": (860.0, 128.0), "bl": (120.0, 610.0), "br": (860.0, 610.0)}
    x_lo, x_hi = 0.8, 9.2

    def sx(ox: float, val: float) -> float:
        return ox + (min(x_hi, max(x_lo, val)) - x_lo) / (x_hi - x_lo) * pw

    def marker(kind: str, cx: float, cy: float) -> str:
        return f'<use href="#m{kind}" x="{cx:.1f}" y="{cy:.1f}"/>'

    marker_defs = (
        '<defs>'
        '<path id="mneg" d="M-4.2,-4.2 l8.4,8.4 m0,-8.4 l-8.4,8.4" stroke="#dc2626" stroke-width="2.1"/>'
        '<path id="mflag" d="M0,-5.5 l5.5,10 l-11,0 Z" fill="#d97706" fill-opacity="0.92" stroke="#92400e" stroke-width="1"/>'
        '<circle id="mok" r="4.2" fill="#0284c7" fill-opacity="0.55" stroke="#0369a1" stroke-width="0.8"/>'
        '</defs>'
    )

    def frame(ox: float, oy: float, title: str, ylabel: str, reject_label_top: bool = True) -> str:
        gate = sx(ox, 4.0)
        rej_y = oy + 20 if reject_label_top else oy + ph - 10
        grid = "".join(
            f'<line x1="{sx(ox, v):.1f}" y1="{oy}" x2="{sx(ox, v):.1f}" y2="{oy + ph}" stroke="#e2e8f0" stroke-width="1"/>'
            f'<text x="{sx(ox, v):.1f}" y="{oy + ph + 20}" font-size="13" font-weight="600" fill="#475569" text-anchor="middle">{v}</text>'
            for v in range(1, 10)
        )
        return (
            f'<rect x="{gate:.1f}" y="{oy}" width="{ox + pw - gate:.1f}" height="{ph}" fill="#fef2f2" fill-opacity="0.75"/>'
            f'{grid}'
            f'<line x1="{gate:.1f}" y1="{oy}" x2="{gate:.1f}" y2="{oy + ph}" stroke="#0f766e" stroke-width="2.2" stroke-dasharray="7,4"/>'
            f'<text x="{(gate + ox + pw) / 2:.1f}" y="{rej_y}" font-size="13.5" font-weight="800" fill="#991b1b" text-anchor="middle">1차 기각 (Score &gt; 4.0)</text>'
            f'<text x="{ox + pw / 2:.1f}" y="{oy - 14}" font-size="16.5" font-weight="800" fill="#0f172a" text-anchor="middle">{title}</text>'
            f'<text x="{ox + pw / 2:.1f}" y="{oy + ph + 44}" font-size="14" font-weight="700" fill="#0f172a" text-anchor="middle">1차 합성 필터: SAPIENS Score (임계 4.0)</text>'
            f'<text x="{ox - 62:.1f}" y="{oy + ph / 2:.1f}" font-size="14" font-weight="700" fill="#0f172a" transform="rotate(-90 {ox - 62:.1f} {oy + ph / 2:.1f})" text-anchor="middle">{ylabel}</text>'
        )

    def border(ox: float, oy: float) -> str:
        return f'<rect x="{ox}" y="{oy}" width="{pw}" height="{ph}" fill="none" stroke="#475569" stroke-width="1.7"/>'

    def continuous(key: str, field: str, title: str, ylabel: str, y_lo: float, y_hi: float, ticks, thr: float, warn_below: bool, warn_label: str, source: str = "uMLIP 중앙값") -> str:
        ox, oy = origins[key]

        def sy(val: float) -> float:
            return oy + ph - (min(y_hi, max(y_lo, val)) - y_lo) / (y_hi - y_lo) * ph

        gate = sx(ox, 4.0)
        y_thr = sy(thr)
        warn_y, warn_h = (y_thr, oy + ph - y_thr) if warn_below else (oy, y_thr - oy)
        ygrid = "".join(
            f'<line x1="{ox}" y1="{sy(v):.1f}" x2="{ox + pw}" y2="{sy(v):.1f}" stroke="#e2e8f0" stroke-width="1"/>'
            f'<text x="{ox - 8}" y="{sy(v) + 4.5:.1f}" font-size="12.5" font-weight="600" fill="#475569" text-anchor="end">{v:g}</text>'
            for v in ticks
        )
        rows = [r for r in cohort if r[field] is not None]
        in_warn = (lambda v: v < thr) if warn_below else (lambda v: v > thr)
        n_wp = sum(1 for r in rows if r["kind"] != "neg" and in_warn(r[field]))
        n_wn = sum(1 for r in rows if r["kind"] == "neg" and in_warn(r[field]))
        clipped = sum(1 for r in rows if not (y_lo <= r[field] <= y_hi))
        pts = "".join(marker(r["kind"], sx(ox, r["score"]), sy(r[field])) for r in sorted(rows, key=lambda r: r["kind"] == "neg"))
        lab_x = (gate + ox + pw) / 2
        lab_y = (y_thr - 16) if warn_below else (y_thr + 26)
        note = f" &#183; 축 범위 밖 {clipped}건은 경계에 표시" if clipped else ""
        miss = len(cohort) - len(rows)
        note += f" &#183; 값 없음 {miss}건" if miss else ""
        return (
            frame(ox, oy, title, ylabel, reject_label_top=warn_below)
            + f'<rect x="{ox}" y="{warn_y:.1f}" width="{gate - ox:.1f}" height="{warn_h:.1f}" fill="#fef3c7" fill-opacity="0.9"/>'
            + ygrid
            + f'<line x1="{ox}" y1="{y_thr:.1f}" x2="{ox + pw}" y2="{y_thr:.1f}" stroke="#d97706" stroke-width="2" stroke-dasharray="6,4"/>'
            + pts
            + f'<rect x="{lab_x - 150:.1f}" y="{lab_y - 15:.1f}" width="300" height="22" rx="5" fill="#ffffff" fill-opacity="0.92" stroke="#d97706" stroke-width="1"/>'
            + f'<text x="{lab_x:.1f}" y="{lab_y:.1f}" font-size="12.5" font-weight="800" fill="#92400e" text-anchor="middle">{warn_label}: 프리커서 {n_wp} &#183; 대조군 {n_wn}</text>'
            + f'<text x="{ox + pw}" y="{oy + ph + 62}" font-size="11.5" fill="#64748b" text-anchor="end">{source}{note}</text>'
            + border(ox, oy)
        )

    # Top-left: 2nd physical filter verdict bands (risk-flag consensus) vs SAPIENS Score
    ox, oy = origins["tl"]
    y_mid = oy + ph * 0.58
    bands = {"ok": (oy + 30.0, y_mid - 12.0), "flag": (y_mid + 12.0, oy + ph - 12.0)}
    counters = {"ok": 0, "flag": 0}
    pts_tl = []
    for r in sorted(cohort, key=lambda r: (r["kind"] == "neg", r["score"])):
        band = "flag" if r["kind"] == "flag" else "ok"
        lo, hi = bands[band]
        i = counters[band]
        counters[band] += 1
        cy = lo + ((i * 37) % max(1, int(hi - lo)))
        pts_tl.append(marker(r["kind"], sx(ox, r["score"]), cy))
    n_ok = sum(1 for r in pos if r["kind"] == "ok")
    n_fl = sum(1 for r in pos if r["kind"] == "flag")
    flag_label = _flag_breakdown([r for r in pos if r["kind"] == "flag"])
    gate = sx(ox, 4.0)
    panel_tl = (
        frame(ox, oy, "① 1차 합성 필터 vs. 2차 물리 필터 판정", "2차 물리 필터 (3/4 합의 플래그)")
        + f'<rect x="{ox}" y="{y_mid:.1f}" width="{gate - ox:.1f}" height="{oy + ph - y_mid:.1f}" fill="#fef3c7" fill-opacity="0.9"/>'
        + f'<line x1="{ox}" y1="{y_mid:.1f}" x2="{ox + pw}" y2="{y_mid:.1f}" stroke="#d97706" stroke-width="2" stroke-dasharray="6,4"/>'
        + f'<text x="{ox - 8}" y="{(oy + y_mid) / 2:.1f}" font-size="12.5" font-weight="800" fill="#065f46" text-anchor="end">리스크</text>'
        + f'<text x="{ox - 8}" y="{(oy + y_mid) / 2 + 15:.1f}" font-size="12.5" font-weight="800" fill="#065f46" text-anchor="end">없음</text>'
        + f'<text x="{ox - 8}" y="{(y_mid + oy + ph) / 2:.1f}" font-size="12.5" font-weight="800" fill="#92400e" text-anchor="end">경고</text>'
        + f'<text x="{ox - 8}" y="{(y_mid + oy + ph) / 2 + 15:.1f}" font-size="12.5" font-weight="800" fill="#92400e" text-anchor="end">플래그</text>'
        + "".join(pts_tl)
        + f'<text x="{ox + pw}" y="{oy + ph + 62}" font-size="11.5" fill="#64748b" text-anchor="end">밴드 내 세로 위치는 겹침 방지용 배치 (값 아님) &#183; 리스크 없음 프리커서 {n_ok} &#183; 경고 {n_fl} ({flag_label})</text>'
        + border(ox, oy)
    )

    panel_tr = continuous("tr", "bde", "② BDE_min (최소 결합 해리 에너지)", "BDE_min (kcal/mol)",
                          -20.0, 220.0, (0, 50, 100, 150, 200), 25.0, True, "열분해 경고 BDE &lt; 25")
    panel_bl = continuous("bl", "vbur", "③ %V_bur (입체 매립 부피)", "%V_bur (%)",
                          0.0, 100.0, (0, 20, 40, 60, 80, 100), 83.5, False, "입체 과밀 %V_bur &gt; 83.5",
                          source="단일 기하 값(SevenNet-0 이완 또는 ETKDG) &#183; 앙상블 %V_bur 플래그 0건")
    panel_br = continuous("br", "dim", "④ &#916;E_dimer (이합체화 에너지)", "&#916;E_dimer (kcal/mol)",
                          -75.0, 25.0, (-75, -50, -25, 0, 25), -25.0, True, "이합체 경고 &#916;E &lt; -25")

    ly = 1046.0
    legend = (
        f'<rect x="220" y="{ly - 24}" width="1080" height="40" rx="9" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.4"/>'
        f'{marker("ok", 250, ly - 4)}<text x="264" y="{ly + 1}" font-size="13.5" font-weight="700" fill="#0f172a">프리커서 · 물리 리스크 없음 ({n_ok})</text>'
        f'{marker("flag", 520, ly - 3)}<text x="534" y="{ly + 1}" font-size="13.5" font-weight="700" fill="#92400e">프리커서 · 물리 경고 플래그 ({n_fl})</text>'
        f'{marker("neg", 800, ly - 4)}<text x="814" y="{ly + 1}" font-size="13.5" font-weight="700" fill="#991b1b">합성 불가 대조군 ({len(neg)}, 화학·배위 규칙으로 전수 차단)</text>'
    )
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1520 1080" width="1520" height="1080" style="font-family:{FONT_SANS};">
  {marker_defs}
  <rect width="1520" height="1080" fill="#ffffff"/>
  <text x="760" y="40" font-size="21" font-weight="800" fill="#0f172a" text-anchor="middle">프리커서({len(pos)}건) + 합성 불가 대조군({len(neg)}건) = {len(cohort)}건: 1차 합성 필터 &#215; 2차 물리 지표 2&#215;2 비교</text>
  <text x="760" y="68" font-size="13.5" fill="#475569" text-anchor="middle">x축은 네 패널 모두 SAPIENS Score(1차 통과 프리커서 {n_pass}/{len(pos)}건). 대조군은 점수가 낮아도 1차 필터의 화학·배위 규칙(gate)으로 차단되므로 점수 위치와 무관하게 기각입니다.</text>
  {panel_tl}{panel_tr}{panel_bl}{panel_br}
  {legend}
</svg>
"""


def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    outputs = [
        ("pres_sec03_fig01_ligand_stats_all.svg", build_sec03_fig01_svg()),
        ("pres_sec03_fig02_br_sascore_selection.svg", build_sec03_fig02_svg()),
        ("pres_sec03_fig03_br_sascore_workflow.svg", build_sec03_fig03_svg()),
        ("pres_sec04_fig01_vanilla_vs_sapis_209.svg", build_sec04_fig01_svg()),
        ("pres_sec04_fig02_track2_physics.svg", build_sec04_fig02_svg()),
        ("pres_sec04_fig03_decision_space_209.svg", build_sec04_fig03_svg()),
        ("pres_sec04_fig04_decision_space_option_b.svg", build_sec04_fig04_svg()),
    ]
    for name, svg in outputs:
        p = os.path.join(OUT_DIR, name)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(svg)
        print(f"Generated {p} ({os.path.getsize(p)} bytes)")


if __name__ == "__main__":
    main()
