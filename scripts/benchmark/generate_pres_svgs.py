"""Generate pure-vector SVG schematics for Presentation Tab Section 1 and Section 2.

Outputs:
    - docs/architecture/pres_sec01_fig01_semiconductor_domain.svg
    - docs/architecture/pres_sec02_fig01_sa_lineage_dropout.svg

Uses RDKit MolDraw2DSVG for exact 2D chemical structures (vertical y-axis aligned)
and crisp vector geometry so text, subscripts, superscripts, and badges can be
updated deterministically without raster pixel patching.
"""

from __future__ import annotations

import math
import os
import re
from typing import Tuple

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

OUT_DIR = os.path.join("docs", "architecture")
FONT_SANS = "'Segoe UI', 'Malgun Gothic', 'Apple SD Gothic Neo', Arial, sans-serif"


def _rdkit_mol_svg_inner(
    smiles: str,
    width: int,
    height: int,
    align_down_ester: bool = False,
    align_para_x: bool = False,
) -> str:
    """Return inner SVG markup (without outer <svg> tag) for a 2D RDKit molecule."""
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    if align_down_ester:
        ring_atoms = list(mol.GetRingInfo().AtomRings()[0])
        target_c = target_sub = None
        for idx in ring_atoms:
            at = mol.GetAtomWithIdx(idx)
            for nb in at.GetNeighbors():
                if nb.GetIdx() not in ring_atoms and nb.GetSymbol() == "O":
                    target_c, target_sub = idx, nb.GetIdx()
                    break
            if target_c is not None:
                break
        if target_c is not None and target_sub is not None:
            pc, ps = conf.GetAtomPosition(target_c), conf.GetAtomPosition(target_sub)
            rot = -math.pi / 2.0 - math.atan2(ps.y - pc.y, ps.x - pc.x)
            ca, sa = math.cos(rot), math.sin(rot)
            for i in range(mol.GetNumAtoms()):
                p = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, (p.x * ca - p.y * sa, p.x * sa + p.y * ca, 0.0))
    elif align_para_x:
        # Align benzene para C-C axis (ring_atoms[0] -> ring_atoms[3]) strictly along +x axis (1, 0)
        ring_atoms = list(mol.GetRingInfo().AtomRings()[0])
        if len(ring_atoms) == 6:
            p0, p3 = conf.GetAtomPosition(ring_atoms[0]), conf.GetAtomPosition(ring_atoms[3])
            rot = -math.atan2(p3.y - p0.y, p3.x - p0.x)
            ca, sa = math.cos(rot), math.sin(rot)
            for i in range(mol.GetNumAtoms()):
                p = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, (p.x * ca - p.y * sa, p.x * sa + p.y * ca, 0.0))

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.0
    opts.baseFontSize = 0.85
    opts.clearBackground = False
    opts.padding = 0.08
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    svg_txt = drawer.GetDrawingText()
    # Strip XML declaration and outer <svg ...>...</svg>
    svg_txt = re.sub(r"<\?xml[^>]*\?>", "", svg_txt)
    m = re.search(r"<svg[^>]*>(.*)</svg>", svg_txt, re.S)
    return m.group(1) if m else svg_txt


def build_sec01_fig01_svg() -> str:
    """Build pure-vector SVG for Section 1: Organic Drug Domain vs Semiconductor Precursor."""
    aspirin_inner = _rdkit_mol_svg_inner("CC(=O)Oc1ccccc1C(=O)O", 216, 166, align_down_ester=True)

    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 760" width="1600" height="760" style="font-family:{FONT_SANS};">
  <defs>
    <clipPath id="clipLeftHdr"><rect x="14" y="14" width="760" height="338" rx="14"/></clipPath>
    <clipPath id="clipRightHdr"><rect x="826" y="14" width="760" height="338" rx="14"/></clipPath>
    <clipPath id="clipC1"><rect x="14" y="408" width="504" height="338" rx="14"/></clipPath>
    <clipPath id="clipC2"><rect x="548" y="408" width="504" height="338" rx="14"/></clipPath>
    <clipPath id="clipC3"><rect x="1082" y="408" width="504" height="338" rx="14"/></clipPath>
    <marker id="arrBlue" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">
      <path d="M0,0 L8,4 L0,8 Z" fill="#1d4ed8"/>
    </marker>
    <marker id="arrGray" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">
      <path d="M0,0 L8,4 L0,8 Z" fill="#64748b"/>
    </marker>
  </defs>

  <rect width="1600" height="760" fill="#ffffff"/>

  <!-- TOP LEFT CARD: Organic Drug Domain -->
  <rect x="14" y="14" width="760" height="338" rx="14" fill="#f8fafc" stroke="#475569" stroke-width="2.2"/>
  <g clip-path="url(#clipLeftHdr)">
    <rect x="14" y="14" width="760" height="58" fill="#475569"/>
  </g>
  <text x="38" y="51" font-size="23" font-weight="700" fill="#ffffff">Organic Drug Domain</text>
  <rect x="614" y="28" width="140" height="30" rx="15" fill="#64748b"/>
  <text x="684" y="48" font-size="14" font-weight="700" fill="#ffffff" text-anchor="middle">Existing SA Target</text>

  <!-- Aspirin 2D Box -->
  <rect x="38" y="92" width="234" height="238" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.4"/>
  <g transform="translate(47, 98)">
    {aspirin_inner}
  </g>
  <text x="155" y="310" font-size="16" font-weight="600" fill="#475569" text-anchor="middle">Covalent Skeleton</text>

  <!-- Left Bullets -->
  <circle cx="296" cy="134" r="4" fill="#2563eb"/>
  <text x="310" y="141" font-size="21" fill="#1e293b">
    <tspan font-weight="700" fill="#0f172a">Covalent Bonding:</tspan> Stable non-metal
  </text>
  <text x="310" y="168" font-size="21" fill="#1e293b">organic frameworks</text>

  <circle cx="296" cy="204" r="4" fill="#2563eb"/>
  <text x="310" y="211" font-size="21" fill="#1e293b">
    <tspan font-weight="700" fill="#0f172a">Massive Public Data:</tspan> 231M molecules
  </text>
  <text x="310" y="238" font-size="21" fill="#1e293b">
    (eMolecules) &amp; ~1M reactions (USPTO)
  </text>

  <circle cx="296" cy="274" r="4" fill="#2563eb"/>
  <text x="310" y="281" font-size="21" fill="#1e293b">
    <tspan font-weight="700" fill="#0f172a">Evaluation Focus:</tspan> 2D covalent
  </text>
  <text x="310" y="308" font-size="21" fill="#1e293b">fragment &amp; organic retrosynthesis</text>

  <!-- VS Badge -->
  <circle cx="800" cy="183" r="24" fill="#0f172a"/>
  <text x="800" y="190" font-size="18" font-weight="800" fill="#ffffff" text-anchor="middle">VS</text>

  <!-- TOP RIGHT CARD: Semiconductor ALD/CVD Precursor -->
  <rect x="826" y="14" width="760" height="338" rx="14" fill="#f0f9ff" stroke="#0284c7" stroke-width="2.2"/>
  <g clip-path="url(#clipRightHdr)">
    <rect x="826" y="14" width="760" height="58" fill="#0284c7"/>
  </g>
  <text x="850" y="51" font-size="23" font-weight="700" fill="#ffffff">Semiconductor ALD/CVD Precursor</text>
  <rect x="1418" y="28" width="144" height="30" rx="15" fill="#38bdf8" fill-opacity="0.35"/>
  <text x="1490" y="48" font-size="14" font-weight="700" fill="#ffffff" text-anchor="middle">SAPIENS Target</text>

  <!-- M-L4 Complex Box -->
  <rect x="850" y="92" width="212" height="238" rx="10" fill="#ffffff" stroke="#bae6fd" stroke-width="1.4"/>
  <line x1="956" y1="184" x2="906" y2="134" stroke="#0284c7" stroke-width="2.4" stroke-dasharray="5,4"/>
  <line x1="956" y1="184" x2="1006" y2="134" stroke="#0284c7" stroke-width="2.4" stroke-dasharray="5,4"/>
  <line x1="956" y1="184" x2="906" y2="234" stroke="#0284c7" stroke-width="2.4" stroke-dasharray="5,4"/>
  <line x1="956" y1="184" x2="1006" y2="234" stroke="#0284c7" stroke-width="2.4" stroke-dasharray="5,4"/>
  <circle cx="956" cy="184" r="24" fill="#0284c7"/>
  <text x="956" y="191" font-size="20" font-weight="800" fill="#ffffff" text-anchor="middle">M</text>
  <g fill="#e0f2fe" stroke="#0284c7" stroke-width="2">
    <circle cx="906" cy="134" r="16"/>
    <circle cx="1006" cy="134" r="16"/>
    <circle cx="906" cy="234" r="16"/>
    <circle cx="1006" cy="234" r="16"/>
  </g>
  <g font-size="16" font-weight="700" fill="#0369a1" text-anchor="middle">
    <text x="906" y="140">L</text>
    <text x="1006" y="140">L</text>
    <text x="906" y="240">L</text>
    <text x="1006" y="240">L</text>
  </g>
  <text x="956" y="286" font-size="16" font-weight="700" fill="#0369a1" text-anchor="middle">Hf, Zr, Ti, Ru, Si</text>
  <text x="956" y="310" font-size="15" font-weight="600" fill="#475569" text-anchor="middle">Metal&#8211;Ligand Complex</text>

  <!-- Right Bullets -->
  <circle cx="1084" cy="134" r="4" fill="#0284c7"/>
  <text x="1098" y="141" font-size="21" fill="#1e293b">
    <tspan font-weight="700" fill="#0f172a">Coordination Bonds:</tspan> Sensitive metal&#8211;ligand
  </text>
  <text x="1098" y="168" font-size="21" fill="#1e293b">complexes</text>

  <circle cx="1084" cy="204" r="4" fill="#0284c7"/>
  <text x="1098" y="211" font-size="21" fill="#1e293b">
    <tspan font-weight="700" fill="#0f172a">Gas-Phase Delivery:</tspan> Must vaporize intact to
  </text>
  <text x="1098" y="238" font-size="21" fill="#1e293b">wafer surface</text>

  <circle cx="1084" cy="274" r="4" fill="#0284c7"/>
  <text x="1098" y="281" font-size="21" fill="#1e293b">
    <tspan font-weight="700" fill="#0f172a">Coupled Criteria:</tspan> Ligand SA + volatility +
  </text>
  <text x="1098" y="308" font-size="21" fill="#1e293b">thermal survival</text>

  <!-- MIDDLE DIVIDER PILL -->
  <line x1="14" y1="380" x2="1586" y2="380" stroke="#cbd5e1" stroke-width="2"/>
  <rect x="466" y="359" width="668" height="42" rx="21" fill="#0f172a"/>
  <text x="800" y="387" font-size="20" font-weight="700" fill="#ffffff" text-anchor="middle">
    3 Essential Criteria for Process-Ready Semiconductor Precursors
  </text>

  <!-- BOTTOM CARD 1: Chemical Synthesizability -->
  <rect x="14" y="408" width="504" height="338" rx="14" fill="#eff6ff" stroke="#1d4ed8" stroke-width="2.2"/>
  <g clip-path="url(#clipC1)">
    <rect x="14" y="408" width="504" height="54" fill="#1d4ed8"/>
  </g>
  <text x="266" y="443" font-size="20" font-weight="700" fill="#ffffff" text-anchor="middle">1. Chemical Synthesizability</text>
  <rect x="38" y="482" width="456" height="148" rx="10" fill="#ffffff" stroke="#bfdbfe" stroke-width="1.2"/>
  <rect x="64" y="522" width="112" height="66" rx="10" fill="#eff6ff" stroke="#2563eb" stroke-width="2"/>
  <text x="120" y="550" font-size="16" font-weight="700" fill="#1e3a8a" text-anchor="middle">Reagent</text>
  <text x="120" y="572" font-size="14" font-weight="600" fill="#1d4ed8" text-anchor="middle">Pro-Ligand</text>
  <text x="195" y="562" font-size="22" font-weight="700" fill="#1d4ed8" text-anchor="middle">+</text>
  <rect x="214" y="522" width="84" height="66" rx="10" fill="#f5f3ff" stroke="#6d28d9" stroke-width="2"/>
  <text x="256" y="562" font-size="18" font-weight="700" fill="#4c1d95" text-anchor="middle">MCl<tspan dy="4" font-size="12">n</tspan></text>
  <line x1="304" y1="555" x2="346" y2="555" stroke="#1d4ed8" stroke-width="2.6" marker-end="url(#arrBlue)"/>
  <rect x="352" y="522" width="114" height="66" rx="10" fill="#1d4ed8"/>
  <text x="409" y="562" font-size="18" font-weight="700" fill="#ffffff" text-anchor="middle">M&#8211;L<tspan dy="4" font-size="12">n</tspan></text>
  <text x="266" y="674" font-size="21" font-weight="700" fill="#0f172a" text-anchor="middle">Accessible Ligands &amp; Complexation</text>
  <text x="266" y="714" font-size="18.5" fill="#475569" text-anchor="middle">Commercial reagents &amp; feasible ligand synthesis</text>

  <!-- BOTTOM CARD 2: Monomer Volatility -->
  <rect x="548" y="408" width="504" height="338" rx="14" fill="#f0fdfa" stroke="#0d9488" stroke-width="2.2"/>
  <g clip-path="url(#clipC2)">
    <rect x="548" y="408" width="504" height="54" fill="#0f766e"/>
  </g>
  <text x="800" y="443" font-size="20" font-weight="700" fill="#ffffff" text-anchor="middle">2. Monomer Volatility</text>
  <rect x="572" y="482" width="456" height="148" rx="10" fill="#ffffff" stroke="#99f6e4" stroke-width="1.2"/>
  <circle cx="670" cy="548" r="46" fill="#ccfbf1" fill-opacity="0.45" stroke="#0d9488" stroke-width="2.4" stroke-dasharray="5,4"/>
  <circle cx="670" cy="548" r="24" fill="#0f766e"/>
  <text x="670" y="555" font-size="18" font-weight="800" fill="#ffffff" text-anchor="middle">M</text>
  <text x="670" y="616" font-size="15" font-weight="700" fill="#0f766e" text-anchor="middle">%V<tspan dy="3" font-size="11">bur</tspan><tspan dy="-3"> Shield</tspan></text>
  <line x1="726" y1="548" x2="836" y2="548" stroke="#94a3b8" stroke-width="2.4" stroke-dasharray="5,4" marker-end="url(#arrGray)"/>
  <circle cx="782" cy="548" r="18" fill="#ffffff" stroke="#dc2626" stroke-width="2.8"/>
  <line x1="770" y1="536" x2="794" y2="560" stroke="#dc2626" stroke-width="2.8"/>
  <rect x="844" y="514" width="154" height="68" rx="10" fill="#f1f5f9" stroke="#cbd5e1" stroke-width="1.8" stroke-dasharray="5,4"/>
  <text x="921" y="544" font-size="16" font-weight="700" fill="#475569" text-anchor="middle">Dimer / Solid</text>
  <text x="921" y="566" font-size="14" font-weight="600" fill="#64748b" text-anchor="middle">Vapor Loss</text>
  <text x="800" y="674" font-size="21" font-weight="700" fill="#0f172a" text-anchor="middle">Steric Shielding Against Aggregation</text>
  <text x="800" y="714" font-size="18.5" fill="#475569" text-anchor="middle">Prevents dimerization &amp; preserves vapor pressure</text>

  <!-- BOTTOM CARD 3: Thermal Stability -->
  <rect x="1082" y="408" width="504" height="338" rx="14" fill="#fffbeb" stroke="#d97706" stroke-width="2.2"/>
  <g clip-path="url(#clipC3)">
    <rect x="1082" y="408" width="504" height="54" fill="#d97706"/>
  </g>
  <text x="1334" y="443" font-size="20" font-weight="700" fill="#ffffff" text-anchor="middle">3. Thermal Stability</text>
  <rect x="1106" y="482" width="456" height="148" rx="10" fill="#ffffff" stroke="#fde68a" stroke-width="1.2"/>
  <!-- Safe Window Bar -->
  <rect x="1138" y="538" width="392" height="32" rx="16" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <rect x="1220" y="538" width="170" height="32" fill="#bbf7d0" stroke="#16a34a" stroke-width="1.5"/>
  <rect x="1390" y="538" width="140" height="32" rx="16" fill="#fee2e2" stroke="#dc2626" stroke-width="1.5"/>
  <line x1="1220" y1="522" x2="1220" y2="578" stroke="#1d4ed8" stroke-width="2.8"/>
  <line x1="1390" y1="522" x2="1390" y2="578" stroke="#b91c1c" stroke-width="2.8"/>
  <text x="1220" y="512" font-size="20" font-weight="700" fill="#1d4ed8" text-anchor="middle">T<tspan dy="4" font-size="14">vap</tspan></text>
  <text x="1390" y="512" font-size="20" font-weight="700" fill="#b91c1c" text-anchor="middle">T<tspan dy="4" font-size="14">dec</tspan></text>
  <text x="1305" y="559" font-size="15" font-weight="700" fill="#15803d" text-anchor="middle">Safe Window</text>
  <text x="1458" y="559" font-size="15" font-weight="700" fill="#b91c1c" text-anchor="middle">Decomp.</text>
  <text x="1334" y="608" font-size="16" font-weight="700" fill="#7c2d12" text-anchor="middle">
    High BDE<tspan dy="3" font-size="12">min</tspan><tspan dy="-3"> &#8594; No Premature Decay</tspan>
  </text>
  <text x="1334" y="674" font-size="21" font-weight="700" fill="#0f172a" text-anchor="middle">No Premature Decomposition</text>
  <text x="1334" y="714" font-size="18.5" fill="#475569" text-anchor="middle">Survives storage &amp; delivery prior to wafer reaction</text>
</svg>
"""


def build_sec02_fig01_svg() -> str:
    """Build pure-vector SVG for Section 2: 1G-4G SA Model Lineage & Drop-out Mechanisms."""
    mol_1g = _rdkit_mol_svg_inner("CC(=O)Nc1ccc(O)cc1", 156, 126, align_para_x=True)

    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 834" width="1600" height="834" style="font-family:{FONT_SANS};">
  <defs>
    <clipPath id="g1Top"><rect x="14" y="14" width="376" height="404" rx="14"/></clipPath>
    <clipPath id="g2Top"><rect x="414" y="14" width="376" height="404" rx="14"/></clipPath>
    <clipPath id="g3Top"><rect x="814" y="14" width="376" height="404" rx="14"/></clipPath>
    <clipPath id="g4Top"><rect x="1214" y="14" width="376" height="404" rx="14"/></clipPath>
    <marker id="arrDownRed" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">
      <path d="M0,0 L8,4 L0,8 Z" fill="#dc2626"/>
    </marker>
    <marker id="arrRightSlate" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">
      <path d="M0,0 L8,4 L0,8 Z" fill="#94a3b8"/>
    </marker>
    <marker id="arrPurple" markerWidth="7" markerHeight="7" refX="6" refY="3.5" orient="auto">
      <path d="M0,0 L7,3.5 L0,7 Z" fill="#7c3aed"/>
    </marker>
    <marker id="arrOrange" markerWidth="7" markerHeight="7" refX="6" refY="3.5" orient="auto">
      <path d="M0,0 L7,3.5 L0,7 Z" fill="#ea580c"/>
    </marker>
  </defs>

  <rect width="1600" height="834" fill="#ffffff"/>

  <!-- Inter-generation connectors (top & down arrows) -->
  <polygon points="395,198 408,208 395,218" fill="#94a3b8"/>
  <polygon points="795,198 808,208 795,218" fill="#94a3b8"/>
  <polygon points="1195,198 1208,208 1195,218" fill="#94a3b8"/>
  <line x1="202" y1="418" x2="202" y2="446" stroke="#dc2626" stroke-width="2.4" marker-end="url(#arrDownRed)"/>
  <line x1="602" y1="418" x2="602" y2="446" stroke="#dc2626" stroke-width="2.4" marker-end="url(#arrDownRed)"/>
  <line x1="1002" y1="418" x2="1002" y2="446" stroke="#ea580c" stroke-width="2.4" marker-end="url(#arrDownRed)"/>
  <line x1="1402" y1="418" x2="1402" y2="446" stroke="#dc2626" stroke-width="2.4" marker-end="url(#arrDownRed)"/>

  <!-- ==================== COLUMN 1: 1G ==================== -->
  <rect x="14" y="14" width="376" height="404" rx="14" fill="#eff6ff" stroke="#1d4ed8" stroke-width="2.2"/>
  <g clip-path="url(#g1Top)"><rect x="14" y="14" width="376" height="58" fill="#1d4ed8"/></g>
  <text x="202" y="51" font-size="24" font-weight="700" fill="#ffffff" text-anchor="middle">1G: Fragment Stats</text>
  <text x="202" y="103" font-size="18" font-weight="700" fill="#0f172a" text-anchor="middle">SAScore &#183; SYBA</text>

  <rect x="34" y="128" width="336" height="222" rx="10" fill="#ffffff" stroke="#bfdbfe" stroke-width="1.2"/>
  <!-- Fragment highlight boxes over horizontally aligned acetaminophen (Amide left, Phenol right) -->
  <rect x="40" y="168" width="56" height="70" rx="10" fill="#fef3c7" fill-opacity="0.45" stroke="#d97706" stroke-width="1.8" stroke-dasharray="4,3"/>
  <rect x="102" y="182" width="84" height="54" rx="10" fill="#dbeafe" fill-opacity="0.45" stroke="#2563eb" stroke-width="1.8" stroke-dasharray="4,3"/>
  <g transform="translate(38, 144)">{mol_1g}</g>
  <text x="68" y="264" font-size="13.5" font-weight="700" fill="#b45309" text-anchor="middle">Amide</text>
  <text x="144" y="264" font-size="13.5" font-weight="700" fill="#1d4ed8" text-anchor="middle">Phenol</text>
  <line x1="198" y1="208" x2="226" y2="208" stroke="#1d4ed8" stroke-width="2.4" marker-end="url(#arrRightSlate)"/>
  <!-- Freq/Odds Bar Chart -->
  <line x1="240" y1="274" x2="348" y2="274" stroke="#334155" stroke-width="2"/>
  <line x1="240" y1="274" x2="240" y2="160" stroke="#334155" stroke-width="2"/>
  <rect x="252" y="218" width="18" height="56" rx="2" fill="#3b82f6"/>
  <rect x="278" y="172" width="18" height="102" rx="2" fill="#1d4ed8"/>
  <rect x="304" y="242" width="18" height="32" rx="2" fill="#60a5fa"/>
  <rect x="330" y="196" width="18" height="78" rx="2" fill="#2563eb"/>
  <text x="116" y="308" font-size="17.5" font-weight="700" fill="#0f172a" text-anchor="middle">Fragments</text>
  <text x="294" y="308" font-size="17.5" font-weight="700" fill="#0f172a" text-anchor="middle">Freq / Odds</text>
  <text x="202" y="392" font-size="19" font-weight="700" fill="#0f172a" text-anchor="middle">Static Organic Dict Lookup</text>

  <!-- 1G Bottom Card -->
  <rect x="14" y="452" width="376" height="368" rx="14" fill="#fff5f5" stroke="#dc2626" stroke-width="2"/>
  <rect x="34" y="472" width="336" height="46" rx="23" fill="#b91c1c"/>
  <text x="202" y="502" font-size="21" font-weight="700" fill="#ffffff" text-anchor="middle">&#9888; Unseen M&#8211;L (OOV)</text>
  <rect x="34" y="534" width="336" height="168" rx="10" fill="#ffffff" stroke="#fecaca" stroke-width="1.2"/>
  <rect x="64" y="562" width="76" height="30" rx="15" fill="#fee2e2" stroke="#dc2626" stroke-width="1.5"/>
  <text x="102" y="582" font-size="14" font-weight="700" fill="#b91c1c" text-anchor="middle">OOV ?</text>
  <circle cx="62" cy="634" r="20" fill="#dbeafe" stroke="#1d4ed8" stroke-width="2.2"/>
  <text x="62" y="641" font-size="17" font-weight="800" fill="#1e3a8a" text-anchor="middle">M</text>
  <line x1="84" y1="634" x2="124" y2="634" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="4,3"/>
  <polygon points="146,612 166,623 166,645 146,656 126,645 126,623" fill="#f1f5f9" stroke="#475569" stroke-width="2"/>
  <text x="146" y="640" font-size="16" font-weight="700" fill="#0f172a" text-anchor="middle">L</text>
  <line x1="172" y1="634" x2="210" y2="634" stroke="#dc2626" stroke-width="2.2" marker-end="url(#arrDownRed)"/>
  <rect x="216" y="598" width="134" height="72" rx="10" fill="#fef2f2" stroke="#dc2626" stroke-width="2"/>
  <text x="283" y="630" font-size="20" font-weight="800" fill="#b91c1c" text-anchor="middle">REJECT</text>
  <text x="283" y="655" font-size="15" font-weight="700" fill="#991b1b" text-anchor="middle">False Negative</text>
  <text x="202" y="748" font-size="20" font-weight="700" fill="#991b1b" text-anchor="middle">M&#8211;L Absent in Organic Dict</text>
  <text x="202" y="786" font-size="16.5" font-weight="600" fill="#475569" text-anchor="middle">SAScore Rejects &#183; SYBA Penalizes Cp</text>

  <!-- ==================== COLUMN 2: 2G ==================== -->
  <rect x="414" y="14" width="376" height="404" rx="14" fill="#f5f3ff" stroke="#7c3aed" stroke-width="2.2"/>
  <g clip-path="url(#g2Top)"><rect x="414" y="14" width="376" height="58" fill="#7c3aed"/></g>
  <text x="602" y="51" font-size="24" font-weight="700" fill="#ffffff" text-anchor="middle">2G: Pair Rank &amp; CASP</text>
  <text x="602" y="103" font-size="16.5" font-weight="700" fill="#0f172a" text-anchor="middle">SCScore &#183; RAscore &#183; RetroGNN &#183; MPScore</text>

  <rect x="434" y="128" width="336" height="222" rx="10" fill="#ffffff" stroke="#ddd6fe" stroke-width="1.2"/>
  <line x1="600" y1="146" x2="600" y2="328" stroke="#cbd5e1" stroke-width="1.5" stroke-dasharray="4,4"/>
  <!-- Left: Pair Rank -->
  <rect x="454" y="156" width="34" height="34" rx="6" fill="#ede9fe" stroke="#7c3aed" stroke-width="2"/>
  <text x="471" y="179" font-size="16" font-weight="700" fill="#5b21b6" text-anchor="middle">R</text>
  <line x1="494" y1="173" x2="532" y2="173" stroke="#7c3aed" stroke-width="2.2" marker-end="url(#arrPurple)"/>
  <rect x="538" y="156" width="34" height="34" rx="6" fill="#ede9fe" stroke="#7c3aed" stroke-width="2"/>
  <text x="555" y="179" font-size="16" font-weight="700" fill="#5b21b6" text-anchor="middle">P</text>
  <rect x="454" y="242" width="38" height="22" rx="3" fill="#c4b5fd"/>
  <text x="513" y="258" font-size="19" font-weight="800" fill="#5b21b6" text-anchor="middle">&lt;</text>
  <rect x="534" y="218" width="38" height="46" rx="3" fill="#7c3aed"/>
  <text x="514" y="308" font-size="17.5" font-weight="700" fill="#0f172a" text-anchor="middle">Pair Rank</text>
  <!-- Right: CASP Tree -->
  <line x1="664" y1="172" x2="632" y2="212" stroke="#6d28d9" stroke-width="2"/>
  <line x1="664" y1="172" x2="696" y2="212" stroke="#6d28d9" stroke-width="2"/>
  <line x1="632" y1="212" x2="618" y2="254" stroke="#6d28d9" stroke-width="2"/>
  <line x1="632" y1="212" x2="646" y2="254" stroke="#6d28d9" stroke-width="2"/>
  <line x1="696" y1="212" x2="682" y2="254" stroke="#6d28d9" stroke-width="2"/>
  <line x1="696" y1="212" x2="710" y2="254" stroke="#6d28d9" stroke-width="2"/>
  <circle cx="664" cy="172" r="10" fill="#6d28d9"/>
  <circle cx="632" cy="212" r="8" fill="#6d28d9"/>
  <circle cx="696" cy="212" r="8" fill="#6d28d9"/>
  <g fill="#f5f3ff" stroke="#6d28d9" stroke-width="2">
    <circle cx="618" cy="254" r="6"/><circle cx="646" cy="254" r="6"/>
    <circle cx="682" cy="254" r="6"/><circle cx="710" cy="254" r="6"/>
  </g>
  <rect x="718" y="198" width="44" height="32" rx="8" fill="#6d28d9"/>
  <text x="740" y="220" font-size="15" font-weight="700" fill="#ffffff" text-anchor="middle">ML</text>
  <text x="684" y="308" font-size="17.5" font-weight="700" fill="#0f172a" text-anchor="middle">CASP Tree</text>
  <text x="602" y="392" font-size="19" font-weight="700" fill="#0f172a" text-anchor="middle">Complexity Rank &amp; Surrogate</text>

  <!-- 2G Bottom Card -->
  <rect x="414" y="452" width="376" height="368" rx="14" fill="#fff5f5" stroke="#dc2626" stroke-width="2"/>
  <rect x="434" y="472" width="336" height="46" rx="23" fill="#b91c1c"/>
  <text x="602" y="502" font-size="21" font-weight="700" fill="#ffffff" text-anchor="middle">&#9888; Physics-Blind FP</text>
  <rect x="434" y="534" width="336" height="168" rx="10" fill="#ffffff" stroke="#fecaca" stroke-width="1.2"/>
  <rect x="450" y="588" width="112" height="62" rx="10" fill="#fef3c7" stroke="#d97706" stroke-width="2"/>
  <text x="506" y="614" font-size="15" font-weight="700" fill="#92400e" text-anchor="middle">TiEt<tspan dy="2" font-size="11">4</tspan><tspan dy="-2">/ZrMe</tspan><tspan dy="2" font-size="11">4</tspan></text>
  <text x="506" y="638" font-size="14" font-weight="700" fill="#b45309" text-anchor="middle">Unstable</text>
  <line x1="566" y1="619" x2="594" y2="619" stroke="#dc2626" stroke-width="2.2" marker-end="url(#arrDownRed)"/>
  <rect x="600" y="584" width="154" height="70" rx="10" fill="#f0fdfa" stroke="#0d9488" stroke-width="2" stroke-dasharray="5,3"/>
  <text x="677" y="614" font-size="17" font-weight="800" fill="#0f766e" text-anchor="middle">False Positive</text>
  <text x="677" y="639" font-size="14" font-weight="700" fill="#b91c1c" text-anchor="middle">No BDE Physics</text>
  <text x="602" y="748" font-size="20" font-weight="700" fill="#991b1b" text-anchor="middle">No Bond-Energy Physics</text>
  <text x="602" y="786" font-size="16.5" font-weight="600" fill="#475569" text-anchor="middle">Passes Unstable Alkyl Precursors</text>

  <!-- ==================== COLUMN 3: 3G ==================== -->
  <rect x="814" y="14" width="376" height="404" rx="14" fill="#f0fdfa" stroke="#0f766e" stroke-width="2.2"/>
  <g clip-path="url(#g3Top)"><rect x="814" y="14" width="376" height="58" fill="#0f766e"/></g>
  <text x="1002" y="51" font-size="24" font-weight="700" fill="#ffffff" text-anchor="middle">3G: GNN / Seq &amp; B/R</text>
  <text x="1002" y="103" font-size="16.5" font-weight="700" fill="#0f172a" text-anchor="middle">GASA &#183; DeepSA &#183; DFRscore &#183; BR-SAScore</text>

  <rect x="834" y="128" width="336" height="222" rx="10" fill="#ffffff" stroke="#99f6e4" stroke-width="1.2"/>
  <line x1="992" y1="146" x2="992" y2="328" stroke="#cbd5e1" stroke-width="1.5" stroke-dasharray="4,4"/>
  <!-- Left: GNN -->
  <g stroke="#0f766e" stroke-width="2">
    <line x1="876" y1="196" x2="914" y2="168"/><line x1="914" y1="168" x2="956" y2="196"/>
    <line x1="876" y1="196" x2="916" y2="218"/><line x1="916" y1="218" x2="956" y2="196"/>
    <line x1="876" y1="196" x2="870" y2="244"/><line x1="870" y1="244" x2="928" y2="256"/>
    <line x1="916" y1="218" x2="928" y2="256"/><line x1="956" y1="196" x2="964" y2="244"/>
    <line x1="928" y1="256" x2="964" y2="244"/>
  </g>
  <g fill="#5eead4" stroke="#0f766e" stroke-width="2">
    <circle cx="876" cy="196" r="9"/><circle cx="914" cy="168" r="9"/><circle cx="956" cy="196" r="9"/>
    <circle cx="916" cy="218" r="9"/><circle cx="870" cy="244" r="9"/><circle cx="928" cy="256" r="9"/>
    <circle cx="964" cy="244" r="9"/>
  </g>
  <text x="914" y="308" font-size="17.5" font-weight="700" fill="#0f172a" text-anchor="middle">GNN / Seq</text>

  <!-- Right: Block / Reaction -> B U R -->
  <rect x="1008" y="176" width="68" height="36" rx="8" fill="#ccfbf1" stroke="#0d9488" stroke-width="2"/>
  <text x="1042" y="199" font-size="13.5" font-weight="700" fill="#0f172a" text-anchor="middle">Block</text>
  <rect x="1008" y="226" width="68" height="36" rx="8" fill="#ccfbf1" stroke="#0d9488" stroke-width="2"/>
  <text x="1042" y="249" font-size="13.5" font-weight="700" fill="#0f172a" text-anchor="middle">Reaction</text>
  <path d="M1076,194 Q1092,194 1098,218 M1076,244 Q1092,244 1098,218" fill="none" stroke="#0d9488" stroke-width="2"/>
  <rect x="1098" y="194" width="60" height="50" rx="10" fill="#0f766e"/>
  <text x="1128" y="226" font-size="19" font-weight="800" fill="#ffffff" text-anchor="middle">B&#8746;R</text>
  <text x="1084" y="308" font-size="17.5" font-weight="700" fill="#0f172a" text-anchor="middle">B / R Split</text>
  <text x="1002" y="392" font-size="19" font-weight="700" fill="#0f172a" text-anchor="middle">Graph &amp; Block/Rxn Split</text>

  <!-- 3G Bottom Card -->
  <rect x="814" y="452" width="376" height="368" rx="14" fill="#fff7ed" stroke="#ea580c" stroke-width="2"/>
  <rect x="834" y="472" width="336" height="46" rx="23" fill="#c2410c"/>
  <text x="1002" y="502" font-size="21" font-weight="700" fill="#ffffff" text-anchor="middle">&#9888; Atom-Encoding Loss</text>
  <rect x="834" y="534" width="336" height="168" rx="10" fill="#ffffff" stroke="#fed7aa" stroke-width="1.2"/>
  <circle cx="868" cy="586" r="18" fill="#ccfbf1" stroke="#0f766e" stroke-width="2"/>
  <text x="868" y="592" font-size="16" font-weight="700" fill="#0f766e" text-anchor="middle">Hf</text>
  <circle cx="868" cy="648" r="18" fill="#ccfbf1" stroke="#0f766e" stroke-width="2"/>
  <text x="868" y="654" font-size="16" font-weight="700" fill="#0f766e" text-anchor="middle">Zr</text>
  <line x1="890" y1="586" x2="926" y2="586" stroke="#ea580c" stroke-width="2.2" marker-end="url(#arrOrange)"/>
  <line x1="890" y1="648" x2="926" y2="648" stroke="#ea580c" stroke-width="2.2" marker-end="url(#arrOrange)"/>
  <rect x="932" y="568" width="218" height="36" rx="8" fill="#ffedd5" stroke="#ea580c" stroke-width="1.8"/>
  <text x="1041" y="592" font-size="16" font-weight="700" fill="#7c2d12" text-anchor="middle">GASA: [0, 0, 0, 0]</text>
  <rect x="932" y="630" width="218" height="36" rx="8" fill="#fef2f2" stroke="#dc2626" stroke-width="1.8"/>
  <text x="1041" y="654" font-size="16" font-weight="700" fill="#991b1b" text-anchor="middle">DFR: ELSE | BR: M&#8211;L</text>
  <text x="1002" y="748" font-size="20" font-weight="700" fill="#9a3412" text-anchor="middle">Metals &#8594; Zero-Vec / ELSE</text>
  <text x="1002" y="786" font-size="16.5" font-weight="700" fill="#0f766e" text-anchor="middle">
    <tspan fill="#475569">BR-SA:</tspan> Fixable via Ligand Split
  </text>

  <!-- ==================== COLUMN 4: 4G ==================== -->
  <rect x="1214" y="14" width="376" height="404" rx="14" fill="#fffbeb" stroke="#d97706" stroke-width="2.2"/>
  <g clip-path="url(#g4Top)"><rect x="1214" y="14" width="376" height="58" fill="#d97706"/></g>
  <text x="1402" y="51" font-size="24" font-weight="700" fill="#ffffff" text-anchor="middle">4G: Route Generative</text>
  <text x="1402" y="94" font-size="13.5" font-weight="700" fill="#0f172a" text-anchor="middle">AiZynthFinder &#183; Retro* &#183; SynNet &#183; ChemProjector</text>
  <text x="1402" y="114" font-size="13.5" font-weight="700" fill="#0f172a" text-anchor="middle">SynFormer &#183; SynFlowNet &#183; RxnFlow &#183; BioNeMo ReaSyn</text>

  <rect x="1234" y="128" width="336" height="222" rx="10" fill="#ffffff" stroke="#fde68a" stroke-width="1.2"/>
  <!-- Retrosynthesis Tree -->
  <line x1="1402" y1="168" x2="1340" y2="206" stroke="#b45309" stroke-width="2"/>
  <line x1="1402" y1="168" x2="1464" y2="206" stroke="#b45309" stroke-width="2"/>
  <line x1="1340" y1="226" x2="1282" y2="266" stroke="#b45309" stroke-width="2"/>
  <line x1="1340" y1="226" x2="1360" y2="266" stroke="#b45309" stroke-width="2"/>
  <line x1="1464" y1="226" x2="1444" y2="266" stroke="#b45309" stroke-width="2"/>
  <line x1="1464" y1="226" x2="1522" y2="266" stroke="#b45309" stroke-width="2"/>
  <rect x="1352" y="144" width="100" height="30" rx="15" fill="#b45309"/>
  <text x="1402" y="165" font-size="16" font-weight="700" fill="#ffffff" text-anchor="middle">Target</text>
  <rect x="1302" y="198" width="76" height="26" rx="13" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <text x="1340" y="216" font-size="14" font-weight="700" fill="#92400e" text-anchor="middle">Rule 1</text>
  <rect x="1426" y="198" width="76" height="26" rx="13" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <text x="1464" y="216" font-size="14" font-weight="700" fill="#92400e" text-anchor="middle">Rule 2</text>
  <g fill="#fffbeb" stroke="#d97706" stroke-width="1.8">
    <rect x="1256" y="256" width="52" height="28" rx="6"/>
    <rect x="1334" y="256" width="52" height="28" rx="6"/>
    <rect x="1418" y="256" width="52" height="28" rx="6"/>
    <rect x="1496" y="256" width="52" height="28" rx="6"/>
  </g>
  <g font-size="15" font-weight="700" fill="#92400e" text-anchor="middle">
    <text x="1282" y="275">BB<tspan dy="2" font-size="11">1</tspan></text>
    <text x="1360" y="275">BB<tspan dy="2" font-size="11">2</tspan></text>
    <text x="1444" y="275">BB<tspan dy="2" font-size="11">3</tspan></text>
    <text x="1522" y="275">BB<tspan dy="2" font-size="11">4</tspan></text>
  </g>
  <text x="1402" y="324" font-size="16.5" font-weight="700" fill="#0f172a" text-anchor="middle">Organic Rules &#8594; Building Block</text>
  <text x="1402" y="392" font-size="19" font-weight="700" fill="#0f172a" text-anchor="middle">Template Route Synthesis</text>

  <!-- 4G Bottom Card -->
  <rect x="1214" y="452" width="376" height="368" rx="14" fill="#fff5f5" stroke="#dc2626" stroke-width="2"/>
  <rect x="1234" y="472" width="336" height="46" rx="23" fill="#b91c1c"/>
  <text x="1402" y="502" font-size="21" font-weight="700" fill="#ffffff" text-anchor="middle">&#8856; No Metal Rules</text>
  <rect x="1234" y="534" width="336" height="168" rx="10" fill="#ffffff" stroke="#fecaca" stroke-width="1.2"/>
  <rect x="1250" y="566" width="76" height="40" rx="8" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <text x="1288" y="592" font-size="17" font-weight="700" fill="#92400e" text-anchor="middle">M + L</text>
  <line x1="1330" y1="586" x2="1474" y2="586" stroke="#94a3b8" stroke-width="2" stroke-dasharray="4,3"/>
  <circle cx="1402" cy="586" r="18" fill="#ffffff" stroke="#dc2626" stroke-width="2.4"/>
  <line x1="1390" y1="574" x2="1414" y2="598" stroke="#dc2626" stroke-width="2.4"/>
  <rect x="1480" y="566" width="74" height="40" rx="8" fill="#f1f5f9" stroke="#cbd5e1" stroke-width="1.8" stroke-dasharray="4,3"/>
  <text x="1517" y="592" font-size="17" font-weight="700" fill="#94a3b8" text-anchor="middle">M&#8211;L</text>
  <rect x="1324" y="638" width="156" height="34" rx="17" fill="#fee2e2" stroke="#dc2626" stroke-width="1.8"/>
  <text x="1402" y="661" font-size="16" font-weight="700" fill="#b91c1c" text-anchor="middle">0 Metal Rules</text>
  <text x="1402" y="748" font-size="20" font-weight="700" fill="#991b1b" text-anchor="middle">Organic-Only Templates</text>
  <text x="1402" y="786" font-size="16.5" font-weight="600" fill="#475569" text-anchor="middle">Cannot Form Metal&#8211;Ligand Bonds</text>
</svg>
"""


def main() -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    p1 = os.path.join(OUT_DIR, "pres_sec01_fig01_semiconductor_domain.svg")
    p2 = os.path.join(OUT_DIR, "pres_sec02_fig01_sa_lineage_dropout.svg")
    with open(p1, "w", encoding="utf-8") as fh:
        fh.write(build_sec01_fig01_svg())
    with open(p2, "w", encoding="utf-8") as fh:
        fh.write(build_sec02_fig01_svg())
    print(f"Generated {p1} ({os.path.getsize(p1)} bytes)")
    print(f"Generated {p2} ({os.path.getsize(p2)} bytes)")


if __name__ == "__main__":
    main()
