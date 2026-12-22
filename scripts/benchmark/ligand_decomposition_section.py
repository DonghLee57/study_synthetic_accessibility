#!/usr/bin/env python3
"""Section 18 card 4: thermal decomposition pathways by ligand family (literature summary + DB counts).

Each ligand fragment of the 102 precursors (``fragment_metal_and_ligands``, proligand SMILES) is put into one
ligand family by ordered SMARTS rules (first match wins). For every family the card shows how many precursors
carry it, the median BDE_min of those precursors (active MLIP, unified 160), the decomposition pathways reported
for that ligand class and the design levers, with the source of each statement. BDE_min is the lowest
homolytic or heterolytic cut of the whole molecule, so it does not measure a concerted pathway such as beta-H
elimination; the column is there to show that gap.
"""

from __future__ import annotations

import html
import statistics
from collections import Counter
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem, RDLogger

# (key, label, SMARTS list or a predicate name). Order matters: first match wins.
_FAMILY_RULES: List[Tuple[str, str, List[str]]] = [
    ("carbonyl", "카보닐 (CO)", ["[C-]#[O+]"]),
    ("halide", "할라이드 (F·Cl·Br·I)", ["[F,Cl,Br,I;D0]"]),
    ("diketonate", "β-다이케토네이트 (acac·thd·hfac·mhdk)", ["[OX1]=[#6]-[#6]=[#6]-[OX2]", "[OX2]-[#6]=[#6]-[#6]=[OX1]"]),
    ("amidinate", "아미디네이트·구아니디네이트·트리아제나이드", ["[NX2]=[#6,#7]-[NX3]"]),
    ("alkoxide", "알콕사이드 (OR·아미노알콕사이드)", ["[OX2H1][CX4]"]),
    ("silylamide", "실릴아마이드 (N(SiMe3)2)", ["[#7]([Si])[Si]"]),
    ("dialkylamide", "다이알킬아마이드 (NMe2·NEtMe·NEt2)", ["[N+0;H1]([CX4])[CX4]", "[N+;H0;D2]([CX4])[CX4]"]),
    ("imido", "이미도·1차 아마이드 (NtBu·NHtBu)", ["[N+0;H2][CX4]"]),
    ("adduct", "중성 공여 부가물 (아민·에테르)", ["[N+;H1]", "[N+;H0;D3]", "[N+0;H0;X3]([CX4])([CX4])[CX4]", "[O+]"]),
    ("cp", "Cp류 (Cp·MeCp·EtCp·Cp*·피롤릴)", ["[#6]1=[#6]-[#6]=[#6]-[#6]1", "[c,n]1[c,n][c,n][c,n][c,n]1"]),
    ("neutral_pi", "중성 π 탄화수소 (다이엔·아렌·알켄)", ["@pi_hydrocarbon"]),
    ("methyl", "메틸 (β-H 없음)", ["@methyl"]),
    ("alkyl", "C2 이상 알킬 (β-H 보유)", ["@sat_hydrocarbon"]),
]
OTHER_KEY, OTHER_LABEL = "other", "기타 (oxo·NH2·단원자·기타)"

# Literature summary per family: pathways, design levers, evidence. "src" names the sources; "basis" says how
# the statement is supported ("문헌" = a cited study of that ligand class; "교과서" = general organometallic
# chemistry, Crabtree 2014 / Hartwig 2010; "본 보고서" = this report's own calculation).
_FAMILY_NOTES: Dict[str, Dict[str, str]] = {
    "methyl": {
        "path": "β-H가 없어 β-H 제거가 막혀 있습니다. 남는 경로는 M&ndash;C 균일 해리(CH<sub>3</sub>&middot; 생성), α-H 이동과 메탄 탈리, 이웃 리간드와의 σ-결합 복분해이며 대체로 β-H 제거보다 높은 온도가 필요합니다.",
        "design": "β-H가 없는 알킬(Me, CH<sub>2</sub>tBu, CH<sub>2</sub>SiMe<sub>3</sub>)로 바꾸는 것이 알킬 프리커서 안정화의 기본 수단입니다. 대가는 표면 탄소 잔류입니다.",
        "basis": "교과서",
        "src": "Crabtree 2014 (6판) 7장; Hartwig 2010 10장",
    },
    "alkyl": {
        "path": "β-H 제거: 금속이 β-탄소의 H를 받아 M&ndash;H와 알켄(C<sub>2</sub>H<sub>4</sub>, C<sub>3</sub>H<sub>6</sub>)을 내놓는 4중심 협동 반응으로, 균일 해리보다 장벽이 낮습니다. 빈 배위 자리와 syn-평면 배치가 필요합니다.",
        "design": "에틸·이소프로필을 메틸이나 β-H 없는 알킬로 교체, 배위 포화(킬레이트·부가물)로 빈 자리 차단. GaEt<sub>3</sub>는 β-H 제거 때문에 약 250 &deg;C 이상에서 열 ALD 상한이 생깁니다.",
        "basis": "문헌",
        "src": "GaEt3: 10.1021/jp5116405; 본 보고서 Section 07 GaEt3 CI-NEB",
    },
    "dialkylamide": {
        "path": "N-알킬의 C&ndash;H가 금속으로 이동(β-H 제거·C&ndash;H 활성화)해 금속아지리딘(η<sup>2</sup>-이민) 고리와 이민(CH<sub>2</sub>=NMe)을 만들고, H를 받은 이웃 아마이드가 HNMe<sub>2</sub>로 떠납니다. TDMAT의 기상 분해에서 β-H 제거와 금속고리 형성이 질량 분석으로 확인되었습니다.",
        "design": "Cp 같은 구경꾼 리간드와 섞어 노출된 아마이드 수를 줄이거나(ZAC: CpZr(NMe<sub>2</sub>)<sub>3</sub>), 킬레이트 다이아마이드로 고리를 만듭니다. 아마이드를 NMe<sub>2</sub>에서 NEtMe로 바꾸면 β-H 제거 경로가 생기지만, 열분해 정리본의 Zr·Hf 값에서는 분해 온도가 오히려 25&ndash;40 &deg;C 높습니다(카드 5).",
        "basis": "문헌",
        "src": "Amato-Wierda, Norton, Wierda, MRS Proc. 606, 103 (2000), 10.1557/PROC-606-103; ZAC: 10.1021/acsami.5c11791; 본 보고서 Section 07 CpZr CI-NEB",
    },
    "imido": {
        "path": "M=N 이미도 결합 자체는 강하지만, tBu 같은 3차 알킬의 N&ndash;C 결합이 끊기며 이소부텐이 빠지는 경로가 이미도·아마이드 혼합 프리커서(TBTDET류)의 대표적 분해 경로로 알려져 있습니다.",
        "design": "N-치환기의 β-H 수를 줄이거나 분해 경로가 막의 질소 공급원이 되도록 공정 온도를 맞춥니다.",
        "basis": "교과서",
        "src": "일반 유기금속 화학 (개별 논문 미확인)",
    },
    "alkoxide": {
        "path": "두 경로가 경쟁합니다. (1) O에 붙은 탄소의 H가 금속으로 이동해 케톤·알데하이드가 빠지는 경로(TTIP &rarr; 아세톤), (2) C&ndash;O 절단과 H 이동으로 알켄이 빠지고 M&ndash;OH가 남는 경로(TTIP &rarr; 프로펜, TEOS &rarr; 에틸렌). ReaxFF 계산에서는 β-H 제거 없이 C&ndash;O가 끊기는 경로도 큰 비중을 차지했습니다. OtBu는 O에 붙은 탄소에 H가 없어 (2)가 주 경로입니다.",
        "design": "아미노알콕사이드(dmamp) 같은 킬레이트로 배위를 포화시켜 올리고머화와 빈 자리를 막습니다. 성장 표면의 &ndash;OH가 분해를 촉매하므로 기상 장벽보다 낮은 온도에서 공정 상한이 생깁니다.",
        "basis": "문헌",
        "src": "TTIP: 10.1021/acs.jpca.7b09904; 10.1116/1.4798587; arXiv:2212.11871 (npj Comput. Mater. 11, 296, 2025); 본 보고서 Section 07 TTIP·TEOS CI-NEB",
    },
    "diketonate": {
        "path": "킬레이트라 열안정성이 높고 보통 리간드째(프로톤화된 Hacac·Hhfac) 떠납니다. 고온이나 금속 표면에서는 리간드 골격이 쪼개져(케텐일리덴 등) 막에 탄소가 남고, hfac은 금속 플루오린화물을 남길 수 있습니다.",
        "design": "작은 금속에는 acac, 큰 금속에는 이합체화를 막는 thd처럼 크기를 맞춥니다. hfac은 휘발성을 높이지만 F 오염과 맞바꿉니다.",
        "basis": "문헌",
        "src": "Crane, You, Nuzzo, Girolami, J. Am. Chem. Soc. 122, 3422 (2000); 리간드 설계 리뷰 10.1088/2631-7990/acd88e",
    },
    "amidinate": {
        "path": "(1) 카보다이이미드 탈삽입: RN=C=NR이 빠지고 M&ndash;R(M&ndash;NR<sub>2</sub>)이 남습니다. Cu(I) 구아니디네이트 이합체는 기상 225&ndash;250 &deg;C에서 이 경로로 Cu 금속을 냈습니다. (2) N-iPr 등의 β-H 제거. Cu 구아니디네이트 DFT에서는 두 경로 모두 발열이었고 실험에서는 β-H 제거가 우세했습니다.",
        "design": "중심 탄소와 N을 고리로 묶어 탈삽입을 막고(이미노피롤리디네이트), N-치환기의 β-H를 메틸 등으로 없앱니다.",
        "basis": "문헌",
        "src": "Coyle et al., Inorg. Chim. Acta 357, 1299 (2004); Inorg. Chem. 47, 683 (2008); Inorg. Chem. 52, 910 (2013); 리뷰: Kurek et al., Aust. J. Chem. 67, 989 (2014), 10.1071/CH14172",
    },
    "silylamide": {
        "path": "β-H가 없어 β-H 제거는 막혀 있습니다. 대신 SiMe<sub>3</sub>의 메틸 C&ndash;H가 금속에 활성화되는 고리화 금속화(cyclometalation)와 Si&ndash;N 절단이 알려진 경로입니다.",
        "design": "β-H 없는 부피 큰 아마이드로 단량체를 유지하는 대신 Si 혼입 가능성을 고려합니다.",
        "basis": "교과서",
        "src": "일반 유기금속 화학 (개별 논문 미확인)",
    },
    "cp": {
        "path": "M&ndash;Cp 결합이 강해 Cp는 대개 끝까지 남는 구경꾼 리간드이고, 분해는 함께 붙은 아마이드·알킬 등에서 먼저 일어납니다. Cp가 떨어지려면 H를 받아 CpH로 빠져야 하며, 본 보고서 CpZr 계산에서도 이 경로가 아마이드 β-H 경로보다 높았습니다.",
        "design": "Cp(또는 MeCp·EtCp)를 하나 넣어 표면 노출 리간드 수를 줄이면 ALD 상한 온도가 올라갑니다(ZAC가 TDMAZ보다 높은 온도에서 사용).",
        "basis": "문헌",
        "src": "10.1021/acsami.5c11791; 본 보고서 Section 07 CpZr Channel B",
    },
    "neutral_pi": {
        "path": "다이엔·아렌·알켄은 전하 없는 L형 리간드라 통째로 떨어지는 해리가 가장 쉬운 경로입니다. 떨어진 자리가 비면 이웃 리간드의 분해가 이어집니다.",
        "design": "Ru(0)·Co(0) 프리커서에서 일부러 쉽게 떨어지는 리간드로 씁니다. 너무 약하면 기화 중 분해되므로 킬레이트 다이엔(COD·CHD)으로 결합을 보강합니다.",
        "basis": "교과서",
        "src": "Crabtree 2014 (6판) 4&middot;5장",
    },
    "carbonyl": {
        "path": "CO가 하나씩 해리하는 탈카보닐화가 주 경로입니다(18전자 &rarr; 16전자 중간체). 본 보고서의 W(CO)<sub>6</sub>·Mo(CO)<sub>6</sub> BDE<sub>min</sub>도 CO 하나가 빠지는 절단에서 나옵니다.",
        "design": "π-역결합이 강한 금속일수록 CO가 단단히 붙습니다. CO를 일부 다른 리간드로 바꿔 해리 온도를 조절합니다.",
        "basis": "교과서",
        "src": "Crabtree 2014 (6판) 4장; 본 보고서 uMLIP 앙상블 BDE",
    },
    "halide": {
        "path": "M&ndash;X 결합이 강해 ALD 온도에서 단분자 분해는 드뭅니다. 반응은 공반응물과의 HX 탈리로 일어나고, Si&ndash;Si 골격(HCDS·DCDS)에서는 1,2-Cl·1,2-H 이동으로 실릴렌이 빠지는 경로가 열분해를 정합니다.",
        "design": "탄소 오염이 없는 고온 공정이 가능하지만 HCl 부식과 낮은 휘발성(이합체화)을 감수해야 합니다. Si&ndash;H를 Si&ndash;Cl로 바꾸면 열분해 온도가 올라갑니다.",
        "basis": "본 보고서",
        "src": "본 보고서 Section 07 HCDS·DCDS CI-NEB",
    },
    "adduct": {
        "path": "아민·에테르(THF) 같은 중성 공여체가 루이스 산 중심에서 떨어지는 해리가 가장 쉬운 경로입니다. 부가물은 기화 전후로 공여체를 잃고 원래의 알킬 화합물처럼 행동합니다.",
        "design": "분자 내 킬레이트 공여체(Me<sub>2</sub>N(CH<sub>2</sub>)<sub>n</sub>&ndash;)로 바꾸면 해리 후 재결합이 쉬워집니다.",
        "basis": "교과서",
        "src": "일반 주족 화학 (개별 논문 미확인)",
    },
    OTHER_KEY: {
        "path": "oxo·NH<sub>2</sub>·단원자 리간드와 분류 규칙에 걸리지 않은 리간드입니다. 계열별 일반 경로를 적용하지 않습니다.",
        "design": "&ndash;",
        "basis": "&ndash;",
        "src": "&ndash;",
    },
}

_COMPILED: Optional[List[Tuple[str, str, List[Any]]]] = None


def _compiled_rules() -> List[Tuple[str, str, List[Any]]]:
    global _COMPILED
    if _COMPILED is None:
        _COMPILED = [(k, lbl, [p if p.startswith("@") else Chem.MolFromSmarts(p) for p in pats])
                     for k, lbl, pats in _FAMILY_RULES]
    return _COMPILED


def _hydrocarbon_kind(mol: Chem.Mol) -> Optional[str]:
    """'methyl', 'sat' or 'pi' for a pure hydrocarbon fragment, else None."""
    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if not heavy or any(a.GetAtomicNum() != 6 for a in heavy):
        return None
    if len(heavy) == 1:
        return "methyl"
    unsat = any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds())
    return "pi" if unsat else "sat"


def classify_ligand_fragment(frag_smiles: str) -> str:
    """Ligand family key of one proligand fragment SMILES (``_FAMILY_RULES`` order, else 'other')."""
    RDLogger.DisableLog("rdApp.*")
    try:
        mol = Chem.MolFromSmiles(frag_smiles) or Chem.MolFromSmiles(frag_smiles, sanitize=False)
    finally:
        RDLogger.EnableLog("rdApp.*")
    if mol is None:
        return OTHER_KEY
    mol.UpdatePropertyCache(strict=False)
    kind = _hydrocarbon_kind(mol)
    special = {"@methyl": kind == "methyl", "@sat_hydrocarbon": kind == "sat", "@pi_hydrocarbon": kind == "pi"}
    for key, _, pats in _compiled_rules():
        for p in pats:
            if special[p] if isinstance(p, str) else mol.HasSubstructMatch(p):
                return key
    return OTHER_KEY


def compute_ligand_family_stats(precursors: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Per ligand family: precursors carrying it, ligand instances, median BDE_min, fragments and examples."""
    from ligand_coord_html_section import LIGAND_COMMON_LABELS, fragment_metal_and_ligands

    labels = dict((k, lbl) for k, lbl, _ in _FAMILY_RULES)
    labels[OTHER_KEY] = OTHER_LABEL
    inst: Counter[str] = Counter()
    frag_by_fam: Dict[str, Counter[str]] = {k: Counter() for k in labels}
    precs_by_fam: Dict[str, List[Dict[str, Any]]] = {k: [] for k in labels}
    for r in precursors:
        _, frags, _, _ = fragment_metal_and_ligands(r["smiles"], r["center_atom"])
        fams = set()
        for fs in frags:
            fam = classify_ligand_fragment(fs)
            inst[fam] += 1
            frag_by_fam[fam][fs] += 1
            fams.add(fam)
        for fam in fams:
            precs_by_fam[fam].append(r)

    rows: List[Dict[str, Any]] = []
    for key in [k for k, _, _ in _FAMILY_RULES] + [OTHER_KEY]:
        precs = precs_by_fam[key]
        if not precs:
            continue
        bdes = [float(r["bde_min_kcal_mol"]) for r in precs if r.get("bde_min_kcal_mol") is not None]
        top_frags = [LIGAND_COMMON_LABELS.get(s, s).split(" (")[0] for s, _ in frag_by_fam[key].most_common(4)]
        rows.append({
            "key": key,
            "label": labels[key],
            "n_precursors": len(precs),
            "n_instances": inst[key],
            "bde_median": round(statistics.median(bdes), 1) if bdes else None,
            "n_bde": len(bdes),
            "fragments": top_frags,
            "examples": [r["name"] for r in sorted(precs, key=lambda x: x["name"])[:3]],
            **_FAMILY_NOTES[key],
        })
    rows.sort(key=lambda x: (x["key"] == OTHER_KEY, -x["n_precursors"]))
    return {"rows": rows, "n_precursors": len(precursors), "n_instances": sum(inst.values()),
            "n_other": inst[OTHER_KEY]}


def build_ligand_decomposition_card(precursors: List[Dict[str, Any]], mlip_label: str) -> str:
    """Card 18.4 HTML: ligand-family decomposition pathways with DB counts and sources."""
    st = compute_ligand_family_stats(precursors)
    badge = {"문헌": ("#dcfce7", "#166534"), "교과서": ("#e0f2fe", "#075985"), "본 보고서": ("#ede9fe", "#5b21b6")}
    rows_html = []
    for r in st["rows"]:
        bg, fg = badge.get(r["basis"], ("#f1f5f9", "#475569"))
        bde = f"{r['bde_median']:.1f}" if r["bde_median"] is not None else "&ndash;"
        rows_html.append(f"""
            <tr>
              <td><strong>{html.escape(r['label'])}</strong><br><span style="font-size:0.71rem; color:#64748b;">{html.escape(', '.join(r['fragments']))}</span></td>
              <td style="text-align:center; font-family:'JetBrains Mono';"><strong>{r['n_precursors']}</strong> / {st['n_precursors']}<br><span style="font-size:0.7rem; color:#64748b;">{r['n_instances']}개 결합</span></td>
              <td style="text-align:center; font-family:'JetBrains Mono';">{bde}</td>
              <td style="font-size:0.77rem; line-height:1.5;">{r['path']}</td>
              <td style="font-size:0.77rem; line-height:1.5;">{r['design']}</td>
              <td style="font-size:0.72rem; line-height:1.45;"><span style="display:inline-block; background:{bg}; color:{fg}; border-radius:4px; padding:0 6px; font-weight:700; margin-bottom:2px;">{r['basis']}</span><br>{r['src']}</td>
            </tr>""")
    covered = st["n_instances"] - st["n_other"]
    return f"""
        <!-- Card 18.4: Thermal decomposition pathways by ligand family -->
        <div class="card" id="ligand-decomposition-pathways" style="margin-top:20px; border-top:4px solid #ea580c;">
          <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; margin-bottom:10px;">
            <h3 class="card-title" style="margin-bottom:0;">4. 리간드 계열별 열분해 경로 (문헌 정리)</h3>
            <span class="badge" style="background:#ffedd5; color:#9a3412; font-size:0.78rem;">{len(st['rows']) - 1}개 계열 + 기타 &bull; {covered}/{st['n_instances']} 결합 분류</span>
          </div>
          <p style="font-size:0.88rem; color:#334155; line-height:1.65; margin-bottom:12px;">
            위 통계의 리간드 절편 {st['n_instances']}개를 SMARTS 규칙으로 {len(st['rows']) - 1}개 계열(+기타)로 묶고, 계열마다 유기금속 화학에서 알려진 열분해 경로와 설계 대응을 정리했습니다. 프리커서의 분해는 대개 가장 약한 결합이 끊어지는 것이 아니라 <strong>리간드 종류가 정하는 협동 경로</strong>(β-H 제거, 카보다이이미드 탈삽입, 공여체 해리 등)로 시작합니다.
            BDE<sub>min</sub> 중앙값({html.escape(mlip_label)}, 해당 리간드를 가진 프리커서 기준)은 분자 전체의 최약 결합 절단값이라 이런 협동 경로의 장벽을 재지 못합니다. 예를 들어 다이알킬아마이드나 알킬을 가진 프리커서도 BDE<sub>min</sub>은 높게 나올 수 있으므로, 두 값을 함께 봐야 합니다.
          </p>
          <div class="table-responsive">
            <table class="data-table collapsible-table" style="font-size:0.79rem;">
              <thead>
                <tr>
                  <th>리간드 계열<br><span style="font-weight:400;">(DB 최빈 절편)</span></th>
                  <th style="text-align:center;">포함 프리커서</th>
                  <th style="text-align:center; text-transform:none;">BDE<sub>min</sub> 중앙값<br>(kcal/mol)</th>
                  <th>주요 열분해 경로</th>
                  <th>설계 대응</th>
                  <th>근거</th>
                </tr>
              </thead>
              <tbody>{''.join(rows_html)}
              </tbody>
            </table>
          </div>
          <div style="background:#fff7ed; border:1px solid #fed7aa; border-radius:6px; padding:10px 14px; margin-top:12px; font-size:0.8rem; color:#7c2d12; line-height:1.6;">
            <strong>읽는 법과 한계:</strong> (1) 한 프리커서가 여러 계열을 가지면 각 계열에 모두 셉니다. 계열은 첫 번째로 맞는 규칙 하나로 정하므로, 아미노알콕사이드(dmamp)는 알콕사이드, 킬레이트 다이아민은 다이알킬아마이드로 들어갑니다.
            (2) 근거 표시는 <strong>문헌</strong>(해당 리간드 계열을 다룬 논문), <strong>교과서</strong>(Crabtree, <em>The Organometallic Chemistry of the Transition Metals</em>, 6판, Wiley 2014; Hartwig, <em>Organotransition Metal Chemistry</em>, University Science Books 2010 등 일반 유기금속 화학), <strong>본 보고서</strong>(Section 07 CI-NEB와 uMLIP 앙상블)로 나눕니다. "개별 논문 미확인"으로 표시한 행은 일반 지식에 기댄 것이므로 인용 전에 원문 확인이 필요합니다.
            (3) 킬레이트 리간드 일부가 SMILES에서 한쪽 결합(κ<sup>1</sup>)으로 그려져 있어, β-다이케토네이트·아미디네이트를 가진 프리커서의 BDE<sub>min</sub>은 실제보다 낮게 나올 수 있습니다(구조 수정 예정).
            (4) 경로는 기상 단분자 분해 기준입니다. 실제 공정에서는 성장 표면(&ndash;OH, 금속 표면)이 분해를 촉매해 상한 온도가 더 낮아질 수 있습니다.
          </div>
        </div>"""
