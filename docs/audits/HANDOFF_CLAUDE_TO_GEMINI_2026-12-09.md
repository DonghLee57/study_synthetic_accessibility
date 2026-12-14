# Claude 작업·검토 이력 인수인계서 (2026-12-09)

이 문서는 Claude Code가 이 저장소에서 진행한 **검토 결과, 수정 내역, 진행 중인 작업**을 Gemini(Antigravity)에게 넘기기 위한 안내문입니다. 기준 커밋은 `516a5cf`이고, 그 뒤의 변경은 모두 **미커밋** 상태입니다. 커밋은 사용자가 직접 합니다.

---

## 0. Gemini에게 붙여 넣을 지시문

> 아래 문서 `docs/audits/HANDOFF_CLAUDE_TO_GEMINI_2026-12-09.md`를 끝까지 읽고 현재 상황을 파악해 줘. 작업을 시작하기 전에 지켜야 할 규칙은 이렇다.
>
> 1. **아무것도 커밋하지 마.** 커밋은 사용자가 직접 한다.
> 2. 먼저 `git status`와 `git diff --stat`으로 미커밋 변경을 확인해. 그다음 이 문서 3절의 "파일별 소유" 표와 대조해서, 다른 쪽이 만든 변경을 덮어쓰지 않도록 해.
> 3. `python scripts/benchmark/audit_sapis_consistency.py`를 실행해서 판정 로직 일관성의 현재 상태를 확인해. 결과는 이 문서 2.3절과 비교해.
> 4. 6절의 "주의 사항"을 지켜. 특히 새 지표는 플래그로만 쓰고, 검증 전에는 판정에 넣지 마.
> 5. 파악한 내용을 다음 형식으로 요약해서 보고해. 코드 수정은 그다음에 사용자의 지시를 받고 시작해.
>    - (a) 현재 판정 구조
>    - (b) 남은 불일치
>    - (c) 리간드 재분배 지표의 상태와 남은 결정
>    - (d) 다음에 할 일 후보

---

## 1. 타임라인 요약

| 순서 | 사용자 요청 | Claude가 한 일 | 상태 |
|---|---|---|---|
| 1 | HTML 리포트와 DB 내용 검증 | 전체 교차 검토. 아래 2.1절 | 완료 |
| 2 | 검토 결과 수정 | 데이터 오류, 리포트 수치 불일치, 과장 표현 정정. 2.2절 | 완료, 커밋 `516a5cf`에 포함 |
| 3 | MoCl5가 "합성 불가"로 태깅된 이유 | 기각 원인은 이합체가 아니라 e_coh 페널티(+3.43)였음을 확인 | 완료 |
| 4 | 모든 DB 값이 같은 로직으로 산출되는지 검증 | 판정 로직 5가지가 섞여 있음을 확인. 2.3절 | 완료, 감사 스크립트 추가 |
| 5 | 페널티 설계 논의 | 물리 페널티 판별력 분석 후 "판정과 플래그 분리" 제안. 2.4절 | 사용자가 일부 수정 후 반영함 (`tmc_sa_scorer.py` 미커밋 변경) |
| 6 | 새 지표 제안 | 분해 장벽, 리간드 재분배, 휘발성 등 제안. 2.5절 | 완료 |
| 7 | "리간드 재분배부터" | ΔE_redist 계산 파이프라인 구축과 4-uMLIP 앙상블 계산. 4절 | 계산 완료. π 착물은 모델 한계로 보류. 4.4절 |

---

## 2. 검토 결과와 결정 사항

### 2.1 최초 검토에서 발견한 문제

1. **"TNR 100% (40/40)"는 순환 검증이었습니다.**
   - SAPIS 연속 점수만으로는 음성대조군 40개 중 4개만 기각합니다.
   - 나머지 36개는 `evaluate_coord_chem_gate`(`tmc_sa_scorer.py`)의 SMARTS 규칙이 기각합니다. 이 규칙들은 대조군의 6개 실패 유형에 1:1로 맞춰 작성되었습니다(예: 주석의 "resolves NEG-040").
   - 따라서 LOFMO 비교 "Gate 1.000 vs ML 0.0"은 in-sample 결과이고, 외삽 성능을 보여주지 않습니다.
2. **리포트 수치가 서로 맞지 않았습니다.** 286/304, 342/353/365, 158/169, 209/221 등이 섞여 있었습니다.
3. **DB 데이터 오류**
   - 중복 2쌍: `EXT-ALD-121` = `EXT-ALD-133` (Ga2(NMe2)6), `EXT-ALD-178` = `EXT-ALD-179`
   - ZMA 분자량 307.53이 틀렸고, 실제 값은 295.54입니다.
   - master 205종 중 103종의 SMILES가 null입니다.
   - 화학식 표기가 섞여 있었습니다(`AlMe3`, `tBuSnCl3`).
4. **물리 계산 의심값**
   - `tiered_dimer_reeval_summary.json`의 평균 변화량이 8×10⁹입니다. 원본 값이 덮어써져서 원인을 추적할 수 없습니다.
   - RuCp2의 ΔE_dimer −61.8, Ru(CpEt)(CpMe)의 ΔE_dimer −85.4 kcal/mol은 uMLIP 아티팩트로 보입니다.
   - −TΔS_dimer가 과대평가되어 있습니다. 진동 엔트로피가 빠져 있기 때문입니다.
5. **통계적으로 약한 근거**
   - Zenodo "94.5% 통과"는 양성 데이터만 있어 판별력 검증이 아닙니다.
   - BDE와 T_decomp의 상관은 ρ = 0.27, p = 0.16으로 유의하지 않습니다.
   - CI-NEB는 8개 중 5개만 수렴했고, 실제 TS로 확인된 것은 4개입니다. MAE 4.46은 사후 제외로 얻은 값입니다.

> 정정: 최초 검토에서 지적한 "깨진 `-->` 주석"은 Claude의 텍스트 추출 방식 때문에 생긴 오탐이었습니다. 브라우저에는 보이지 않습니다.

### 2.2 Claude가 수정한 것 (커밋 `516a5cf`에 포함됨)

- **데이터**
  - ZMA 분자량을 295.54로 고쳤습니다. 수정한 곳은 `precursors.json`/`.csv`, `expanded_semiconductor_precursors_master.json`, `build_semiconductor_db.py`입니다.
  - 화학식을 `C3H9Al`, `C4H9Cl3Sn`으로 바꿨습니다. 수정한 곳은 `building_blocks.json`/`.csv`와 `build_semiconductor_db.py`입니다.
- **리포트 수치 통일:** 304 / 353 / +49 / 169 / 35 / 16→26
- **표현 정정**
  - TNR: 점수만으로는 4/40이고, 나머지는 in-sample 게이트가 기각한다고 명시했습니다.
  - LOFMO: "in-sample, 외삽 아님"으로 바꿨습니다.
  - TPR: 중복을 빼면 94/100이고, 인히비터 11/18도 함께 표기했습니다.
  - Zenodo: "양성 전용"이라고 명시했습니다.
  - BDE–T_decomp 상관: ρ = 0.269, p = 0.16 (n.s.)로 적었습니다.
  - NEB: 수렴 5/8, TS 4/8을 공개했습니다.
- **새 파일:** `scripts/benchmark/validity_audit.py`. 리포트 수치를 원본 레코드에서 자동으로 계산합니다.
- **하지 않은 것**
  - Ga 중복 2건을 160종 평가셋에서 실제로 빼지는 않았습니다(공개만 함).
  - 이합체 이상값과 −TΔS 보정은 손대지 않았습니다.

### 2.3 판정 로직 일관성 감사 (`docs/audits/SAPIS_LOGIC_CONSISTENCY_AUDIT.md`)

재현 명령: `python scripts/benchmark/audit_sapis_consistency.py [out.json]` (읽기 전용)

- 앙상블 값 295건은 저장된 입력으로 모두 재현됩니다. 계산 자체는 맞습니다.
- 하지만 **판정 연결이 출처마다 달랐습니다.**
  - DB 탐색기에 보이는 점수는 앙상블 중앙값입니다. 반면 통과·기각은 출처에 따라 SevenNet 점수 + 게이트, SevenNet 단일 점수, 또는 리간드 SA만으로 정해집니다.
  - 그 결과 앙상블 기준 판정과 다른 경우가 260건 중 73건입니다.
- **160종 평가셋 내부도 섞여 있었습니다.**
  - `run_unified_latest_160_analysis.py`는 물리 반영 여부를 캐시에 `ligand_sa` 키가 있는지로 정합니다. 그래서 확장 프리커서 75종 중 72종은 물리 페널티가 빠졌습니다.
  - 인히비터 10종은 기본 점수가 BR-SAScore로 바뀌어 있었습니다.
- **헤드라인 TPR은 판정 로직에 따라 크게 달라집니다.**
  - 현재 저장값(혼합 로직): 95/102
  - 앙상블 일괄 적용: 67/102
  - SevenNet 일괄 적용: 42/102
- **모델 간 척도 차이**
  - e_coh 중앙값이 모델에 따라 최대 약 1 eV/atom 차이 납니다.
  - MACE-MP-0에는 BDE −5750 같은 발산값이 있습니다.

### 2.4 페널티 설계 결정

실제 프리커서·인히비터 255종과 대조군 40종의 앙상블 중앙값으로 AUROC를 계산했습니다. 높을수록 실제 프리커서 쪽이라는 방향입니다.

| 지표 | AUROC | 비고 |
|---|---|---|
| BDE_min | 0.28 | 방향이 반대입니다. ALD 프리커서는 일부러 결합을 약하게 설계합니다 |
| e_coh | 0.35 | C–H 비율을 대신 반영할 뿐이고, 할라이드에 불리하게 치우칩니다 |
| ΔE_dimer | 0.46 | 무작위 수준입니다 |

이 결과를 바탕으로 Claude는 다음을 제안했습니다.

1. **판정:** 합성 판정은 Track 1 리간드 SA ≤ 4.0과 게이트 통과만으로 내립니다.
2. **e_coh:** 완전히 제거합니다.
3. **BDE·이합체:** 4개 모델 중 3개 이상이 합의할 때만 다는 경고 플래그로 내립니다.
4. **게이트 오탐 수정:** d10 금속(Zn, Cd, Hg)과 Cp 계열, Si2H6를 고칩니다.

**사용자가 이 제안을 일부 수정해 반영했습니다(미커밋).** 현재 `tmc_sa_scorer.py`의 상태는 다음과 같습니다.

- `compute_tmc_sa_score`는 `base_sa`만 반환합니다(1~10으로 clip). 물리 인자는 받기만 하고 쓰지 않습니다.
- `homoleptic_tm_sp3` 게이트에서 Zn, Cd, Hg를 제외했고, 고리 탄소(Cp)도 제외했습니다.
- `compute_ensemble_sapis_metrics`를 플래그 방식으로 개편했습니다.
- `element_physics.py`, `tests/`, 템플릿, `index.html`, 앙상블 JSON도 함께 바뀌었습니다.

이 변경을 누가 만들었는지(사용자 또는 Gemini)는 `git diff`로 확인하세요. Claude는 이 파일들을 수정하지 않았습니다.

### 2.5 새 지표 후보 (Claude 제안, 우선순위 순)

1. **최저 열분해 장벽 E_a,min과 1% 분해 온도 T_1%**
   - 계산 방법: 반응 템플릿(β-H, γ-H, 환원적 제거, 1,2-이동)을 자동으로 열거하고 CI-NEB로 장벽을 구합니다.
   - 값싼 대체 지표: "β-H 개수 × 빈 배위 자리"
2. **리간드 재분배 에너지 ΔE_redist:** 계산을 마쳤습니다. 4절을 보세요.
3. **휘발성:** ΔH_sub 대용 지표를 씁니다.

2순위 후보는 ALD 반응성 창, 상온 액체 여부, 불순물 위험, PU 학습입니다.

**새 지표를 넣을 때 지킬 원칙**
- 판정에 넣기 전에 검증합니다.
- 처음에는 플래그로만 씁니다.
- 모든 출처에 같은 코드 경로로 적용합니다.
- 실제 실패 사례로 만든 대조군을 확보합니다.

---

## 3. 파일별 소유 (미커밋 변경)

| 파일 | 변경 주체 | 비고 |
|---|---|---|
| `scripts/benchmark/tmc_sa_scorer.py`, `element_physics.py`, `tests/test_benchmark_reproducibility.py` | 사용자 또는 Gemini | 판정과 플래그를 분리한 구조 반영 |
| `database/benchmark_unified_latest_160.json`, `umlip_ensemble_198.json`, `patent_lit_expansion_candidates.json` | 사용자 또는 Gemini | 재계산 결과 |
| `templates/tab_presentation.html`, `tab_technical.html`, `index.html`, `synthetic_accessibility_report.html`, `docs/architecture/*.png` | 혼합 | 2.2절의 Claude 수정이 일부 포함되어 있습니다 |
| `scripts/benchmark/audit_sapis_consistency.py` | Claude (새 파일) | 읽기 전용 감사 스크립트 |
| `docs/audits/SAPIS_LOGIC_CONSISTENCY_AUDIT.md` | Claude (새 파일) | 2.3절의 근거 문서 |
| `scripts/benchmark/ligand_redistribution.py` | Claude (새 파일) | 재분배 반응식 생성 |
| `scripts/benchmark/run_ligand_redistribution.py` | Claude (새 파일) | 계산 실행과 집계 |
| `scripts/benchmark/hapticity.py` | Claude (새 파일) | Cp η⁵ 구조 생성 |
| `database/external/ligand_redistribution*.json` | Claude (새 파일) | 계산 결과 |
| `docs/audits/HANDOFF_CLAUDE_TO_GEMINI_2026-12-09.md` | Claude (새 파일) | 이 문서 |

> 2.2절의 Claude 수정(`precursors.*`, `building_blocks.*`, `main_report_sections.py`, `neb_html_section.py`, `validity_audit.py` 등)은 사용자가 이미 커밋 `516a5cf`에 포함했습니다. 그래서 위 표는 그 이후의 미커밋 변경만 다룹니다.

---

## 4. 리간드 재분배 에너지 ΔE_redist

### 4.1 정의와 반응식 생성 (`ligand_redistribution.py`)

- **반응식:** N·M(A)ₙₐ(B)ₙᵦ → nₐ·M(A)_N + nᵦ·M(B)_N. 에너지는 이종 착물 1 mol당 값이고, 단위는 kcal/mol입니다. 값이 음수이면 재분배가 일어나기 쉽다는 뜻입니다.
- **맞바꾸는 리간드:** 같은 전하를 가진 X형 리간드끼리만 맞바꿉니다. L형(배위 결합, CO, 그리고 2026-12-09부터 cod 같은 7원 이상 고리 폴리올레핀)은 그대로 둡니다.
- **제외 대상:** 비금속 중심(H, B, C, N, O, F, Si, P, S, Cl, As, Se, Br, Te, I)은 계산하지 않습니다.
- **리간드 동일성:** 표기와 무관하게 골격 키로 판정합니다.
- **통계 혼합항:** −RT ln(N!/∏nᵢ!)을 따로 저장합니다(298 K).
- **적용 결과:** NEG를 제외한 레코드 중 27개 반응에 적용됩니다. Ru(thd)₂(cod)는 cod를 L형으로 다시 분류해 "homoleptic"(적용 불가)이 되었습니다.

### 4.2 계산 프로토콜 (`run_ligand_redistribution.py`)

| 모드 | 실행 환경 | 내용 |
|---|---|---|
| `--mode sevenn` | 기본 python | ETKDGv3 시드 3개(42/7/2026)로 형태를 만들고 SevenNet-0 LBFGS로 이완합니다(fmax 0.04, 150 steps). 가장 낮은 에너지를 고릅니다 |
| `--mode refine` | 기본 python | 미수렴 분자를 저장된 구조에서 이어서 이완합니다(LBFGS 800 + FIRE 600). 68종 모두 수렴했습니다 |
| `--mode hapto` | 기본 python | Cp형 고리(Cp, MeCp, 피롤릴)를 η⁵로 다시 놓은 변이체를 이완합니다. η¹ 원래 구조를 포함해 최저 에너지를 선택합니다 |
| `--mode eval-mace` | `.venv_mace/Scripts/python` | 같은 구조로 MACE-OMol, MACE-MP-0 단일점을 계산합니다 |
| `--mode eval-orb` | `.venv_orb/Scripts/python` | 같은 구조로 ORB-v3-omol 단일점을 계산합니다 |
| `--mode aggregate` | 기본 python | 4개 모델의 ΔE, 중앙값, 편차, 부호 합의를 집계해 `ligand_redistribution.json`에 씁니다 |

**결과 필드**
- `depiction_flags`
  - `cp_eta1_depiction`: hapto 탐색이 끝나면 지워집니다.
  - `acyclic_pi_ligand_eta1`: DMPD처럼 열린 사슬 π 리간드입니다. 아직 보정하지 않았습니다.
  - `neutral_olefin_drawn_as_X`
  - `pi_ligand_detached`: 선택된 구조에서 Cp형 고리가 금속에서 떨어졌습니다(hapticity 0).
  - `pi_ring_slipped`: η²~η⁴로 미끄러진 고리가 있습니다. 4.4절을 보세요.
- `usable_for_scoring`: 플래그가 없고 4개 모델 값이 모두 있을 때 참입니다.
- `sign_consensus`: 4개 모델의 부호가 일치할 때 참입니다.
- `selected_hapticity`: 분자별로 최종 선택된 결합 방식(hapticity)입니다.

`hapticity.py`의 동작은 이렇습니다.
- η¹로 그려진 Cp 고리에서 고리 안의 CH₂ 수소 하나를 결합 탄소로 옮겨, 방향족 음이온 고리로 다시 만듭니다.
- 고리 중심을 R_cov(M) + 0.40 Å 위치에 놓고, 금속을 정면으로 바라보게 배치합니다. 회전각은 다른 원자와의 최소 거리가 가장 커지는 쪽으로 고릅니다.
- 변이체는 "모든 고리 η⁵", "하나 빼고 η⁵", "둘 빼고 η⁵"를 만들되, 고리 수별로 최대 3가지 조합까지 만듭니다. Cp4M에서는 모든 고리가 η⁵일 수 없기 때문입니다.

### 4.3 지금까지의 결과 (Cp η⁵ 보정 전)

대상은 28개 반응이고, 4개 모델 모두 계산했습니다. 68종 모두 수렴했습니다.

- **쓸 수 있는 반응 16개 중 부호가 일치한 7개:** 모두 양수였습니다(재분배되지 않음). GaEt₂Cl +5.9, In(NMe₂)Me₂ +6.8, InClMe₂ +7.7, InMe₂(tBuAMD) +2.2, InMe₂(NtBu…OMe) +12.1, InEtMe₂ +0.4, In(dmamp)₂(OiPr) +0.3
- **네 모델이 모두 음수를 낸 반응은 0개입니다.**
- **모델 간 편차 중앙값은 약 5 kcal/mol입니다.** 그래서 ±3 kcal/mol 안의 부호는 판단할 수 없습니다.
- **Cp가 η¹로 그려진 반응 12개는 편차가 6~57 kcal/mol이라 쓸 수 없었습니다.** 이것을 고치기 위해 hapto 모드를 만들었습니다.
- **판별력 검증은 불가능합니다.** DB에 실제로 재분배가 일어나 실패한 사례가 없기 때문입니다.

### 4.4 Cp η⁵ 보정 결과 (2026-12-09 완료)

- hapto 탐색에서 22개 분자, 78개 변이체가 모두 수렴했습니다. MACE·ORB 단일점과 집계도 다시 실행했습니다.
- **η¹ 표기의 핵심 오류는 수소 위치였습니다.** `[C]1=CC=CC1`처럼 그린 SMILES는 고리에 CH₂가 있고 결합 탄소에는 H가 없어서, 사실상 다른 화학종이었습니다. 수소 위치를 고치자 SevenNet 에너지가 23~116 kcal/mol 내려갔습니다.
- **모델이 η⁵ 구조 자체를 유지하지 못합니다.**
  - SevenNet-0는 η⁵/η⁵ 루테노센에서 출발해도 η⁵/η³로 이완합니다. CpPtMe₃에서는 고리가 떨어집니다.
  - MACE-OMol은 RuCp₂와 CpPtMe₃를 η⁵로 유지합니다. 대신 CpZr(NMe₂)₃를 η²로 미끄러뜨립니다.
  - 테스트 스크립트: `C:\Users\user\AppData\Local\Temp\claude\s\387232356933\scratchpad\mace_eta5_test.py`
  - 즉, 금속에 따라 실패하는 모델이 다릅니다. 그래서 구조를 만드는 방식만으로는 고칠 수 없고, π 착물 반응을 `pi_ring_slipped`로 점수 계산에서 뺐습니다.
- **최종 결과**
  - 적용 반응은 27개(Ru(thd)₂(cod) 제외), 쓸 수 있는 반응은 17개, 그중 4개 모델의 부호가 일치한 반응은 8개입니다. 8개 모두 양수입니다.
  - 쓸 수 있는 반응의 모델 간 편차 중앙값은 4.5 kcal/mol입니다.
  - π 착물 중 남은 것은 CpTi(NMe₂)₃ 하나입니다. 값은 +9.2이고, TiCp₄ 생성물은 η⁵,η⁵,η¹,η¹로 실제 구조와 같습니다.
  - Cp 착물이 빠졌는데 결과는 Cp 보정 전과 거의 같습니다. 남은 반응이 주족 원소(Ga, In, Sn) 착물 위주이기 때문입니다.
  - 네 모델이 모두 음수를 낸 반응은 여전히 0개입니다.
- **백업 파일:** `species_before_refine.json`, `species_before_hapto.json`, `result_before_hapto.json`. 모두 위 scratchpad 폴더에 있습니다.
- **남은 선택지 (사용자 결정 필요)**
  1. π 착물은 모델마다 각자 구조를 이완한 뒤 에너지를 비교합니다(모델별 최적화). 비용은 약 4배입니다. → **실행함, 4.5 참고**
  2. π 착물은 이 지표에서 계속 제외하고, 주족 원소 착물만 플래그로 씁니다.
- **남은 한계**
  - DMPD(열린 사슬 펜타디에닐)는 보정하지 않았습니다.
  - Pt(MeCp)₄처럼 실재하지 않는 동종 생성물이 반응식에 들어갑니다.
  - 큰 분자는 형태를 3개만 시도했습니다.
  - GaMe₂NH₂처럼 실제로는 다량체인 화합물을 단량체로 계산했습니다.
- **권장 사용법:** 판정에는 넣지 말고 경고 플래그로만 씁니다. 조건은 `usable_for_scoring`이 참이고 네 모델 모두 ΔE < 0인 경우입니다.

### 4.5 모델별 최적화 결과 (2026-12-09 완료, 위 선택지 1 실행)

- **대상:** Cp를 포함한 π 착물 반응 10개, 화학종 27개, 시작 구조 70개입니다. 시작 구조는 η¹ 최소 구조와 η⁵ 개수를 n, n−1, n−2로 바꾼 변이체입니다. 네 모델이 각자 이완했고, 화학종마다 수렴한 구조 중 에너지가 가장 낮은 것을 씁니다.
  - 파일: `database/external/ligand_redistribution_permodel_{starts,sevenn,mace_omol,mace_mp,orb}.json`
  - 해당 반응에는 `energy_protocol: "per_model_relaxed"`가 붙고, 이전 단일점 값은 `de_redist_single_point_kcal_mol`에 남깁니다.
- **핵심 결과: η⁵를 유지하는 모델은 OMol 계열 두 개뿐입니다.**
  - MACE-OMol과 ORB-v3-omol은 Ru 메탈로센·피롤릴, CpM(NMe₂)₃(M=Ti, Zr, Hf)를 모두 η⁵로 유지합니다.
  - 동종 생성물 ZrCp₄·HfCp₄는 (η⁵)₃(η¹)로, TiCp₄는 (η⁵)₂(η¹)₂로 나옵니다. 두 모델 모두 실험 결정 구조와 같습니다.
  - SevenNet-0와 MACE-MP-0(MPtrj 결정 데이터로 학습)는 자기 최소 구조에서도 고리를 η²·η³로 미끄러뜨리거나 떼어 냅니다. 그래서 이 두 모델의 π 착물 ΔE는 쓸 수 없습니다.
- **OMol 두 모델의 ΔE (kcal/mol, 중앙값 / 두 모델 차이)**
  - CpTi(NMe₂)₃ +15.8 / 5.5, Cp(NMe₂)₃Zr +14.7 / 2.7, CpHf(NMe₂)₃ +15.1 / 2.7, MeCpHf(NMe₂)₃ +13.2 / 0.7, ZMA +28.2 / 1.5
  - Ru(CpEt)(pyr) +1.3 / 0.9, Ru(CpMe)(pyr) +1.2 / 1.4, Ru(CpEt)(CpMe) +0.9 / 1.1, RuCp(CpCH(Me)NMe₂) −1.3 / 0.2
  - 이전 단일점 값은 −118~+60으로 크게 흔들렸습니다(예: Ru(CpMe)(pyr) −118/−108). 이 값들은 SevenNet 구조를 그대로 쓴 결과물이었습니다.
  - 해석: 4족 CpM(NMe₂)₃는 재분배에 안정합니다. 혼합 Ru 메탈로센은 열적으로 중립(|ΔE| ≤ 1.5)이어서, 혼합 엔트로피(−RT ln 2 ≈ −0.4)까지 더하면 리간드 교환이 일어날 수 있습니다.
- **MeCpPtMe₃는 판단 불가입니다.** 생성물 Pt(MeCp)₄는 실재하지 않는 종이고, 어느 모델도 일관된 hapticity를 내지 못합니다.
- **(OMol 쌍 규칙 도입 전) 기존 집계 규칙에서는 10개 모두 `usable_for_scoring = false`였습니다.** 규칙이 "유효 모델 3개 이상"이기 때문이며, `pi_hapticity_unresolved` 플래그가 붙습니다. 그래서 전체 쓸 수 있는 반응은 16개입니다(CpTi(NMe₂)₃가 빠짐). 부호 일치 8개, 모두 음수 0개는 그대로입니다.
- **OMol 쌍 규칙 채택 (사용자 결정, 2026-12-09)**
  - 조건: 유효 모델이 3개 미만이어도 MACE-OMol과 ORB-v3-omol이 모두 유효하고 두 값의 차이가 6 kcal/mol 이하이면 쓸 수 있다고 봅니다.
  - 코드: `OMOL_MODELS`, `OMOL_PAIR_MAX_GAP_KCAL = 6.0` (`run_ligand_redistribution.py`). 레코드마다 `usability_rule`에 `valid_models_ge3` 또는 `omol_pair`가 기록되고, 해당하지 않으면 `null`입니다.
  - 결과: 쓸 수 있는 반응 16 → 25, 그중 유효 모델 부호 일치 16개, 모두 음수 1개입니다. 사용 불가는 MeCpPtMe₃(`pi_hapticity_unresolved`)와 Ru(CpEt)(DMPD) 두 개입니다.
  - 주의: 이전 집계의 "부호 일치 8개"는 사용 불가인 Ru(CpEt)(DMPD)를 포함한 수였습니다. 사용 가능 반응만 세면 7개입니다.
- **리포트 반영 (2026-12-09):** 기술 탭 Part V Section 10 끝에 Module 9로 들어갔습니다(Module 8 다음).
  - 생성 모듈: `scripts/benchmark/redistribution_html_section.py`. `ligand_redistribution.json`의 값을 읽어 표를 그리며, 하드코딩한 수치는 해석 문단뿐입니다.
  - 연결: `tab_technical.html`의 `<!-- LIGAND_REDISTRIBUTION_TECHNICAL_PLACEHOLDER -->`와 `generate_html.py`의 치환 항목 하나입니다.
  - 해석 기준: ΔG_est = 중앙값 + 혼합항이 +3 kcal/mol보다 크면 "재분배 안정", ±3 안이면 "중립권"입니다.
  - 모두 음수인 1건은 RuCp(CpCH(Me)NMe₂) −1.3입니다. 두 모델만의 합의이고 값도 작으므로, 경고 플래그로만 쓰세요.
  - 주의: `omol_pair` 반응의 `sign_consensus`는 두 모델의 합의입니다. 네 모델 합의보다 약한 근거이므로 `usability_rule`과 함께 보고하세요.
- **재실행 비용:** 6개 작업자 기준 SevenNet·MACE-MP·ORB는 각각 약 10분, MACE-OMol(float64, 4개 작업자)은 가장 오래 걸립니다.

---

## 5. 재현 명령

PowerShell 기준이며, 저장소 루트에서 실행합니다.

```
python scripts/benchmark/audit_sapis_consistency.py
python scripts/benchmark/run_ligand_redistribution.py --mode hapto --workers 6
.venv_mace/Scripts/python scripts/benchmark/run_ligand_redistribution.py --mode eval-mace
.venv_orb/Scripts/python scripts/benchmark/run_ligand_redistribution.py --mode eval-orb
python scripts/benchmark/run_ligand_redistribution.py --mode permodel-prep --eta1-source <hapto 이전 species 백업>
python scripts/benchmark/run_ligand_redistribution.py --mode permodel-relax --model SevenNet-0 --workers 6
.venv_mace/Scripts/python scripts/benchmark/run_ligand_redistribution.py --mode permodel-relax --model MACE-MP-0 --workers 6
.venv_orb/Scripts/python scripts/benchmark/run_ligand_redistribution.py --mode permodel-relax --model ORB-v3-omol --workers 6
.venv_mace/Scripts/python scripts/benchmark/run_ligand_redistribution.py --mode permodel-relax --model MACE-OMol --workers 4
python scripts/benchmark/run_ligand_redistribution.py --mode aggregate
```

- permodel 단계는 이어서 실행할 수 있습니다(완료한 시작 구조는 건너뜀). aggregate는 네 모델 파일이 모두 있는 반응에만 모델별 값을 적용합니다.

- 기본 python에는 rdkit, sevenn, ase가 있습니다. NumPy 2.x 호환 경고가 나오지만 실행에는 지장이 없습니다.
- `.venv_mace`와 `.venv_orb`에는 rdkit이 없습니다. 그래서 단일점 계산 모드만 실행합니다.
- `python -I`를 쓰면 사용자 site-packages가 숨겨져서 rdkit을 찾지 못합니다.

---

## 6. 주의 사항

1. **동시 편집:** Claude와 Gemini가 같은 작업 트리를 씁니다. 같은 파일을 동시에 고치지 말고, 시작하기 전에 `git status`로 확인하세요.
2. **커밋 금지:** 사용자가 직접 커밋합니다.
3. **판정 로직 단일화:** 점수와 판정을 바꿀 때는 모든 출처(160종, 특허 49종, Zenodo 12종, 역충전 74종)에 같은 함수 경로를 적용하세요. 바꾼 뒤에는 `audit_sapis_consistency.py`로 다시 검증하세요.
4. **과장 금지:** in-sample 게이트의 TNR을 외삽 성능처럼 쓰지 마세요. 양성만 있는 데이터의 통과율을 판별력처럼 쓰지 마세요.
5. **새 지표는 플래그부터:** 실측 데이터와의 상관이나 AUROC, 그리고 모델 합의를 확인하기 전에는 기각 사유로 쓰지 마세요.
6. **데이터셋 규모는 계층 코드로 씁니다 (2026-12-10).** R 원본 365 · C 정준 304 · S SMILES 253 · U 3D 앙상블 295 · E 분류 평가 160 · P 특허·문헌 49 · Z Zenodo 254. 정의와 집계는 `scripts/benchmark/dataset_tiers.py` 한 곳에 있고, 요약 탭 표가 여기서 생성됩니다. 리포트를 다시 만든 뒤 `python scripts/benchmark/dataset_tiers.py`로 예전 값(특허 38/28종, 221, 286)이 남았는지 검사하세요.
7. **미해결 항목**
   - 평가셋에서 Ga 중복 2건 제거와 160종 파이프라인 재실행
   - 이합체 이상값 처리, −TΔS 보정
   - master DB의 SMILES null 103건
   - 게이트 규칙을 만들 때 보지 않은 새 음성대조군(실제 실패가 보고된 금속 착물) 확보
