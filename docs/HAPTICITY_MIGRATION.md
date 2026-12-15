# Hapticity 표기 이전 (η¹ σ-결합 → RDKit 배위결합)

## 현재 상태 (2026-12-14, 이전 완료)

- π-리간드 착물(Cp, pyrrolyl, diene, arene, DMPD, TMM, COD, cyclopropenyl)의 SAPIENS SMILES는
  **배위된 원자마다 금속으로 향하는 배위결합(`->`)** 으로 쓴다. 음이온 리간드는 전하를 리간드에 두고
  금속 형식전하로 맞춘다 (예: Mn(EtCp)₂ = EtCp⁻ 두 개가 `->` 5개씩, `[Mn+2]`).
- η는 SMILES에서 계산한다: `element_physics.hapto_groups()` (리간드별 배위 원자 묶음, η = 묶음 크기).
- `database/external/hapticity_annotations.json`(45건; 2026-12-16 EXP_21 Cu(hfac)(vtms) η² 추가)은 **검증 기준값**이다.
  `hapticity_meta.check_hapticity_reference()`가 계산한 η와 비교하고 `test_29`가 불일치 0건을 확인한다.
  일부러 배위결합으로 바꾸지 않은 레코드는 `smiles_form`으로 표시한다.

| 레코드 | `smiles_form` | 이유 |
|---|---|---|
| NEG-010 Cp₂AlH, NEG-040 Cp₂GaH | `sigma` | 주족 수소화물: 실제로 η¹ σ-결합(유동적). 기준값도 η¹ |
| PREC_MET_05 CCTBA | `cluster` | μ-η²:η² 알카인을 Co₂C₂ 사면체 클러스터 결합으로 표기. 이전 대상(고리·디엔·아렌)이 아님 |
| BB_29 LiCp | `sigma` | BR-SAScore 빌딩블록 라이브러리 항목. 바꾸면 BB 조각 사전이 바뀜 |

## SMILES 출처

| 파일 | 바뀐 항목 |
|---|---|
| `database/external/expanded_semiconductor_precursors_master.json` | 23 (PREC 4 + EXT 19) |
| `database/external/curated_target_element_identifiers.json` | 19 |
| `database/external/patent_lit_expansion_candidates.json` + `run_patent_lit_expansion.py` | 5 (`smiles`, `canonical_smiles`) |
| `scripts/benchmark/db_explorer_section.py` `_CURATED_DISPLAY_2D_SMILES` | 12 (`_CP`, `_ETCP`, `_IPRCP`, `_CP_IPR3` 상수 삭제) |

`database/precursors.json`, `precursors.csv`, `scripts/data/build_semiconductor_db.py`는 **η¹ 그대로 둔다**.
Phase-1 기존 점수기 비교(SAScore·SCScore·SYBA·RAscore, test_02~05)가 이 문자열로 매긴 값을 고정해 두었기 때문이다
(ZMA를 배위결합으로 바꾸면 SAScore 4.82→6.73, RAscore 0.92→0.27). DB 탐색기는 PREC 레코드도 expanded master의
SMILES를 쓰므로 SAPIENS 쪽은 모두 배위결합이다. 옛 결과 파일(`benchmark_*.json`, `sevenn_physical_features.json` 등)도 손대지 않았다.
(2026-12-15, dev_sw) 7net-omni feature cache 4개의 π-착물 28건은 `run_hapto_dative_sevenn.py --mode caches`로 배위결합 구조에서 다시 계산했다.
`smiles`는 η¹ 그대로 두고 계산에 쓴 SMILES를 `geometry_smiles`에 적는다. tiered dimer도 배위결합 SMILES로 임베딩한다 (README 2026-12-15).
(2026-12-16, dev_sw) 화살표가 잘못된 원자에 붙은 SMILES 4개를 고쳤다. RDKit `A->B`의 공여 원자는 화살표 바로 앞 원자다.
Mo(CO)₆·W(CO)₆ `[C-]#[O+]->M` → `[O+]#[C-]->M` (O 결합 CO 하나), Ag(fod)(PEt₃) `CCP(CC)CC->[Ag]` → `CCP(CC)(CC)->[Ag]`
(에틸 CH₃ 결합), Cu(hfac)(vtms) Si-CH₃→Cu → η² 비닐 `[CH]1=[CH2]->[Cu]<-1`. 이 넷은 원본(`run_patent_lit_expansion.py`,
`_CURATED_DISPLAY_2D_SMILES`)에서 고쳤고 `smiles` 자체가 바뀌었다. EXT-ALD-141의 Phase-1 η¹ `smiles`(O 결합 CO)는
기존 점수기 값이 걸려 있어 그대로 두었다 (`test_33`은 구조 계산용 SMILES만 검사).

## 코드 변경

1. **리간드 분리** (`tmc_sa_scorer.detach_pro_ligands`, `compute_ligand_sa`, `run_track1_ablation._ligand_fragments`):
   금속을 지우면 배위결합으로 붙은 고리는 한 조각으로 남는다. π-리간드 배위 원자의 전하를 0으로 돌리고 H를 채워
   중성 프로리간드로 점수를 매긴다 (Cp⁻→CpH, pyrrolyl⁻→pyrrole, TMM²⁻→isobutene, C₃R₃⁺→cyclopropene).
   변환할 때 음전하를 η¹ 표기의 sp³ 탄소(또는 N-H)에 두었으므로 Cp 계열 프로리간드는 η¹과 같은 분자다.
2. **π 개수** (`compute_refined_pi_hapticity`): 배위결합 묶음 수. 탄소 공여 원자가 2개 이상인 묶음만 π-리간드다.
   - 오탐 정리: Ga₂(NMe₂)₆, [Ga(NMe₂)₃]₂, (GaMe₂NH₂)₃의 M–N–M 고리 1→0
   - 누락 정리: Ru(DMPD)₂ 0→2, Ru(CpEt)(DMPD) 1→2, Ru(DMBD)(CO)₃ 0→1, Ir(CO)₃(tBu₃C₃) 0→1,
     Ru(IMBCH)·Ru(EBCHD) 1→2 (아렌+디엔), Ru(TMM)(CO)₃·Ru(thd)₂(cod) 1 유지(이제 배위결합에서 셈)
3. **규칙 게이트**:
   - `pi_conjugated_main_group_hydride`는 π-리간드 **또는** 불포화 고리·사슬 탄소에 σ-결합(`has_unsaturated_sigma_ligand`)으로 본다.
     Cp₂AlH·Cp₂GaH·실라사이클은 π 수가 0이 되어도 계속 차단된다.
   - `overcrowded_poly_aryl_tm`은 방향족 고리 수에서 금속에 면으로 배위한 고리(Cp⁻, 아렌)를 뺀 σ-아릴 수로 판단한다.
   - 기술자(`metal_c_sigma_frac`, 배위 상태 `cn_eff`·`n_ve`)는 π-리간드 하나를 결합 하나로 센다(`ligand_attachment_atoms`).
     η¹ 표기 때와 같은 값이다. `n_ve`는 금속 형식전하와 함께 π-리간드 배위 원자의 전하도 되돌려 중성 리간드로 센다
     (2026-12-15 수정 전에는 Cp⁻ 하나당 전자 1개씩 적었다: CpZr(NMe₂)₃ 11e, Ru(EtCp)₂ 16e).
4. **3D** (`hapticity.embed_hapto_3d`, `embed_etkdg_3d`·`compute_precursor_physical_features`에서 호출):
   ETKDG는 배위결합을 2중심 결합으로 다뤄 η⁵ 고리가 기울고 M–C가 1.2~2.9 Å로 흩어졌으며 12건은 임베딩에 실패했다.
   그래서 금속 코어를 리간드 자리표시 원자(I)와 함께 임베딩해 방향을 정하고, 리간드는 따로 임베딩해
   면이 금속을 향하도록 놓는다 (배위 원자 중심까지 `d = √((R_cov(M)+R_cov(C))² − ρ²)`).
   UFF 금속 형(팔면체 Ru 등)은 자리표시 사이 각을 90°로 고정해 Ru 샌드위치가 굽고 고리 간 H···H가 1.3~1.7 Å였다.
   그래서 π-리간드 방향만 단위구 위에서 서로(가중 4)와 고정된 σ 배위 원자(가중 1)에 대해 척력 이완한다
   (`_spread_pi_directions`). 샌드위치의 최소 리간드 간 접촉이 3.3~3.8 Å가 된다.
   SevenNet-0 BDE는 π-리간드 전체를 떼어 내는 해리로 계산한다 (η¹ 때 M–C 절단과 같은 조각).
5. **표시**: 2D SVG의 반복 inline style(결합 끝 폴리라인, 배위결합 화살촉)을 CSS 클래스(`path.q`, `path.a`)로 옮겼다.
   같은 선언이라 그림은 같고, 배위결합 그림이 커진 만큼(+93 KB) 보고서 크기를 상쇄한다.

## 3D 기하 검증 (4단계)

배위결합 SMILES로 만든 초기 구조와 `run_ligand_redistribution.py --mode hapto`(η¹ 구조에서 η⁵ 변이를 SevenNet-0로 이완)의 M–C:

| 착물 | hapto 탐색 (SevenNet 이완) | 배위결합 배치 |
|---|---|---|
| Cp(NMe₂)₃Zr / CpHf(NMe₂)₃ | η⁵, 2.59–2.62 / 2.54–2.59 | η⁵, 2.51 / 2.51 |
| CpTi(NMe₂)₃ | η⁵, 2.56–2.63 | η⁵, 2.36 |
| ZMA | η⁵ η⁵, 2.57–2.68 | η⁵ η⁵, 2.51 |
| Ru(EtCp)₂ | η⁵ + η³(미끄러짐), 2.12–2.15 | η⁵ η⁵, 2.21–2.23 |
| Ru(CpEt)(pyr) / Ru(CpEt)(CpMe) | η⁵ + η³ / η⁵ + η² | η⁵ η⁵, 2.21–2.23 |
| Ru(CpEt)(DMPD) | η⁵ + 열린 η⁴, 2.05–2.70 | η⁵ + η⁵(측정 3), 1.78–2.79 |
| FeCp₂ / InCp / Ga(Cp*) | – | η⁵ 2.07 / 2.17 / 1.97 |

Cp 고리의 기울기는 0°, 고리 안 M–C 편차는 0.02 Å 이하다. 2차 Cp가 η²·η³로 미끄러지는 것은 MPtrj 계열(SevenNet-0)
모델의 알려진 경향이며(모듈 9 설명 참조), 배치 단계는 기준값의 η로 시작해 SevenNet-0 이완에 맡긴다.
열린 DMPD는 U자형 형태 선택이 대략적이라 초기 M–C 폭이 넓다.

## 회귀 검사 (5단계)

`run_track1_ablation.py` (`track1_ablation.json`)와 4-uMLIP 앙상블(`umlip_ensemble_198.json`)을 이전 전 값과 비교했다.

**판정: 변화 없음.**

| 지표 | 이전 전 | 이전 후 |
|---|---|---|
| 리간드 SA (`lig_min`) 통과 — 전구체 / 음성 대조 | 220/227 · 40/40 | 220/227 · 40/40 |
| 규칙 게이트 차단 — 전구체 / 음성 대조 | 0 · 40/40 | 0 · 40/40 |
| 앙상블 SAPIENS 중앙값 > 4 — 전구체 | 8 (→ 219/227) | 8 (→ 219/227) |

220과 219의 차이 1건(ZEN_11 P(NMe₂)₃, 앙상블 중앙값 8.72)은 이전 전부터 있던 것이다.

**리간드 점수가 바뀐 기록** (모두 4.0 이하라 판정 불변):

| 기록 | 이전 전 → 후 | 이유 |
|---|---|---|
| EXT-ALD-157/158 Ru(Cp)(pyr) | 3.13 / 3.25 → 3.43 | η¹ 표기에서는 피롤릴 조각이 케쿨레화에 실패해 조용히 빠졌다. 이제 피롤(3.43)이 채점된다 |
| EXT-ALD-196 Ru(Me₂pyr)₂ | 1.00 → 2.70 | 채점된 조각이 하나도 없어 하한값 1.0이었다 |
| EXT-ALD-141 Ir(CO)₃(tBu₃Cyp) | 3.35 → 3.01 | 1,3,3- 대신 1,2,3-tBu₃-사이클로프로펜(π-리간드의 실제 이성질체) |
| EXT-ALD-159 Ru(DMPD)₂ | 3.02 → 3.03 | 펜타디엔 이성질체 차이 |

**기준선 비교 열(판정에 쓰이지 않음)**:
- `whole_sa` 통과 53 → 51: Ga(Cp*) 3.85 → 5.86, Ru(Me₂pyr)₂ 3.96 → 6.52.
  배위결합 SMILES 전체를 SAScore로 채점하면 고원자가 금속·전하 고리 원자가 벌점을 받는다.
  분자 전체 채점이 착물에 맞지 않는다는 비교 결론은 더 강해진다.
- `lig_br` 통과 142 → 140: Ru(CpMe)(pyr)와 Ru(Me₂pyr)₂.
  새로 채점되는 피롤 조각에 BRSAScore가 4.95~5.91을 준다(작은 조각 BR 인공물).
  `lig_min`(조각마다 SA·BR 중 작은 값)은 4 이하로 유지된다.

**π 수가 바뀐 기록**(게이트 판정 불변): 위 "현재 상태" 참조.
`has_unsaturated_sigma_ligand`가 π 수 대신 Cp₂AlH·Cp₂GaH·실라사이클을 계속 차단한다.

### 3D/uMLIP 재계산 (SMILES가 바뀐 40건만)

순서:
1. `run_hapto_dative_sevenn.py`: SevenNet-0 `_eval_one`, 40/40 성공 → `hapto_dative_sevenn.json`.
2. `--mode export-geoms`: 새로 내보낸 파일에서 `hapto_dative` 40건만 기존 `ensemble_geoms_198.json`에 이어 붙였다.
   새로 내보내면 바뀌지 않은 기록의 나중 패치 메타데이터(`sevenn_0`, `tmc_sa_v2` 등)가 되돌아가기 때문이다.
3. `.venv_mace` / `.venv_orb`에서 `--mode eval-mace|eval-orb --only-changed`.
4. `--mode aggregate`.

확인: MACE·ORB 결과에서 나머지 255건은 이전 파일과 바이트 단위로 같고, 앙상블에서 바뀐 기록은 정확히 이 40건이다.

`sapis_median`은 위 4건(리간드 점수)만 바뀌었다. 바뀐 것은 물리 지표와 신뢰도뿐이다.

- **BDE 중앙값**: 샌드위치는 이제 55~98 kcal/mol이다(FeCp₂ 43 → 83, Mn(EtCp)₂ 44 → 98, RuCp₂ 58 → 63).
  η¹ 구조의 M–C σ 절단 값은 기하가 맞지 않아 들쭉날쭉했다.
- **`low_bde_thermal_risk` 플래그**: Ru(DMBD)(CO)₃와 CpCo(CO)₂에서 해제되고(10 → 21, 16 → 29 kcal/mol), Ru(DMPD)₂에 새로 붙었다(56 → −9).
  EXT-ALD-141 사이클로프로펜일은 계속 음수(−4 → −40)로 플래그가 유지된다.
- **신뢰도 분포**(High/Medium/Low): 27/152/116 → 28/138/129.
  π-착물에서 SevenNet-0만 BDE가 낮게 나와 모델 간 불일치가 커진 탓이다.
  SevenNet-0는 이완 중 Ru의 두 번째 고리를 η³·η²로 미끄러뜨린다(RuCp₂ −2.9, Ru(CpEt)(pyr) −8.3 kcal/mol; 3D 검증 표 참조).
  MACE·ORB(고정 구조 단일점)는 같은 착물에 60~80 kcal/mol을 준다. 그래서 DFT 확인 플래그가 늘어난 것은 의도대로다.

### 남은 일
- `ligand_redistribution*.json`(리간드 재분배 모듈)은 아직 η¹ SMILES로 계산된 값이다. 배위결합 SMILES로 다시 계산하지 않았다. 화살표가 잘못된 SMILES 4개(Mo(CO)₆, W(CO)₆, Cu(hfac)(vtms), Ag(fod)(PEt₃); 2026-12-16 원본 수정)도 이 파일과 `7net-0` 태그 파일에는 옛 문자열로 남아 있다.
- `precursors.json`·`precursors.csv`(1단계 기준선 입력)는 의도적으로 η¹로 남겼다(위 "SMILES 출처").
- Ru(DMPD)₂·사이클로프로펜일의 음수 BDE와 SevenNet-0의 Ru 고리 미끄러짐은 DFT로 확인해야 한다.
- 남은 근접 접촉: CpTi(NMe₂)₃ 1.36 Å, Ru(thd)₂(cod) 1.53 Å.
  배치 단계는 σ-리간드를 고정하므로, 고정 구조 단일점(MACE·ORB)에서 이 두 기록의 BDE는 낮게 치우칠 수 있다.

