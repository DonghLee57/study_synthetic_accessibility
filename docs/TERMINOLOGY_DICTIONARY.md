# SAPIENS Terminology Dictionary (표준 용어 통일 사전)

This dictionary defines the canonical terminology used across all SAPIENS reports, HTML tabs, figures, and documentation to ensure strict consistency.

| Canonical Term | Deprecated / Avoided Variants | Context & Usage Rule |
| :--- | :--- | :--- |
| **SAPIENS** | `SAPIS` | Official model name: *Synthetic Accessibility of Precursors and Inhibitors Extended to Novel Species*. |
| **Precursor** | `착물`, `금속 착물`, `착체`, `알킬 착물` (when referring to candidate precursor molecules) | Use **Precursor** for candidate ALD/CVD metal-ligand or main-group precursor molecules (e.g., `불안정 알킬 Precursor`, `백금족 할라이드 Precursor`). Preserve `착물화` (*complexation*) when describing the chemical synthesis reaction itself. |
| **Inhibitor** | (context-dependent) | Surface-selective passivation molecules for AS-ALD (`AS-ALD 인히비터` / `Inhibitor`). |
| **False Positive** | `오탐 통과`, `오탐 통과(False Positive)` | Unsynthesizable or unstable negative control incorrectly classified as synthesizable (`Pass`). |
| **False Negative** | `오기각`, `오거부` (prefer `False Negative` alongside Korean where clarified) | Valid commercial/literature precursor or inhibitor incorrectly rejected (`Reject`). |
| **Pro-ligand** | `프로리간드` / `해리 리간드` | Protonated neutral ligand ($\mathrm{HL}_i$) decoupled from the metal center for Track 1 SA evaluation. |
| **uMLIP 앙상블** (uMLIP Ensemble) | `4-uMLIP 앙상블`, `4-uMLIP`, `4종 uMLIP 앙상블`, `4종 MLIP 앙상블`, `4종 범용 MLIP`, `4-모델` | Three universal MLIPs evaluated on the same geometries: the active SevenNet model, `MACE-OMol`, `ORB-v3-omol` (`MACE-MP-0` left out since 2026-12-16). Physical values are the robust median (`uMLIP 앙상블 중앙값`); risk flags need 2/3 model consensus. State the model count only where it matters (e.g. `4개 모델 중 3개 합의`). Data set code: `U 295` (3D uMLIP 앙상블). |
| **Soft Risk Flag** | `물리 페널티 기각` (in v3) | 3/4 uMLIP consensus diagnostic warning (`BDE < 25`, `ΔE_dimer < -25 kcal/mol`, `%V_bur > 83.5%`) decoupled from the Pass/Reject gate. |
| **Negative Control** | `합성 불가 대조군` (interchangeable, prefer `Negative Control` in technical tables) | 40-molecule stratified negative benchmark across 6 failure mechanisms. |
| **Log-odds ratio** | `로그오즈`, `Odds` (in `SYBA`) | $\ln\frac{P(f \mid S^+)}{P(f \mid S^-)}$ comparing fragment probability in synthesizable (`ZINC15`) vs. non-synthesizable virtual molecules. Positive ($>0$) favors synthesizable fragments; negative ($<0$) penalizes rare/virtual fragments. |
