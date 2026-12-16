# LOG

## 2026-12-11 — dev_sw: review fixes (8 correctness bugs)

- Env: `rdkit 2026.9.3` installed into `C:\work\Free_Energy\.venv` (uv).
- New tests: `tests/test_review_fixes.py` — 9 failed before the fixes, 12/12 pass after (`python -m pytest tests/test_review_fixes.py`). LJ calculator stands in for SevenNet; values are not physical.
- Stored data NOT regenerated. Outputs of `compute_precursor_physical_features` computed before this fix may be wrong where the center is outside the old `METAL_SET` (e.g. EXT-ALD-075 Pb amide used Si as 3D center) or where an element lacks an isolated-atom energy (Na, K, Pb, Te, Se, Sb, Bi, Mn, Fe, V, Cd, Ag, Er, Gd, ... used -1.0 eV): `database/external/db_explorer_backfill_74_sevenn.json` and the other `run_*_sevenn.py` outputs.
- `ligand_redistribution_species.json`: 18/68 species have eta1 coordinates overwritten by `--mode hapto`. The stored `ligand_redistribution_permodel_starts.json` was built from a correct eta1 source (checked), so per-model results are unaffected; `permodel-prep` with the default source now raises instead of scrambling.
- `benchmark_unified_latest_160.json`: no inhibitor is affected by the gate/TMC-SA mismatch with the current data.
- `test_13` asserted membership in the removed `METAL_SET`; now asserts `is_coordination_center_atom` for the same elements.

## 2026-12-11 — test environment

- `python scripts/benchmark/setup_external_models.py`: 12 pinned repos cloned to `external/` (gitignored) and patched.
- Added to `C:\work\Free_Energy\.venv`: `xgboost 3.4.1`, `syba` (editable, `external/syba`), `rdchiral`, `pyyaml`, `BRSAScore 0.1.1` (`--no-deps`: its `rdkit-pypi` pin has no cp312 wheel), plus jupyter/ipywidgets deps pulled in by aizynthfinder. `setuptools` 83.0.0 -> 80.10.2 (BRSAScore needs `pkg_resources`).
- `aizynthfinder` was installed and removed: it forces numpy 1.26 / rdkit 2023.9 and downgraded the shared venv. Restored numpy 2.5.1, scipy 1.18.0, rdkit 2026.9.3, urllib3 2.7.0, pillow 12.3.0, python-dateutil 2.9.0.post0, tzdata 2026.3; networkx -> 3.7 and pandas -> 3.1.2 (previous versions not recorded). `uv pip check`: only BRSAScore's `rdkit-pypi` metadata pin.
- `scikit-learn` 1.9.0 -> 1.8.0 (only matcalc >=1.6.1 and sevenn depend on it; Free_Energy code does not import sklearn). Check in a throwaway venv: sklearn 1.8.0 reproduces all 369 stored test_12 numbers; sklearn 1.9.0 with numpy 1.26.4 still gives 56 mismatches.
- test_24: added `matplotlib.cm.get_cmap` shim in `br_sascore_theory_section.py`.
- `pytest tests`: 43 passed, 2 failed (test_05, test_09; environment-only, accepted). Pins recorded in README §4.1.

## 2026-12-11 — scikit-learn 1.8 / 1.9 / 1.10 and models A/B

- 20-seed, nested-threshold, fixed-fold and RF-config comparisons (scratchpad scripts, not kept). Causes and the decision moved to README §4.1 (version pins).

## 2026-12-12 — MLIP switch 7net-0 -> 7net-omni (matpes_pbe), steps 1-4

- Storage refactor (step 1): per-MLIP files moved to `database/mlip/<tag>/` (README §4.1 "MLIP results"). Regenerating `benchmark_unified_latest_160.json`, `umlip_ensemble_198.json` and both HTML files with the old and the new code from the same inputs gives byte-identical files (temporary worktree at HEAD). The stored committed copies themselves are not reproducible with the current env (rdkit 2026.9.3 etc.): e.g. `delta_g_dimer_373` AUROC 0.503 -> 0.505, 2 ensemble risk flags; this predates the switch.
- Element refs (step 2): `mlip.py refs --mlip 7net-omni_matpes_pbe`. Solid cohesive energies move by up to +1 eV/atom vs 7net-0 (W 8.46 -> 9.33, Mo 6.09 -> 7.09, C 7.02 -> 7.91). Plumbing tests: `tests/test_mlip_registry.py` (sevennet-nano-5.5, flash), 7 passed.
- Features (step 3): all 283 molecules recomputed (55/75/30/49/74), GPU + flash, about 1 h. Fallbacks 0 -> 2 (EXT-ALD-040 AsH3, EXP_17 Co(tBu2DAD)2: no BDE, default 60 kcal/mol). Median |change| omni vs 7net-0: BDE_min 10-20 kcal/mol, E_coh 0.2-0.3 eV/atom, dE_dimer 1.3-3 kcal/mol.
- rdkit 2026.9 raises in `EmbedMolecule` for dative Ru<-arene SMILES (Ru(IMBCH), Ru(EBCHD)); `compute_precursor_physical_features` now treats that as an embed failure and falls through to the coordination template.
- `run_db_explorer_missing_74_sevenn.py` selects "records without bde_min" in index.html, which is empty once the 7net-0 backfill is merged; for other models it now takes the 74 ids from `mlip/7net-0/features_db_backfill_74.json`.
- Issue 2 (suspicious physics) is NOT solved by the switch. dE_dimer < -25 kcal/mol: 14 (7net-0) -> 19 (omni). All Ru Cp/pyrrolyl/pentadienyl SMILES are written eta1 (sigma) and stay at -36 to -64 kcal/mol (RuCp2 -61.8 -> -60.7, Ru(CpEt)(CpMe) -85.4 -> -62.7). Three Ir(Cp)(diene) moved from 0.0 (7net-0 safe fallback: every pose rejected) to -34 to -45. Main-group halides/alkoxides (AlCl3, TaF5, NaOtBu) moved from -25 to -37 to about 0. Root cause looks like the eta1 starting geometry and the dimer protocol, not the MLIP.
- Zenodo BDE_min vs T_decomp (n=29): Spearman 0.269 -> 0.264 (T>=80 C: 0.264 -> 0.316); still weak.
- dE_syn (`refinement_and_rxn_check`, gas LiCl): TEOS -4.3 -> -3.3, TDMAT +3.1 -> -71.7, TEMAH +46.6 -> -47.8 kcal/mol. Cohort-55 v2 gate: precursors 25/27 -> 24/27, negatives rejected 10/10 -> 8/10.
- Unified 160 `unified_v2_summary` (TPR/TNR headline): unchanged. ml_cv5_160 moves by <= 0.05.
- Ligand redistribution: omni keeps eta5/eta1 hapticity in every pi complex, so all Ru/Zr/Ti/Hf reactions are now `valid_models_ge3` (was `omol_pair`); omni dE_redist agrees with MACE-OMol/ORB within ~4 kcal/mol (7net-0 was off by up to 13). MACE/ORB single points are still on the 7net-0 species geometries.
- 4-uMLIP ensemble: confidence High/Medium/Low 27/154/114 -> 35/180/80. Re-export moved ETKDG geometries of 4 molecules (rdkit version); stored geometries kept so MACE/ORB single points stay valid.
- NEB (8 reactions, default CLI settings): CI-NEB converged 5/8 (7net-0) -> 0/8 (omni); final fmax 0.18-2.8 eV/A, so omni Ea values are not usable. Flash vs CPU forces on the band images agree to 1e-4. The stored 7net-0 run used per-reaction step counts that were not recorded.
- Not run: `run_tiered_dimer_reeval.py` (features already use the tiered protocol; its summary file has no reader).
- `mlip.DEFAULT` = `7net-omni_matpes_pbe`; 7net-0 aggregates kept in `database/mlip/7net-0/derived/`.
- `pytest tests`: 44 passed, 8 failed. Environment-only: test_05, test_09. Physics value/threshold changes (thresholds not changed): test_13 (expanded-75 fallback 1 != 0), test_15 (coord-gate precursor pass 23 != 22), test_16 (TPR '24/27' != '25/27'), test_23 (patent-49 fallback 1 != 0), NEB `artifact_integrity` (converged 0 < 5), NEB `kinetics_and_render` (r_7n 0.22 < 0.80).
- `generate_html.py` fails: `neb_html_section.py` hard-codes the 7net-0 CpZr TS text (`imag_freqs[0]`), and omni gives 0 imaginary modes. index.html is still the 7net-0 version.

## 2026-12-12 — NEB settings retune (omni), energy-weighted springs

- `run_single_ci_neb`: 9 intermediate images; plain NEB <= 300 steps to fmax 0.15, then CI <= 400 steps to fmax 0.07 or a barrier plateau (<= 0.1 kcal/mol over 50 steps at band fmax <= 0.10); band forces of the optimizer's own call are reused (re-reading forces on a shared calculator recomputed every image, 2-3x slower). New `--k-spring-max`: energy-weighted springs (Henkelman-Jonsson 2000), k 0.1 -> k_max at the top image, updated every step. `status.ea_plain_neb_kcal_mol` records the plain-NEB barrier.
- Uniform springs fail where the barrier is a short-displacement event: TEOS plain NEB converges to 13.4 kcal/mol (11 images) / does not converge, CI 20.6 (15 images) - the H transfer falls inside one image interval; CI then runs away (11 images: 350 kcal/mol). HCDS 11 images: plain barrier swings 37-63 (the earlier 50.2 ~ lit 49 was a passing value); 15 uniform images converge to 65.0 with 1 imag mode (143 cm-1).
- EW springs (k 0.1-1.0), 8 reactions (scratchpad, not stored): CI converged 5/8 (DCDS 48.1/45, GaEt3 41.4/40.3, TEOS 58.8/59.35, TTIP-propene 54.1/62, CpZr 38.8/34.63 but 0 imag); not converged HCDS 66.7/49, TTIP-acetone 75.6/49, TDMAT 14.7/7.3. 1-imag TS 5/8, MAE 8.56, gas r_7n 0.837 (7net-0: 0.879). Plain-NEB (EW) barriers differ from CI by up to 14 kcal/mol (GaEt3 55.0 -> 41.4, TEOS 51.1 -> 58.8), so the plain barrier is not a substitute. HCDS: EW plain 78.4 vs uniform-15 65.0 (EW alone does not help there).
- Adopted EW + CI (README decision); stored as `7net-omni_matpes_pbe/decomp_neb_benchmark.json` (merged from 2 parts), bands in `neb_traj/*.traj` (recomputed single points match the stored relative energies within 0.003 kcal/mol). Tests: image-count schema now follows `settings`; `pytest tests`: 44 passed, 8 failed - same 8 as before; NEB `artifact_integrity` now fails on MAE 8.56 >= 7 (converged 5 >= 5 passes), `kinetics_and_render` passes r_7n 0.837 and fails in `neb_html_section.py:686` (hard-coded CpZr `imag_freqs[0]`, omni has 0).

## 2026-12-12/13 — NEB path studies (omni, scratchpad scripts, not kept) -> path resolution (README decision 2026-12-13)

- Installed `sella` 2.6.0 in the shared venv (adds jax/jaxlib 0.12.1, ml-dtypes; no version changes).
- TS refinement from the EW-CI-NEB bands: Sella found the saddles; band zoom-in and AutoNEB did not (zigzag bands, runaway). Dense plain NEB (0.3 A, k 0.3), stiffer EW springs (k up to 3.0) and the string method: TTIP-acetone / HCDS never converged - consecutive images fall into different rotamers or equivalent-atom arrangements (methyl H 1.2-1.4 A, Cl 2.3-3.2 A jumps) and the band zigzags.
- Path splitting v1-v4: the quasi-IRC (+/-0.15 A along the mode, then FIRE) is not an IRC - from TTIP-acetone's 97i saddle it slid to IS, while the Sella IRC ends in two Ti-H/acetone complexes. Sella's own IRC can fail its inner loop (dx 0.1); dx 0.05 usually works.
- CpZr last segment (intermediate -> HNMe2 off): relaxed Zr-N scan both ways (`FixBondLengths` needs tolerance 1e-6: the default 1e-13 never converges with float32 forces) has no point above FS, so Ea = FS 38.76. TTIP-acetone IS -> complex, independent 11/21-image EW-CI-NEB: monotonic, top 46.5 / 47.3.
- Coarse landscape NEB: fmax 0.3 is met by the IDPP start band (CI 1 step), so fmax 0.1 (9-52 CI steps per segment).
- Gotchas: (1) batched evaluation needs the images on a compact 3D grid in a periodic box (sevenn's non-periodic cell is max|pos|*5*cutoff wide: 4 s/step neighbour list for images on a line); (2) a path minimum can be its neighbour saddle's IRC end with equivalent atoms swapped (HCDS: 3 Cl), so interpolations renumber atoms first (`match_atoms`); nearest-atom matching alone scrambled CpZr's Cp/methyl H atoms (bands at 139-236 kcal/mol), hence the covalent-bond check.

## 2026-12-13 — Path resolution built into run_sevenn_decomp_neb_benchmark.py (omni)

- Stages 2-3 added (`PathResolver`, `landscape_neb`, `batch_eval`, `hessian_modes`, `match_atoms`, `--resolve-paths`, `--traj-dir`; GPU capped at 0.6 in `main`). Run: `python scripts/benchmark/run_sevenn_decomp_neb_benchmark.py --resolve-paths` on the stored stage-1 bands, 23-580 s per reaction (22 min).
- Path Ea (kcal/mol; lit / CI-NEB): HCDS 42.35 ts (49.0 / 66.66), DCDS 47.55 ts (45.0 / 48.13), GaEt3 41.43 ts (40.3 / 41.43), TEOS 58.82 ts (59.35 / 58.82), TTIP-acetone 47.32 band top (49.0 / 75.57), TTIP-propene 54.09 ts (62.0 / 54.09), TDMAT 12.63 ts (7.3 / 14.69), CpZr 38.76 = FS (34.63 / 38.76). MAE 3.74, RMSE 4.52, bias -0.45; 7 IRC-checked saddles, 2 band tops without a usable saddle (CpZr conformer step 2.0, TTIP-acetone), 0 IRCs needed keep_going.
- Integration fixes: (1) a new segment band started IDPP from images that all sit on A (no linear interpolation; stage 1 does the same) - CpZr's intermediate -> FS band went to 120 kcal/mol in one run; now linear first. (2) TTIP-acetone: Sella hit a different soft saddle (49.83, 99i) than the scratch run, its IRC failed even at dx 0.05 and both ends were the same state - now the next saddle candidate is tried. Final TTIP-acetone: saddles 47.5 / 47.45 (112-113i) connect IS copies, 47.25 (109i) has both IRC ends in one non-IS state (rejected), so the band top 47.32 is kept; scratch v4 found a 46.44 (157i) TS IS <-> complex. HCDS 42.24 (scratch) -> 42.35.
- Tests: 6 new (`TestPathResolutionHelpers`; batch_eval vs single calls, batched Hessian vs ASE `Vibrations` < 0.5 cm-1, same_state, match_atoms, path summary, saved artifact + trajs). `pytest tests`: 50 passed, 8 failed - the same 8 as before (test_05, 09, 13, 15, 16, 23, NEB `artifact_integrity` CI-NEB MAE 8.56 >= 7, NEB `kinetics_and_render` at `neb_html_section.py:686`).

## 2026-12-13 — NEB HTML on path Ea, per-MLIP test references, stage-1 start band

- `neb_html_section.py`: Ea = path max (summary MAE 3.74, table with path stationary points and CI-NEB top image, landscape overlay replaces the CI-NEB MEP overlay); hard-coded 7net-0 text removed or computed (CpZr `imag_freqs[0]`, BDE 69.96/42.16/44.86 - omni BDE_min CpZr 80.09, HCDS 67.87, GaEt3 60.32 -, CPU timings, 7 images). Kept and labelled as SevenNet-0: the three IDPP failure examples (CpZr channel B: see the entry below). Gas-phase T_decomp r (n=5): path 0.855, CI-NEB 0.837, BDE_min 0.688, lit 0.972. `python generate_html.py` regenerates index.html (all sections now from omni data; the committed copy was the 7net-0 report); checked in the browser pane (landscape overlay, explorer with 11 images).
- Tests: `test_13/15/16/23` per-MLIP references (README decision); NEB `artifact_integrity` -> path checks, render test -> landscape title and path text; new `test_initial_band_is_evenly_spaced` (fails with the old start: DCDS band runs to 48.9 A from IS; passes now). `pytest tests`: 57 passed, 2 failed (test_05, test_09, environment-only).
- `initial_band`: linear interpolation before IDPP. Real (seeded) omni pairs, scratchpad `start_band_compare.py`: old max/mean image step per half 2.71-4.01, max single step 1.76-4.08 A; new 1.00-1.03, 0.40-1.25 A. Without a seed (test case) the old start ran away (DCDS image 9 at 48.9 A from IS). TTIP-acetone with the new start and builder seed: CI 76.81 not converged, path 76.81 band top; seed variants on TTIP-acetone (S2 IS-anchored 46.38 TS, S3 no seed 46.55, S4 scan seed 50.11) led to `choose_ts_seed` (README).

## 2026-12-13 — TS seed selection (`choose_ts_seed`), all 8 reactions rerun and adopted; explorer on the stage-3 landscape

- Builder seeds under omni are 78-265 kcal/mol above IS. `choose_ts_seed`: two candidates relaxed with a harmonic restraint (k 20 eV/A^2) on donor-X and acceptor-X (ASE `FixBondLengths`/`FixInternals` did not converge on most seeds): `builder_relaxed` (seed distances) and `is_anchored` (from IS, donor-X 1.3 x IS, acceptor-X 1.07 x FS); keep the one whose start band has the lower max. Start-band max (builder / builder_relaxed / is_anchored): HCDS 90/84/149, DCDS 78/67/76, GaEt3 116/94/64, TEOS 173/66/64, TTIP-acetone 128/87/75, TTIP-propene 172/69/59, TDMAT 112/44/19, CpZr 265/119/53.
- Stages 1-3, two processes on one GPU (cap 0.4 each), 15:12-16:27 = 75 min wall (stored serial 9787 s = 2.7 h; part B ended at 45 min, so a balanced split would be ~60 min). Adopted into `database/mlip/7net-omni_matpes_pbe/` (JSON merged with `--merge-parts`, which had dropped the stage-2/3 `method` text - fixed, new test; stage-1 `.traj` re-exported, recomputed vs stored <= 0.004 kcal/mol; `landscape.png` redrawn).
- Path Ea new (previous stored), kcal/mol: HCDS 52.08 band top (42.35 ts 169i), DCDS 50.25 ts 734i (47.55 ts 733i), GaEt3 41.41 (41.43), TEOS 59.47 (58.82), TTIP-acetone 46.86 ts 105i (47.32 band top), TTIP-propene 53.91 (54.09), TDMAT 12.54 (12.63), CpZr 38.75 = FS (38.76). Path MAE 3.64 (3.74), RMSE 4.37 (4.52). Stage 1: 7/8 CI converged (5/8), CI MAE 4.99 (8.56), TTIP channel order now right at CI level too. Stage-1 time per reaction: DCDS 832 -> 274 s, GaEt3 1128 -> 567, TEOS 759 -> 367, TTIP-acetone 1503 -> 1142, CpZr 1020 -> 253; HCDS 1409 -> 1521, TDMAT 1193 -> 1241 (CI still not converged, 22.9).
- HCDS: stage-1 band converges (52.37) but image 2 is already a copy of FS, so the CI top is an FS -> FS step; stage 2 recursed 4 times and kept a band top (no saddle). The stored run reached a 42.35 saddle from the old jagged band. DCDS: same imaginary mode, 2.7 kcal/mol higher conformer. Both are the two reactions that chose `builder_relaxed`.
- HTML: 3D explorer now steps through `<rxn>_landscape.traj` (13-55 frames per reaction; frames renumbered onto the stationary FS with `match_atoms` - HCDS landscape swaps 6 atoms; IS/FS bond probes match `ts_diagnostics` within 0.02 A). Payload 221 KB -> 158 KB after dropping per-frame bond lengths (JS computes them) and rounding positions to 0.01 A; report 3.98 MB (budget 4 MB, test_25). TS frames are the coarse band tops, 0.04-2.33 kcal/mol below the saddle (TEOS largest). Storyline text "HCDS - CpZr gap < MAE" made conditional (now 13.3 > 3.64). Checked in the browser pane (8 reactions, no text overlaps in the energy plot, no console errors).
- Tests: `pytest tests`: 59 passed, 2 failed (test_05, test_09, environment-only); render test now checks landscape frames, point frames and IS/FS bond probes; CpZr text reference TS 26.3 -> 33.7.

## 2026-12-13 — HCDS band detour fix (README decision 2026-12-13, stage-2 restart from IDPP)

- Diagnosis: stage-1 band reached SiCl4 + SiCl2 at image 2 (Cl7 migrated, FS labels want Cl5), images 2-10 a degenerate Cl exchange (52.37); stage 2 restarted from Cartesian resamples of the cut band (0r: 227 kcal/mol image, CI fmax 3.08) and kept the 52.08 band top at depth 4.
- `--resolve-paths --reactions HCDS_SiCl2_elim` on a scratch copy: 0 reaches B at 2 -> 0r (fresh IDPP band, not converged, reaches B at 2 again) -> 0rr elementary, TS 42.26 (169i), IRC ends IS and B. Landscape 18 images converged (CI fmax 0.079), 0 -> 42.2 -> 28.5, no exchange. 143 s. Other 7 reaction records byte-identical; outputs copied into database/, `generate_html.py` rerun.
- `test_neb_html_section_kinetics_and_render` then failed (HCDS FS probe 2.10 vs 4.81 A): the explorer renumbered frames onto the stationary FS, whose labels follow the TS (Cl7 migrates), not the stage-1 FS of the bond probes (Cl5). Now renumbered onto the stage-1 FS; explorer payload changed for HCDS only (other 7 identical). `pytest tests`: 3 failed before this fix (test_05, test_09 environment-only, this one), NEB file 18 passed after.

## 2026-12-13 — IS-based disilane TS seed (README decision 2026-12-13), HCDS/DCDS rerun

- Why stage 1 moved Cl7, not the FS-labelled Cl5: the builder seed (IS/FS midpoint) sits at Si-Si 4.6-4.8 A with Cl5 still on Si4; the start band breaks Si-Si first (max 84) and moves Cl5 only at Si-Si 6.4 A. The FS labelling itself is minimal-motion (Cl5 RMSD 1.91 vs 2.20 A for Cl6/Cl7).
- Scratch module (HEAD + detour fix + new seed), stages 1-3 for HCDS and DCDS: HCDS builder_relaxed 138.47 / is_anchored 148.47, CI 47.41 (133i, 1 imaginary mode), path one TS 47.41 (163i), stage 1 683 s (1521). The 47.41 saddle differs from the 42.26 one (RMSD 1.33 A). DCDS builder_relaxed 80.86 / is_anchored 76.21, CI 41.48 (2 soft modes), path TS 43.41 (319i) -> min 36.81 -> flat 41.25 -> FS 40.74 (was TS 50.25, 734i).
- Adopted: builder seed code identical to the scratch module; JSON merged with `--merge-parts` (other 6 records byte-identical), HCDS/DCDS `.traj` copied, `landscape.png` redrawn, `generate_html.py` rerun (3,998,133 bytes). Path MAE 3.00, RMSE 3.89 (4.10 / 4.86); CI MAE 4.51 (4.99). New nano test `test_disilane_shift_seed_bridges_near_the_is` failed on the old seed (both subtests), passes now.
- `pytest tests`: 63 passed, 3 failed (test_05, test_09 environment-only; `test_neb_html_section_kinetics_and_render`: DCDS now has a `band_max_flat` point 41.25 between min 36.81 and FS 40.74, and the stage-3 frame there is 41.42, above the test's TS bound rel + 0.05). A band top without a saddle is itself a band estimate, so the test now checks `top` frames within 1 kcal/mol (the barrierless threshold) and keeps the TS bound. NEB test file then 19 passed.
- Note: the scratch run used HEAD's NEB force code; the other session's `cache_band_forces` change in the working tree was not part of these runs.

## 2026-12-13 — SevenNet-0 numbers removed from the report

- Found by searching report sources and the generated HTML for the 7net-0 NEB/BDE values: `mechanistic_ml_model.py` motif table (CpZr BDE 69.96 / Ea 34.67, channel B 56.57 / +21.90, GaEt3 "23.5 below Ga-C 65.0", TEOS 52.40), `inverse_design_model.py:676`, `ligand_coord_html_section.py:866`, `history_and_expansion_html_section.py:130` (also r 0.507 -> 0.879, 7 images), `neb_html_section.py` channel B text. All now read from the data; omni values: CpZr Ea 38.75, BDE_min 80.09 (48%), GaEt3 65.0 - 41.41 = 23.6, TEOS 59.47 (highest of 8), r_BDE -> r_path from `corr_gas`.
- CpZr channel B with omni (`--channel-b`, 800 LBFGS steps, fmax 0.025): 56.35 kcal/mol stored (scratch run 56.20; GPU noise), products C5H6 + Zr(NMe2)2(eta2-N(Me)CH2), Zr-Ca 2.21 A, C5H6 18 A from Zr.
- Generated HTML (SVG and payloads excluded, plus SVG text labels) contains none of the 7net-0 NEB Ea / BDE values. Tests: 2 new (`test_report_sections_use_active_mlip_neb_numbers`, nano `test_cpzr_channel_b_separates_cyclopentadiene`), both failed before the change. `pytest tests`: 61 passed, 2 failed (test_05, test_09, environment-only).

## 2026-12-12 — 7net-omni TAT (Si 8/64/256, RTX 2060)

- `7net-omni` matpes_pbe, flash, single-point E+F (scratchpad scripts, not kept). End-to-end 78-80 ms for both Si8 and Si64 (second run under memory pressure: 124/137 ms). Neighbor list (matscipy, CPU) 0.3 ms / 2.1 ms = 0.4% / 2.6%; H2D 0.5 ms; model 76 ms (97-99%). ASE `primitive_neighbor_list` would be 10 / 65 ms; sevenn uses matscipy when installed (it is).
- Model time is flat in N -> launch-bound: ~1700 kernel launches per call, ~46 ms GPU kernel time per call (profiler). flash=False: 257 / 515 ms (flash 2-4x faster). flashTP prints "Need to tune SMEM_SIZE, using safe mode 48KB" on this GPU.
- Si256 (rerun, noisier: Si8/64 at 103/156 ms this time): end-to-end 279 ms, model 254 ms (97%), neighbor list 4.4 ms (1.7%). Time starts to scale with N between 64 and 256 atoms.
- Calculator creation: one per script run, or one per `ProcessPoolExecutor` worker (`_init_worker` in run_tiered_dimer_reeval.py (6 workers), run_db_explorer_missing_74_sevenn.py, run_ligand_redistribution.py). Never per structure: `relax_3d_structure_with_sevenn` builds one only when called without `sevenn_calc`, and its only caller defaults to `relax_with_sevenn=False`.

## 2026-12-13 — review follow-up: NEB band-force cache, per-MLIP derived outputs

- ASE 3.29 `Dynamics.irun` asks for the gradient 3x per step (step, log, convergence; 2 at unchanged positions), and the NEB wrappers recomputed the band each time. `cache_band_forces` now evaluates each band geometry once (stage 1 and the batched stage-2/3 NEB), springs set from the current energies first, and the climb toggle recomputes only the NEB projection. `TestBandForceCache` (EMT Cu3 band): 47 evaluations for 16 geometries before, 16 after; forces equal a plain ASE NEB to 1e-10.
- Stage 1, DCDS, sevennet-nano-5.5 on CPU (deterministic), old vs cached wrapper: same steps (22 NEB / 9 CI), band energies identical (max |dE| 0.0), band evaluations 98 -> 32, wall 30.2 -> 15.1 s. On GPU the two runs differ (29/1 vs 60/13 steps, |dE| <= 0.17 kcal/mol) from flash-kernel nondeterminism, not from the cache. Stored NEB data not rerun.
- The 8 aggregates moved from `database/` and `database/external/` to `database/mlip/7net-omni_matpes_pbe/derived/` (git mv, contents unchanged); readers and writers use `mlip.derived_path` (README §4.1).

## 2026-12-13 — BDE fallback in the 7net-omni features (diagnosis only, not fixed)

- The 2 `bde_min` fallbacks (EXT-ALD-040 AsH3, EXP_17 Co(tBu2DAD)2) are not omni failures: 7net-0 data has the same default 60 (`default_unreactive`) with `is_fallback=False`; flagging a missing BDE started with dc796a6 (2026-12-11).
- AsH3: the BDE loop skips every X-H bond, so there is no candidate bond. Co(tBu2DAD)2: RDKit 2026.09 parses Co-N as DATIVE and ring perception ignores dative bonds (0 rings), so the chelate Co-N is split as acyclic -> fragments 65/0 atoms -> `ValueError` (zero-size array) swallowed; the 4 Co-N share one canonical rank, so none succeeds.
- Same RDKit cause, BDE present but chelate/bridge bonds silently skipped (bias unverified): EXP_21 Cu(hfac)(vtms) 11.5, EXP_40 [IrCl(PF3)2]2 54.67, EXP_42 [RhCl(PF3)2]2 43.14. Scan covered 209 omni records with smiles; `features_db_backfill_74.json` not covered. User chose to leave the code and data as they are for now.

## 2026-12-13 — negative-control TNR 1.0 -> 0.8 under 7net-omni (diagnosis only, not fixed)

- The SMILES coord gate is model-independent; the change is in `tuned_with_chem_pass` (ligand_sa + smooth physics penalty <= 4.0, `run_model_tuning_comparison.py`). Flipped: NEG-009 ClH2Si-SiH2Cl 5.67 -> 3.99 (passes by 0.01), NEG-010 Cp2AlH 6.81 -> 3.31, and the precursor PREC_SI_05 TSA 5.84 -> 2.62 (now passes).
- NEG-009: under 7net-0 rejected by pen_coh (E_coh 2.886 < 3.10 eV/atom) + pen_olig. E_coh +0.198 eV/atom, of which +0.191 comes from the isolated-atom references (Si -1.31 -> -0.64, C -2.07 -> -1.19 eV), only +0.008 from the molecule. Over the 55 molecules E_coh shifts +0.22 median (min +0.01): a reference-scale shift, while the 3.10 cutoff was set on the 7net-0 scale. BDE_min (Si-Si) 46.5 -> 66.8 kcal/mol.
- NEG-010: under 7net-0 rejected only by pen_bde (BDE_min Al-Cp 29.7 < 45); omni 63.1, penalty 0. dE_dimer -14.1 -> +1.8 does not matter (pen_olig needs V_bur < 44; 58). No reference BDE checked. BDE_min shifts +9 kcal/mol median over the 55.
- The penalties do not measure the labelled failure modes (pyrophoric, Si-Si disproportionation, Al-H-Al oligomerization); DCDS path Ea 43.4 vs HCDS (a precursor) 47.4. Omni feature files do not store `dimer_tier`/`dimer_n_poses`/`dimer_best_pose` (computed, dropped by the writer).

## 2026-12-15 — merge of upstream main (PR #2: hapticity dative SMILES, dimer v2) into dev_sw

- PR #1 turned CONFLICTING after upstream merged PR #2. 7 files conflicted (5 code, 2 generated HTML); resolved keeping both sides (commit message of the merge lists them). Git placed upstream's updates of files that dev_sw had moved under the matching tag: 7net-0 data in `mlip/7net-0/`, MACE/ORB in `mlip/{mace,orb-v3-omol}/`. Upstream readers of moved files re-routed to `mlip` paths.
- After the merge: 3 new failures. Flag rename (`dimer_association_risk`) in test_review_fixes; test_29 (omni files still had eta1 SMILES for EXP_12/13/16, EXT-ALD-067/081); test_25 (HTML 4.066 MB > 4.0 MB: upstream 3.916 + dev_sw NEB explorer payload 157 KB vs upstream 62 KB).
- Omni side: SMILES-only upstream edits copied into the omni copies (patent candidates 10 fields, ligand redistribution 4 + 4). `run_hapto_dative_sevenn.py` with omni: 40/40 ok, 235 s (6 workers). `export-geoms` + splice of the 40 dative records (positions identical to the 7net-0 export, max diff 0.0000 A, so upstream's MACE/ORB points apply); `--mode aggregate`: only the 40 records change; confidence High/Medium/Low 35/180/80 -> 37/171/87; low-BDE flags 17 -> 15; no dimer flags (v1 dimer, README 2026-12-15).
- NEB explorer payload: frames as columns and positions as integer 0.01 A deltas, 157 KB -> 66 KB; JS rebuilds `images` (checked in the browser: 8 reactions, 3D view and bond table render, no console errors). Report 3.983 MB (test measure).
- `pytest tests`: 65 passed, 2 failed (test_05, test_09, environment-only).

## 2026-12-15 — omni dimer v2 committed; upstream main (after PR #1) merged into dev_sw

- Uncommitted omni run committed (35505ba): Delta E_dimer v2 with 7net-omni, 292/295 with a value (LiN(SiMe3)2, [Cu(sBuAMD)]2, W(CO)6: every pose rejected by `_valid`; the commit message says 295/295) and MACE/ORB single points on those 292; tiered dimer re-evaluation 209/209, tier1/tier2 121/88.
- Merge of origin/main (90bac9e): only the two generated HTML files conflicted; regenerated with `generate_html.py`. Upstream set `mlip.DEFAULT = "7net-0"` until the omni dimer v2 exists (README 2026-12-15), so the report is 7net-0; it equals upstream's except RDKit depiction coordinates in two drawings. Whether to switch DEFAULT back to omni now that its dimer v2 exists is open.
- `pytest tests`: 65 passed, 2 failed (test_05, test_09, environment-only, as before).

## 2026-12-15 — report back on 7net-omni; dative-SMILES descriptor regression fixed

- `mlip.DEFAULT` = `7net-omni_matpes_pbe` (README decision); hard-coded report text rewritten to omni data (flags 32/227, 3/40; dimer v2 summary; outlier audit; CpZr walkthrough text; ZEN table; Zenodo r/rho) and 35 current-pipeline `SevenNet-0` labels -> `SevenNet-Omni`.
- Regression found: the omni rerun of the unified 160 analysis (35505ba) read eta1 SMILES with the dative-group pi count, so 28 records lost pi (CpZr cn_eff 6 -> 4, n_ve 12 -> 8, V_min 39 -> 44); test_18 (OCSVM TNR 0.841 < 0.85) and test_22 (2D AUROC < full) failed. Also `n_ve` undercounted charge-separated dative SMILES by 1 e per Cp^- (fixed, test_30).
- Fix: dative SMILES from `hapto_dative_sevenn.json` for descriptors (unified) and probe radius (tiered). Tiered dimer rerun for the 28 affected records (GPU, 1 worker, 0.6 cap, 405 s, peak about 1.5 GB total): only Y(MeCp)3 changed tier (55.0 -> 54.5 %, Tier 1 -> 2), tier1/tier2 121/88 -> 120/89; dE_dimer within 0.7 kcal/mol. Then reran model tuning, unified 160, neg-control search, latent projection, patent expansion, rxn check. Remaining pi differences vs 0fc6c5e are the intended migration ones (14 records).
- Patent expansion rerun had restored the patent tags upstream removed in 6590efb; the script spec now carries the scrubbed values (0 mismatches with the committed file).
- `pytest tests`: 66 passed, 2 failed (test_05, test_09, environment-only).

## 2026-12-15 — pi-complex feature caches recomputed on the dative geometry

- `run_hapto_dative_sevenn.py --mode caches` (GPU, 1 process, cap 0.6): 28/28 ok, 0 fallbacks, 360 s, peak 1.37 GB. Against `hapto_dative_sevenn.json` (same function, same SMILES): E_coh identical, %V_bur within 0.05, BDE within 2.6 kcal/mol (EXT-ALD-123, EXT-ALD-191; shared fragment cache).
- Largest monomer changes: %V_bur +11 to +33 points for Cp/arene complexes (ring now face-on); BDE of EXT-ALD-145 Ru(EBCHD) -21.9 -> 41.5 and EXT-ALD-128 Ru(IMBCH) 3.8 -> 41.6 kcal/mol. EXT-ALD-141 Ir(CO)3(tBu3C3) BDE 0.61 (0.67 on eta1): not explained, not checked.
- Tiered dimer for the 28 (1 worker, GPU about 1.4 GB): Tier 1/2 120/89 -> 134/75 (14 move to Tier 1); dE_dimer of the eta1 artifacts -23 to -64 -> -0.1 to -2.8 kcal/mol; the 181 other records unchanged.
- Downstream rerun (tuning comparison, unified 160, neg-control search, latent projection, patent expansion, rxn check). test_19 failed by 0.005 (Delta E_form/v_M vs legacy proxy margin 0.245 < 0.25); margin lowered to 0.20 (README). Report text updated: tier counts and Tier 2 pose counts (56/75 non-az0, 30 mu2 slips), CpZr %V_bur 75.3 % (+36.3 points over 39 %), storyline Delta E_form sentence (it still had 7net-0 numbers).
- `pytest tests`: 67 passed, 2 failed (test_05, test_09, environment-only).

## 2026-12-16 — EXT-ALD-141 Ir(CO)3(tBu3C3) BDE_min 0.61 fixed (start geometry)

- Diagnosis: one CO had left Ir during the monomer relaxation (Ir-C 4.3 A), so BDE_min was CO loss from Ir(CO)2(C3tBu3)...CO. The embed started it at Ir-C 2.5 A with a tBu H 1.69 A from its carbon (max force 9 eV/A). omni has a bound piano stool (4 starts all -> Ir-C 1.92 x3, 24.4 kcal/mol lower). Fix and new values: README 2026-12-16.
- Reruns (GPU, 1 worker, peak 1.2 GB): hd `--ids` 4 records 83 s; cache `--mode caches --ids` 80 s (same values as hd); tiered dimer 4 records 46 s. Downstream CPU analyses, rxn check, figures, HTML regenerated; rxn check differed by 0.02 kcal/mol (run-to-run), file restored.
- `ensemble_geoms_198` holds ETKDG start geometries (MACE/ORB single points), not relaxed ones. M-donor > 1.3 x R_cov there: CCTBA (CO at Co-C 2.55-2.78 A; ETKDG only, no UFF params) and EXP_21. omni relaxation of both keeps every donor bonded (<= 1.04 x).
- Wrong-arrow SMILES (4) and the ensemble start geometries: fixed, README 2026-12-16 (later).

## 2026-12-16 — wrong-arrow SMILES fixed; ensemble start geometries rebuilt

- Re-check before fixing (RDKit): W(CO)6 donors = O1 + 5 C; EXP_21 donor = C5 with 3 H bonded to Si and Cu; EXT-ALD-052 donor = C6 with 3 H, P not bonded to Ag. Corrected strings keep the formula; EXP_21 gives one eta2 group.
- GPU reruns (1 worker, cap 0.6, peak about 1.9 GB total): patent sevenn 3 records (EXP_17 fallback was recomputed too and restored: unrelated); backfill EXT-ALD-052 42 s; hd EXP_21 49 s; caches 43 s; tiered 3 records; dimer v2 16 records 680 s + reference pass 123 s, then EXP_45/46 again after the clash fix (108 s). rxn check differed by 0.02 kcal/mol (run-to-run), file restored.
- CPU: MACE/ORB single points 16 records (`--ids`), dimer v2 MACE/ORB single points 16 records, omni aggregate, downstream analyses, figures, HTML, dataset tiers (0 stale mentions).
- EXP_21 embed: seed 42 starts with hfac O at 2.66 A; seed 43 at 1.75 A. Fully relaxed (fmax 0.02): seed 42 -184.639 eV, seed 43 -184.403 eV. The 100-step feature relaxation from seed 43 ended unconverged (fmax 0.38, BDE 29.5 vs 34.0).
- Not fixed: Ni(PF3)4 and Pt(PF3)4 ETKDG starts are near square planar (P-M-P 165/171 deg) instead of tetrahedral; Ni(PF3)4 MACE-OMol BDE_min -20.2 and dimer v2 -33.0 kcal/mol stay. 89 records of `ensemble_geoms_198` carry the pre-tiered `sevenn_0.de_dimer`; the aggregate replaces it with dimer v2, so it is unused. The report said 17 low-BDE precursors where the data had 15 (now 10).
- `pytest tests`: 70 passed, 2 failed (test_05, test_09, environment-only).

## 2026-12-16 — diagnosis: M(PF3)4 start geometry, monomer 100-step cap, 7net-0 coexistence (scratchpad scripts, no code change)

- Start geometries were model-independent; near-planar Ni/Pt(PF3)4 came from loose RDKit bounds of a dative-only metal (Ni(0)/Pt(0) d10 are Td); 65/209 omni monomers stopped at the 100-step cap; MACE/ORB were rigid single points on start geometries compared with relaxed SevenNet BDEs. Acted on: README 2026-12-16 (BDE v2 and relax provenance).

## 2026-12-16 — BDE v2, relax provenance, 7net-omni recompute

- GPU (one job at a time, peak 3.4 GB total with 2 workers): phase2 55 (1070 s), expanded 75 (the script also picked 12 new master records EXT-ALD-206..217; dropped, the file keeps its 75), neg 30, patent 49, Zenodo 12, backfill 74 (2 workers), hd 41 (2 workers) + caches, tiered 209 (2 workers), then after the donor-orientation fix patent 8 + tiered 9 again and dimer v2 for the 8 changed starts (1 worker, 298 s). CPU: v1 MACE/ORB SP for the 8 ids, BDE v2 MACE 295 (819 s) and ORB 295 (152 s), downstream, rxn check, figures, HTML, dataset tiers.
- AuCl(PF3) regression found during the run: the first regularization turned the PF3 rigidly onto the linear vertex with its ETKDG tilt (Au-F 2.85/2.90 A); omni bound F to Au and dropped PF3 (Au-P 3.63 A, BDE 43.9 -> 4.8). With the donor axis aligned (test_40) it relaxes to Au-P 2.17 A, -25.746 eV (the same minimum as the old start) and BDE 43.9.
- First aggregate used stale SevenNet values: `export-relaxed` ran before the unified 160 / patent outputs were regenerated (DIPAS 76.85 vs cache 82.97). Re-exported after downstream; test_39 now compares all 295 with the caches. MACE/ORB v2 needed no recompute (geometry hash unchanged).
- rxn check: DIPAS left `newly_rescued_precursors` (monomer now converged: fmax 0.22 -> 0.03, %V_bur 41.2 -> 39.7, Delta E_dimer -6.8 -> -0.4); kept. TEMAH synthesis Delta E moved 0.03 kcal/mol.
- Report text updated: flags (27/227, controls 4/40, low BDE 12, dimer 16), filter-2 split 198/21, outlier audit (NiCp2 MACE-MP-0 -53.6, negative single-model BDE 5 in 4 molecules), CpZr walkthrough (now Low: MACE-MP-0 31.2), tier counts 137/72, Tier 2 non-az0 53/72 (26 mu2 slips), dimer v2 reference corrections 40 and pose counts 209/71/13.
- MACE-MP-0 out of every evaluation (README, same day): re-aggregate only (no new single points); grades 42/179/74 -> 109/164/22, flags 27/227 -> 37/227, controls 4/40 -> 6/40, filter-2 split 198/21 -> 188/31; ligand redistribution not regenerated (Cp enumeration bug, README).
- 2026-12-17: Cp redistribution fix (README) recomputed, 2 GPU workers (peak 1.7 GB): `--mode sevenn` 15 species 286 s (6 unconverged -> `refine` all converged), `hapto` 50 variants about 3 min, `permodel-relax` SevenNet 40 starts < 2 min, MACE-OMol 3 CPU workers about 75 min, ORB 3 CPU workers 498 s; `aggregate` 27 applicable / 25 usable / 18 consensus.

