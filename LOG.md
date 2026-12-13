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

## 2026-12-12 — 7net-omni TAT (Si 8/64/256, RTX 2060)

- `7net-omni` matpes_pbe, flash, single-point E+F (scratchpad scripts, not kept). End-to-end 78-80 ms for both Si8 and Si64 (second run under memory pressure: 124/137 ms). Neighbor list (matscipy, CPU) 0.3 ms / 2.1 ms = 0.4% / 2.6%; H2D 0.5 ms; model 76 ms (97-99%). ASE `primitive_neighbor_list` would be 10 / 65 ms; sevenn uses matscipy when installed (it is).
- Model time is flat in N -> launch-bound: ~1700 kernel launches per call, ~46 ms GPU kernel time per call (profiler). flash=False: 257 / 515 ms (flash 2-4x faster). flashTP prints "Need to tune SMEM_SIZE, using safe mode 48KB" on this GPU.
- Si256 (rerun, noisier: Si8/64 at 103/156 ms this time): end-to-end 279 ms, model 254 ms (97%), neighbor list 4.4 ms (1.7%). Time starts to scale with N between 64 and 256 atoms.
- Calculator creation: one per script run, or one per `ProcessPoolExecutor` worker (`_init_worker` in run_tiered_dimer_reeval.py (6 workers), run_db_explorer_missing_74_sevenn.py, run_ligand_redistribution.py). Never per structure: `relax_3d_structure_with_sevenn` builds one only when called without `sevenn_calc`, and its only caller defaults to `relax_with_sevenn=False`.
