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
