# Literature thermal decomposition temperatures of ALD/CVD precursors (2026-12)

Experimental decomposition temperatures collected from precursor patents and papers, for a composition-only
(metal + ligand) T_dec model that does not use MLIP results. Collected on 2026-12-22 under `PROTOCOL.md`.

## Files

| File | Content |
|---|---|
| `PROTOCOL.md` | What counts as a value, source order, rules (numbers only from fetched text), CSV schema |
| `records.csv` | 260 rows from 77 sources (patents and papers), one row per (compound, source, value kind) |
| `smiles_unresolved.csv` | 52 rows of `records.csv` without a SMILES, with the reason |
| `derived/` | Outputs of `scripts/benchmark/tdec_composition/` (regenerate, do not edit) |

`records.csv` columns: `family` (collection batch: g4, g56, late3d, noble, maingroup, rare, silicon, pilot),
`compound`, `smiles`, `metal`, `role` (invention / comparative / reported), `value_c`, `value_kind`
(onset, extrapolated_onset, peak, tga_decomp, nmr_onset, isothermal_decomp, ald_window_max, stable_to),
`method`, `atmosphere`, `heating_rate`, `source_id` (patent number or DOI), `source_url`, `read`, `evidence`
(short paraphrase with a locator such as "Table 1, Comparative Example 2"; no quotations).

`read`: `verbatim` (209 rows) = the number was seen in the fetched page text; `summary` (51 rows) = it came from
a web-reader summary of the page and should be checked against the source before citing. 24 SMILES were drawn
from the compound name during review; those rows say so in `evidence`.

## Caveats

- **Values from different sources are not directly comparable.** The same compound measured as a DSC onset in
  two patents differs by 40-125 C (Ti(NMe2)4 229 vs 270; Ru(EtCp)2 320 vs 364; CpZr(NMe2)3 160 vs 285).
  Compare values only within a (source, value kind) group, or fit a per-source offset.
- Several patents do not say whether a DSC value is an onset or a peak; such rows are recorded as `onset` with
  a note in `evidence`. `isothermal_decomp` mixes multi-week storage tests and short reactor pyrolysis; filter
  on `method`.
- 51 rows are `summary`; 76 rows had no SMILES at collection time (24 drawn later, 52 left in
  `smiles_unresolved.csv`: structure only in a patent drawing, ligand defined elsewhere in the source,
  second-hand review citation, or not a single compound).
- Coverage is uneven (Al 25, Ti/Zr/Hf 34 modelled rows; Group 5/6 only 6 rows). Google Patents rate-limited
  automated reading during collection; patents left unread are listed in the LOG entry of 2026-12-22.

## Result (scripts/benchmark/tdec_composition, 2026-12-22; literature set rerun 2026-12-23)

- Zenodo (Kwak & Kang 2026, `../zenodo_ald_thermal_2026`): no composition model beats the global median
  (Si-free, 236 structures: median 126 C MAE, best model 125 C). The labels mix properties (TEOS 40 C, TMA 25 C,
  TTIP 977 C); two records of the same structure differ by 140 C on average.
- This set: 156 modelled rows (148 compounds, 24 metals, 55 source x kind groups). Within held-out sources, the
  random forest on metal + ligand features orders pairs correctly 0.63 of the time (chance 0.50), source
  bootstrap 95% CI 0.45-0.71: not distinguishable from chance yet.
- Group 4 amides only (`group4_amide_pairwise.py`, 30 rows, 104 within-source pairs): pathway features rank
  pairs inside the largest patent at 0.88 but held-out sources at 0.64; each ligand effect (chelate, pyrazolate,
  pendant donor) is measured in one source only.
