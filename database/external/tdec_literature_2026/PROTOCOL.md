# Collection protocol: thermal decomposition temperatures of ALD/CVD precursors

Goal: experimental thermal decomposition temperatures of neat molecular precursors, with the measurement
method recorded so that values from different sources can be aligned later.

## What counts
- Preferred: DSC decomposition (exothermic) onset / extrapolated onset / peak, TGA-derived decomposition
  temperature that the authors call decomposition, sealed-tube/ampoule NMR thermolysis onset, isothermal
  stability test temperature where decomposition was observed.
- Also record (different value_kind): ALD self-limiting window upper limit ("ald_window_max") when the source
  states the precursor decomposes above it.
- Do NOT record: melting/boiling points, vapor-pressure temperatures, flash/autoignition, SDS handling limits,
  "stable up to X" with no decomposition observed (record those only as value_kind "stable_to", a lower bound).

## Sources (in this order)
1. Precursor patents (Google Patents text pages, https://patents.google.com/patent/<number>/en; USPTO PDFs are
   scanned images and unreadable). Patents by precursor makers (ADEKA, Tosoh, DNF, Soulbrain, UP Chemical,
   Hansol, Air Liquide, Air Products/Versum, Merck/EMD, Sigma-Aldrich, SK Materials, Samsung, Entegris,
   Strem, Tanaka, JX/Nippon) usually report a DSC table with invention AND comparative compounds measured the
   same way. Comparative (prior-art) compounds are as valuable as invention compounds: always record them.
2. Peer-reviewed papers (open pages: PMC, RSC open, ACS abstracts, ChemRxiv, theses).

## Rules
- Only numbers you saw in the fetched text. Never fill a value from memory. If a value is only in a figure,
  skip it.
- `read` = "verbatim" if you saw the number in the page text yourself, "summary" if it only came from the
  fetch tool's summary.
- One row per (compound, source, value_kind). Keep every compound of a patent table, including ones outside
  your metal list (but note them).
- Give a SMILES you are confident in for each compound (neutral, metal bonded to donor atoms, e.g.
  CN(C)[Ti](N(C)C)(N(C)C)N(C)C ; for eta5-Cp write the ring bonded through one carbon, e.g. C1=CC=CC1 attached
  to the metal: [Zr](C1C=CC=C1)...). Leave smiles empty if you cannot draw it with confidence.
- No long quotations from sources; the `evidence` column is a short paraphrase with a locator
  (e.g. "Table 1, Comparative Example 2").

## Output
Append rows to your CSV file (header below, comma-separated, quote fields containing commas):
compound,smiles,metal,role,value_c,value_kind,method,atmosphere,heating_rate,source_id,source_url,read,evidence

- role: invention | comparative | reported (papers)
- value_kind: onset | extrapolated_onset | peak | tga_decomp | nmr_onset | isothermal_decomp | ald_window_max | stable_to
- source_id: patent number (e.g. US12421259B2) or DOI
