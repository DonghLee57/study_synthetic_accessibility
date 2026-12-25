# Evidence for the literature failed-precursor candidates (second pass 2026-12-19, third pass 2026-12-22)

For each record of `database/external/literature_failed_precursors_candidates.json`: the first-pass label, the verified label, why, and short verbatim quotes with the page, so each judgement can be checked in the paper.

Generated from the JSON `verification` blocks and `manifest.json` by `scripts/data/verify_failed_precursor_evidence.py --build`; the same script checks that every quote occurs on the cited page. Edit the JSON, not this file.

## How to check a quote

1. Open `pdf/<bib key>.pdf` (local copy, gitignored; `manifest.json` gives the download URL and `references.bib` the full reference).
2. Go to the page given (the PDF page index, 1 = first page of the file, not the journal page number).
3. Ctrl+F a few words of the quote. PDF text layers can drop subscript digits, ligatures (fi, fl, ft) and degree signs, so search a shorter part if the full quote is not found.
4. Two MDPI PDFs, `vikulova2024AgPrecursors` and `karakovskaya2021IrPtMOCVD`, contain a hidden second text layer from the review draft; Ctrl+F can land on the hidden copy. Use the open-access HTML (PMC / MDPI) if the highlight looks wrong.

## Labels

| verified label | meaning |
| :--- | :--- |
| negative | the source reports a failure or unsuitability, and no use was found |
| conditional | fails under one condition (temperature, co-reactant, storage, pressure) and is used under another: in the source, in another paper listed in `sources`, or as a positive in the project DB |
| not_failure | the source reports the compound as working or promising: remove it from a negative set |
| insufficient | only a relative weakness, an expectation, or a generic class statement: not enough for a failure label |
| unverified | there is no local copy of the deciding source, or the claim is not in the text that could be read; the note gives a provisional reading where there is one |

Confidence: **high** = the paper's own measurement with an explicit verdict; **medium** = a review or introduction statement, or own data without an explicit verdict; **low** = an expectation, an ambiguous sentence, or a patent background assertion.

The third pass re-read every quote in its context and searched other papers for a use of the negative compounds. Papers read only as an abstract or online are paraphrased under Why and Note; they have no quote, so the script does not check them.

## Summary

| verified label | records |
| :--- | ---: |
| negative | 41 |
| conditional | 29 |
| not_failure | 16 |
| insufficient | 11 |
| unverified | 7 |
| total | 104 |

| first pass -> verified | records |
| :--- | ---: |
| negative -> negative | 37 |
| conditional -> conditional | 21 |
| conditional -> not_failure | 16 |
| conditional -> insufficient | 8 |
| negative -> conditional | 8 |
| conditional -> negative | 4 |
| negative -> unverified | 4 |
| conditional -> unverified | 3 |
| negative -> insufficient | 3 |

### Records whose label changed (46)

| id | compound | first pass | verified | confidence |
| :--- | :--- | :--- | :--- | :--- |
| [LITNEG-001](#litneg-001) | Nb(NEt2)5 (pentakis(diethylamido)niobium) | negative | **unverified** | - |
| [LITNEG-002](#litneg-002) | Mo(NMe2)6 | negative | **unverified** | - |
| [LITNEG-003](#litneg-003) | Ta(NEt2)5 (PDEAT) | negative | **conditional** | medium |
| [LITNEG-009](#litneg-009) | (eta3-allyl)Co(CO)3 (unsubstituted) | negative | **conditional** | low |
| [LITNEG-011](#litneg-011) | Sr(thd)2 | conditional | **insufficient** | low |
| [LITNEG-013](#litneg-013) | Mg(thd)2 | conditional | **unverified** | - |
| [LITNEG-014](#litneg-014) | FeCp2 (ferrocene) | conditional | **unverified** | - |
| [LITNEG-015](#litneg-015) | Ru(acac)3 (also Ru(tfac)3) | conditional | **insufficient** | low |
| [LITNEG-017](#litneg-017) | Cu(I) guanidinate dimers [Cu(R2N-C(NiPr)2)]2 | negative | **conditional** | medium |
| [LITNEG-019](#litneg-019) | Me2Au(acac) | conditional | **not_failure** | medium |
| [LITNEG-020](#litneg-020) | Hf(BH4)4 (also Zr(BH4)4) | conditional | **not_failure** | medium |
| [LITNEG-021](#litneg-021) | Co2(CO)6(1-heptyne) | conditional | **not_failure** | high |
| [LITNEG-022](#litneg-022) | Me3Au(PMe3) | conditional | **not_failure** | medium |
| [LITNEG-025](#litneg-025) | [Ag(hfac)(glyme)] polyether adducts (diglyme, triglyme, tetraglyme) | negative | **conditional** | medium |
| [LITNEG-030](#litneg-030) | Ag S-donor chelate complex with Ag3S3 core (single-source Ag2S/Ag precursor) | negative | **conditional** | medium |
| [LITNEG-034](#litneg-034) | 1-methyl-1-propenylsilver (non-fluorinated sigma-organosilver) | negative | **insufficient** | low |
| [LITNEG-036](#litneg-036) | [HB(3,4,5-(CF3)3pz)3]Ag(CO) | conditional | **insufficient** | low |
| [LITNEG-038](#litneg-038) | Ag(I) aryloxide-PPh3 adduct with CH2NMe2-substituted phenoxide | conditional | **negative** | medium |
| [LITNEG-040](#litneg-040) | (1,5-cod)W(CO)4 | conditional | **not_failure** | medium |
| [LITNEG-043](#litneg-043) | [AuMe2(p-tolyl2dtc)] | conditional | **negative** | medium |
| [LITNEG-047](#litneg-047) | Ge(acac)(mdpa), Ge(acac)(edpa) | conditional | **negative** | medium |
| [LITNEG-049](#litneg-049) | [Ir(cod)(acac)] | conditional | **not_failure** | medium |
| [LITNEG-051](#litneg-051) | CuCl2 | negative | **insufficient** | low |
| [LITNEG-061](#litneg-061) | [Ni(acac)2]3 | negative | **conditional** | medium |
| [LITNEG-062](#litneg-062) | [Co(acac)2]4 | negative | **conditional** | medium |
| [LITNEG-064](#litneg-064) | [Zn(acac)2]n | negative | **conditional** | medium |
| [LITNEG-068](#litneg-068) | [Au(tBu2N3)]n (gold(I) 1,3-di-tert-butyltriazenide, dimer and tetramer) | conditional | **not_failure** | high |
| [LITNEG-069](#litneg-069) | [Ag(tBu2N3)]n (silver(I) 1,3-di-tert-butyltriazenide) | conditional | **not_failure** | high |
| [LITNEG-070](#litneg-070) | Group 11 1,3-diaryltriazenides | conditional | **insufficient** | low |
| [LITNEG-071](#litneg-071) | Au(I) amidinates, monocyclic and bicyclic | conditional | **not_failure** | medium |
| [LITNEG-074](#litneg-074) | [Ag(tBuNHC)(fod)] | conditional | **not_failure** | medium |
| [LITNEG-078](#litneg-078) | [Ce(bedmg)3] and [Ce(dpdeg)3] (tris-guanidinates, asymmetric tBu/Et or NEt2 backbone) | negative | **insufficient** | medium |
| [LITNEG-079](#litneg-079) | [Ce(dpdmg)3] and [Yb(dpdmg)3] | conditional | **not_failure** | high |
| [LITNEG-080](#litneg-080) | [Ce(beamd)3] (asymmetric tBu/Et amidinate) | conditional | **insufficient** | medium |
| [LITNEG-084](#litneg-084) | [Sr(ddemamb)(tmhd)]2 | conditional | **negative** | medium |
| [LITNEG-087](#litneg-087) | [Cu(tBuNHC)(NacNacMe)] and [Cu(tBuNHC)(NacacMe)] | conditional | **not_failure** | high |
| [LITNEG-088](#litneg-088) | [Ag(tBuNHC)(NacNacMe)] and [Ag(tBuNHC)(NacacMe)] | conditional | **not_failure** | high |
| [LITNEG-090](#litneg-090) | La(iPrCp)3 | conditional | **not_failure** | medium |
| [LITNEG-092](#litneg-092) | Zr(NMe2)4 (TDMAZ) | conditional | **not_failure** | high |
| [LITNEG-097](#litneg-097) | (MeCp)2ZrMe2 (bis(methylcyclopentadienyl)dimethylzirconium) | negative | **unverified** | - |
| [LITNEG-098](#litneg-098) | Hf(NEtMe)4 (TEMAH) | conditional | **insufficient** | medium |
| [LITNEG-099](#litneg-099) | Ti(NMe2)4 (TDMAT) | conditional | **not_failure** | high |
| [LITNEG-100](#litneg-100) | Er(tBuNC(Me)NtBu)3 (erbium tris(N,N'-di-tert-butylacetamidinate)) | conditional | **unverified** | - |
| [LITNEG-101](#litneg-101) | Er(thd)3 | conditional | **insufficient** | low |
| [LITNEG-102](#litneg-102) | Er enaminolate complexes (compounds 1-3 of the dissertation) | negative | **unverified** | - |
| [LITNEG-103](#litneg-103) | Ge(II) and Pb(II) amidinates | conditional | **insufficient** | low |

## Records

### LITNEG-001

**Nb(NEt2)5 (pentakis(diethylamido)niobium)** (Nb)  
First pass: negative -> verified: **unverified**, confidence: -

Why: No local copy of the primary paper (Bradley 1962, abstract read). The 1971 RSC paper is paywalled and the DTIC report (AD0623088) returned an HTML page, not the PDF.


Note: Third pass (2026-12-22): primary paper found, abstract read: with LiNR2 the reduction to Nb(IV) grows with the alkyl chain, only Nb(NMe2)5 was isolated of the NMe2/NEt2/NPr2/NBu2 series and the others gave Nb(NR2)4 on distillation; the NMeBu and piperidino pentakis amides were also isolated. Provisional reading: negative. The label stays unverified until a local copy allows the quote check.

### LITNEG-002

**Mo(NMe2)6** (Mo)  
First pass: negative -> verified: **unverified**, confidence: -

Why: Source not obtained: J. Chem. Soc. Faraday Trans. 1 (1979) is paywalled; the book excerpt is not a citable source.


Note: Third pass (2026-12-22): the abstract of Adedeji 1979 (read) calls Mo(NMe2)6 an unknown compound and only estimates its enthalpy. Provisional reading: negative. The label stays unverified until a local copy allows the quote check.

### LITNEG-003

**Ta(NEt2)5 (PDEAT)** (Ta)  
First pass: negative -> verified: **conditional**, confidence: medium

Why: Fails: PDEAT decomposes to an imide on heating and cannot be vacuum-distilled (ATMI patent; the abstract of Bradley 1962 reports the same decomposition). Used: thermal MOCVD of Ta-C-N films at <= 400 degC (Jun 1998) and CVD of TaN with NH3 (Cho 1998), abstracts read.

- `chen2006US20060013943`, p. 6, `pdf/chen2006US20060013943.pdf`: "readily decomposing to a tantalum imide Species"
- `chen2006US20060013943`, p. 6, `pdf/chen2006US20060013943.pdf`: "unsatisfactory as a liquid Source reagent for TaN barrier layer formation"
- `chen2006US20060013943`, p. 13, `pdf/chen2006US20060013943.pdf`: "PDEAT and pentaethylmethylaminotantalum (PEMAT) are unstable and cannot be purified by vacuum distillation"

Note: Third pass (2026-12-22): negative -> conditional. The patent reports no use, but other papers deposited films from PDEAT.

### LITNEG-004

**DMEAA (AlH3·NMe2Et)** (Al)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: The patent calls DMEAA a typical Al CVD precursor and also says it is thermally unstable at room temperature and decomposes in the storage container.

- `shin2011US7985450`, p. 2, `pdf/shin2011US7985450.pdf`: "has been a typical precursor compound for Al CVD"
- `shin2011US7985450`, p. 2, `pdf/shin2011US7985450.pdf`: "because DMEAA is thermally unstable at room temperature"

### LITNEG-005

**InCp (cyclopentadienylindium(I))** (In)  
First pass: conditional -> verified: **conditional**, confidence: medium
  
In the project DB as a positive: EXT-ALD-123

Why: Review statement: InCp works for In2O3 ALD but cannot be used for InN ALD. The patent part of the record (InCp unstable in the liquid state, citing JP 2018-90855) was not found in the US 11859283 B2 text; that patent only says InCp* decomposes slightly with donor solvents.

- `pedersen2023InNALD`, p. 9, `pdf/pedersen2023InNALD.pdf`: "InCp can thus not be used in ALD of InN"

Note: US 11859283 B2 PDF has no text layer; its Google Patents full text was searched instead. Third pass (2026-12-22): the liquid-state instability claim (not found in the source) and the InCp* remark (another compound) removed from mechanism; failure_stage storage -> reactivity.

### LITNEG-006

**Co2(CO)8** (Co)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Patent comparative example: Co2(CO)8 stored in N2 with 1 ppm O2 at 40 degC converts to Co4(CO)12 (6 % after one month). Co2(CO)8 has been used for Co ALD (Franz 2023 intro), with heavy carbon contamination.

- `nishimura2015US9126849`, p. 8, `pdf/nishimura2015US9126849.pdf`: "change rate after 1 month of storage at 40"
- `franz2023CoHeptyneALD`, p. 2, `pdf/franz2023CoHeptyneALD.pdf`: "Kim et al. have reported the ALD of Co with Co2(CO)8"

Note: Third pass (2026-12-22): the quoted paper added to sources; it was missing there.

### LITNEG-007

**Al(OiPr)3 (aluminum tri-isopropoxide)** (Al)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: IBM patent: Al(OiPr)3 is the LPCVD source, but prolonged storage below 80 degC changes its melting point, probably by conversion to the involatile tetramer, and growth rates were poorly reproducible.

- `barbee1996US5540777`, p. 9, `pdf/barbee1996US5540777.pdf`: "Prolonged storage at temperatures below 80"
- `barbee1996US5540777`, p. 9, `pdf/barbee1996US5540777.pdf`: "phase transformation to the involatile tetramer"

### LITNEG-008

**TEMAZ (Zr(NEtMe)4)** (Zr)  
First pass: conditional -> verified: **conditional**, confidence: medium
  
In the project DB as a positive: PREC_HK_04

Why: ATMI application: TEMAZ is a good current precursor but not suitable for the 4x nm node because of its thermal window (<230 degC). The storage discoloration claim attributed to US 9273391 B2 was not found in that patent; the ATMI application itself reports only about 2 % decomposition after 2 months at 110 degC.

- `xu2010US20100270508`, p. 18, `pdf/xu2010US20100270508.pdf`: "TEMAZ is not suitable for the 4xnm node due to its limited thermal window"
- `xu2010US20100270508`, p. 20, `pdf/xu2010US20100270508.pdf`: "frequently decomposes prematurely in ALD applications"

Note: Third pass (2026-12-22): the storage discoloration claim and the ~240 degC value (not found in the sources) removed from mechanism; failure_stage storage -> deposition.

### LITNEG-009

**(eta3-allyl)Co(CO)3 (unsubstituted)** (Co)  
First pass: negative -> verified: **conditional**, confidence: low

Why: Patent (Sigma-Aldrich): ALD is not attainable with (allyl)Co(CO)3 because it decomposes at low temperature. The same patent calls it the previously used precursor, cites its use in MOCVD (Dickson 1996) and says its films hold too much carbon (> 3 %).

- `odedra2015US9028917`, p. 15, `pdf/odedra2015US9028917.pdf`: "not attainable with (allyl)Co(CO) due to its low thermal decomposition temperature"
- `odedra2015US9028917`, p. 10, `pdf/odedra2015US9028917.pdf`: "previously used unsubstituted precursor"
- `odedra2015US9028917`, p. 10, `pdf/odedra2015US9028917.pdf`: "yield metal film layers which contain an impermissible level of carbon incorporation"

Note: Third pass (2026-12-22): negative -> conditional; failure_stage evaporation -> deposition, because the claim is decomposition in the ALD temperature range.

### LITNEG-010

**Ba(thd)2 ([Ba(thd)2]4)** (Ba)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: TNO patent: Ba(thd)2 dissociates partially during evaporation, so its vapor concentration falls with time; Ba beta-diketonates decompose rapidly at >= 200 degC. Ba(thd)2 is still named as a volatile, used precursor (Park 2023 intro).

- `timmer1991EP0405634`, p. 3, `pdf/timmer1991EP0405634.pdf`: "its concentration in the vapor phase diminishes as a function of time"
- `park2023BaComplexes`, p. 1, `pdf/park2023BaComplexes.pdf`: "the instability of the β-diketonate precursors at their evaporation temperatures"

Note: Third pass (2026-12-22): the quoted paper added to sources; it was missing there.

### LITNEG-011

**Sr(thd)2** (Sr)  
First pass: conditional -> verified: **insufficient**, confidence: low
  
In the project DB as a positive: EXT-ALD-049

Why: Only class-level statements (Sr and Ba complexes tend to oligomerize; homoleptic Sr beta-diketonates polymerize); neither source names Sr(thd)2 as failed. The record's second source, PMC10308515, is a Ba-complex paper (Park 2023), not a group-2 review.

- `cameron2012US8168811`, p. 3, `pdf/cameron2012US8168811.pdf`: "both Sr and Ba tend to form polymeric or oligomeric complexes"
- `park2021SrComplexes`, p. 1, `pdf/park2021SrComplexes.pdf`: "homoleptic strontium complexes with β-diketonate ligands often polymerize"

Note: Third pass (2026-12-22): the quoted paper added to sources; it was missing there.

### LITNEG-012

**La(thd)3** (La)  
First pass: conditional -> verified: **conditional**, confidence: medium
  
In the project DB as a positive: EXT-ALD-036

Why: Introduction of an ALD paper: La(thd)3 is polynuclear with a high melting point and poor volatility (evaporation 180 degC in ALD). The need for ozone is a class statement (Kaur 2021, introduction).

- `zhao2023LathdDMEA`, p. 1, `pdf/zhao2023LathdDMEA.pdf`: "most lanthanide β-diketonates are polynuclear structures with high melting points and poor volatility, such as La(thd)3"
- `kaur2021CeYbGuanidinates`, p. 2, `pdf/kaur2021CeYbGuanidinates.pdf`: "often require strong oxidizing agents such as ozone"

Note: Third pass (2026-12-22): the 0.36 A/cycle value (no source) removed from mechanism; the low reactivity is supported only at class level.

### LITNEG-013

**Mg(thd)2** (Mg)  
First pass: conditional -> verified: **unverified**, confidence: -
  
In the project DB as a positive: EXT-ALD-096

Why: The cited source (PMC8223417 = Park et al. 2021, a Sr-complex paper) does not mention Mg(thd)2 or its reactivity with water.


Note: Third pass (2026-12-22): primary paper found, abstract read: [Mg2(thd)4] volatilizes completely and gives MgO by ALD with H2O2 at 325-425 degC. The missing reactivity with water is not in the abstract and stays unconfirmed.

### LITNEG-014

**FeCp2 (ferrocene)** (Fe)  
First pass: conditional -> verified: **unverified**, confidence: -
  
In the project DB as a positive: EXT-ALD-046

Why: Source not obtained: Yu 2021 (CrystEngComm, d0ce01252a) is open access, but the publisher site refuses automated downloads; Martinson 2011 (J. Phys. Chem. C) is paywalled (abstract read).


Note: Third pass (2026-12-22): the ozone process is confirmed (Martinson 2011, abstract read: self-limiting at 200 degC; Kalam 2018, read online: very long pulses needed at 200 degC). The result without iron for water (Yu 2021, supporting information) could not be read.

### LITNEG-015

**Ru(acac)3 (also Ru(tfac)3)** (Ru)  
First pass: conditional -> verified: **insufficient**, confidence: low

Why: Generic list statement in the introduction: several Ru complexes (the list includes ruthenocene, a working precursor) are not used at large scale for poor thermal stability or laborious synthesis. Not a failure report for Ru(acac)3.

- `lai2003RuCVDSource`, p. 1, `pdf/lai2003RuCVDSource.pdf`: "poor thermal stabilities, or the involvement of laborious synthetic manipulations"

### LITNEG-016

**CuCl** (Cu)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Review: CuCl gave conductive Cu films by CVD but needs 300-350 degC to volatilize.

- `gordon2015CuPrecursors`, p. 5, `pdf/gordon2015CuPrecursors.pdf`: "This precursor required an extremely high temperature to volatilize"

### LITNEG-017

**Cu(I) guanidinate dimers [Cu(R2N-C(NiPr)2)]2** (Cu)  
First pass: negative -> verified: **conditional**, confidence: medium

Why: Review: Cu(I) guanidinates deposit Cu without a reducing gas at 225 degC (beta-hydrogen elimination), i.e. they decompose; [Cu(iPr-guan)]2 was used for pulsed CVD of Cu at 200 degC.

- `gordon2015CuPrecursors`, p. 8, `pdf/gordon2015CuPrecursors.pdf`: "copper metal was found to deposit without a reducing gas at 225"
- `gordon2015CuPrecursors`, p. 8, `pdf/gordon2015CuPrecursors.pdf`: "Cu(I) guanidinates decompose by β-hydrogen elimination"

### LITNEG-018

**Ag(I) guanidinates (trinuclear)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review statement: trinuclear Ag guanidinates decompose during sublimation.

- `vikulova2024AgPrecursors`, p. 16, `pdf/vikulova2024AgPrecursors.pdf`: "trinuclear guanidinates decompose during sublimation"

### LITNEG-019

**Me2Au(acac)** (Au)  
First pass: conditional -> verified: **not_failure**, confidence: medium

Why: Listed among the existing precursors to Au thin films ([AuMe2(bdk)], bdk = acac or thd; Brown 2025, Fig. 1) and used for Au CVD (Tsarapkin 2024, read online). The > 120 degC statement comes from an electron-beam deposition study in which thermal decomposition starts to compete with the electron-induced one (Carden 2019, p. 2, read online): normal behaviour of a CVD precursor, not a failure.

- `brown2025AuDtc`, p. 1, `pdf/brown2025AuDtc.pdf`: "Existing precursors to Au thin films via ALD"

Note: Third pass (2026-12-22): unverified -> not_failure; the > 120 degC statement is now traced.

### LITNEG-020

**Hf(BH4)4 (also Zr(BH4)4)** (Hf)  
First pass: conditional -> verified: **not_failure**, confidence: medium

Why: The poster calls Zr(BH4)4 and Hf(BH4)4 well-established CVD precursors for borides and measures Tdec = 130.4 / 136.4 degC. Being a single-source CVD precursor rather than an ALD one is not a failure.

- `burkmann2024ZrHfBoranatePoster`, p. 1, `pdf/burkmann2024ZrHfBoranatePoster.pdf`: "are well established precursors for the chemical vapor deposition of borides"

### LITNEG-021

**Co2(CO)6(1-heptyne)** (Co)  
First pass: conditional -> verified: **not_failure**, confidence: high

Why: The paper itself reports a working ALD process (window 50-110 degC); decomposition from 125 degC only marks the upper end of the window, as for any ALD precursor.

- `franz2023CoHeptyneALD`, p. 1, `pdf/franz2023CoHeptyneALD.pdf`: "decomposition occurs at temperatures of 125 °C and above, resulting in a film growth in chemical vapour deposition mode"

### LITNEG-022

**Me3Au(PMe3)** (Au)  
First pass: conditional -> verified: **not_failure**, confidence: medium

Why: The cited open-access paper (PMC10176613 = Vihervaara 2023) names Me3Au(PMe3) as the precursor of the first two gold PEALD processes. The surface-instability claim of the record is not in it (the PCCP surface study was not identified).

- `vihervaara2023AuThermalALD`, p. 1, `pdf/vihervaara2023AuThermalALD.pdf`: "The first gold ALD process9 was plasma-enhanced ALD (PEALD) and used trimethyl(trimethylphosphine)gold(III)"

Note: Third pass (2026-12-22): no source found for the surface-instability claim in mechanism; it is now marked as a first-pass claim.

### LITNEG-023

**Ag(I) beta-diketonates, base-free (e.g. [Ag(hfac)]n, [Ag(acac)]n)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: base-free Ag beta-diketonates do not vaporize even in vacuum and are unsuitable for classical MOCVD.

- `vikulova2024AgPrecursors`, p. 9, `pdf/vikulova2024AgPrecursors.pdf`: "even in vacuum conditions, vaporization is not observed"

Note: The first pass cited only Vikulova 2022 (the review's ref 64), which does not contain this sentence; the review, where the sentence is, is now listed as the first source.

### LITNEG-024

**[Ag(hfac)(SR2)] (R2S = SMe2, SEt2, SnPr2, SnBu2, 1,4-oxathiane)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: the thioether adducts [Ag(hfac)(SR2)] decomposed even at reduced pressure.

- `vikulova2024AgPrecursors`, p. 13, `pdf/vikulova2024AgPrecursors.pdf`: "decomposition was observed even at reduced pressure (0.05 Torr)"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-025

**[Ag(hfac)(glyme)] polyether adducts (diglyme, triglyme, tetraglyme)** (Ag)  
First pass: negative -> verified: **conditional**, confidence: medium

Why: Fails: the glyme adducts of Ag(hfac) were low-melting but all decomposed at atmospheric and low pressure (review). Used: the triglyme adduct [Ag(triglyme)2][Ag(hfac)2] gave pure Ag coatings by aerosol-assisted MOCVD (Liu 2017, the review's ref 36, abstract read).

- `vikulova2024AgPrecursors`, p. 13, `pdf/vikulova2024AgPrecursors.pdf`: "all adducts decomposed at both atmospheric and low pressure"
- `vikulova2024AgPrecursors`, p. 38, `pdf/vikulova2024AgPrecursors.pdf`: "Deposition of metallic silver coatings by Aerosol Assisted MOCVD"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source. Third pass (2026-12-22): negative -> conditional; ref 36 identified (its DOI was missing).

### LITNEG-026

**[Ag(3,5-tBu2pz)]3 (non-fluorinated silver pyrazolate)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: the non-fluorinated Ag pyrazolate decomposed on heating (the fluorinated one is the working precursor).

- `vikulova2024AgPrecursors`, p. 17, `pdf/vikulova2024AgPrecursors.pdf`: "The non-fluorinated complex decomposed upon heating"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-027

**Ag methanesulfonate and methanedisulfonate (base-free)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: Ag methane(di)sulfonates were not volatile.

- `vikulova2024AgPrecursors`, p. 23, `pdf/vikulova2024AgPrecursors.pdf`: "which were not volatile"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-028

**Ag(I) N-hydroxysuccinimide (base-free)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: the Ag N-hydroxysuccinimide complex decomposes on heating, probably because it is polymeric.

- `vikulova2024AgPrecursors`, p. 23, `pdf/vikulova2024AgPrecursors.pdf`: "the complex decomposes upon heating, likely due to its polymeric structure"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-029

**Ag(I) beta-ketoiminate phosphine adducts, non-fluorinated** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: the non-fluorinated beta-ketoiminate phosphine adducts all decomposed on heating; only the fluorinated ones worked (AA-MOCVD).

- `vikulova2024AgPrecursors`, p. 24, `pdf/vikulova2024AgPrecursors.pdf`: "All of these adducts decomposed upon heating"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-030

**Ag S-donor chelate complex with Ag3S3 core (single-source Ag2S/Ag precursor)** (Ag)  
First pass: negative -> verified: **conditional**, confidence: medium

Why: Review: the Ag3S3 complex is not volatile enough for classical CVD, but gave a metal film zone in AA-MOCVD at 475-525 degC.

- `vikulova2024AgPrecursors`, p. 26, `pdf/vikulova2024AgPrecursors.pdf`: "the complex was not volatile enough to be used in classical CVD; however, in AA-MOCVD"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-031

**Ag(PPh3)(eta5-Cp)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: Ag(PPh3)(eta5-Cp) decomposes within minutes at room temperature.

- `vikulova2024AgPrecursors`, p. 28, `pdf/vikulova2024AgPrecursors.pdf`: "decomposes within a few minutes at room temperature"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source. Third pass (2026-12-22): truncated URL fixed.

### LITNEG-032

**Ag(PBu3)(1,2,4-(SiMe3)3C5H2)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: the bulky silyl-Cp phosphine adduct only raises the decomposition temperature to 32 degC.

- `vikulova2024AgPrecursors`, p. 28, `pdf/vikulova2024AgPrecursors.pdf`: "increased the decomposition temperature to 32"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-033

**Ag(PEt3)(C5Ph5)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: with C5Ph5 and PEt3 the decomposition temperature rises only to 40 degC.

- `vikulova2024AgPrecursors`, p. 28, `pdf/vikulova2024AgPrecursors.pdf`: "increase only up to 40"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-034

**1-methyl-1-propenylsilver (non-fluorinated sigma-organosilver)** (Ag)  
First pass: negative -> verified: **insufficient**, confidence: low

Why: The review sentence contradicts itself (decomposes at room temperature and is stable up to 175 degC) and the primary paper (Miller 1969, on the perfluoro compound) was not read.

- `vikulova2024AgPrecursors`, p. 28, `pdf/vikulova2024AgPrecursors.pdf`: "decomposes at room temperature and is stable up to 175"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-035

**Ag(I) carboxylates (polymeric, base-free)** (Ag)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Review: at atmospheric pressure all Ag carboxylates decompose to Ag + CO2 before or during melting; in vacuum most sublime at least partly. The primary TG study (N2, atmospheric) finds decomposition to Ag at 215-465 degC.

- `vikulova2024AgPrecursors`, p. 6, `pdf/vikulova2024AgPrecursors.pdf`: "At atmospheric pressure, all silver carboxylates decompose with the release of metal and carbon dioxide before or during melting"
- `vikulova2024AgPrecursors`, p. 6, `pdf/vikulova2024AgPrecursors.pdf`: "in vacuum, most of the complexes shown in Figure 2 are capable of sublimation"
- `szczesny2013AgCarboxylates`, p. 1, `pdf/szczesny2013AgCarboxylates.pdf`: "decomposed in one- or multistep processes with metallic silver formation in the range 215"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-036

**[HB(3,4,5-(CF3)3pz)3]Ag(CO)** (Ag)  
First pass: conditional -> verified: **insufficient**, confidence: low

Why: Review expectation only: the adducts are not expected to be volatile; no evaporation test is reported.

- `vikulova2024AgPrecursors`, p. 27, `pdf/vikulova2024AgPrecursors.pdf`: "not expected to exhibit significant volatility"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source.

### LITNEG-037

**Ag(I) alkoxides (non-fluorinated)** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review cites the known instability of Ag alkoxides (primary paper title: 'The Instability of Silver Alkoxides'). Bulky fluorinated alkoxides are the exception: AgOC(CF3)3 sublimes at 130 degC / 0.0075 Torr.

- `vikulova2024AgPrecursors`, p. 22, `pdf/vikulova2024AgPrecursors.pdf`: "the known instability of the corresponding derivatives"
- `vikulova2024AgPrecursors`, p. 22, `pdf/vikulova2024AgPrecursors.pdf`: "the ability of the complex to sublime at 130"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source. Third pass (2026-12-22): restricted to non-fluorinated alkoxides.

### LITNEG-038

**Ag(I) aryloxide-PPh3 adduct with CH2NMe2-substituted phenoxide** (Ag)  
First pass: conditional -> verified: **negative**, confidence: medium

Why: Review (TGA, atmospheric pressure): the CH2NMe2-substituted aryloxide adduct decomposes at 55 degC versus 195 degC for the Cl analogue; the PPh3 adducts of this class were ineffective even in AA-MOCVD.

- `vikulova2024AgPrecursors`, p. 22, `pdf/vikulova2024AgPrecursors.pdf`: "55 °C (R = CH2N(CH3)2) << 195 °C (Cl)"
- `vikulova2024AgPrecursors`, p. 22, `pdf/vikulova2024AgPrecursors.pdf`: "were ineffective even in the AA-MOCVD process"

Note: The first pass cited only the primary paper (not read); the review, the text actually read, is now listed as the first source. Third pass (2026-12-22): 'no use reported' replaced by the review's explicit verdict.

### LITNEG-039

**(mes)W(CO)3 (mesitylene tungsten tricarbonyl)** (W)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA plus ALD attempts: high residue and no reliable ALD growth under any condition tried.

- `currie2024WTGA`, p. 6, `pdf/currie2024WTGA.pdf`: "reliable ALD growth could not be achieved under any of the conditions"

### LITNEG-040

**(1,5-cod)W(CO)4** (W)  
First pass: conditional -> verified: **not_failure**, confidence: medium

Why: The authors judge (1,5-cod)W(CO)4 likely adaptable to ALD despite higher-than-average residue.

- `currie2024WTGA`, p. 5, `pdf/currie2024WTGA.pdf`: "is likely adaptable to an ALD growth process"

### LITNEG-041

**[AuCl2(Et2dtc)] (and the class [AuCl2(dtc)])** (Au)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA: [AuCl2(dtc)] are unsuitable ALD precursors even as pure crystals.

- `brown2025AuDtc`, p. 4, `pdf/brown2025AuDtc.pdf`: "are unsuitable ALD precursors even when used in a pure, crystalline form"

### LITNEG-042

**[Au(dtc)]n gold(I) dithiocarbamates (e.g. [Au(Et2dtc)]n)** (Au)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA: [Au(dtc)]n are not good precursors for gold ALD.

- `brown2025AuDtc`, p. 5, `pdf/brown2025AuDtc.pdf`: "are not good precursors for the ALD of gold thin films"

Note: Third pass (2026-12-22): residue of the matched positive [AuMe2(Et2dtc)] corrected: ~20 % in this paper (p. 4), not little.

### LITNEG-043

**[AuMe2(p-tolyl2dtc)]** (Au)  
First pass: conditional -> verified: **negative**, confidence: medium

Why: Own TGA: two-step mass loss; the authors conclude the diaryl-dtc complexes are unlikely to make good ALD precursors.

- `brown2025AuDtc`, p. 5, `pdf/brown2025AuDtc.pdf`: "were unlikely to make good ALD precursors"

### LITNEG-044

**Ge(acac)(mpa) (mpa = N-methoxypropanamidate)** (Ge)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own TGA: complexes 3-7 leave high residues (3: 47.1 %, 5: 32.2 %, 7: 42.9 %) with poor vaporization; Ge(tmhd)Cl is the ALD precursor of the paper.

- `choi2023GeHeteroleptic`, p. 9, `pdf/choi2023GeHeteroleptic.pdf`: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"

### LITNEG-045

**Ge(acac)(empa) (empa = N-ethoxy-2-methylpropanamidate)** (Ge)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own TGA: complexes 3-7 leave high residues (3: 47.1 %, 5: 32.2 %, 7: 42.9 %) with poor vaporization; Ge(tmhd)Cl is the ALD precursor of the paper.

- `choi2023GeHeteroleptic`, p. 9, `pdf/choi2023GeHeteroleptic.pdf`: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"

### LITNEG-046

**Ge(acac)(mba) (mba = N-methoxybenzamidate)** (Ge)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own TGA: complexes 3-7 leave high residues (3: 47.1 %, 5: 32.2 %, 7: 42.9 %) with poor vaporization; Ge(tmhd)Cl is the ALD precursor of the paper.

- `choi2023GeHeteroleptic`, p. 9, `pdf/choi2023GeHeteroleptic.pdf`: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"

### LITNEG-047

**Ge(acac)(mdpa), Ge(acac)(edpa)** (Ge)  
First pass: conditional -> verified: **negative**, confidence: medium

Why: Split: Ge(acac)(mdpa) (4, 15.4 %) and Ge(acac)(edpa) (6, 18.1 %) fall in the authors' poorly vaporizing group 3-7. Ge(tmhd)(mba) (12, 12.5 %) belongs to the tmhd group the authors call volatile and is removed from this record.

- `choi2023GeHeteroleptic`, p. 9, `pdf/choi2023GeHeteroleptic.pdf`: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"

Note: Third pass (2026-12-22): the 12.5 % value of the removed Ge(tmhd)(mba) deleted from mechanism.

### LITNEG-048

**Ir(acac)3** (Ir)  
First pass: conditional -> verified: **conditional**, confidence: medium
  
In the project DB as a positive: EXT-ALD-127

Why: Review: Ir(acac)3 is the most common Ir precursor, but its vapor is so stable in H2 that deposition needs >460 degC. In the project DB as a positive (EXT-ALD-127).

- `karakovskaya2021IrPtMOCVD`, p. 13, `pdf/karakovskaya2021IrPtMOCVD.pdf`: "which requires high deposition temperatures (>460"

### LITNEG-049

**[Ir(cod)(acac)]** (Ir)  
First pass: conditional -> verified: **not_failure**, confidence: medium

Why: Review: [Ir(cod)(acac)] sublimes with partial decomposition (3.4 % residue) but was used for Ir MOCVD since 1967 and for PtIr co-deposition.

- `karakovskaya2021IrPtMOCVD`, p. 28, `pdf/karakovskaya2021IrPtMOCVD.pdf`: "passes into the gaseous phase with partial decomposition (3.4 mass.% residue)"
- `karakovskaya2021IrPtMOCVD`, p. 14, `pdf/karakovskaya2021IrPtMOCVD.pdf`: "were deposited from [Ir(cod)(OMe)]2 and [Ir(cod)(acac)] in the presence of hydrogen"

### LITNEG-050

**Me(R)PtQ2 with Q = nitrile (HCN, RCN)** (Pt)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review: the nitrile complexes have the lowest thermal stability, gave films with up to 40 at.% C and found no real application in MOCVD.

- `karakovskaya2021IrPtMOCVD`, p. 19, `pdf/karakovskaya2021IrPtMOCVD.pdf`: "Q = RCN, nbd and their derivatives possess the lowest thermal stability"
- `karakovskaya2021IrPtMOCVD`, p. 17, `pdf/karakovskaya2021IrPtMOCVD.pdf`: "have not found a real application in MOCVD processes"

Note: Third pass (2026-12-22): Me2Pt(nbd) removed from the record. The same review lists it as a liquid-delivery MOCVD precursor (Table 7, p. 26, ref 78) and counts Me2Pt(Q) among the most widely used Pt precursors (p. 24).

### LITNEG-051

**CuCl2** (Cu)  
First pass: negative -> verified: **insufficient**, confidence: low

Why: The 2015 review knows no CVD or ALD process with CuCl2 and presumes low volatility (no measurement). That is outdated: Ghiyasi 2022 obtained Cu-Zn films from CuCl2 + diethylzinc in preliminary ALD tests (full text read online).

- `gordon2015CuPrecursors`, p. 7, `pdf/gordon2015CuPrecursors.pdf`: "There are no known CVD or ALD processes using copper(II) chloride"

Note: Third pass (2026-12-22): negative -> insufficient. Non-use is not a failure report, and a later paper reports a use.

### LITNEG-052

**[Cu(iPr-amd)]2 (copper(I) N,N'-diisopropylacetamidinate)** (Cu)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Review: [Cu(iPr-amd)]2 was used for Cu CVD (200-300 degC with H2) but decomposes slowly from 140 degC, faster above 200 degC.

- `gordon2015CuPrecursors`, p. 8, `pdf/gordon2015CuPrecursors.pdf`: "[Cu(iPr-amd)]2 was used for CVD deposition of copper metal in 2009"
- `gordon2015CuPrecursors`, p. 8, `pdf/gordon2015CuPrecursors.pdf`: "very slow decomposition at 140"

### LITNEG-053

**Ce(thd)3(MOMA) (MOMA = N-(2-methoxyethyl)methylamine)** (Ce)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own TGA and verdict: the adducts with a mixed O,N-donor neutral ligand (3: 0.01 %, 4: 1.02 % residue) lose the neutral ligand on heating and were judged unsuitable; the MEDA adduct 2 is the ALD precursor.

- `zhao2024CeHeteroleptic`, p. 6, `pdf/zhao2024CeHeteroleptic.pdf`: "which was not suitable as ALD precursor"

### LITNEG-054

**Ce(thd)3(DMDE) (DMDE = N,N-dimethylethanolamine)** (Ce)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own TGA and verdict: the adducts with a mixed O,N-donor neutral ligand (3: 0.01 %, 4: 1.02 % residue) lose the neutral ligand on heating and were judged unsuitable; the MEDA adduct 2 is the ALD precursor.

- `zhao2024CeHeteroleptic`, p. 6, `pdf/zhao2024CeHeteroleptic.pdf`: "which was not suitable as ALD precursor"

### LITNEG-055

**[Tm(tfaa)3(DME)] (tfaa = trifluoroacetylacetonate)** (Tm)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own sublimation tests: the authors conclude compound 5 is not a suitable volatile precursor.

- `fuhrmann2023TmFluoroacac`, p. 15, `pdf/fuhrmann2023TmFluoroacac.pdf`: "Thus, 5 is not a suitable volatile precursor material"

### LITNEG-056

**[Tm(tfaa)3(H2O)2]** (Tm)  
First pass: negative -> verified: **negative**, confidence: low

Why: The hydrate 2a is unstable (it loses water and turns into 1); a statement about the hydrate, not about volatility.

- `fuhrmann2023TmFluoroacac`, p. 15, `pdf/fuhrmann2023TmFluoroacac.pdf`: "[Tm(tfaa)3(H2O)2] (2a) is unstable"

### LITNEG-057

**[Tm(hfaa)3(H2O)2]** (Tm)  
First pass: conditional -> verified: **conditional**, confidence: low

Why: Complex 3 is volatile but slowly decomposes at 100 degC in vacuo.

- `fuhrmann2023TmFluoroacac`, p. 14, `pdf/fuhrmann2023TmFluoroacac.pdf`: "Complex 3 slowly decomposes at 100"

### LITNEG-058

**Acetylruthenocene CpRu(C5H4C(O)Me)** (Ru)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA and sublimation-pressure study: compounds 5, 7 and 8 are not recommended as CVD precursors (numbering checked in the experimental section).

- `siddiqi2010Ruthenocenes`, p. 11, `pdf/siddiqi2010Ruthenocenes.pdf`: "not recommended to be used as CVD precursors"

Note: DOI typo in the first-pass citation fixed (10.3390/ma3021172). Third pass (2026-12-22): the same typo corrected in the citation text as well.

### LITNEG-059

**CpRu(C5H4C(O)(CH2)3CO2H)** (Ru)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA and sublimation-pressure study: compounds 5, 7 and 8 are not recommended as CVD precursors (numbering checked in the experimental section).

- `siddiqi2010Ruthenocenes`, p. 11, `pdf/siddiqi2010Ruthenocenes.pdf`: "not recommended to be used as CVD precursors"

### LITNEG-060

**CpRu(C5H4C(O)(CH2)2CO2H)** (Ru)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA and sublimation-pressure study: compounds 5, 7 and 8 are not recommended as CVD precursors (numbering checked in the experimental section).

- `siddiqi2010Ruthenocenes`, p. 11, `pdf/siddiqi2010Ruthenocenes.pdf`: "not recommended to be used as CVD precursors"

### LITNEG-061

**[Ni(acac)2]3** (Ni)  
First pass: negative -> verified: **conditional**, confidence: medium
  
In the project DB as a positive: EXT-ALD-059

Why: Introduction of a primary paper (citing ref 10): [Ni(acac)2]3 shows four mass-loss steps and a high non-volatile residue. The source reports no use, but Ni(acac)2 is a positive in the project DB (EXT-ALD-059), so the label is conditional.

- `stienen2022MtfacTMEDA`, p. 2, `pdf/stienen2022MtfacTMEDA.pdf`: "four distinctive mass loss events and a high amount of non-volatile residue"

Note: Citation corrected: Stienen et al., RSC Adv. 2022, 12, 22974 (PMC9379779), not Dalton Trans.

### LITNEG-062

**[Co(acac)2]4** (Co)  
First pass: negative -> verified: **conditional**, confidence: medium

Why: Fails: oligomeric M(acac)2 such as tetranuclear (Co(acac)2)4 have low volatility; ref 11 reports the same behaviour as for [Ni(acac)2]3 (multi-step loss, high residue) for Co(acac)2 (introduction). Used: Co3O4 CVD from Co(acac)2 + O2 at 200-500 degC (Fischer Rivera 2001, abstract read).

- `stienen2022MtfacTMEDA`, p. 1, `pdf/stienen2022MtfacTMEDA.pdf`: "Such oligomeric complexes not only exhibit low volatilities"
- `stienen2022MtfacTMEDA`, p. 2, `pdf/stienen2022MtfacTMEDA.pdf`: "A comparable thermal behaviour was recently reported for Co(acac)2 and Co(acac)2 (TMEDA)"
- `stienen2022MtfacTMEDA`, p. 1, `pdf/stienen2022MtfacTMEDA.pdf`: "were resolved by injecting these precursors into the gas-phase reactor"

Note: Citation corrected: Stienen et al., RSC Adv. 2022, 12, 22974 (PMC9379779), not Dalton Trans. Third pass (2026-12-22): negative -> conditional, consistent with [Ni(acac)2]3 (LITNEG-061) and M(acac)3 (LITNEG-065).

### LITNEG-063

**Fe(acac)2 and Fe(acac)2(TMEDA)** (Fe)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own TGA (atmospheric pressure): high non-volatile residues for Fe(acac)2 and Fe(acac)2(TMEDA); the fluorinated analogues evaporate almost completely.

- `stienen2022MtfacTMEDA`, p. 3, `pdf/stienen2022MtfacTMEDA.pdf`: "a high amount of non-volatile residues remained for Fe(acac)2 and Fe(acac)2 (TMEDA)"

Note: Citation corrected: Stienen et al., RSC Adv. 2022, 12, 22974 (PMC9379779), not Dalton Trans. Third pass (2026-12-22): no vapour-phase use of Fe(acac)2 found. The introduction says for M(acac)2 in general that solution injection (DLI-, AA-, PSE-CVD) resolves these problems (p. 1), without naming Fe(acac)2.

### LITNEG-064

**[Zn(acac)2]n** (Zn)  
First pass: negative -> verified: **conditional**, confidence: medium

Why: Fails: own TGA: [Zn(acac)2]n loses water from ~75 degC, then sublimes from ~120 degC with a high non-volatile residue; the TMEDA adducts evaporate much better. Used: transparent conductive ZnO by atmospheric-pressure CVD from Zn(acac)2 + H2O (Minami 1994, abstract read).

- `stienen2022MtfacTMEDA`, p. 3, `pdf/stienen2022MtfacTMEDA.pdf`: "The second mass loss indicates the sublimation of [Zn(acac)2]n"
- `stienen2022MtfacTMEDA`, p. 3, `pdf/stienen2022MtfacTMEDA.pdf`: "Compared to the uncoordinated [M(acac)2]n, the TMEDA adducts show a"

Note: Citation corrected: Stienen et al., RSC Adv. 2022, 12, 22974 (PMC9379779), not Dalton Trans. Third pass (2026-12-22): negative -> conditional.

### LITNEG-065

**M(acac)3, M = Cr, Mn, Fe, Co** (Mn)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Introduction: M(acac)3 (Cr, Mn, Fe, Co) tend to decompose to M(acac)2; they are used as solution precursors.

- `stienen2022MtfacTMEDA`, p. 1, `pdf/stienen2022MtfacTMEDA.pdf`: "tend to decompose into M(acac)2"

Note: Citation corrected: Stienen et al., RSC Adv. 2022, 12, 22974 (PMC9379779), not Dalton Trans.

### LITNEG-066

**Cu(tfac)2(TMEDA)** (Cu)  
First pass: conditional -> verified: **conditional**, confidence: high

Why: Own data: complex 3 decomposes under low vacuum, which limits its MOCVD use; it sublimes in high vacuum and deposited Cu.

- `stienen2022MtfacTMEDA`, p. 8, `pdf/stienen2022MtfacTMEDA.pdf`: "which limits the use of 3 as a MOCVD precursor"

Note: Citation corrected: Stienen et al., RSC Adv. 2022, 12, 22974 (PMC9379779), not Dalton Trans.

### LITNEG-067

**Ln(thd)3 in commercial bubblers (Tm, Er, ...)** (Tm)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Introduction (citing ref 11): significant residues in commercial Ln(thd)3 bubblers.

- `fuhrmann2023TmFluoroacac`, p. 1, `pdf/fuhrmann2023TmFluoroacac.pdf`: "Significant amounts of residues were observed in commercial bubblers"

### LITNEG-068

**[Au(tBu2N3)]n (gold(I) 1,3-di-tert-butyltriazenide, dimer and tetramer)** (Au)  
First pass: conditional -> verified: **not_failure**, confidence: high

Why: Own data: the Au and Ag triazenides sublimed quantitatively at reduced pressure and are called highly promising single-source precursors (TGA residues 39/43 % and 7 % at atmospheric pressure).

- `samii2022Group11Triazenides`, p. 1, `pdf/samii2022Group11Triazenides.pdf`: "highly promising as single-source precursors"
- `samii2022Group11Triazenides`, p. 7, `pdf/samii2022Group11Triazenides.pdf`: "sublimed quantitatively at reduced pressure"

### LITNEG-069

**[Ag(tBu2N3)]n (silver(I) 1,3-di-tert-butyltriazenide)** (Ag)  
First pass: conditional -> verified: **not_failure**, confidence: high

Why: Own data: the Au and Ag triazenides sublimed quantitatively at reduced pressure and are called highly promising single-source precursors (TGA residues 39/43 % and 7 % at atmospheric pressure).

- `samii2022Group11Triazenides`, p. 1, `pdf/samii2022Group11Triazenides.pdf`: "highly promising as single-source precursors"
- `samii2022Group11Triazenides`, p. 7, `pdf/samii2022Group11Triazenides.pdf`: "sublimed quantitatively at reduced pressure"

### LITNEG-070

**Group 11 1,3-diaryltriazenides** (Cu)  
First pass: conditional -> verified: **insufficient**, confidence: low

Why: Authors' expectation only: diaryltriazenides are 'most likely not volatile'; no test reported.

- `samii2022Group11Triazenides`, p. 2, `pdf/samii2022Group11Triazenides.pdf`: "rendering them unsuitable for vapor deposition"

### LITNEG-071

**Au(I) amidinates, monocyclic and bicyclic** (Au)  
First pass: conditional -> verified: **not_failure**, confidence: medium

Why: Au amidinates leave 40/25 % TGA residue but gave Au films by low-temperature CVD (introduction).

- `samii2022Group11Triazenides`, p. 6, `pdf/samii2022Group11Triazenides.pdf`: "40 and 25% for the mono- and bicyclic Au amidinate"

### LITNEG-072

**[Ag(tBuNHC)(maac)]** (Ag)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own synthesis: [Ag(tBuNHC)(maac)] could not be isolated, unstable at room temperature.

- `boysen2022NHCCoinage`, p. 3, `pdf/boysen2022NHCCoinage.pdf`: "could not be isolated due to its inherently unstable nature at room-temperature"

### LITNEG-073

**[Ag(tBuNHC)(acac)], [Ag(tBuNHC)(dmm)], [Ag(tBuNHC)(hfac)]** (Ag)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA (residues 40.1, 29.3, 32.9 %) and verdict: only the fod complex might suit Ag ALD.

- `boysen2022NHCCoinage`, p. 9, `pdf/boysen2022NHCCoinage.pdf`: "All the other synthesized complexes might not be specifically suited for the ALD of silver metal"

Note: Third pass (2026-12-22): duplicate source entry (same paper) removed.

### LITNEG-074

**[Ag(tBuNHC)(fod)]** (Ag)  
First pass: conditional -> verified: **not_failure**, confidence: medium

Why: The authors single out [Ag(tBuNHC)(fod)] (17.0 % residue, slight decomposition) as the candidate for future ALD.

- `boysen2022NHCCoinage`, p. 9, `pdf/boysen2022NHCCoinage.pdf`: "might be used in ALD experiments in future studies"

### LITNEG-075

**Ag(I) and Cu(I) simple alkyls** (Ag)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Introduction: simple Ag and Cu alkyls are stable only for seconds to minutes.

- `boysen2022NHCCoinage`, p. 4, `pdf/boysen2022NHCCoinage.pdf`: "only stable for a short period of time (seconds to minutes)"

### LITNEG-076

**[Co(dmamp)(acac)]2, [Co(dmamp)(tfac)]2, [Co(dmamp)(hfac)]2** (Co)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own sublimation tests: complexes 3-5 stayed non-volatile up to 150 degC/0.5 Torr and partly decomposed; the tmhd analogues sublime.

- `han2017CoHeteroleptic`, p. 5, `pdf/han2017CoHeteroleptic.pdf`: "remained nonvolatile"

Note: Third pass (2026-12-22): confidence high -> medium. The failure rests on the sublimation test; the conclusions also mention minimal TGA residues for complexes 4-7 and good stability for all complexes.

### LITNEG-077

**Heteroleptic Sn(II) aminoalkoxide/carboxamide complexes [Sn(dmamp)(empa)]2, [Sn(dmamp)(mdpa)]2, [Sn(dmamp)(edpa)]2** (Sn)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Own TGA: compounds 4-6 decompose thermally; 6 was used for solution deposition (CSD) only. [XSn(dmamp)]2 (1-3) were not TGA-tested and are removed from the record.

- `han2022SnHeteroleptic`, p. 5, `pdf/han2022SnHeteroleptic.pdf`: "thermal decomposition of compounds 4−6"

### LITNEG-078

**[Ce(bedmg)3] and [Ce(dpdeg)3] (tris-guanidinates, asymmetric tBu/Et or NEt2 backbone)** (Ce)  
First pass: negative -> verified: **insufficient**, confidence: medium

Why: Own TGA: 2 and 3 (34.1 / 33.4 % residue) show lower thermal stability than 1, which is itself the ALD precursor with 25.2 % residue; a relative statement, not a failure verdict.

- `kaur2021CeYbGuanidinates`, p. 7, `pdf/kaur2021CeYbGuanidinates.pdf`: "indicating lower thermal stability for the complexes 2 and 3 when compared to complex 1"

Note: Citation corrected: Kaur et al., Chem. Eur. J. 2021, 27, 4913 (not Beer et al., 27, 4320). Matched positive corrected: complex 7 is [Yb(dpamd)3], not [Ce(dpamd)3].

### LITNEG-079

**[Ce(dpdmg)3] and [Yb(dpdmg)3]** (Ce)  
First pass: conditional -> verified: **not_failure**, confidence: high

Why: [Ce(dpdmg)3] (1) is the paper's ALD precursor (self-limiting with water at 160 degC); [Yb(dpdmg)3] (6) is named for potential use.

- `kaur2021CeYbGuanidinates`, p. 1, `pdf/kaur2021CeYbGuanidinates.pdf`: "[Ce(dpdmg)3] 1 was used for proof-of-principle ALD depositions of CeO2"
- `kaur2021CeYbGuanidinates`, p. 6, `pdf/kaur2021CeYbGuanidinates.pdf`: "The potential applicability of the complexes 6 and 7 is indicated based on the TGA"

Note: Citation corrected: Kaur et al., Chem. Eur. J. 2021, 27, 4913 (not Beer et al., 27, 4320).

### LITNEG-080

**[Ce(beamd)3] (asymmetric tBu/Et amidinate)** (Ce)  
First pass: conditional -> verified: **insufficient**, confidence: medium

Why: Own TGA: [Ce(beamd)3] (15.5 % residue) has lower thermal stability than complex 4; relative statement only.

- `kaur2021CeYbGuanidinates`, p. 6, `pdf/kaur2021CeYbGuanidinates.pdf`: "the asymmetry in complex 5 results in lower thermal stability compared to complex 4"

Note: Citation corrected: Kaur et al., Chem. Eur. J. 2021, 27, 4913 (not Beer et al., 27, 4320).

### LITNEG-081

**NaN(SiMe3)2 (Na-HMDS)** (Na)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review (citing ref 49): Na/K-HMDS and K-TMSO were deemed unsuitable for ALD because they decomposed instead of subliming.

- `madadi2021AlkaliALD`, p. 9, `pdf/madadi2021AlkaliALD.pdf`: "deemed unsuitable for ALD, as they seemed to decompose instead of sublimating when heated"

Note: Third pass (2026-12-22): the primary abstract says Na-HMDS was also tried in depositions; only NaOtBu, KOtBu and sodium trimethylsilanolate showed self-limiting growth. The label stays.

### LITNEG-082

**KN(SiMe3)2 (K-HMDS)** (K)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review (citing ref 49): Na/K-HMDS and K-TMSO were deemed unsuitable for ALD because they decomposed instead of subliming.

- `madadi2021AlkaliALD`, p. 9, `pdf/madadi2021AlkaliALD.pdf`: "deemed unsuitable for ALD, as they seemed to decompose instead of sublimating when heated"

### LITNEG-083

**KOSiMe3 (potassium trimethylsilanolate, K-TMSO)** (K)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Review (citing ref 49): Na/K-HMDS and K-TMSO were deemed unsuitable for ALD because they decomposed instead of subliming.

- `madadi2021AlkaliALD`, p. 9, `pdf/madadi2021AlkaliALD.pdf`: "deemed unsuitable for ALD, as they seemed to decompose instead of sublimating when heated"

### LITNEG-084

**[Sr(ddemamb)(tmhd)]2** (Sr)  
First pass: conditional -> verified: **negative**, confidence: medium

Why: Own sublimation test: compound 3 decomposed at 150 degC / 0.7 Torr (4.99 % TGA residue); the ddemap analogue is the ALD precursor.

- `lee2026SrHeteroleptic`, p. 4, `pdf/lee2026SrHeteroleptic.pdf`: "compound 3 was decomposed at this condition"

Note: Third pass (2026-12-22): the same paragraph (p. 4) says all three complexes have high potential as ALD or CVD precursors; the failure rests on the sublimation test alone.

### LITNEG-085

**[Sr(bdeamp)(hfac)]3, [Sr(dadamb)(hfac)]3, [Sr3(dadamb)4(tmhd)2]** (Sr)  
First pass: negative -> verified: **negative**, confidence: medium

Why: The primary paper (Park 2021, ref 36 of Lee 2026) measured multi-step mass loss with 36, 30 and 29 % residue (its complexes 5-7, close to SrCO3) and calls complex 6 thermally unstable; Lee 2026 adds low vapor pressure and limited ALD performance.

- `lee2026SrHeteroleptic`, p. 2, `pdf/lee2026SrHeteroleptic.pdf`: "leading to low vapor pressure and limited ALD performance"
- `park2021SrComplexes`, p. 6, `pdf/park2021SrComplexes.pdf`: "complexes 4 and 6 were thermally unstable"
- `park2021SrComplexes`, p. 7, `pdf/park2021SrComplexes.pdf`: "showed non-volatile residual masses of 40, 36, 30, and 29%"

Note: Third pass (2026-12-22): confidence low -> medium; ref 36 is Park 2021, already a local source.

### LITNEG-086

**In(dmguan)3 = tris(N,N-dimethyl-N',N''-diisopropylguanidinato)indium(III)** (In)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Review: the trisguanidinate gave the lowest-quality InN films and decomposes on sublimation.

- `pedersen2023InNALD`, p. 10, `pdf/pedersen2023InNALD.pdf`: "prone to decompose upon sublimation"

### LITNEG-087

**[Cu(tBuNHC)(NacNacMe)] and [Cu(tBuNHC)(NacacMe)]** (Cu)  
First pass: conditional -> verified: **not_failure**, confidence: high

Why: Own data and conclusion: all four NHC complexes are suitable MOCVD precursor candidates.

- `selvakumar2023NHCCuAg`, p. 15, `pdf/selvakumar2023NHCCuAg.pdf`: "are suitable candidates for precursors for the MOCVD"
- `selvakumar2023NHCCuAg`, p. 15, `pdf/selvakumar2023NHCCuAg.pdf`: "very interesting as a precursor in ALD"

Note: Third pass (2026-12-22): 'judged MOCVD-only, not ALD' contradicted the paper and was removed.

### LITNEG-088

**[Ag(tBuNHC)(NacNacMe)] and [Ag(tBuNHC)(NacacMe)]** (Ag)  
First pass: conditional -> verified: **not_failure**, confidence: high

Why: Own data and conclusion: all four NHC complexes are suitable MOCVD precursor candidates.

- `selvakumar2023NHCCuAg`, p. 15, `pdf/selvakumar2023NHCCuAg.pdf`: "are suitable candidates for precursors for the MOCVD"

Note: Third pass (2026-12-22): citation completed (authors, first page 2038); duplicate source entry (same paper) removed.

### LITNEG-089

**[Cu(TMVS)(hfac)]** (Cu)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Introduction: [Cu(TMVS)(hfac)] is a current precursor but disproportionates on vaporization at higher temperatures.

- `selvakumar2023NHCCuAg`, p. 2, `pdf/selvakumar2023NHCCuAg.pdf`: "reported to disproportionate upon vaporizing at higher temperatures"

Note: Third pass (2026-12-22): citation completed (authors, first page 2038).

### LITNEG-090

**La(iPrCp)3** (La)  
First pass: conditional -> verified: **not_failure**, confidence: medium
  
In the project DB as a positive: EXT-ALD-110

Why: In-situ IR paper: early studies called Cp-type La compounds unsuited for ALD, later work found no decomposition up to 480 degC, and La(iPrCp)3 functions satisfactorily as an ALD precursor. With 500 s exposures it decomposes at 350 degC.

- `sperling2018LaiPrCp3IR`, whole text (XML), `pdf/sperling2018LaiPrCp3IR.xml`: "functions satisfactorily as an ALD precursor"
- `sperling2018LaiPrCp3IR`, whole text (XML), `pdf/sperling2018LaiPrCp3IR.xml`: "clear evidence of La( i PrCp) 3 decomposition is observed"

### LITNEG-091

**Ti(OiPr)4 (TTIP)** (Ti)  
First pass: conditional -> verified: **conditional**, confidence: high
  
In the project DB as a positive: PREC_TI_02

Why: Own stress test: TTIP, a standard TiO2 ALD precursor, decomposes in a closed container under thermal stress; the impurities change growth rate and film composition.

- `kim2022TTIPDecomposition`, p. 1, `pdf/kim2022TTIPDecomposition.pdf`: "impurities are generated by the decomposition of TTIP under thermal stress"

### LITNEG-092

**Zr(NMe2)4 (TDMAZ)** (Zr)  
First pass: conditional -> verified: **not_failure**, confidence: high
  
In the project DB as a positive: PREC_HK_05

Why: The paper reports a working ALD process (window 200-250 degC); decomposition above 250 degC marks the upper end of the window.

- `liu2019ZrO2TDMAZ`, p. 3, `pdf/liu2019ZrO2TDMAZ.pdf`: "thermal decomposition of TDMAZr at the high deposition temperatures, which leads to CVD-like deposition"

### LITNEG-093

**Ce(mmp)4 (mmp = 1-methoxy-2-methyl-2-propoxide)** (Ce)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Introduction: Ce(mmp)4 reacts with water but has limited thermal stability and high residue.

- `seo2026CeO2ALD`, p. 2, `pdf/seo2026CeO2ALD.pdf`: "suffers from limited thermal stability and a high residue"

### LITNEG-094

**Ce(iPrCp)3 with H2O** (Ce)  
First pass: conditional -> verified: **conditional**, confidence: medium

Why: Introduction: with H2O, Ce(iPrCp)3 gave incomplete surface reactions.

- `seo2026CeO2ALD`, p. 2, `pdf/seo2026CeO2ALD.pdf`: "use of H2O as the oxidant resulted in incomplete surface reactions"

### LITNEG-095

**[(La(L1)2tmhd)2M(tmhd)2], M = Cu, Co, Ni (L1 = fluorinated methoxy-beta-diketonate); Ln analogues** (La)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own data: the heterometallic complexes are not volatile and decompose on heating.

- `krisyuk2022LnTMHeterometallics`, p. 1, `pdf/krisyuk2022LnTMHeterometallics.pdf`: "The heterometallic complexes were found to be not volatile and decomposed under heating"

### LITNEG-096

**[(La(L1)2tmhd)2Mn(tmhd)2]** (Mn)  
First pass: negative -> verified: **negative**, confidence: medium

Why: Own synthesis: the Mn derivative was very unstable during recrystallization.

- `krisyuk2022LnTMHeterometallics`, p. 3, `pdf/krisyuk2022LnTMHeterometallics.pdf`: "the manganese derivative turned out to be very unstable during recrystallization"

Note: Third pass (2026-12-22): the paper gives the non-volatility for the heterometallic complexes as a class; mechanism now says so.

### LITNEG-097

**(MeCp)2ZrMe2 (bis(methylcyclopentadienyl)dimethylzirconium)** (Zr)  
First pass: negative -> verified: **unverified**, confidence: -

Why: Source not obtained: the paper (Surf. Coat. Technol. 2007, doi:10.1016/j.surfcoat.2007.04.050) is paywalled.


Note: Third pass (2026-12-22): not a clean negative: Niinistö 2008 (abstract read) reports self-limiting ZrO2 ALD from this compound with O3 at 350 degC and no decomposition up to 400 degC. The decomposition claim of Rushworth 2007 could not be read. Provisional reading: conditional.

### LITNEG-098

**Hf(NEtMe)4 (TEMAH)** (Hf)  
First pass: conditional -> verified: **insufficient**, confidence: medium
  
In the project DB as a positive: PREC_HK_01

Why: Own comparison: TEMA ligands decompose more readily than TDMA (3.9 vs 2.4 at.% C), yet the TEMAH/TEMAZ films were ferroelectric; a relative weakness, not a failure.

- `kim2020HZOTEMAvsTDMA`, p. 5, `pdf/kim2020HZOTEMAvsTDMA.pdf`: "The outmost carbon atoms in the TEMA ligands are prone to be thermally dissociated"

### LITNEG-099

**Ti(NMe2)4 (TDMAT)** (Ti)  
First pass: conditional -> verified: **not_failure**, confidence: high
  
In the project DB as a positive: PREC_TI_01

Why: The paper reports a working ALD process with O3 (window 100-250 degC, self-limiting at 0.46 A/cycle); decomposition above 250 degC marks the upper end of the window.

- `jin2015TiO2TDMAT`, whole text (XML), `pdf/jin2015TiO2TDMAT.xml`: "a saturated growth window appears at the growth temperature from 100°C to 250°C"
- `jin2015TiO2TDMAT`, whole text (XML), `pdf/jin2015TiO2TDMAT.xml`: "strong thermal decomposition of the TDMAT precursor"

Note: Third pass (2026-12-22): unverified -> not_failure; source found and saved locally. Same rule as LITNEG-021 and LITNEG-092. For the process with water the paper cites a narrow window (120-150 degC) or none.

### LITNEG-100

**Er(tBuNC(Me)NtBu)3 (erbium tris(N,N'-di-tert-butylacetamidinate))** (Er)  
First pass: conditional -> verified: **unverified**, confidence: -

Why: Source not obtained: the dissertation PDF (Wayne State, 2022) is behind a Cloudflare bot check.


Note: Third pass (2026-12-22): abstract of the primary paper read: Er2O3 ALD with ozone at 225-300 degC, thickness gradients above 300 degC, sublimes without decomposition. The missing reactivity with water is not in the abstract and stays unconfirmed.

### LITNEG-101

**Er(thd)3** (Er)  
First pass: conditional -> verified: **insufficient**, confidence: low
  
In the project DB as a positive: EXT-ALD-065

Why: Class statement only: rare-earth beta-diketonates often need a strong oxidant such as ozone (Kaur 2021, introduction); no source read tests Er(thd)3 with water. With ozone it is a working ALD precursor (Tamm 2017, read online; positive in the project DB).

- `kaur2021CeYbGuanidinates`, p. 2, `pdf/kaur2021CeYbGuanidinates.pdf`: "often require strong oxidizing agents such as ozone"

Note: Third pass (2026-12-22): unverified -> insufficient. The dissertation is still unread.

### LITNEG-102

**Er enaminolate complexes (compounds 1-3 of the dissertation)** (Er)  
First pass: negative -> verified: **unverified**, confidence: -

Why: Source not obtained: the dissertation PDF (Wayne State, 2022) is behind a Cloudflare bot check. The public abstract says all new complexes sublimed and that the thermal stability of the enaminolates depends on the substituents.


Note: Third pass (2026-12-22): the group's published abstracts contradict the claim: the enaminolates sublime at 95-160 degC / 0.5 Torr, the Ln(L3)3 series (incl. Er) is called promising for ALD, and Er(L1)3 gives Er2O3 by ALD with water at 200 degC. Which compounds are 1-3 of the dissertation is still unknown.

### LITNEG-103

**Ge(II) and Pb(II) amidinates** (Ge)  
First pass: conditional -> verified: **insufficient**, confidence: low

Why: Literature-gap statement only: no volatility data reported for Ge(II) and Pb(II) amidinates and none demonstrated as suitable (abstract and introduction). The paper tests triazenides, not amidinates.

- `samii2021GeSnPbTriazenides`, whole text (XML), `pdf/samii2021GeSnPbTriazenides.xml`: "Volatility data have not been reported for the tetracoordinated Ge(II) and Pb(II) amidinates"
- `samii2021GeSnPbTriazenides`, whole text (XML), `pdf/samii2021GeSnPbTriazenides.xml`: "No Ge(II) and Pb(II) amidinates suitable for vapor deposition have been demonstrated"

Note: Third pass (2026-12-22): unverified -> insufficient; source found and saved locally; 'judged unsuitable' removed from mechanism. For Ge the statement is doubtful: US 9190609 B2 and US 9070875 B2 (read online) name germanium n-butylamidinate as an example Ge precursor for GeSbTe films; no worked example with it was checked.

### LITNEG-104

**[Cu(tBuNHC)(maac)] and [Cu(tBuNHC)(dmm)] (ester-containing beta-dicarbonyl anions)** (Cu)  
First pass: negative -> verified: **negative**, confidence: high

Why: Own TGA: the ester-containing anions give poor thermal stability (27.7 and 23.5 % residue) versus 0.5-3.6 % for fod/hfac/acac.

- `boysen2022NHCCoinage`, p. 8, `pdf/boysen2022NHCCoinage.pdf`: "only a poor thermal stability"

## Checklist by PDF

Open one file and check all its quotes in page order.

**`pdf/barbee1996US5540777.pdf`**: Aluminum oxide LPCVD system (1996)  
- p. 9, LITNEG-007: "Prolonged storage at temperatures below 80"
- p. 9, LITNEG-007: "phase transformation to the involatile tetramer"

**`pdf/boysen2022NHCCoinage.pdf`**: Role of Anionic Backbone in NHC‐Stabilized Coinage Metal Complexes: New Precursors for Atomic Layer Deposition** (2022)  
- p. 3, LITNEG-072: "could not be isolated due to its inherently unstable nature at room-temperature"
- p. 4, LITNEG-075: "only stable for a short period of time (seconds to minutes)"
- p. 8, LITNEG-104: "only a poor thermal stability"
- p. 9, LITNEG-073: "All the other synthesized complexes might not be specifically suited for the ALD of silver metal"
- p. 9, LITNEG-074: "might be used in ALD experiments in future studies"

**`pdf/brown2025AuDtc.pdf`**: A Higher-Yielding Route for the Synthesis of Molecular Precursors to Thin Films of Gold by Atomic Layer Deposition (2025)  
- p. 1, LITNEG-019: "Existing precursors to Au thin films via ALD"
- p. 4, LITNEG-041: "are unsuitable ALD precursors even when used in a pure, crystalline form"
- p. 5, LITNEG-042: "are not good precursors for the ALD of gold thin films"
- p. 5, LITNEG-043: "were unlikely to make good ALD precursors"

**`pdf/burkmann2024ZrHfBoranatePoster.pdf`**: Thermodynamic Study of Zirconium and Hafnium Boranate - Zr(BH4)4 and Hf(BH4)4 (2024)  
- p. 1, LITNEG-020: "are well established precursors for the chemical vapor deposition of borides"

**`pdf/cameron2012US8168811.pdf`**: Precursors for CVD/ALD of metal-containing films (2012)  
- p. 3, LITNEG-011: "both Sr and Ba tend to form polymeric or oligomeric complexes"

**`pdf/chen2006US20060013943.pdf`**: Tantalum amide complexes for depositing tantalum-containing films, and method of making same (2006)  
- p. 6, LITNEG-003: "readily decomposing to a tantalum imide Species"
- p. 6, LITNEG-003: "unsatisfactory as a liquid Source reagent for TaN barrier layer formation"
- p. 13, LITNEG-003: "PDEAT and pentaethylmethylaminotantalum (PEMAT) are unstable and cannot be purified by vacuum distillation"

**`pdf/choi2023GeHeteroleptic.pdf`**: New Heteroleptic Germanium Precursors for GeO2 Thin Films by Atomic Layer Deposition (2023)  
- p. 9, LITNEG-044: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"
- p. 9, LITNEG-045: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"
- p. 9, LITNEG-046: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"
- p. 9, LITNEG-047: "Complexes 3−7 exhibited high residues of up to 47.1% with poor vaporization"

**`pdf/currie2024WTGA.pdf`**: Thermogravimetric analysis of commercial tungsten molecular precursors for vapor phase deposition processes (2024)  
- p. 5, LITNEG-040: "is likely adaptable to an ALD growth process"
- p. 6, LITNEG-039: "reliable ALD growth could not be achieved under any of the conditions"

**`pdf/franz2023CoHeptyneALD.pdf`**: Low temperature atomic layer deposition of cobalt using dicobalt hexacarbonyl-1-heptyne as precursor (2023)  
- p. 1, LITNEG-021: "decomposition occurs at temperatures of 125 °C and above, resulting in a film growth in chemical vapour deposition mode"
- p. 2, LITNEG-006: "Kim et al. have reported the ALD of Co with Co2(CO)8"

**`pdf/fuhrmann2023TmFluoroacac.pdf`**: Exploring Volatile Precursors: Synthesis, Characterization and Thermal Properties of Thulium Fluoroacetylacetonate Complexes (2023)  
- p. 1, LITNEG-067: "Significant amounts of residues were observed in commercial bubblers"
- p. 14, LITNEG-057: "Complex 3 slowly decomposes at 100"
- p. 15, LITNEG-055: "Thus, 5 is not a suitable volatile precursor material"
- p. 15, LITNEG-056: "[Tm(tfaa)3(H2O)2] (2a) is unstable"

**`pdf/gordon2015CuPrecursors.pdf`**: Trends in Copper Precursor Development for CVD and ALD Applications (2015)  
- p. 5, LITNEG-016: "This precursor required an extremely high temperature to volatilize"
- p. 7, LITNEG-051: "There are no known CVD or ALD processes using copper(II) chloride"
- p. 8, LITNEG-017: "Cu(I) guanidinates decompose by β-hydrogen elimination"
- p. 8, LITNEG-017: "copper metal was found to deposit without a reducing gas at 225"
- p. 8, LITNEG-052: "[Cu(iPr-amd)]2 was used for CVD deposition of copper metal in 2009"
- p. 8, LITNEG-052: "very slow decomposition at 140"

**`pdf/han2017CoHeteroleptic.pdf`**: New Heteroleptic Cobalt Precursors for Deposition of Cobalt-Based Thin Films (2017)  
- p. 5, LITNEG-076: "remained nonvolatile"

**`pdf/han2022SnHeteroleptic.pdf`**: Novel Heteroleptic Tin(II) Complexes Capable of Forming SnO and SnO2 Thin Films Depending on Conditions Using Chemical Solution Deposition (2022)  
- p. 5, LITNEG-077: "thermal decomposition of compounds 4−6"

**`pdf/jin2015TiO2TDMAT.xml`**: Structure and photoluminescence of the TiO2 films grown by atomic layer deposition using tetrakis-dimethylamino titanium and ozone (2015)  
- p. -, LITNEG-099: "a saturated growth window appears at the growth temperature from 100°C to 250°C"
- p. -, LITNEG-099: "strong thermal decomposition of the TDMAT precursor"

**`pdf/karakovskaya2021IrPtMOCVD.pdf`**: Volatile Iridium and Platinum MOCVD Precursors: Chemistry, Thermal Properties, Materials and Prospects for Their Application in Medicine (2021)  
- p. 13, LITNEG-048: "which requires high deposition temperatures (>460"
- p. 14, LITNEG-049: "were deposited from [Ir(cod)(OMe)]2 and [Ir(cod)(acac)] in the presence of hydrogen"
- p. 17, LITNEG-050: "have not found a real application in MOCVD processes"
- p. 19, LITNEG-050: "Q = RCN, nbd and their derivatives possess the lowest thermal stability"
- p. 28, LITNEG-049: "passes into the gaseous phase with partial decomposition (3.4 mass.% residue)"

**`pdf/kaur2021CeYbGuanidinates.pdf`**: Rational Development of Guanidinate and Amidinate Based Cerium and Ytterbium Complexes as Atomic Layer Deposition Precursors: Synthesis, Modeling, and Application (2021)  
- p. 1, LITNEG-079: "[Ce(dpdmg)3] 1 was used for proof-of-principle ALD depositions of CeO2"
- p. 2, LITNEG-012: "often require strong oxidizing agents such as ozone"
- p. 2, LITNEG-101: "often require strong oxidizing agents such as ozone"
- p. 6, LITNEG-079: "The potential applicability of the complexes 6 and 7 is indicated based on the TGA"
- p. 6, LITNEG-080: "the asymmetry in complex 5 results in lower thermal stability compared to complex 4"
- p. 7, LITNEG-078: "indicating lower thermal stability for the complexes 2 and 3 when compared to complex 1"

**`pdf/kim2020HZOTEMAvsTDMA.pdf`**: A Comparative Study on the Ferroelectric Performances in Atomic Layer Deposited Hf0.5Zr0.5O2 Thin Films Using Tetrakis(ethylmethylamino) and Tetrakis(dimethylamino) Precursors (2020)  
- p. 5, LITNEG-098: "The outmost carbon atoms in the TEMA ligands are prone to be thermally dissociated"

**`pdf/kim2022TTIPDecomposition.pdf`**: Decomposition Characteristics of the TTIP (Tetraisopropyl Orthotitanate) Precursor for Atomic Layer Deposition (2022)  
- p. 1, LITNEG-091: "impurities are generated by the decomposition of TTIP under thermal stress"

**`pdf/krisyuk2022LnTMHeterometallics.pdf`**: Structure and Properties of Heterometallics Based on Lanthanides and Transition Metals with Methoxy-β-Diketonates (2022)  
- p. 1, LITNEG-095: "The heterometallic complexes were found to be not volatile and decomposed under heating"
- p. 3, LITNEG-096: "the manganese derivative turned out to be very unstable during recrystallization"

**`pdf/lai2003RuCVDSource.pdf`**: Deposition of Ru and RuO2 thin films employing dicarbonyl bis-diketonate ruthenium complexes as CVD source reagents (2003)  
- p. 1, LITNEG-015: "poor thermal stabilities, or the involvement of laborious synthetic manipulations"

**`pdf/lee2026SrHeteroleptic.pdf`**: Synthesis of heteroleptic [Sr(ddemap)(tmhd)]2 and its use in atomic layer deposition of low carbon SrO thin films (2026)  
- p. 2, LITNEG-085: "leading to low vapor pressure and limited ALD performance"
- p. 4, LITNEG-084: "compound 3 was decomposed at this condition"

**`pdf/liu2019ZrO2TDMAZ.pdf`**: Structure and Dielectric Property of High-k ZrO2 Films Grown by Atomic Layer Deposition Using Tetrakis(Dimethylamido)Zirconium and Ozone (2019)  
- p. 3, LITNEG-092: "thermal decomposition of TDMAZr at the high deposition temperatures, which leads to CVD-like deposition"

**`pdf/madadi2021AlkaliALD.pdf`**: Atomic and Molecular Layer Deposition of Alkali Metal Based Thin Films (2021)  
- p. 9, LITNEG-081: "deemed unsuitable for ALD, as they seemed to decompose instead of sublimating when heated"
- p. 9, LITNEG-082: "deemed unsuitable for ALD, as they seemed to decompose instead of sublimating when heated"
- p. 9, LITNEG-083: "deemed unsuitable for ALD, as they seemed to decompose instead of sublimating when heated"

**`pdf/nishimura2015US9126849.pdf`**: Container containing a cobalt carbonyl complex and cobalt carbonyl complex composition (2015)  
- p. 8, LITNEG-006: "change rate after 1 month of storage at 40"

**`pdf/odedra2015US9028917.pdf`**: High molecular weight alkyl-allyl cobalttricarbonyl complexes and use thereof for preparing dielectric thin films (2015)  
- p. 10, LITNEG-009: "previously used unsubstituted precursor"
- p. 10, LITNEG-009: "yield metal film layers which contain an impermissible level of carbon incorporation"
- p. 15, LITNEG-009: "not attainable with (allyl)Co(CO) due to its low thermal decomposition temperature"

**`pdf/park2021SrComplexes.pdf`**: Synthesis and Crystal Structures of New Strontium Complexes with Aminoalkoxy and β-Diketonato Ligands (2021)  
- p. 1, LITNEG-011: "homoleptic strontium complexes with β-diketonate ligands often polymerize"
- p. 6, LITNEG-085: "complexes 4 and 6 were thermally unstable"
- p. 7, LITNEG-085: "showed non-volatile residual masses of 40, 36, 30, and 29%"

**`pdf/park2023BaComplexes.pdf`**: Novel Volatile Heteroleptic Barium Complexes Using Tetradentate Ligand and β‑Diketonato Ligand (2023)  
- p. 1, LITNEG-010: "the instability of the β-diketonate precursors at their evaporation temperatures"

**`pdf/pedersen2023InNALD.pdf`**: Atomic Layer Deposition as the Enabler for the Metastable Semiconductor InN and Its Alloys (2023)  
- p. 9, LITNEG-005: "InCp can thus not be used in ALD of InN"
- p. 10, LITNEG-086: "prone to decompose upon sublimation"

**`pdf/samii2021GeSnPbTriazenides.xml`**: Synthesis, Characterization, and Thermal Study of Divalent Germanium, Tin, and Lead Triazenides as Potential Vapor Deposition Precursors (2021)  
- p. -, LITNEG-103: "No Ge(II) and Pb(II) amidinates suitable for vapor deposition have been demonstrated"
- p. -, LITNEG-103: "Volatility data have not been reported for the tetracoordinated Ge(II) and Pb(II) amidinates"

**`pdf/samii2022Group11Triazenides.pdf`**: Synthesis, Structure, and Thermal Properties of Volatile Group 11 Triazenides as Potential Precursors for Vapor Deposition (2022)  
- p. 1, LITNEG-068: "highly promising as single-source precursors"
- p. 1, LITNEG-069: "highly promising as single-source precursors"
- p. 2, LITNEG-070: "rendering them unsuitable for vapor deposition"
- p. 6, LITNEG-071: "40 and 25% for the mono- and bicyclic Au amidinate"
- p. 7, LITNEG-068: "sublimed quantitatively at reduced pressure"
- p. 7, LITNEG-069: "sublimed quantitatively at reduced pressure"

**`pdf/selvakumar2023NHCCuAg.pdf`**: In Pursuit of Next Generation N-Heterocyclic Carbene-Stabilized Copper and Silver Precursors for Metalorganic Chemical Vapor Deposition and Atomic Layer Deposition Processes (2023)  
- p. 2, LITNEG-089: "reported to disproportionate upon vaporizing at higher temperatures"
- p. 15, LITNEG-087: "are suitable candidates for precursors for the MOCVD"
- p. 15, LITNEG-087: "very interesting as a precursor in ALD"
- p. 15, LITNEG-088: "are suitable candidates for precursors for the MOCVD"

**`pdf/seo2026CeO2ALD.pdf`**: Comparative Growth and Functional Integration of CeO2 Films via Plasma-Enhanced and Thermal ALD Using a Tailored Cerium Precursor for Artificial Synaptic Devices (2026)  
- p. 2, LITNEG-093: "suffers from limited thermal stability and a high residue"
- p. 2, LITNEG-094: "use of H2O as the oxidant resulted in incomplete surface reactions"

**`pdf/shin2011US7985450.pdf`**: Method for thin film vapor deposition of a dialkyl amido dihydroaluminum compound (2011)  
- p. 2, LITNEG-004: "because DMEAA is thermally unstable at room temperature"
- p. 2, LITNEG-004: "has been a typical precursor compound for Al CVD"

**`pdf/siddiqi2010Ruthenocenes.pdf`**: Thermal Stability and Sublimation Pressures of Some Ruthenocene Compounds (2010)  
- p. 11, LITNEG-058: "not recommended to be used as CVD precursors"
- p. 11, LITNEG-059: "not recommended to be used as CVD precursors"
- p. 11, LITNEG-060: "not recommended to be used as CVD precursors"

**`pdf/sperling2018LaiPrCp3IR.xml`**: In situ infrared spectroscopy during La2O3 atomic layer deposition using La(iPrCp)3 and H2O (2018)  
- p. -, LITNEG-090: "clear evidence of La( i PrCp) 3 decomposition is observed"
- p. -, LITNEG-090: "functions satisfactorily as an ALD precursor"

**`pdf/stienen2022MtfacTMEDA.pdf`**: Fluorinated β-diketonate complexes M(tfac)2(TMEDA) (M = Fe, Ni, Cu, Zn) as precursors for the MOCVD growth of metal and metal oxide thin films (2022)  
- p. 1, LITNEG-062: "Such oligomeric complexes not only exhibit low volatilities"
- p. 1, LITNEG-062: "were resolved by injecting these precursors into the gas-phase reactor"
- p. 1, LITNEG-065: "tend to decompose into M(acac)2"
- p. 2, LITNEG-061: "four distinctive mass loss events and a high amount of non-volatile residue"
- p. 2, LITNEG-062: "A comparable thermal behaviour was recently reported for Co(acac)2 and Co(acac)2 (TMEDA)"
- p. 3, LITNEG-063: "a high amount of non-volatile residues remained for Fe(acac)2 and Fe(acac)2 (TMEDA)"
- p. 3, LITNEG-064: "Compared to the uncoordinated [M(acac)2]n, the TMEDA adducts show a"
- p. 3, LITNEG-064: "The second mass loss indicates the sublimation of [Zn(acac)2]n"
- p. 8, LITNEG-066: "which limits the use of 3 as a MOCVD precursor"

**`pdf/szczesny2013AgCarboxylates.pdf`**: Thermal decomposition of some silver(I) carboxylates under nitrogen atmosphere (2013)  
- p. 1, LITNEG-035: "decomposed in one- or multistep processes with metallic silver formation in the range 215"

**`pdf/timmer1991EP0405634.pdf`**: Volatile organic barium, strontium and calcium compounds and method for the preparation of layered materials with barium, strontium or calcium oxides or fluorides from these compounds (1991)  
- p. 3, LITNEG-010: "its concentration in the vapor phase diminishes as a function of time"

**`pdf/vihervaara2023AuThermalALD.pdf`**: Reductive Thermal Atomic Layer Deposition Process for Gold (2023)  
- p. 1, LITNEG-022: "The first gold ALD process9 was plasma-enhanced ALD (PEALD) and used trimethyl(trimethylphosphine)gold(III)"

**`pdf/vikulova2024AgPrecursors.pdf`**: Silver CVD and ALD Precursors: Synthesis, Properties, and Application in Deposition Processes (2024)  
- p. 6, LITNEG-035: "At atmospheric pressure, all silver carboxylates decompose with the release of metal and carbon dioxide before or during melting"
- p. 6, LITNEG-035: "in vacuum, most of the complexes shown in Figure 2 are capable of sublimation"
- p. 9, LITNEG-023: "even in vacuum conditions, vaporization is not observed"
- p. 13, LITNEG-024: "decomposition was observed even at reduced pressure (0.05 Torr)"
- p. 13, LITNEG-025: "all adducts decomposed at both atmospheric and low pressure"
- p. 16, LITNEG-018: "trinuclear guanidinates decompose during sublimation"
- p. 17, LITNEG-026: "The non-fluorinated complex decomposed upon heating"
- p. 22, LITNEG-037: "the ability of the complex to sublime at 130"
- p. 22, LITNEG-037: "the known instability of the corresponding derivatives"
- p. 22, LITNEG-038: "55 °C (R = CH2N(CH3)2) << 195 °C (Cl)"
- p. 22, LITNEG-038: "were ineffective even in the AA-MOCVD process"
- p. 23, LITNEG-027: "which were not volatile"
- p. 23, LITNEG-028: "the complex decomposes upon heating, likely due to its polymeric structure"
- p. 24, LITNEG-029: "All of these adducts decomposed upon heating"
- p. 26, LITNEG-030: "the complex was not volatile enough to be used in classical CVD; however, in AA-MOCVD"
- p. 27, LITNEG-036: "not expected to exhibit significant volatility"
- p. 28, LITNEG-031: "decomposes within a few minutes at room temperature"
- p. 28, LITNEG-032: "increased the decomposition temperature to 32"
- p. 28, LITNEG-033: "increase only up to 40"
- p. 28, LITNEG-034: "decomposes at room temperature and is stable up to 175"
- p. 38, LITNEG-025: "Deposition of metallic silver coatings by Aerosol Assisted MOCVD"

**`pdf/xu2010US20100270508.pdf`**: Zirconium precursors useful in atomic layer deposition of zirconium-containing films (2010)  
- p. 18, LITNEG-008: "TEMAZ is not suitable for the 4xnm node due to its limited thermal window"
- p. 20, LITNEG-008: "frequently decomposes prematurely in ALD applications"

**`pdf/zhao2023LathdDMEA.pdf`**: Atomic Layer Deposition of La2O3 Film with Precursor La(thd)3-DMEA (2023)  
- p. 1, LITNEG-012: "most lanthanide β-diketonates are polynuclear structures with high melting points and poor volatility, such as La(thd)3"

**`pdf/zhao2024CeHeteroleptic.pdf`**: Atomic Layer Deposition of CeO2 Film with a Novel Heteroleptic Ce(III) Complex (2024)  
- p. 6, LITNEG-053: "which was not suitable as ALD precursor"
- p. 6, LITNEG-054: "which was not suitable as ALD precursor"
