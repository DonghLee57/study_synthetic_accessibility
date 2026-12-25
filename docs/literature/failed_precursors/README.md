# Literature for the failed-precursor candidates

> **Scope**: sources of `database/external/literature_failed_precursors_candidates.json` (104 records, second pass 2026-12-19, third pass 2026-12-22)  
> **Metadata check**: 75 / 75 DOI sources verified against CrossRef; 11 patents against their front page; 1 poster and 1 dissertation against the document or landing page  
> **Local full texts**: 48 / 88 in `pdf/` (gitignored, like `downloaded_papers/`)

Generated from `manifest.json` by `scripts/data/verify_failed_precursor_evidence.py --build`.

## Files

| file | content |
| :--- | :--- |
| `EVIDENCE.md` | per record: first-pass label, verified label, confidence, rationale, verbatim quotes with PDF page; checklist by PDF |
| `references.bib` | BibTeX, one entry per source; the key is also the local file name |
| `manifest.json` | per source: metadata, CrossRef check, download URL, local file status (or why it is missing), records citing it (`cited_by`) and records whose evidence it holds (`evidence_for`) |
| `pdf/` | local copies, `<key>.pdf` (one `.xml`: the PMC author manuscript of Sperling 2018, which has no PDF) |

Re-check all quotes against the PDFs (needs poppler `pdftotext`):

```bash
python scripts/data/verify_failed_precursor_evidence.py
```

## Local full texts (48)

| key (= file name) | year | first author | title | type | evidence for records |
| :--- | :---: | :--- | :--- | :--- | :--- |
| `vikulova2024AgPrecursors` | 2024 | Evgeniia S. Vikulova | Silver CVD and ALD Precursors: Synthesis, Properties, and Application in Deposition Processes | Journal | 018, 023, 024, 025, 026, 027, 028, 029, 030, 031, 032, 033, 034, 035, 036, 037, 038 |
| `vikulova2022AgFluorinatedDiketonates` | 2022 | Evgeniia S. Vikulova | Structural Diversity of Silver Fluorinated β-Diketonates: Effect of the Terminal Substituent and Solvent | Journal | - (read, nothing used) |
| `park2023BaComplexes` | 2023 | Chanwoo Park | Novel Volatile Heteroleptic Barium Complexes Using Tetradentate Ligand and β‑Diketonato Ligand | Journal | 010 |
| `park2021SrComplexes` | 2021 | Chanwoo Park | Synthesis and Crystal Structures of New Strontium Complexes with Aminoalkoxy and β-Diketonato Ligands | Journal | 011, 085 |
| `stienen2022MtfacTMEDA` | 2022 | Christian Stienen | Fluorinated β-diketonate complexes M(tfac)2(TMEDA) (M = Fe, Ni, Cu, Zn) as precursors for the MOCVD growth of metal and metal oxide thin films | Journal | 061, 062, 063, 064, 065, 066 |
| `sperling2018LaiPrCp3IR` | 2018 | Brent A. Sperling | In situ infrared spectroscopy during La2O3 atomic layer deposition using La(iPrCp)3 and H2O | Journal | 090 |
| `liu2019ZrO2TDMAZ` | 2019 | Junqing Liu | Structure and Dielectric Property of High-k ZrO2 Films Grown by Atomic Layer Deposition Using Tetrakis(Dimethylamido)Zirconium and Ozone | Journal | 092 |
| `vihervaara2023AuThermalALD` | 2023 | Anton Vihervaara | Reductive Thermal Atomic Layer Deposition Process for Gold | Journal | 022 |
| `kim2020HZOTEMAvsTDMA` | 2020 | Baek Su Kim | A Comparative Study on the Ferroelectric Performances in Atomic Layer Deposited Hf0.5Zr0.5O2 Thin Films Using Tetrakis(ethylmethylamino) and Tetrakis(dimethylamino) Precursors | Journal | 098 |
| `zhao2023LathdDMEA` | 2023 | Wenyong Zhao | Atomic Layer Deposition of La2O3 Film with Precursor La(thd)3-DMEA | Journal | 012 |
| `franz2023CoHeptyneALD` | 2023 | Mathias Franz | Low temperature atomic layer deposition of cobalt using dicobalt hexacarbonyl-1-heptyne as precursor | Journal | 006, 021 |
| `kim2022TTIPDecomposition` | 2022 | Hayeong Kim | Decomposition Characteristics of the TTIP (Tetraisopropyl Orthotitanate) Precursor for Atomic Layer Deposition | Journal | 091 |
| `pedersen2023InNALD` | 2023 | Henrik Pedersen | Atomic Layer Deposition as the Enabler for the Metastable Semiconductor InN and Its Alloys | Journal | 005, 086 |
| `gordon2015CuPrecursors` | 2015 | Peter G. Gordon | Trends in Copper Precursor Development for CVD and ALD Applications | Journal | 016, 017, 051, 052 |
| `sievers2024CoinageCp` | 2024 | Robin Sievers | Synthesis and structural characterization of stable coinage metal (Cu, Ag, Au) cyclopentadienyl complexes | Journal | - (read, nothing used) |
| `szczesny2013AgCarboxylates` | 2013 | R. Szczęsny | Thermal decomposition of some silver(I) carboxylates under nitrogen atmosphere | Journal | 035 |
| `currie2024WTGA` | 2024 | Taylor M. Currie | Thermogravimetric analysis of commercial tungsten molecular precursors for vapor phase deposition processes | Journal | 039, 040 |
| `brown2025AuDtc` | 2025 | Ryan K. Brown | A Higher-Yielding Route for the Synthesis of Molecular Precursors to Thin Films of Gold by Atomic Layer Deposition | Journal | 019, 041, 042, 043 |
| `choi2023GeHeteroleptic` | 2023 | Heenang Choi | New Heteroleptic Germanium Precursors for GeO2 Thin Films by Atomic Layer Deposition | Journal | 044, 045, 046, 047 |
| `karakovskaya2021IrPtMOCVD` | 2021 | Ksenya I. Karakovskaya | Volatile Iridium and Platinum MOCVD Precursors: Chemistry, Thermal Properties, Materials and Prospects for Their Application in Medicine | Journal | 048, 049, 050 |
| `zhao2024CeHeteroleptic` | 2024 | Wenyong Zhao | Atomic Layer Deposition of CeO2 Film with a Novel Heteroleptic Ce(III) Complex | Journal | 053, 054 |
| `fuhrmann2023TmFluoroacac` | 2023 | Daniel Fuhrmann | Exploring Volatile Precursors: Synthesis, Characterization and Thermal Properties of Thulium Fluoroacetylacetonate Complexes | Journal | 055, 056, 057, 067 |
| `siddiqi2010Ruthenocenes` | 2010 | M. Aslam Siddiqi | Thermal Stability and Sublimation Pressures of Some Ruthenocene Compounds | Journal | 058, 059, 060 |
| `samii2022Group11Triazenides` | 2022 | Rouzbeh Samii | Synthesis, Structure, and Thermal Properties of Volatile Group 11 Triazenides as Potential Precursors for Vapor Deposition | Journal | 068, 069, 070, 071 |
| `boysen2022NHCCoinage` | 2022 | Nils Boysen | Role of Anionic Backbone in NHC‐Stabilized Coinage Metal Complexes: New Precursors for Atomic Layer Deposition** | Journal | 072, 073, 074, 075, 104 |
| `han2017CoHeteroleptic` | 2017 | Seong Ho Han | New Heteroleptic Cobalt Precursors for Deposition of Cobalt-Based Thin Films | Journal | 076 |
| `han2022SnHeteroleptic` | 2022 | Seong Ho Han | Novel Heteroleptic Tin(II) Complexes Capable of Forming SnO and SnO2 Thin Films Depending on Conditions Using Chemical Solution Deposition | Journal | 077 |
| `kaur2021CeYbGuanidinates` | 2021 | Parmish Kaur | Rational Development of Guanidinate and Amidinate Based Cerium and Ytterbium Complexes as Atomic Layer Deposition Precursors: Synthesis, Modeling, and Application | Journal | 012, 078, 079, 080, 101 |
| `madadi2021AlkaliALD` | 2021 | Milad Madadi | Atomic and Molecular Layer Deposition of Alkali Metal Based Thin Films | Journal | 081, 082, 083 |
| `lee2026SrHeteroleptic` | 2026 | Yeji Lee | Synthesis of heteroleptic [Sr(ddemap)(tmhd)]2 and its use in atomic layer deposition of low carbon SrO thin films | Journal | 084, 085 |
| `selvakumar2023NHCCuAg` | 2023 | Ilamparithy Selvakumar | In Pursuit of Next Generation N-Heterocyclic Carbene-Stabilized Copper and Silver Precursors for Metalorganic Chemical Vapor Deposition and Atomic Layer Deposition Processes | Journal | 087, 088, 089 |
| `seo2026CeO2ALD` | 2026 | Yewon Seo | Comparative Growth and Functional Integration of CeO2 Films via Plasma-Enhanced and Thermal ALD Using a Tailored Cerium Precursor for Artificial Synaptic Devices | Journal | 093, 094 |
| `krisyuk2022LnTMHeterometallics` | 2022 | Vladislav V. Krisyuk | Structure and Properties of Heterometallics Based on Lanthanides and Transition Metals with Methoxy-β-Diketonates | Journal | 095, 096 |
| `lai2003RuCVDSource` | 2003 | Ying-Hui Lai | Deposition of Ru and RuO2 thin films employing dicarbonyl bis-diketonate ruthenium complexes as CVD source reagents | Journal | 015 |
| `chen2006US20060013943` | 2006 | Tianniu Chen | Tantalum amide complexes for depositing tantalum-containing films, and method of making same | Patent | 003 |
| `shin2011US7985450` | 2011 | Hyun Koock Shin | Method for thin film vapor deposition of a dialkyl amido dihydroaluminum compound | Patent | 004 |
| `koh2016US9255324` | 2016 | Wonyong Koh | Aluminum precursor composition | Patent | - (read, nothing used) |
| `bruneau2024US11859283` | 2024 | Antoine Bruneau | Heteroalkylcyclopentadienyl indium-containing precursors and processes of using the same for deposition of indium-containing layers | Patent | - (read, nothing used) |
| `nishimura2015US9126849` | 2015 | Hideki Nishimura | Container containing a cobalt carbonyl complex and cobalt carbonyl complex composition | Patent | 006 |
| `barbee1996US5540777` | 1996 | Steven G. Barbee | Aluminum oxide LPCVD system | Patent | 007 |
| `xu2010US20100270508` | 2010 | Chongying Xu | Zirconium precursors useful in atomic layer deposition of zirconium-containing films | Patent | 008 |
| `barry2016US9273391` | 2016 | Sean T. Barry | ALD of zirconium-containing films using cyclopentadienyl compounds | Patent | - (read, nothing used) |
| `odedra2015US9028917` | 2015 | Rajesh Odedra | High molecular weight alkyl-allyl cobalttricarbonyl complexes and use thereof for preparing dielectric thin films | Patent | 009 |
| `timmer1991EP0405634` | 1991 | Klaas Timmer | Volatile organic barium, strontium and calcium compounds and method for the preparation of layered materials with barium, strontium or calcium oxides or fluorides from these compounds | Patent | 010 |
| `cameron2012US8168811` | 2012 | Thomas M. Cameron | Precursors for CVD/ALD of metal-containing films | Patent | 011 |
| `burkmann2024ZrHfBoranatePoster` | 2024 | Konrad Burkmann | Thermodynamic Study of Zirconium and Hafnium Boranate - Zr(BH4)4 and Hf(BH4)4 | poster | 020 |
| `jin2015TiO2TDMAT` | 2015 | Chunyan Jin | Structure and photoluminescence of the TiO2 films grown by atomic layer deposition using tetrakis-dimethylamino titanium and ozone | Journal | 099 |
| `samii2021GeSnPbTriazenides` | 2021 | Rouzbeh Samii | Synthesis, Characterization, and Thermal Study of Divalent Germanium, Tin, and Lead Triazenides as Potential Vapor Deposition Precursors | Journal | 103 |

## No local copy (40)

Cited by a record without a checked quote. Not read, unless the status column says that the abstract or an online copy was read. Where a review was read instead, the record's evidence quotes the review.

| key | year | first author | title | status | cited by records |
| :--- | :---: | :--- | :--- | :--- | :--- |
| `bradley1971NbDialkylamides` | 1971 | D. C. Bradley | Covalent compounds of quadrivalent transition metals. Part IV. Niobium(IV) dialkylamides | RSC archive; no open-access copy found | 001 |
| `adedeji1979DimethylamidoEnthalpies` | 1979 | Festus A. Adedeji | Enthalpies of formation of homoleptic dimethylamido compounds of tantlum (V), molybdenum (III), molybdenum (IV), tungsten (III) and tungsten (VI). Enthalpy contributions of metal–metal triple bonds | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 002 |
| `martinson2011Fe2O3Ferrocene` | 2011 | Alex B. F. Martinson | Atomic Layer Deposition of Fe2O3 Using Ferrocene and Ozone | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 014 |
| `yu2021GdFeOxideALD` | 2021 | Pengmei Yu | Fabrication of GdxFeyOz films using an atomic layer deposition-type approach | open access at RSC, but pubs.rsc.org blocks automated downloads (bot check); download it in a browser | 014 |
| `whitehorne2011Group11Amidinates` | 2011 | Todd J. J. Whitehorne | Group 11 Amidinates and Guanidinates: Potential Precursors for Vapour Deposition | closed access (OpenAlex: no open-access copy) | 018 |
| `parkhomenko2025AuDimethylgold` | 2025 | Roman G. Parkhomenko | ALD and CVD deposition of pure thin gold films from a stable dimethylgold( iii ) precursor | closed access (OpenAlex: no open-access copy) | 019 |
| `griffiths2020AuFiguresOfMerit` | 2020 | Matthew Griffiths | Thermal Ranges and Figures of Merit for Gold-Containing Precursors For ALD | ChemRxiv/figshare copy behind a bot check or moved; journal version doi:10.1116/6.0000707 | 019 |
| `xu1994AgHfacAdducts` | 1994 | Chongying Xu | Synthesis and characterization of Lewis-base adducts of 1,1,1,5,5,5-hexafluoroacetylacetonatosilver(I) | closed access (OpenAlex: no open-access copy) | 024 |
| `darr1998AgHfacPolyether` | 1998 | Jawwad A. Darr | Synthesis and Properties of Polyether Adducts of Hexafluoropentanedionatosilver(I) | closed access (OpenAlex: no open-access copy) | 025 |
| `chi2005AgPyrazolate` | 2005 | Y. Chi | Deposition of Silver Thin Films Using the Pyrazolate Complex [Ag(3,5‐(CF3)2C3HN2)]3 | closed access (OpenAlex: no open-access copy) | 026 |
| `roberts1981AgSaltsMS` | 1981 | Gerald D. Roberts | The mass spectra of some silver salts | closed access (OpenAlex: no open-access copy) | 027 |
| `panneerselvam2008Ag2SCVD` | 2008 | Arunkumar Panneerselvam | The CVD of silver sulfide and silver thin films from a homoleptic crystalline single-source precursor | closed access (OpenAlex: no open-access copy) | 030 |
| `hofstee1976AgCpPPh3` | 1976 | H.K. Hofstee | Synthesis and properties of h5-cyclopentadienyl-(triphenylphosphine)silver(I) | closed access (OpenAlex: no open-access copy) | 031 |
| `stammler1998AgCpPBu3` | 1998 | H.-G. Stammler | (Tributylphosphine-P)[1,2,4-tris(trimethylsilyl)cyclopentadienyl]silver(I) | closed access (OpenAlex: no open-access copy) | 032 |
| `lettko2000AgCpPEt3` | 2000 | Linda Lettko | Synthesis and Characterization of Functionally Substituted Cyclopentadienyl Derivatives of Silver and Copper | closed access (OpenAlex: no open-access copy) | 033 |
| `miller1969PerfluoroPropenylAg` | 1969 | William Taylor Miller | Perfluoro-1-methylpropenylsilver | closed access (OpenAlex: no open-access copy) | 034 |
| `jayaratna2013AgTpCO` | 2013 | Naleen B. Jayaratna | Silver(I) and Copper(I) Adducts of a Tris(pyrazolyl)borate Decorated with Nine Trifluoromethyl Groups | closed access (OpenAlex: no open-access copy) | 036 |
| `macomber1977AgAlkoxides` | 1977 | Roger S. Macomber | The Instability of Silver Alkoxides | closed access (OpenAlex: no open-access copy) | 037 |
| `buttera2018InGuanidinate` | 2018 | Sydney C. Buttera | Thermal study of an indium trisguanidinate as a possible indium nitride precursor | green open-access copies (DiVA, ChemRxiv) behind a bot check | 086 |
| `rushworth2007HfZrThermalStability` | 2007 | Simon Rushworth | Thermal stability studies for advanced Hafnium and Zirconium ALD precursors | Elsevier; no open-access copy found | 097 |
| `jayakodiarachchi2022ErDissertation` | 2022 | Navoda Amali Jayakodiarachchi | Atomic Layer Deposition (ALD) of Lanthanide Oxide Films: Synthesis, Characterization, and Precursor Property Evaluation of New Classes of Lanthanide Complexes and Thermal ALD of Erbium Oxide Thin Films | open-access dissertation, but the PDF is behind a Cloudflare bot check; download it in a browser | 100, 101, 102 |
| `bradley1962NbDialkylamides` | 1962 | D. C. Bradley | METALLO-ORGANIC COMPOUNDS CONTAINING METAL–NITROGEN BONDS: PART II. SOME DIALKYLAMINO DERIVATIVES OF Nb(V) AND Nb(IV) | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 001 |
| `bradley1962TaDialkylamides` | 1962 | D. C. Bradley | METALLO-ORGANIC COMPOUNDS CONTAINING METAL–NITROGEN BONDS: PART III. DIALKYLAMINO COMPOUNDS OF TANTALUM | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 003 |
| `jun1998PDEATTaCN` | 1998 | Gyu-Chang Jun | Low Temperature Deposition of TaCN Films Using Pentakis(diethylamido)tantalum | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 003 |
| `cho1998PDEATTaN` | 1998 | Sung-Lae Cho | Chemical Vapor Deposition of Tantalum Nitride Films Using Pentakis(Diethylamido)Tantalum and Ammonia | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 003 |
| `dickson1996CoMOCVD` | 1996 | Ron S. Dickson | The assessment of some cobalt and cobalt-tellurium complexes for MOCVD applications | Elsevier; no open-access copy and no public abstract found | 009 |
| `liu2017AgTriglymeAACVD` | 2017 | H. Liu | Deposition of metallic silver coatings by Aerosol Assisted MOCVD using two new silver β-diketonate adduct metalorganic precursors | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 025 |
| `ghiyasi2022FeZnALD` | 2022 | Ramin Ghiyasi | Atomic Layer Deposition of Intermetallic Fe4Zn9 Thin Films from Diethyl Zinc | no local copy; open-access full text read online (PMC9202305, 2026-12-22) | 051 |
| `fischerrivera2001Co3O4CVD` | 2001 | E. Fischer Rivera | CVD deposition of cobalt oxide (CO3O4) from Co(acac)2 | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 062 |
| `minami1994ZnOAPCVD` | 1994 | Tadatsugu Minami | Transparent and Conductive ZnO Thin Films Prepared by Atmospheric-Pressure Chemical Vapor Deposition Using Zinc Acetylacetonate | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 064 |
| `carden2019AuFEBID` | 2019 | Will G. Carden | Design, Synthesis, and Evaluation of CF3AuCNR Precursors for Focused Electron Beam-Induced Deposition of Gold | no local copy; open-access full text read online (NSF PAR accepted manuscript, 2026-12-22) | 019 |
| `tsarapkin2024AuCVD` | 2024 | Aleksei Tsarapkin | Area‐Selective Chemical Vapor Deposition of Gold by Electron Beam Seeding | no local copy; open-access full text read online (arXiv:2312.00653, 2026-12-22) | 019 |
| `tamm2017ErFeOALD` | 2017 | Aile Tamm | Magnetic and Electrical Performance of Atomic Layer Deposited Iron Erbium Oxide Thin Films | no local copy; open-access full text read online (PMC6645657, 2026-12-22) | 101 |
| `kalam2018ZrFeOALD` | 2018 | Kristjan Kalam | Atomic layer deposition and properties of ZrO2/Fe2O3 thin films | no local copy; open-access full text read online (PMC5789441, 2026-12-22) | 014 |
| `hatanpaa1999MgthdALD` | 1999 | Timo Hatanpää | Properties of [Mg2(thd)4] as a Precursor for Atomic Layer Deposition of MgO Thin Films and Crystal Structures of [Mg2(thd)4] and [Mg(thd)2(EtOH)2] | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 013 |
| `ostreng2014NaKALD` | 2014 | E. Østreng | Atomic layer deposition of sodium and potassium oxides: evaluation of precursors and deposition of thin films | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 081 |
| `niinisto2008CpZrALD` | 2008 | Jaakko Niinistö | Advanced cyclopentadienyl precursors for atomic layer deposition of ZrO2 thin films | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 097 |
| `paivasaari2005ErAmidinateALD` | 2005 | Jani Päiväsaari | Synthesis, structure and properties of volatile lanthanide complexes containing amidinate ligands: application for Er2O3 thin film growth by atomic layer deposition | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 100 |
| `jayakodiarachchi2021LnEnaminolates` | 2021 | Navoda Jayakodiarachchi | Evaluation of Volatility and Thermal Stability in Monomeric and Dimeric Lanthanide(III) Complexes Containing Enaminolate Ligands | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 102 |
| `jayakodiarachchi2023Er2O3ALD` | 2023 | Navoda Jayakodiarachchi | Thermal atomic layer deposition of Er2O3 films from a volatile, thermally stable enaminolate precursor | no local copy; abstract read (OpenAlex/CrossRef, 2026-12-22) | 102 |

Sources named in a record without an identifiable reference (search excerpts, a vendor page, a book excerpt) have no BibTeX entry; the records that rest only on them are `unverified` in `EVIDENCE.md`.
