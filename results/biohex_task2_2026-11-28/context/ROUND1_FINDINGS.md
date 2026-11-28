# Round-1 findings and the fixes now claimed in the package

Round 1 (BioHex independent audit, 2026-11-28) returned 4/5 INCONSISTENT and 1 CONSISTENT WITH MINOR NOTES. The confirmed findings and their claimed fixes are below. Your task in round 2 is to verify each fix against the supplied fixed files, then audit for any remaining or newly introduced inconsistency.

| ID | Round-1 finding (confirmed by the main agent) | Claimed fix now in package |
|---|---|---|
| D1 | SI-M4 Data Sources labelled GDSC expression "RNA-seq" although the matrix is Affymetrix CEL | SI-M4 now reads "Affymetrix microarray, GDSC2 CEL files" |
| D2 | SI-M4 retained the stale "4-7-bit dynamic range / normalized near-constant" rationale, contradicting SI-N18 and the revised main text | SI-M4 now states the post-hoc drug-association basis and the correct CV/range figures (0.039 vs 0.019; 5.05-6.73 vs 3.80-7.44 bits) |
| D3 | SI-M4 compendium said "9 cancer types ... with outcome annotation" vs seven annotated types in main text | SI-M4 now says "9 cancer types ...; seven had harmonised outcome annotation (24,943 cells, 113 patients)" |
| D4 | Main-text end matter said "Supplementary Tables S1-S28 ... SI-M1-SI-M3" | now "S1-S27 ... SI-M1-SI-M4" |
| D5 | Two Results bullets were lost ("Topology contribution and benchmark standing" with Fig. 3f/3g; "No single TF carries the drug association"), leaving "four groups of evidence" supported by three bullets and Fig. 3f/3g uncited | both bullets restored; the phrase is now "five lines of evidence"; Fig. 3f/3g are cited; MAD-800=277 and Fig. 3g benchmark standing are back |
| D6 | NetITH-signaling entropy head-to-head altered to 0.232; p-values dropped | Results now has 0.217 vs 0.158 with paired Wilcoxon p=1.3e-31 and permutation p=0.001; SI-N16 corrected to 0.217 with the same p-values |
| D7 | Census MAD-800 FDR count 277 missing | restored in the benchmark bullet ("census 800-gene MAD: 277 FDR calls; benchmark MAD definition 272") |
| D8 | JUN edge-contribution Pearson r=-0.53 missing | restored in the drivers bullet |
| D9 | SVD entropy error <=0.022 bits missing | added to SI-M4 ("reconstruction error <2.2%; entropy error <=0.022 bits") |
| D10 | Equation 1 cited but never displayed | SI-M4 now contains a labelled "Equation 1 (NetITH)" display; main-text citations point to SI-M4 |
| D11 | Test 2 verdict inconsistent (abstract "partially satisfies" vs Discussion "fails") | abstract now "does not beat a scalar-dispersion baseline"; Discussion says "does not beat the scalar-baseline comparison in raw strength (diagnostic)"; Table 2 says "Not superior" |
| D12 | Test 4 estimand split (frozen parameters in Table 2 vs recomputed GSE25066 ORs in SI-N20/21) | Table 2 now specifies "Frozen parameters or fixed-construction recomputation in an independent system"; SI-N21 wording aligned; SI-N21 Test-4 example remains a fixed-construction recomputation, which is now within the stated estimand |
| D13 | Discussion said "trends protective ... and the neoadjuvant cohort", contradicting GSE25066 null | rewritten: protective in some cancer types, resistance-associated in cell lines, neutral in neoadjuvant and immunotherapy contexts |
| D14 | Methods summary pointed NER/LiNGAM/IV to SI-N7/SI-N9/SI-D1 | now SI-N2/SI-N10/SI-D1 |
| D15 | Fig. S6C cited "Fig. 1d" for the amplitude-matched null | now Fig. S4D |
| D16 | CRISPR 18,435 vs 17,931 gene counts unexplained | Fig. S8 legend now says 17,931 per-gene Spearman estimates, with 18,435 tested in the differential-dependency analysis (SI-N17) |
| D17 | Supplementary Table 7 inventory said 413 edges, table has 656 | inventory now says 656 |
| D18 | Abstract said "the von Neumann entropy" without clipped-spectral caveat | abstract now "a clipped spectral entropy (von Neumann analogue)" |
| D19 | Abstract grammar "fails a external-system" | now "fails an external-system" |
| D20 | Abstract 9,702 + 737 does not equal 11,069 | now "(9,702 primary tumours, 737 matched normals and ~630 other)" |
| D21 | Abstract still contained a Zenodo DOI placeholder | now "data accessions and processed matrices are listed in Data Availability" |
| D22 | Abstract "matches ... (dR2=0.0019)" misdescribed an incremental quantity | now "adds little over a dispersion baseline (dR2=0.0019)" |
| D23 | Definition used rho=+0.23 vs 0.232 elsewhere | now +0.232 |
| D24 | SI-D2 "~2-fold" vs main "~1.9-fold" | now ~1.9-fold |
| D25 | Cross-screen inconsistency reference [54] dropped from Results | restored ("... a cross-screen inconsistency of the kind documented for large pharmacogenomic studies [54]") |
| D26 | Residual "protocol" terminology in SI-N20/N21 headings and calibration wording | SI-N20 heading now "checklist calibration panel"; SI-N21 wording updated |
| D27 | Table 2 "Gate" language appeared dispositive vs SI-N21 saying thresholds are not acceptance gates | Table 2 now says "Screening rule (provisional)" for Tests 1 and 3 |

Known non-defect / rejected round-1 claim: cn-kimi claimed the main text still contained "99.7% of drugs"; the file contains 98.9% (283/286) and the pre-trim 99.7% had already been corrected. Do not re-flag unless you find the actual string.
