<<<ANSWER>>>
[结论] **VERDICT: CONSISTENT WITH MINOR NOTES** — all 27 round-1 defects are fixed or justified; I found no blocking or major mismatch, only minor citation/wording/numeric-summary residuals that should be cleaned before submission.

[理由]
**Fix verification (D1–D27).** All RESOLVED except D26 (PARTIALLY).

| ID | Verdict | Evidence (current text) |
|---|---|---|
| D1 | RESOLVED | SI-M4: "Affymetrix microarray, GDSC2 CEL files" |
| D2 | RESOLVED | SI-M4: "median ρ=−0.127 with 4/286 positive… CV 0.039 vs 0.019… 5.05–6.73 versus 3.80–7.44 bits" |
| D3 | RESOLVED | SI-M4: "seven had harmonised outcome annotation (24,943 cells, 113 patients)" |
| D4 | RESOLVED | MS end matter: "S1–S27 … SI-M1–SI-M4"; no "Table 28" remains (IMvigor MV now Table 21) |
| D5 | RESOLVED | Both bullets restored; "five lines of evidence"; "census 800-gene MAD: 277 FDR calls; benchmark MAD definition 272"; no duplication or contradiction with Construct Controls |
| D6 | RESOLVED | MS: "0.217 versus 0.158; paired Wilcoxon p=1.3×10⁻³¹; permutation p=0.001"; SI-N16 matches |
| D7 | RESOLVED | See D5; Fig. 3G legend "272/286" consistent |
| D8 | RESOLVED | "*JUN*-only R²=0.28; Pearson r=−0.53" |
| D9 | RESOLVED | SI-M4: "reconstruction error <2.2%; entropy error ≤0.022 bits" |
| D10 | RESOLVED | SI-M4: "**Equation 1 (NetITH).** … H_s = −Σᵢ λ̃ᵢ log₂ λ̃ᵢ"; MS cites "(equation 1; SI-M4)" |
| D11 | RESOLVED | Abstract "does not beat a scalar-dispersion baseline"; Discussion "does not beat… (diagnostic)"; Table 2 "Not superior" — aligned |
| D12 | RESOLVED | Table 2: "Frozen parameters or fixed-construction recomputation in an independent system"; SI-N21 wording matches |
| D13 | RESOLVED | "protective… in some cancer types, is resistance-associated in cell lines, and is neutral in the neoadjuvant and immunotherapy contexts" (but see finding 3) |
| D14 | RESOLVED | "SI-N2/SI-N10/SI-D1" |
| D15 | RESOLVED | Fig. S6C: "NetITH's amplitude-matched null from Fig. S4D" |
| D16 | RESOLVED | Fig. S8: "17,931 genes with per-gene Spearman estimates (18,435 genes tested…; SI-N17)" |
| D17 | RESOLVED | Table 7 inventory: "656 edges" |
| D18 | RESOLVED | "a clipped spectral entropy (von Neumann analogue)" |
| D19 | RESOLVED | "fails an external-system transfer test" |
| D20 | RESOLVED | "9,702 primary tumours, 737 matched normals and ≈630 other" (sums to 11,069) |
| D21 | RESOLVED | "data accessions and processed matrices are listed in Data Availability" |
| D22 | RESOLVED | "adds little over a dispersion baseline (ΔR²=0.0019)" |
| D23 | RESOLVED | "median ρ=+0.232; 286/286 positive" |
| D24 | RESOLVED | SI-D2: "~1.9-fold" |
| D25 | RESOLVED | "…documented for large pharmacogenomic studies [54]" |
| D26 | PARTIALLY | Headings fixed ("checklist calibration panel"), but SI-N21 body still says "the protocol's acceptance-direction calibration", "the protocol's acceptance-direction discrimination", "the protocol's in-system requirements" — terminology drift only, no overclaim |
| D27 | RESOLVED | Table 2: "Screening rule (provisional)" for Tests 1/3; "Diagnostic (no validated gate)" for 2/4 |

**Remaining inconsistencies (all minor).**
1. (minor) TF-activity baseline numbers: MS Discussion "median ρ=−0.098; 7/286 positive" vs SI-N16 "−0.11 to −0.19 (9–11/286 positive) for all estimators" — −0.098 lies outside the SI range; either cite the specific estimator or reconcile.
2. (minor) Panel-citation order: Fig. 3h is cited before Figs. 3f/3g ("**Cell-line drivers do not transfer to tumours.** (Fig. 3h)" precedes "**Topology and benchmark standing.** (Fig. 3f)…(Fig. 3g)"); journals typically require ascending order.
3. (minor) Discussion opening "neutral in the… immunotherapy contexts" sits in tension with the same paragraph's "resistance-consistent OS trend (HR=1.14… p=0.036)" and Table 1's "resistance-consistent trend"; suggest "null-to-resistance-consistent".
4. (minor) Supplementary Figs. S6 and S10 (and Supplementary Tables 13, 23) are no longer cited in the main text (they were in MS_pretrim); S2 was never cited in MS. All exist and are cited within SI, but main-text first citations are missing.
5. (minor) SI-M2 "All 695 CollecTRI edges within the focused 266-gene set" vs SI-N11 "266 genes (53 TFs, 511 edges)" — the edge-filtering explanation covers 695 vs 511, but the 266- vs 239-gene set difference across compendium analyses is nowhere reconciled for the reader.
6. (minor) Abstract word count: CL claims 215; not independently verifiable from supplied files (authors' machine count: 223 incl. headings, 215 without). State the counting convention.

**Claim preservation (vs MS_pretrim).** No still-missing numeric or scientific claim identified. Altered items are all justified corrections, consistently propagated: 99.7%→98.9% (283/286, SI-N9); 4-TF LASSO "R²=0.739"→in-sample LASSO 0.05 / RF 0.71 (SI-N7, SI-M4, MS all agree); calibrated samples 12,687→12,082 (1,013+11,069, arithmetic fix); Test-4 estimand redefined per D12. One pretrim caveat is dropped without SI relocation: "the cross-row Test-1 comparison is qualitative (SI-N20)" — SI-N20's realization-sensitivity discussion partially covers it.

**Positioning.** No overclaim found. Title/abstract/Discussion consistently say "four-test evaluation checklist… preliminarily calibrated"; Discussion: "we propose as a provisional checklist… it is preliminary because its acceptance-direction calibration rests on seven expression signatures in one pharmacogenomic arena (SI-N21)"; CL: "a provisional checklist, not a validated reporting standard". Table 2 marks Tests 2/4 as diagnostics with no validated gate and reports the exact-binomial lower bounds (0.16/0.48). The only residual is the SI-N21 "protocol" pronoun drift (D26), which is stylistic, not substantive.

[风险与不确定]
- The TF-activity −0.098 vs −0.11-to−0.19 mismatch is the one quotable numeric discrepancy a careful reviewer could flag; low scientific weight but easy to fix.
- Census Test-1 uses 1,000 draws for NetITH but 50 draws for other descriptors (SI-N20 discloses realization sensitivity); a reviewer may press on unequal null depth even though it is disclosed.
- Abstract/main-text word counts (215; "under ~5,000") are not verifiable from the supplied Markdown alone; the journal-formatted build must be re-counted.
- The post-hoc Laplacian-choice disclosure is now consistent across MS/SI-M4/SI-N18, but the "co-primary sensitivity construction" framing may still draw a degree-of-freedom comment.
- Single-cell compendium uses a 266-gene/511-edge network while all other analyses use the 239-gene "fixed network"; the phrase "fixed network" is used loosely across both, a latent reviewer confusion point.

[建议]
1. Reconcile the TF-activity summary (MS −0.098/7 vs SI-N16 range) — either name the estimator behind −0.098 or adopt the SI range in the Discussion.
2. Reorder the two Results bullets (or renumber panels) so Fig. 3f/3g precede 3h; add main-text first citations for Supplementary Figs. S6, S10 (and Tables 13, 23 if journal policy requires).
3. Replace SI-N21's three residual "the protocol's" with "the checklist's"; soften "neutral in the… immunotherapy contexts" to "null-to-resistance-consistent".
4. Add one SI sentence reconciling the compendium's 266-gene/511-edge network with the 239-gene fixed network, and re-verify the 215-word abstract count on the formatted PDF before submission.
<<<END>>>