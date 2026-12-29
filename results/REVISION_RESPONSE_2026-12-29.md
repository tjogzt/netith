# Response to the reviewer panel — working revision (2026-12-29)

**Decision addressed:** Major Revision  
**Manuscript:** *Transcription-factor network entropy associations are lineage- and readout-dependent: a boundary characterization and provisional checklist*

This is a working revision of the manuscript, SI and cover letter. It does not tag or publicly release a new version; the previous v5.9 archive remains the archived code/data release.

## Blocking issues

### BI-1 / R1 — Audit-list contribution and calibration

**Changes made**
- The claimed object is now explicitly a **proposed four-item audit checklist**, not a validated four-test instrument or reporting standard.
- **Test 3 now includes tissue lineage**: it reports pooled purity/depth and the within-lineage residual association. Table 2 records that NetITH fails the lineage component (raw 0.232 → partial 0.052; 5/286 FDR<0.05).
- The main text now reports the calibration failures: Test 2 specificity 0.57, Test 3 specificity 0.2 (original seven-member panel), summed pass/fail ROC AUC 0.4, and Test 4 sensitivity 0.5 (lower bound 0.10).
- A main-text paragraph now compares the checklist with **TRIPOD, REMARK and PROBAST** (refs 53–55) and states that Tests 2–4 are adapted from existing prediction-model validation logic; Test 1 plus the same-gene scalar negative control are the network-specific increment.
- Claim language has been removed from the title and front matter: the title no longer advertises a “four-test audit list”; the Summary, Bigger Picture, Highlights, Discussion and Conclusion call it a proposed characterization checklist.
- The paper now states that the checklist has **not been validated across domains** and that its calibration is an eleven-member control panel in one pharmacogenomic arena.

**Residual**
- No new validation on a second network-state descriptor or a second arena was performed. The paper therefore takes the “proposed checklist” route rather than claiming a validated instrument.

### BI-2 / R2 — Construction selection and definition

**Changes made**
- Summary now states: the normalized Laplacian is null (ρ=−0.124; 4/286 positive); the primary ±3 construction was never selected in 200 split samples (99% unclipped; 1% ±4).
- Main-text construction-selection paragraph and Limitations now call p=0.002 a **label-permutation p through the selection procedure**, not a selection-bias correction, and explicitly report 0/200 selection of ±3.
- Table 2 and SI-N0 now state that the normalized construction is a null/boundary result rather than a robustness variant; the prior “none of the alternatives changes the main conclusions” sentence was removed.
- The main-text Definition and Methods now disclose that clipping precedes division by the **unclipped trace**, that the clipped spectrum sums to 1+ε (ε=0 in 80.3% of GDSC samples; median 1.97%, max 18.26% among affected samples), and that H is a clipped spectral entropy on a near-normalized spectrum rather than a strict von Neumann entropy.
- Table 4/Results wording now reports the primary construction as outcome-chosen and the normalized form as a co-primary boundary construction.

**Residual**
- No new construction or reanalysis was run; this is a reporting/claim correction of the existing analysis.

### BI-3 / R1 — Survival estimates and stale SI numbers

**Changes made**
- SI-N22 no longer calls the 26-cancer tertile analysis the “primary main-text meta-analysis”; it is retained only as a sensitivity analysis.
- SI now matches the archived `subgroup_per_sd.json` and main text: primary per-SD subgroup F(4,15)=1.68, p=0.207, with the corresponding subgroup HRs.
- SI now reports PH violation in 1/20 cancers (GBM), matching the main text/archive, instead of 2/20 (BLCA, BRCA).
- SI-N3 raw median was harmonized to 0.232 (276/286 FDR<0.05), matching the primary pipeline.

**Residual**
- A single consolidated table of every archived TCGA meta-analysis (26-cancer tertile, 29-cancer per-unit, 20-cancer per-SD, 20-cancer tertile) was not added; the main text and SI now distinguish the specifications and no longer call the 26-cancer result primary.

## Other required revisions

### R4 — Prior literature

Added and cited refs 48–57: Cheng 2016, Kim 2016, Park 2016, Feng 2021 (network entropy/ITH/drug response); Venet 2011 (random signatures); TRIPOD (Collins 2015), REMARK (McShane 2005), PROBAST (Wolff 2019); SCENIC (Aibar 2017) and DoRothEA (Garcia-Alonso 2019). Main-text Introduction and Discussion now position the contribution against this literature.

### R5 — DSML and cover letter

Data science maturity changed to **DSML 2 (Proof-of-concept)** in the main text and cover letter. The cover letter now uses the proposed-checklist language, the new title, 134-word Summary, and reconciled word counts (6,413 narrative / 7,787 including Experimental procedures).

### R6 — Construct/irreducibility claims

- The claim is scoped to “no single gene or small **expression** panel”.
- JUN/all-TF values are described as **edge-contribution** components, not independent predictors, with a caveat that they are within-construction components.
- “Directional uniformity” is no longer used as a differentiator; the text states that 8% of null networks also reach 286/286.
- The 239-gene focused-set circularity with the single-cell NetITH_E comparison is now disclosed in Methods; the single-cell association remains exploratory.
- A limitation now states that confidence intervals for across-drug medians are not reported and that FDR counts are drug-class-level statements.

**Residual**
- Lineage-adjusted reanalysis of the DepMap/CRISPR convergence and a gene-set recomputation on an independent single-cell reference were not performed; the paper now discloses these limitations and narrows the claims.

### R7 — Display, numbers and metadata

- Title changed to a finding-led title (139 characters).
- The eTOC blurb was shortened to 63 words and uses the proposed-checklist language.
- The cover letter’s word counts were reconciled with the checklist.
- SI edge-count filters are now described in one place (658 within the 239-gene set; 613 after GDSC expression filtering; 415 non-default interactions).
- Checklist and citation audit counts updated to 57 references.

**Residual**
- NER remains a main figure; the audit checklist has no new main figure. Tables 3–4 were not merged or moved.
- No new bootstrap confidence intervals were computed.

## Net result

The revision removes the strongest claim–evidence mismatch identified by the panel: the checklist is no longer presented as a validated four-test instrument; Test 3 no longer omits lineage; the selection and normalization claims now match SI-N28; the stale survival statements are corrected; the prior literature and reporting frameworks are engaged; and DSML is corrected to 2. The empirical analyses themselves were not re-run, and the paper still makes a broad characterization claim from one descriptor in one pharmacogenomic arena, now explicitly labelled as such.

## Addendum (2026-12-29): BioHex-prioritized residual items

- **Q2 lineage-adjusted DepMap.** Added `scripts/04_validation/run_depmap_lineage_adjusted.py` and `results/control/depmap_lineage_adjusted*.csv`. With 27 OncotreeLineage fixed effects, 0/18,435 genes retained FDR<0.05 (minimum FDR 0.125; top GREB1L); excluding 72 Lymphoid/Myeloid lines also gave 0/18,435. The unadjusted 109-gene CRISPR signal is now explicitly labelled lineage-confounded; the "irreducibility" wording was removed from the main text and SI.
- **Q4 cell-line joint bootstrap.** Added `scripts/04_validation/run_cellline_bootstrap_ci.py`; B=2,000 shared resamples of the 1,013 cell lines. 95% CI: median raw ρ 0.185–0.270; median partial ρ 0.013–0.094 (bootstrap point 0.230/0.051). Main text and SI-N3 now report these CIs; mean ΔR² remains descriptive without a cell-line CI.
- **Q7 TCGA meta-analysis archive.** Added `Supplementary_Table_31_tcga_meta_archived.csv` and SI table entry; main text already points to the primary per-SD analysis and the original per-unit sensitivity.
- **Q5 NER-to-SI / checklist display.** Main NER Figure 4 was moved to Supplementary Fig. 18 with the "hypothesis generation" framing intact; main text now has 3 figures. NER references updated. Table 2 remains the checklist; calibration summary remains in main text. No new main checklist figure was added (chair chose the compact option).
- **Q6 provenance tables.** Main Tables 3–4 were merged into `Supplementary_Table_32_provenance_merged.csv` (SI Table 32); main text retains one pointer paragraph. Main tables are now Tables 1–2.
- **Q1–Q4 BioHex final decisions (2026-12-29):** Q1 strict B — SI now states that application to a second network-state descriptor is future work and the present analysis is calibration, not validation; no second-descriptor example added. Q2 fallback B — the cell-line bootstrap CI for mean ΔR² was not computed and the manuscript says so explicitly; no partial-ρ CI was used as a substitute. Q3 B — no new LOCO analysis. Q4 A — v5.10 tag/Zenodo version deferred; Data/Code Availability remains v5.9; final commit must be pushed and verified public before resubmission.

