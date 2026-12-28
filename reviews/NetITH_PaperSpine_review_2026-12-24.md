# PaperSpine review — NetITH

- **Review mode**: `paper-spine-review`, balanced policy, review-only (no manuscript edits made)
- **Manuscript**: `results/MANUSCRIPT_DRAFT.md` (25-page PDF: `submission/manuscript/MANUSCRIPT_DRAFT.pdf`)
- **Supplementary material**: `results/submission/Supplementary_Information.md` (56-page PDF)
- **Target venue**: *Patterns* (Cell Press)
- **Review date**: 2026-12-24

## Scope and overall judgement

I reviewed the main text, Supplementary Information, figure legends/artwork and the data/code-availability statements, and checked selected external bibliographic/archive claims. The manuscript is unusually rigorous and self-critical for a negative/audit study: it discloses the outcome-chosen primary construction, separates descriptive single-cell/spatial analyses from validation, and does not claim clinical utility. The main problems are not fabricated results; they are **traceability and estimand consistency problems** that affect the central "four-test audit list" contribution and could confuse referees.

**Overall disposition: major revision before submission.** The core negative result is credible, but the manuscript should not be sent out until the provenance wording, subgroup estimand and audit-list rule application are reconciled. The issues below are ordered by decision relevance.

## Priority findings

### F1. MAJOR — "Pre-specified primary construction" contradicts the repeated "outcome-chosen" disclosure

**Locations**: Results, Definition, p. 3/l. 57; Table 3, lines 151–156; Experimental procedures, p. 22/l. 198.

**Quotes**:
- p. 22/l. 198: "The fixed 239-gene focused-set construction is the pre-specified primary construction for all external cohorts; alternative constructions are computed and reported only as sensitivity analyses."
- p. 3/l. 57: "We adopted the non-normalized form as the primary construction after observing this contrast, a post hoc choice that we disclose..."
- Table 3/l. 156: "Primary construction (239-gene focused set; non-normalized Laplacian; z-clip ±3; GDSC ln(IC50)) | Adopted after inspecting the drug association (outcome-chosen)."

**Evidence/gap**: The 239-gene focused set may have been fixed before external analyses, but the full primary construction (non-normalized Laplacian, readout, z-clip and GDSC screen choice) was not pre-specified. The Methods sentence can be read as claiming the opposite and directly conflicts with the Results/Table 3 disclosure. A referee will ask which analysis is confirmatory and which is exploratory.

**Required correction**: Rewrite the Methods passage to separate (i) the pre-specified 239-gene node set and external-cohort construction from (ii) the post hoc GDSC choice of non-normalized Laplacian/readout/z-clip. Use the same provenance terms everywhere ("fixed for external cohorts" vs "outcome-chosen for the primary GDSC analysis"). Consider adding a small provenance table in Methods rather than leaving the distinction in prose.

**Confidence**: high.

### F2. MAJOR — Subgroup heterogeneity is computed on a different estimand from the primary survival analysis

**Locations**: Results, Multi-cancer survival meta-analysis, p. 9/l. 69; SI-N22, p. 28/l. 368.

**Quote (main)**: "Between-cancer heterogeneity was attributable to tissue lineage (subgroup meta-analysis, k=20 archived cancers; Q=15.4, df=4, p=0.004): adenocarcinomas pooled toward risk (HR=1.27 [0.87–1.84]), whereas brain and other lineages pooled protective (HR=0.61 and 0.57; SI-N22)."

**Evidence**: The SI passage states that this decomposition uses "archived per-cancer **tertile log-HRs**" and gives overall RE HR=0.83 [0.64–1.08], I²=68.5%. The primary per-SD analysis in the Results is RE HR=0.953 [0.896–1.013], p=0.118, I²=56.5%. The subgroup Q/HR therefore describes the earlier tertile-coded analysis, not the primary per-SD estimand.

**Required correction**: Either rerun the subgroup meta-analysis on the primary per-SD per-cancer estimates and report its Q/HR, or explicitly label the current result as a **tertile-coded sensitivity analysis** and remove "between-cancer heterogeneity was attributable..." from the primary-results sentence. Do not mix the overall estimates (0.83 vs 0.953) without a one-line note.

**Confidence**: high.

### F3. MAJOR — Test 3 is marked "Pass" while its own EL exception violates the stated rule

**Location**: Table 2, p. 18/l. 141–147 (especially l. 146).

**Quote**: Test 3 decision rule: "Screening rule (provisional): no abs(ρ)>0.3 with either covariate"; result: "Pass: max abs(ρ)=0.093; depth ρ=−0.114 (pooled; per-cancer EL exception ρ=−0.422, SI-N14)."

**Evidence/gap**: The stated rule has no pooled/per-cancer qualification, and the EL depth correlation is −0.422, i.e. |ρ|>0.3. A protocol whose central contribution is an audit list cannot call this an unqualified Pass without defining whether the rule is applied pooled, per cancer, or after excluding small strata.

**Required correction**: Predefine the aggregation level, report EL separately as a failed stratum or a prespecified exception, and mark Test 3 "pass with one stratum exception" or "partial" rather than "Pass". Re-run the audit-list calibration if the rule changes.

**Confidence**: high.

### F4. MAJOR — Penalised I²=0 is acknowledged as a shrinkage artefact but then interpreted as "consistently null"

**Location**: Results, NetITH vs. TMB, p. 11/l. 71.

**Quotes**: "I²=0%, a shrinkage artefact of the ridge penalty rather than true homogeneity, whereas the unpenalised per-SD analysis above gives I²=56.5%"; then "The contrast separates a consistently null association (NetITH: RE HR=0.964 [0.923–1.008], p=0.109, I²=0%) from a null pooled estimate with strong tissue-dependent heterogeneity (TMB)".

**Evidence/gap**: The same paragraph says I²=0 cannot be interpreted as homogeneity, then uses it to describe NetITH as "consistently null." The unpenalised estimate (I²=56.5%, p=0.118) does not support consistency. This is an internal interpretive contradiction in a result used to contrast NetITH with TMB.

**Required correction**: Delete "consistently null" and present the penalised model solely as a sensitivity analysis; use the unpenalised per-SD estimate as the primary heterogeneity statement. If the contrast with TMB is retained, state explicitly that the heterogeneity comparison is not estimable from penalised I².

**Confidence**: high.

### F5. MINOR-to-MAJOR (numeric) — Top-1,000-gene CV R² is 0.24 in the main text but 0.21 in Figure 3E/source table

**Locations**: Results, Predictive insufficiency, p. 12/l. 83; Figure 3E legend, line 251; `code/R/figures/fig03_robustness.R` line 106; `results/NUMBER_TRUTH_TABLE.csv` line 11.

**Quotes**:
- Main: "top-1,000 genes 0.24"
- Figure 3E legend: "top-1,000-gene Lasso (0.34 in-sample, 0.21 CV)"
- Source: `r2 = c(0.71, 0.041, 0.34, 0.21)`; truth table: "3-fold CV 0.21".

**Evidence/gap**: The main-text out-of-fold value does not match the displayed/source CV value. If 0.24 comes from a different split/model definition, it is not labelled.

**Required correction**: Reconcile to the verified source (likely 0.21 CV); if 0.24 is retained, name the alternative procedure and report both. Update the main text and PDF together.

**Confidence**: high.

### F6. MAJOR (availability) — Cited frozen Zenodo record is v5.8 and lists 15 supplementary figures; current submission contains 16

**Locations**: Data and code availability, p. 21/l. 188 and l. 190; SI data statement, line 550; external check of `https://doi.org/10.5281/zenodo.25533767`.

**Evidence**: The DOI resolves to a Zenodo record titled "…lineage-dependent, readout- and panel-variable drug associations…" dated v5.8, 2026-12-22, whose description lists "4 main figures, 15 supplementary figures…". The current manuscript has the newer title "lineage-, readout- and panel-dependent…" and SI includes Supplementary Figures S1–S16. The manuscript calls this a frozen snapshot containing the same materials.

**Required correction**: Update the Zenodo record to the current submission version (including S16/current title), or cite the exact archived version and explicitly state that later figure/version changes are not in that snapshot. Do not say "frozen reviewer archive contains the same matrices" without a version-level check.

**Confidence**: high.

### F7. MODERATE (positioning) — The four-test audit list is a promising idea, but the reported calibration does not yet establish it as a method

**Locations**: Results, "Illustration and calibration…" line 161; Conclusion line 165; Summary/Introduction lines 36 and 50.

**Quotes**: "A first acceptance-direction calibration on an eleven-member control panel (four literature-positive, seven negative) gives sensitivity 0.5 and specificity 1.0… exact-binomial 95% lower bound on sensitivity is 0.10… Summed pass/fail status did not separate the original seven-member panel (ROC AUC=0.4)." The Conclusion correctly says "calibration remains preliminary".

**Evidence/gap**: The authors disclose the limitation, but the title/abstract and repeated "methodological contribution" framing may still lead readers to treat the list as validated. The calibration has four positives, sensitivity 0.5, AUC 0.4, and only one arena; this is a pilot illustration, not a demonstrated reporting standard.

**Required correction**: Keep the transparent limitations, but consistently call the list **provisional/illustrative** (not "calibrated") in the Summary and Conclusion; consider moving the calibration numbers into the abstract only as a limitation, not as support. A stronger version would require an independent multi-arena panel.

**Confidence**: moderate-high.

### F8. MINOR (citation truth) — Reference 10 DOI points to a different record than the cited journal article

**Location**: References, line 278.

**Evidence**: Reference 10 cites *Bioinformatics Advances* **2**, vbac016 (decoupleR), but the listed DOI `10.7490/f1000research.1119067.1` is a F1000Research record. Crossref gives the journal article DOI `10.1093/bioadv/vbac016` for the same title. Reference 11 (CollecTRI) now has the correct NAR DOI `10.1093/nar/gkad841`.

**Required correction**: Replace the reference-10 DOI with `10.1093/bioadv/vbac016` (or cite the F1000Research version consistently with its own venue/DOI). Run a final DOI-to-title check on all references.

**Confidence**: high.

### F9. DELIVERABLE NOTE — Figure S16 in the reviewed submission is still legacy artwork

The current `submission/figures/FigS16_gwps_bulk_crossval.pdf` is 20.4 × 8.3 cm with 5.9 pt minimum text and 40 sub-8 pt spans; the new 17.4 cm / ≥8 pt preview exists only in scratch and is not in the submitted figure directory. This is already documented in the figure-review reconciliation; I record it here because a *Patterns* figure check would still flag it if the current package is submitted unchanged.

## What is already strong

- The negative/audit framing is explicit; the manuscript does not hide the outcome-chosen construction (Summary line 36; Results line 48; Table 3).
- Construct controls are unusually thorough (signed/unsigned, topology/sign nulls, scalar MAD baseline, purity/depth, amplitude-equalized, same-scaffold signaling entropy).
- Single-cell/spatial results are labelled descriptive and not used as validation; the covariate-adjusted collapse and spatial block-permutation null are reported.
- The TMB/survival and neoadjuvant/immunotherapy null results are generally reported with uncertainty and boundary conditions.

## Suggested revision order

1. Fix F1 and F2 before any further rewriting: these determine which analysis is confirmatory and which estimand supports the heterogeneity claim.
2. Fix F3 and F4 in the audit-list section; then re-check Table 2 and all "Pass" statuses.
3. Reconcile F5 and F8 against source/Crossref; update PDFs.
4. Update the Zenodo archive (F6) or explicitly version it.
5. Soften the audit-list framing (F7) and decide whether to replace S16 in the submission (F9).

*Review performed as an author-side PaperSpine review; it is not an independent peer review or an editorial decision.*
