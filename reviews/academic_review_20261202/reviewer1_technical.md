# Reviewer Report — Patterns (R1: technical soundness)

**Manuscript:** "NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list" (MANUSCRIPT_DRAFT.md)

## 1. Overall assessment and recommendation posture

This is an unusually honest calibration/audit paper: it defines a per-sample spectral-entropy descriptor on a CollecTRI TF–target graph, then systematically documents where its headline drug-response association collapses (lineage adjustment, readout switch, panel switch, growth-rate correction) and distils a provisional four-test audit list. The technical disclosure is exemplary in places (post-hoc construction selection, clipped-spectrum normalization, I²=0 shrinkage artefact), but several practices — outcome-guided selection of the primary construction, cohort-relative scoring, a thinly calibrated acceptance rule, and a submission package whose cover letter contradicts the manuscript — need attention before the audit list can be recommended as more than an illustration.

**Recommendation posture: Major revision** — the core audit contribution is sound and valuable, but the quantitative claims of the audit tests themselves rest on post-selection inference and a nearly unvalidated calibration panel, and the submission materials contain a superseded cover letter asserting claims the manuscript explicitly repudiates.

## 2. Audience fit for Patterns

Good fit. Patterns foregrounds methodological soundness, transparent negative results, and reusable evaluation practice; a descriptor-audit framework with full boundary documentation is squarely in scope. The interdisciplinary spread (graph spectral theory, curated GRN priors, pharmacogenomics, spatial statistics) is broad but the shared thread — "what does this scalar actually measure?" — is accessible. The main barrier for a general data-science reader is the proliferation of construction variants and dual estimands (see R1-M3, R1-m2).

## 3. Strengths

1. **Rare negative-result rigor.** The manuscript reports the collapse of its own headline association under lineage residualization (median partial ρ 0.232→0.052, 5/286 FDR; MANUSCRIPT line 69), readout change (AUC median ρ=0.022 vs 0.232; SI line 297), panel transfer (PRISM median ρ=0.002, 0/1,482; SI line 313), and growth-rate correction (CTRPv2 GR_AOC ρ=0.063; SI line 387) — with numbers, not vague caveats.
2. **Disclosed researcher degrees of freedom.** The outcome-guided adoption of the non-normalized Laplacian is stated explicitly (lines 48, 55; SI-N18 line 307), including that all headline statistics are conditional on it (line 132). Most papers bury this.
3. **Layered null-model suite.** Directed configuration-model, canonical double-edge-swap, signed-permutation, rank-equalized amplitude, expression-permutation, and 500 size-matched random sub-network controls (line 61; SI-N14 lines 273–283; SI-N26 line 394) is a genuinely thorough construct-control battery.
4. **Internal-consistency auditing.** The SI documents supersession of erroneous drafts with verified recomputation (DepMap version audit, SI-N17 lines 301–303; pseudotime draft superseded, SI-N11 line 233; GWPS subsample artefact superseded, SI-N24 line 374) and a Python↔R cross-implementation check at ρ=0.999999 (SI line 115).
5. **Estimand honesty in secondary domains.** Spatial claims are explicitly demoted by a block-permutation correction (Moran's I≈0.98, nominal p→empirical p=0.73; line 101, SI-N12 line 245); the single-cell signal is reported as an effect-size observation with Bonferroni p=0.086 rather than a multiplicity-controlled finding (line 98; SI-N11 line 239).

## 4. Major concerns

### R1-M1 — Headline "pass" statistics are post-selection and not validly inferential
- **Claim pointer:** "the non-normalized form was adopted as the primary construction after observing that contrast" (MANUSCRIPT line 55); "all headline statistics are conditional on that choice; we report this as a limitation rather than correct for it" (line 48). Test 1's screening decision rests on empirical p=0.001–0.002 (lines 134, 140).
- **Evidence pointer:** The normalized-vs-non-normalized contrast (ρ=+0.232 vs −0.127) was itself selected because it carried the drug association (SI-N18, SI line 307). All subsequent null-model p-values, FDR counts, and the Table 2 "Pass" verdicts (lines 140–143) are computed on the selected construction. Selection-adjusted or held-out confirmation (e.g., re-deriving the construction on CTRPv2 or TCGA before evaluating it) was not performed (line 132 explicitly declines it).
- **Blocking:** No — the manuscript's *descriptive* audit case survives; but every empirical p-value in Table 2 should be labelled "conditional, post-selection," and the manuscript should state whether any pre-registered construction exists against which Test 1 could be re-run unconditionally (the focused set was fixed pre-drug-analysis, line 178, but the normalization/entropy convention was not).

### R1-M2 — NetITH is not a per-sample quantity; the "descriptor" estimand is cohort-relative
- **Claim pointer:** "a spectral entropy … computed for each sample" (line 36); edge weight w·|z(TF)|·|z(target)| with z "computed across the reference cohort" (SI-M4 line 51; line 55).
- **Evidence pointer:** SI-M4 (line 51) concedes NetITH is "reference-cohort-normalized … adding or removing samples changes the cohort moments and hence the score scale"; GDSC and TCGA medians differ ~1.9-fold (5.70 vs 2.96; line 57), requiring post-hoc quantile normalization (line 95). The focused set itself was selected on the same compendium later used for the NetITH_E outcome comparison (line 178; SI-M1 line 24). Single-sample scoring on frozen quantiles (line 95) is offered but its stability to reference-panel composition is not quantified.
- **Blocking:** No — but this is the single most important technical property of the score and should be elevated from a parenthetical to a stated estimand ("a relative, cohort-conditioned statistic"), with a sensitivity analysis of how much a score changes when the reference cohort changes (e.g., random 80% reference subsets).

### R1-M3 — The audit list's acceptance-direction calibration is over-claimed relative to its evidence
- **Claim pointer:** "a provisional four-test audit list … calibrated on a seven-member control panel" (line 48); Test 4 "separated the panel perfectly … sensitivity 1.0, specificity 1.0" (SI-N21, SI line 135).
- **Evidence pointer:** The positive arm contains exactly two signatures; the SI itself reports exact-binomial 95% lower bounds of 0.16 (sensitivity) and 0.48 (specificity) (SI line 135), notes summed pass/fail did not separate the panel (ROC AUC 0.4), and that the panel "calibrates direction detection rather than frozen-parameter transfer" (SI line 137; main text line 145). Additionally, the positive labels are literature-assigned, and the authors themselves excluded the Buffa hypoxia metagene because assigning it a label "would have been circular" (SI line 133) — the same circularity logic arguably applies, in weaker form, to the retained positives.
- **Blocking:** No — the provisional framing is largely honest; but "sensitivity 1.0, specificity 1.0" should not appear without its binomial bounds in the same sentence in the main text (line 145 currently presents bounds, so tighten the SI's standalone claim to match).

### R1-M4 — Submission package contains a superseded cover letter asserting claims the manuscript repudiates
- **Claim pointer:** COVER_LETTER.md is marked "SUPERSEDED" (line 1), addressed to *Nature Computational Science* (line 5), and asserts "RE HR=0.886" protective survival, "41.3% of 286 GDSC drugs FDR<0.05," NER "predicted to reduce NetITH by ~30%," "DrugComb external validation confirms 8/14 (57.1%) predicted synergies," and a "biopsy implications" spatial claim (lines 19–25).
- **Evidence pointer:** The manuscript reports the primary pooled survival estimate as null (HR=0.953 [0.896–1.013], p=0.118; line 65), 276/286 (96.5%) FDR-significant drugs (line 69), DrugComb concordance 6/11 permissive and 1/11 strict with no enrichment (p=0.75; line 90), and the spatial gradient as "descriptive at best" (line 101). The cover letter describes a different, advocacy-framed paper inconsistent with the audit framing.
- **Blocking:** No for the manuscript's scientific case, but the editor should require that the submitted package be reconciled — a reviewer or reader encountering this file could reasonably question version control over the entire submission.

### R1-M5 — NER hypothesis pipeline propagates an essentially null fitted model
- **Claim pointer:** "the TF-combination search ranked JUN+FOS+STAT1+ZBTB20 top for NetITH lowering (Fig. 4b)" (line 90); NER-2 predicts ΔNetITH for 6,175 TF combinations from "LASSO coefficients from the GDSC 4-TF model" (SI-M4 line 81).
- **Evidence pointer:** That source model has nested-CV out-of-fold R²=0.04 and in-sample R²=0.05 (SI-M4 line 81; line 79), i.e., the coefficients used to rank 6,175 combinations carry essentially no out-of-sample signal; the random-forest R²=0.71 is in-sample only. The authors disclose this (lines 89–92; SI-N10 line 223), but the ranked output is still presented as the workflow's flagship deliverable. A null-model ranking conveys no information beyond coefficient sign and noise.
- **Blocking:** No — NER is framed as hypothesis generation; recommend either removing the ranked-combination claim or demonstrating the ranking is stable to coefficient perturbation at the measured out-of-fold R².

## 5. Minor comments

- **R1-m1 — Drug-panel multiplicity is handled well but inconsistently surfaced.** Claim pointer: "≈19 effective independent tests" (lines 69, 134). Evidence: Cheverud–Nyholt effective-test count is stated (SI-N3 line 157), but Table 2 does not propagate it into the Test 1/2 decision rules, and the census (SI-N20) uses uncorrected per-descriptor FDR counts as a ranking metric. Recommend stating the effective-test unit in Table 2's design column.
- **R1-m2 — Variant nomenclature burden.** "NetITH_E (a patient-level Shannon entropy, not the von Neumann score)" (line 98) is the only positive single-cell result, and it is a different functional from the title construct; readers skimming Highlights (line 29–32) will conflate them. Recommend a distinct name or a bolded variant label at first use in Highlights/Summary.
- **R1-m3 — Two survival specifications with an unclear pre-specification timeline.** The "primary" per-SD analysis (20 types, ≥50 events) and "original" per-unit analysis (26 types, ≥10 events) give HR=0.953 vs 0.827 (line 65; SI-N27 line 398). The switch is well documented, but which was pre-registered before seeing pooled estimates is not stated; clarify the temporal ordering.
- **R1-m4 — |z|·|z′| edge weighting discards expression sign.** The edge weight uses absolute z-scores (line 55), so a co-low pair and a co-high pair contribute identically; the operational interpretation "regulatory influence distributed across many TF–target pairs" (line 46) is asserted rather than demonstrated. A brief justification or alternative-signed-weight sensitivity would help.
- **R1-m5 — Sobel mediation ratios are unstable near zero total effect.** The mediated-proportion range (−37.2 to 0.24; SI-N3 line 155) is disclosed, but the 14.8% median "mediated" figure still appears in Discussion framing (SI-D1 line 406) alongside the stronger readout-level evidence; ensure the reader does not read 14.8% as a stable estimate.
- **R1-m6 — Deposited-artifact chain incomplete at review time.** "Code Ocean capsule (link to be provided at submission)", "Zenodo … DOI inserted … at the formatting stage" (line 172; SI line 510). The frozen reviewer archive is stated to exist; please enumerate its contents/access route so checksum claims (SI lines 522–523) are verifiable during review, not only post-acceptance.
- **R1-m7 — Pseudoreplication labels are good; extend to the pseudotime per-origin table.** Per-origin pseudotime ρ values (SI-N11 line 233) are cell-level correlations over ≤900 cells from 44 patients; a patient-clustered or per-patient mean sensitivity would strengthen "descriptive" labelling.

## 6. Technical failings roll-up

- Post-selection inference: primary construction chosen on the outcome; all Test-1 empirical p-values and "Pass" verdicts conditional on it (lines 48, 55, 134–143).
- Cohort-relative estimand: z-scoring within reference cohort makes scores non-comparable across cohorts; ~1.9-fold GDSC–TCGA scale gap patched post hoc by quantile normalization (lines 57, 95; SI-M4 line 51).
- Audit-list calibration: 7-member panel, 2 positives, exact-binomial lower bounds 0.16/0.48; "sensitivity 1.0" over-claimed; literature-derived positive labels carry residual circularity (SI-N21).
- Null-model ceiling: degree-preserving nulls retain expression amplitudes and degree structure, so 98.3% of nulls already show uniform positive direction; the real-vs-null gap (0.232 vs 0.127–0.140) mixes topology, sign, and gene-set selection (SI-N14 line 273; SI-N26 line 394: focused set only at 96th percentile of random sub-networks).
- NER-2 ranking built on an out-of-fold R²=0.04 model (line 79; SI-M4 line 81).
- Survival specification multiplicity: per-SD vs per-unit codings presented with primary status changed after analysis (line 65; SI-N27).
- Clipped-spectrum entropy is not a strict von Neumann entropy; spectrum sums to 1+ε with ε up to 18% in affected samples — disclosed (SI-N18 line 309) but the title/abstract retain the strict term.
- Submission-package integrity: superseded cover letter to a different journal containing contradicted headline numbers (COVER_LETTER.md).
- Reproducibility chain: Zenodo DOI, Code Ocean link, and reviewer-archive contents pending as submitted (line 172; SI lines 510, 554).

## 7. Five-axis assessment

**Originality.** The descriptor itself is a modest recombination (clipped spectral entropy on a CollecTRI prior), but the framing — a self-undermining audit with an explicit four-test checklist and published boundary matrix — is genuinely uncommon and arguably the paper's real contribution. Originality lies in the evaluation protocol, not the score.

**Scientific importance.** Moderate-to-high for methodology: the demonstration that a 286/286-directional, 276-FDR-significant drug association is largely lineage + readout + panel artefact is a cautionary result the biomarker-score literature needs. The audit list itself is not yet a validated instrument (two positive controls; direction-detection rather than frozen-parameter transfer), so its importance is currently as a proposal, not a standard.

**Interdisciplinary readership.** Strong topical breadth — spectral graph theory, curated regulatory priors, pharmacogenomics, survival meta-analysis, spatial statistics — with a boundary matrix (Table 1) that generalizes. However, the density of variant names, dual estimands, and construction-specific numbers will tax non-genomics readers; a worked "how to read this paper" paragraph would broaden reach.

**Technical soundness.** Mixed, and deliberately so. The control battery, disclosure practice, and internal audits are unusually rigorous; the residual failings are real: post-selection headline inference, a cohort-relative score marketed as per-sample, an under-powered calibration panel, and a hypothesis pipeline built on a near-null fitted model. None is fatal given the audit framing, but several quantitative claims (Test-1 p-values, calibration sensitivity/specificity) must be downgraded in wording or re-derived unconditionally.

**Readability for nonspecialists.** The prose is careful and the consistent hedge-then-number style is admirable, but the paper is long, the notation heavy, and the honest presentation means key results appear three times under slightly different numbers (e.g., 0.232/0.231/0.235; 26-type vs 20-type meta-analyses). Table 2 and the limitations section do much of the orienting work; Highlights and the Summary should name the variant and cohort for each statistic.
