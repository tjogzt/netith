# Cross-review synthesis (post-review; not shown to reviewers)

This synthesis was generated only after the three reviewer reports were frozen. Reviewer-local
concern IDs are preserved. An issue is called consensus only when at least two frozen reports
independently raise the same underlying concern.

## Consensus strengths

- **Unusual transparency about analytic choices.** All three reviewers credit the explicit
  disclosure that the non-normalized construction was adopted after the drug association was
  observed, and the accompanying split-sample selection analysis (R1, R2, R3). R2 calls the
  attention to researcher degrees of freedom a strong practice. R1 calls the disclosure rare and
  trust-improving.
- **A broad and thoughtfully designed construct-control suite.** The degree-preserving
  configuration-model null, signed-permutation null, amplitude-equalized construction,
  expression-permutation controls, random size-matched sub-networks, purity and depth controls and
  the cross-language implementation agreement are all singled out as strengths (R1, R2, R3).
- **Negative and null results are reported at full size.** PRISM, the AUC readout, the
  lineage-adjusted attenuation, the neoadjuvant nulls, the post-adjustment single-cell null, the
  spatial block-permutation null and the DrugComb non-enrichment are visible rather than buried
  (R1, R2, R3).
- **Adversarial external comparisons.** The matched signaling-entropy functional on the same nodes
  and edges (SI-N20G) and the published SCENT pipeline on its own scaffold (SI-N20H) are judged
  exactly the kind of comparison a score paper should make (R2, R3; R1 discusses the matched
  functional in the same spirit).
- **Claim moderation in the Discussion and Limitations.** The repeated statements that the score
  is not a clinical assay and that the associations are bounded are treated as genuine strengths
  (R1, R2, R3), even where the same reviewers find the front matter less disciplined.
- **Reproducibility intentions and documentation.** The tagged release, environment file,
  checksums, dual Python and R implementation, consistency checks and reviewer archive are the
  right design (R1, R2, R3), although the same reviewers note that the release is not yet public
  and verifiable from the supplied material.

## Consensus blocking concerns

### CB1. The external-system transfer conclusion, and the comparability of the score across cohorts

Equivalent concerns were independently raised as blocking by Reviewer 1 (R1-M1, R1-M7) and
Reviewer 2 (R2-M3). Reviewer 3 does not treat the bounded descriptive claims as blocking, but
agrees that Test 4 cannot carry the checklist's claimed calibration and that the broad transfer
conclusion is unsupported as framed (R3-M2, R3-M3).

The underlying issues are:

- **Construction comparability.** The score is normalized against cohort-specific moments; the
  z-score reference used for external recomputations is not stated consistently; node coverage
  varies (224 GDSC, 235 TCGA, 213 GSE25066, 224 GSE20194, 266 in the single-cell analyses); the
  node set, weighting rule and normalization therefore change across the comparisons that are
  described as frozen-construction tests (R1-M1).
- **The transfer test is not a clean transfer test.** The transferred model is a four-TF
  expression model with out-of-fold R2 about 0.039, so a null transfer is expected from a model
  with no in-system predictive validity. The neoadjuvant arm changes the endpoint from cell-line
  ln(IC50) to pathological complete response. The independently re-estimated PRISM score
  correlates with the GDSC score at only rho=0.43, so a recomputation in a new cohort is not the
  same measurement (R2-M3; R1-M7).
- **The "fails" language overstates the evidence.** The supported statement is that no evidence
  of transfer of a moderate-or-larger effect was found under the tested conditions, not that
  transfer failure is established. The transfer failure should not be the headline conclusion in
  the Summary and cover letter while the test remains ill-posed (R2-M3; R1-M7).

**Synthesis status.** Consensus blocking, with a genuine disagreement about whether the bounded
negative case still stands without the transfer framing. R1 and R2 both conclude that the current
transfer conclusion cannot carry the claimed contribution. R3 would accept the bounded negative
claims if the broad framing is removed. The practical resolution is the same in all three reports,
which is to redefine Test 4, report in-system and external effects with a formal comparison or
equivalence margin, and replace "fails" with a bounded statement.

## Other consensus major concerns

### CM1. The four-test audit list is not yet calibrated or operational

Raised by Reviewer 1 (R1-M8, blocking), Reviewer 2 (R2-M2, non-blocking) and Reviewer 3 (R3-M2,
non-blocking). All three agree the audit list is the stated contribution and that the supplied
evidence does not establish it as a calibrated or operational protocol.

Shared specifics include the expanded eleven-member panel with sensitivity 0.5 (exact-binomial 95
percent lower bound 0.10) and specificity 1.0 (lower bound 0.65), the two added literature-positive
controls failing to transfer, the original seven-member panel's summed status not separating the
panel (ROC AUC 0.4), Test 2 specificity 0.57 among negatives, Test 3 not re-expanded and not
reproducible from the supplied material, and comparison draws and null designs being unequal across
descriptors. R1 and R2 additionally note that the list is retrospective, that two of four tests are
labelled diagnostic rather than gates, and that no decision rule for combining tests is given.

**Difference in calibration.** R1 calls this blocking because the paper's claimed methodological
contribution is not established. R2 and R3 treat the bounded case study as surviving while the
broad protocol claim does not. All three recommend either validating the list with a pre-specified
protocol and matched comparators, or demoting it explicitly to a retrospective checklist.

### CM2. Positive-association framing and the interpretation of the selection-adjusted p-value

Raised by Reviewer 1 (R1-M2, R1-M5), Reviewer 2 (R2-M4) and Reviewer 3 (R3-M3, R3-m9).

The selection procedure chose the unclipped signed construction in about 99 percent of splits and
never selected the declared plus or minus 3 primary construction or the normalized construction.
The primary construction's held-out median (0.231) is below the selected construction's (0.258),
and the normalized construction is null. The one-sided selection-adjusted p=0.002 therefore
supports at least one positive association in the six-variant family, not stability of the
declared primary construction. The title, Summary, Highlights and Take-home message still use
positive-association framing that a broad reader can read as a robust positive core, while the
authors' own controls show a shared association with a matched functional, a stronger same-gene
dispersion baseline, and a null normalized construction.

The consensus resolution is to reframe the positive association as a conditional observation
within a construction family, state the selected construction explicitly, and move the robust
conclusion to the boundary characterization.

### CM3. What is genuinely new, and what drives the sign change

Raised by Reviewer 2 (R2-M1, R2-M5, R2-M6) and Reviewer 3 (R3-M1, R3-M3), with Reviewer 1's
originality assessment supporting the same conclusion.

The score is a variation on established spectral and signaling-entropy constructions. The
matched signaling-entropy functional on the same nodes and edges gives a near-identical positive
association (median rho 0.222 versus 0.232), and the published SCENT pipeline on its own scaffold
gives the opposite sign (median rho -0.263). The manuscript treats this as a scaffold effect, but
the comparisons vary scaffold, functional, expression weighting and sign handling together, so a
factorial construction comparison would be needed before attributing the sign change to the network
scaffold rather than to construction more broadly. The field-level premise that most network-state
scores are proposed as biomarkers before characterization is asserted rather than assembled, and
the phrase "mathematical characterization" is not supported by analytic results (R2-M6, R3-M1,
R2-m12).

### CM4. Data and code availability, and reproducibility claims

Raised by Reviewer 2 (R2-M7) and Reviewer 3 (R3-M5, R3-M6), with a minor concern from Reviewer 1
(R1-m10).

The public release is promised rather than delivered. The manuscript says the code will be archived
at Zenodo and the DOI inserted at the formatting stage; the SI names a Code Ocean capsule with a
link to be provided at submission; no license is stated; the processed matrices and calibrated
values are said to be deposited with the final article. The SI also documents a calibration input
(the per-sample purity matrix) that is not reproducible from the materials present, and the PRISM
availability account is chronologically inconsistent between SI-N16 (403 placeholder) and SI-N19
(re-obtained later). The claim of reproducibility from raw data to every figure is therefore not
supported as written. The three reports converge on the need for a DOI, a license, dataset
accessions including the spatial sections, a dataset-level governance statement, and an
analysis-status table that separates pre-specified, post hoc, revised and superseded analyses.

### CM5. Readability for nonspecialists

This is the weakest axis for all three reviewers (R3-M4 is a Major Concern; R2's criteria section
and R1's readability comments reach the same judgment). The Bigger Picture is accessible but the
main text is dense, long, statistically heavy and repetitive in its hedging. Terms such as
signed Laplacian, clipped spectral entropy, eigenvalue clipping, trace normalization and
reference-cohort z-scoring are not introduced with intuition. The boundary matrix and audit list,
the two most transferable products, are presented as a table and a dense paragraph rather than as
a conceptual workflow. The clinical, NER and spatial material is interleaved with the core claims.

### CM6. Clinical and translational material over-extends the scope

Raised as a Major Concern by Reviewer 3 (R3-M6), with supporting minor concerns from Reviewer 2
(R2-m7) and Reviewer 1's assessment. The clinical analyses are null or exploratory, the nomogram and
decision-curve analyses are not validated, the NER predictions are untested, and the manuscript
explicitly recommends against clinical adoption. The clinical content enlarges the apparent scope
without adding a defensible clinical claim. The reviewers differ on whether to remove it or to
consolidate it into a clearly bounded transfer-probes section.

## Single-reviewer major concerns retained

These are not called consensus because only one report raises them as Major Concerns. They are
retained because they materially affect the strength of the case and should not be dropped merely
for lack of overlap.

- **R1-M3, null models and topology controls.** Two null designs with different centres, a real
  value near the edge of the canonical null range, unequal draw counts across comparators, and
  multiple null tests without family-wise adjustment.
- **R1-M4, effective-test structure of the 286-drug panel.** About 19 effective independent tests
  from highly correlated response profiles; the 286/286 and 276/286 counts are descriptive and
  shared with null networks and scalar baselines.
- **R1-M5, normalized construction and scalar baseline.** The normalized Laplacian has a
  coefficient of variation of 0.0014, so its null association may be a degeneracy artifact; the
  same caution applies to the near-constant random-sign and SCENT comparators. The MAD comparison
  is a raw-median comparison without paired uncertainty.
- **R1-M6, lineage decomposition.** No variance component, intraclass correlation, per-lineage
  slopes or formal test of within-lineage heterogeneity; "largely between lineages" is not
  quantified.
- **R1-M9, survival meta-analysis.** Multiple specifications without a pre-specified hierarchy,
  fixed-effect and random-effects estimates leading to different nominal conclusions, per-cancer
  tests unadjusted for 20 tests, and a TMB contrast that relies on an I-squared shrinkage artifact.
- **R1-M10, perturbation analyses.** Computed on reduced gene sets and not targeting JUN, FOS or
  ATF3 directly in some arms; "mechanistic validation" overstates what consistency checks
  establish.
- **R2-M6, mathematical characterization.** No analytic results on bounds, monotonicity or
  relation to standard spectral entropy; the clipped spectrum does not sum to one and the score is
  reference-cohort-normalized. The phrase "mathematically characterizable" is not delivered.
- (The field-level premise and originality concern is treated as consensus in CM3 rather than
  repeated here.)

## Where emphasis differs across reviewers

- **Reviewer 1** treats the quantitative/inferential chain as the primary problem. R1 concludes
  that the central case is currently not established, and marks the frozen-construction issue, the
  transfer conclusion and the audit-list calibration as blocking. R1's emphasis is on null designs,
  multiplicity, mixed models, specification tables and formal decomposition.
- **Reviewer 2** treats originality and prior-work positioning as the primary problem. R2 accepts
  the bounded descriptive case as largely supported and marks only the transfer test as blocking.
  R2's emphasis is on what is new relative to prior entropy functionals, on factorial attribution
  of the sign change, and on claim moderation in the front matter.
- **Reviewer 3** treats broad readership, significance and readability as the primary problem. R3
  explicitly finds no blocking concern for the bounded negative claims and considers the technical
  controls largely sound for those claims. R3's emphasis is on whether a broad reader would care,
  on clinical scope, on nonspecialist accessibility, and on public data and code release.
- **Calibration differences.** The same audit-list weakness is blocking for R1, a non-blocking
  major concern for R2 and R3. The same construction comparability issue is blocking for R1 and
  part of a blocking transfer concern for R2, but not blocking for R3's bounded framing. Clinical
  scope is Major for R3, minor for R2 and largely absent from R1's major list.
- **Common ground.** Despite these differences, all three reports converge on three practical
  corrections. The transfer and selection-adjusted claims must be narrowed. The audit list must
  either be validated on matched descriptors or explicitly demoted to a retrospective checklist.
  The code and processed data must be publicly released with a DOI and a license, and the internal
  number and version inconsistencies must be reconciled.

## Minor revision checklist (deduplicated, with original IDs)

1. **Terminology.** Use one term for the score (clipped spectral entropy, with the historical name
   NetITH explained) and one term for the audit list rather than audit list, checklist, protocol and
   reporting standard. Reserve "von Neumann entropy" for the mathematical object it approximates.
   (R1-m1, R1-m6, R2-m1, R3-m1)
2. **Number and version ledger.** Add a table mapping each headline number to pipeline version,
   input set and source file. Reconcile or label superseded values, including the raw median drug
   rho values around 0.230 to 0.235, positive counts around 276 to 286, PRISM 1,448 versus 1,482,
   the top-1,000-gene R2 values, seven versus eleven calibration members, five versus six candidate
   constructions, and the 98.3 versus 98.5 percent adjacent quantities. (R1-m2, R2-m3, R2-m4,
   R3-m3)
3. **Define "EL"** or correct the TCGA abbreviation and state whether Test 3 is pooled or
   per-cancer. (R1-m3)
4. **Figure 2A.** Present the primary per-SD specification in the main panel, or label the earlier
   26-cancer per-unit specification as such. (R1-m4)
5. **800-TF scaling claim.** Report the full 800-TF construction association or drop the scaling
   claim. (R1-m5)
6. **Spatial p-values.** Label spot-level and cell-level p-values as descriptive in every
   occurrence, including legends, and align the gradient wording with the block-permutation null.
   (R1-m7, R2-m6)
7. **Reconstructability claims.** Separate expression reconstruction from clinical-panel input
   coverage, report the best out-of-fold reconstruction with uncertainty, and justify the r>0.95
   threshold. (R1-m8, R2-m13)
8. **Coefficient transfer.** Report a confidence interval and the source-model fit, or drop this
   arm. (R1-m9, R2-M3)
9. **Post hoc power.** Replace with a minimum detectable effect at a stated power or with
   equivalence bounds. (R1-m12)
10. **Summary scope.** Scope construction dependence to the analyses where it was tested. The
    survival analysis is specification-sensitive rather than construction-dependent. (R1-m13)
11. **"Approximately zero" claims.** Report exact coefficients, sample sizes, confidence intervals
    and tests for mutation burden and related null properties. (R1-m11)
12. **IMvigor210 OS.** Keep it as an exploratory univariable observation, label it unadjusted, and
    remove it from the boundary-matrix summary or mark it non-inferential. (R3-m10)
13. **Decision-curve and nomogram material.** Move to the SI or retitle as exploratory calibration
    examples with no demonstrated clinical utility. (R2-m7)
14. **NER section.** Condense, state the absence of DrugComb enrichment in the same sentence as
    the prediction claim, and move module details to the SI. (R2-m8)
15. **Review-history artefacts.** Replace "reviewer-requested", "added in response to the review"
    and "post-review supplement analyses" with neutral provenance wording and a change log.
    (R2-m10, R3-m2)
16. **Spatial accessions.** Add URLs or accessions, versions, download dates and section
    identifiers for the Visium and Xenium data. (R3-m5, R2-m9)
17. **Data governance.** Add a dataset-level paragraph distinguishing open and controlled access,
    identifying data-use agreements, stating redistribution permissions, and confirming no
    re-identification or linkage was attempted. (R3-m7)
18. **One-sided p-values.** Label one-sided empirical and selection-adjusted p-values and state
    the direction. (R3-m8)
19. **Highlights and Take-home.** Add the carried-over-score caveat for the CTRPv2 result.
    (R2-m2)
20. **Title and Highlights.** Shorten the title and use plain-language Highlights that foreground
    the construct-validity lesson and the audit list. (R3-m1, R2-m1)
21. **Figure 2B legend.** Add the per-drug n range and the minimum coverage rule. (R2-m11)
22. **Irreducibility wording.** Report the approximately 52 percent TF-activity reconstructability
    alongside the irreducibility claim and rephrase "no single TF carries the drug association".
    (R2-m13)
23. **Single-cell node set.** Explain or reconcile the 239-gene focused set and the 266-gene
    single-cell set. (R2-m4, R1-M1)
24. **Central displays.** Add a conceptual workflow for the audit list and a summary figure for the
    boundary result. (R3-m11, R3-M2)
25. **Availability statements.** Align the manuscript and SI, reconcile environment.yml and
    ENVIRONMENT.txt, and replace placeholder links. (R2-m9, R3-m6, R1-m10)
26. **PRISM labelling.** Distinguish the archived log2AUC analysis from the frozen-construction
    re-estimation consistently across Summary, Results, Discussion, Table 1 and cover letter.
    (R3-m3)
27. **Calibration panel wording.** Replace the Take-home message's "seven expression signatures"
    with the current eleven-member panel description. (R2-m3, R1-m2)
28. **Construction-selection count.** Align the Experimental procedures' "five z-clip/sign
    constructions" with the six-candidate Results and SI-N28 analysis. (R1-M2, R1-m2)
29. **Figure S6 caption.** Correct the attribution of NetITH Test 1 to a topology null versus an
    amplitude-matched null. (R1-m2)
30. **Pre-specified/post hoc accounting.** Add a table classifying each headline result and each
    audit-list element as pre-specified, post hoc, added in revision or superseded. (R2-M7,
    R3-m2)

## Broad-interest / significance readout

All three reviewers conclude that the work is a careful and useful bounded characterization of one
score, with an unusually transparent construct-control suite and a provisional checklist, but that
it does not establish a Nature-style interdisciplinary advance. R1 says the central case is
currently not established from the evidence. R2 says the bounded descriptive case is largely
supported but the broad-interest case is underdeveloped. R3 says the negative and boundary claims
are supported but the broad-interest and nonspecialist case is underdeveloped.

The natural readership is network science, computational cancer biology and pharmacogenomics, TF
activity and GRN methods, and reproducibility and methods research. Clinical and translational
readers have little actionable material. A general biology reader would need a demonstrated
field-level problem, an operational and validated protocol, or a new biological mechanism, none of
which the supplied material establishes. The manuscript's current positioning for *Patterns* as a
data-science case study is more plausible than a Nature-style broad-interest claim, but this
synthesis is a reviewer readout and not an editorial decision.

## Most important issues to resolve before a strong Nature-style case is established

1. **Correct the external-transfer conclusion.** Redefine Test 4 as transfer of a pre-specified,
   in-system-valid score to the same estimand, report in-system and external effects with a
   formal difference or equivalence test, and remove "fails" from the Summary and cover letter.
2. **Reframe the positive association.** Present it as a conditional observation in a
   construction family, state the selected construction and the null normalized construction, and
   rewrite the title, Summary and Highlights accordingly.
3. **Validate or demote the audit list.** Pre-specify the four tests, null designs, draw counts,
   multiplicity handling, thresholds and decision rule; apply them identically to a larger
   descriptor panel with known positives and negatives; report sensitivity and specificity with
   uncertainty. If that is not feasible, call it a retrospective checklist illustrated on one
   score.
4. **Make the construction comparable across cohorts.** State the z-score reference for every
   cohort, reconcile node coverage and weighting, and report frozen-moment and cohort-refit
   versions of the key analyses before calling any external analysis a frozen-construction test.
5. **Release the code and data.** Deposit the tagged code, processed matrices, calibrated values
   and figure source data with a DOI and a license, add spatial dataset accessions, and add an
   analysis-status and provenance table that separates pre-specified, post hoc and superseded
   results.
6. **Restructure for nonspecialist readers and narrow the scope.** Lead with the boundary matrix
   and the audit list, add conceptual workflow displays, move most numerical detail and the
   clinical, NER and spatial material to bounded sections or the SI, and state what is core and
   what is exploratory.
7. **Assemble the field-level premise or soften it.** Either provide a short survey of published
   network-state scores and their adoption claims, or explicitly frame the paper as an empirical
   case study of one construction without a field-level prevalence claim.
