# Risk / unsupported claims

This list records claims that the frozen reviewer reports and the post-review synthesis judge
unsupported, overstated, or not assessable from the supplied material. It also records where the
review necessarily relied on partial material. It is not an author response and it does not propose
new experiments.

## Unsupported or overstated claims

| Claim or framing | Status | Source concern IDs |
|---|---|---|
| "Most" network-state scores are proposed as biomarkers before their behaviour is characterized, and computational biology is "full of scores" of this kind. | Asserted rather than assembled. No survey, prevalence estimate or curated adoption case set is supplied; the Bigger Picture explicitly says documented adoption cases are not assembled. | R3-M1, R2-m12, R2-M1 |
| NetITH is a new descriptor and the paper's innovation is the score. | Not established as written. The score is a construction variant, and a matched signaling-entropy functional on the same nodes and edges gives a near-identical association (median rho 0.222 versus 0.232). The authors themselves relocate the contribution to the boundary characterization. | R2-M1, R2-M6, R3-M3 |
| The study provides a "mathematical characterization" of the descriptor. | Not supported. The supplied text contains a definition and empirical behaviour, not analytic results on bounds, monotonicity, behaviour under sign changes or relation to standard spectral entropy. The clipped spectrum does not sum to one. | R2-M6 |
| NetITH "fails an external-system transfer test" and this failure is the basis for concluding that its associations do not transfer. | Overstated. The transfer arm uses a four-TF model with out-of-fold R2 about 0.039, changes endpoint between arenas, and relies on reference-cohort-normalized scores; a null result cannot distinguish non-transfer from an uninformative source model or non-identical measurement. | R2-M3, R1-M7, R1-M1 |
| The fixed 239-gene construction is "frozen" across cohorts and external tests. | Overstated. The formula and prior are fixed, but cohort-specific z-scoring, varying node coverage, a 266-gene single-cell set and a different weighting rule mean the measurement is not frozen in the sense needed for cross-system comparison. The external z-score reference is not stated consistently. | R1-M1, R1-M5 |
| The drug association "survives split-sample selection" and selection-adjusted p=0.002 protects the declared primary construction. | Overstated. The procedure selected the unclipped signed construction in about 99 percent of splits and never selected the declared plus or minus 3 construction or the normalized construction. The one-sided p supports at least one positive association in the six-variant family, not stability of the declared primary. | R1-M2, R2-M4, R3-M9 |
| The positive GDSC drug association is a robust positive core. | Not established. The normalized construction is null, the same-gene dispersion baseline is stronger (0.274 versus 0.232), the amplitude-equalized construction retains only 0.158, and a matched functional on the same scaffold gives a near-identical association. The positive association is a conditional observation, not a unique or robust core. | R3-M3, R2-M4, R1-M5 |
| The four-test audit list "can be run on any proposed network-state score" and is the study's methodological contribution. | Unsupported as a validated protocol. Sensitivity is 0.5 with a lower bound of 0.10, specificity 1.0 with a lower bound of 0.65, two added positive controls fail, Test 2 specificity is 0.57, Test 3 is not re-expanded, and summed pass/fail did not separate the original panel (ROC AUC 0.4). The list is retrospective and two tests are diagnostic rather than gates. | R1-M8, R2-M2, R3-M2 |
| "Complete reproducibility infrastructure" and "reproducibility from raw data to every figure is documented." | Not supported as written. The public archive, DOI and license are prospective; a Code Ocean capsule link is deferred; the per-sample purity matrix used in the calibration is not reproducible from the supplied material; the PRISM availability chronology is inconsistent between SI-N16 and SI-N19. | R2-M7, R3-M5, R3-M6, R1-m10 |
| The clinical and translational analyses are part of the central case. | Not established. The clinical associations are null or exploratory, the nomogram and decision-curve analyses are not validated, and the manuscript itself recommends against clinical adoption. The clinical material enlarges scope without a defensible clinical claim. | R3-M6, R2-m7 |
| "No single-gene dependency" or "no single gene explains NetITH." | Too absolute for the reported 109 genes at FDR below 0.05 and the largest reported effect size. The supported claim is limited single-gene dependence and failure of faithful reconstruction. | R3-m4, R1-m8 |
| The public perturbation analyses provide "mechanistic validation." | Overstated. They are consistency checks on reduced gene sets (56 to 190 of 239 genes), some libraries do not target the relevant AP-1 genes, and the GRN ablation is computational rather than an experimental causal manipulation. | R1-M10 |
| The sign and strength of the drug association "depend on the network scaffold." | Too specific. The comparisons vary scaffold, functional, expression weighting and sign handling together. The supported statement is construction dependence; scaffold attribution requires a factorial comparison. | R2-M5, R1-M1 |
| "Largely between cell lineages" as a quantified partition of the drug association. | Directionally supported but not quantified. No variance component, intraclass correlation, per-lineage slopes or formal within-lineage heterogeneity test is reported. | R1-M6 |
| 286/286 directional consistency and 276/286 FDR-significant drugs are evidence specific to NetITH. | Descriptive statistics rather than independent replications. The response profiles are highly correlated (about 19 effective tests), and null networks and scalar baselines also show high directional consistency. | R1-M3, R1-M4 |

## Internal inconsistencies and version ambiguities flagged by reviewers

These are reporting-integrity risks, not necessarily scientific errors. Several were spot-checked in
the current files during synthesis and are confirmed to be present as described.

| Element | Issue | Source concern IDs |
|---|---|---|
| Take-home message versus Results and SI-N21 | Take-home says the calibration rests on "seven expression signatures"; Results and SI-N21 describe an eleven-member panel with four positives and seven negatives. | R2-m3, R1-m2, R1-M8 |
| Experimental procedures versus Results and SI-N28 | Experimental procedures says selection over "five z-clip/sign constructions"; Results and SI-N28 describe six candidates including the normalized Laplacian. | R1-M2, R1-m2 |
| Raw drug association and positive counts | Values around 0.230, 0.231, 0.232 and 0.235, and positive counts around 276, 277, 285 and 286, appear in different places without a version ledger. Some may be legitimate different subsets or analyses; the text does not label which. | R1-m2 |
| PRISM analyses | An archived log2AUC analysis (1,482 compounds, median rho 0.002, 0 of 1,482 FDR) and a frozen-construction re-estimation (1,448 compounds, median rho 0.007, 2 of 1,448 FDR) are both present; the Discussion attaches "independent PRISM screen" to the archived analysis in one sentence. | R3-m3, R1-m2 |
| PRISM data availability chronology | SI-N16 says the PRISM matrix is a 403 placeholder and a full decomposition could not be performed; SI-N19 says the matrix was re-obtained and SHA-256 verified. The chronology is not explained. | R2-M7 |
| Single-cell node set | The primary construction uses 239 focused genes; the single-cell compendium row reports 266 focused genes and a different weight rule. The manuscript does not explain the change. | R1-M1, R2-m4 |
| Null-network directional percentages | SI-N14 reports 281.0/286 (98.3 percent) and later 98.5 percent for adjacent null-network quantities without clearly distinguishing them. | R2-m4, R1-m2 |
| Figure S6 caption | Attributes NetITH Test 1 to an amplitude-matched null while SI-N20 reports a topology null. | R1-m2 |
| Environment and archive names | Manuscript says environment.yml; SI says ENVIRONMENT.txt. The archive and Code Ocean capsule are placeholders. | R2-m9, R3-m6, R3-m5 |
| Review-history artefacts in SI | "reviewer-requested", "added in response to the review", "post-review supplement analyses" and superseded earlier values appear in the Supplementary Information as process history. | R2-m10, R3-m2 |

## Not assessable from the supplied material

- Figure image quality, panel composition, colour encodings and visual accessibility. Judgments
  about figures rely on legends and rendered table descriptions.
- Whether the deposited code, environment, checksums and reviewer archive actually reproduce the
  reported numbers.
- Whether the cited prior work supports the Introduction's characterizations and whether the
  reference list is accurate.
- Whether the source data and intermediate files exist and match the reported values.
- The data-use terms and redistribution permissions for third-party datasets and network snapshots.

## Boundary statement

The three reports were produced from the manuscript, Supplementary Information and cover letter
only, in separate contexts, without access to figures, code, raw data or external literature. Any
claim in this package that depends on those materials is marked not assessable rather than treated
as a flaw. The reviewers were instructed not to invent locations, experiments, citations or
analyses, and no such inventions are intended in this synthesis.
