# Reviewer 2 Report

## Overall assessment

The manuscript defines NetITH, a clipped spectral entropy of a sample-specific signed Laplacian over a 239-node CollecTRI TF–target prior, characterises it across GDSC/TCGA/single-cell/spatial data, reports largely bounded or null associations, and proposes a four-test checklist calibrated on a six-descriptor census plus a seven-member panel. On originality and importance the paper is weaker than the volume of its analysis suggests.

Execution is unusually candid: negatives are reported at full size, and disclosures (post hoc Laplacian choice, clipped-spectrum mass ε, superseded analyses, DepMap audit, unavailable PRISM matrix) are exemplary. Internally, though, NetITH is a modest sample-specific application of published graph spectral entropy [13–15]: it does not beat a same-gene dispersion baseline (0.232 vs 0.274), its FDR count (276/286) is matched by census 800-gene MAD (277), it fails transfer, adds ΔR²=0.0019 and is not independently prognostic — "interpretability, not accuracy, is its contribution." The transferable contribution is therefore the checklist, but its calibration is weak and partly circular, and the authors themselves find summing outcomes does not separate the panel (ROC AUC 0.4). Honest negatives are a virtue of framing, not a field-level contribution: they concern the authors' own score, and because the construction was chosen after observing the one positive association, both positive and negative findings share a selection step. I cannot check the external literature (no such comparison is made; I do not browse), so novelty is unestablished internally, not shown absent.

## Intended audience

Methods developers working on network/GRN entropy and graph-spectral descriptors, and computational cancer biologists who evaluate network-state scores; secondarily, bioinformaticians interested in descriptor evaluation. This is narrower than Bioinformatics' general readership: a score not shown to outperform baselines plus a checklist calibrated in one pharmacogenomic arena will interest the descriptor community but is unlikely to change general practice. The released calibrated matrices are reusable only if the score proves useful downstream.

## Strengths

- Exceptional transparency about negatives: "We report these boundaries as the paper's content, not its appendix" (cover letter); abstract, Table 1 and Results carry nulls and failures, and the paper applies its own checklist to itself and reports the failure.
- A serious control suite: configuration-model and double-edge-swap nulls, sign-permutation and amplitude-equalised nulls, expression-permutation control, five purity estimates and a depth proxy, with multiplicity disclosure (≈19 effective drug tests).
- Disclosed researcher degrees of freedom and self-correction (Laplacian choice, z-clip, superseded pseudotime and JUN comparisons, DepMap mislabel), plus reproducibility infrastructure (Python/R agree to ρ=0.999999; fixed seeds, checksums, tagged code).
- The four question families are the right ones, and Table 2's estimand/design/status format is a sensible starting template.

## Major Concerns

### R2-M1 — Descriptor novelty is asserted rather than established; internally NetITH is a modest variant of published spectral entropy, and the paper's own benchmarks remove performance as a differentiator.
**Pointer:** "We introduce NetITH, the von Neumann entropy of a sample-specific signed Laplacian" (Introduction); "interpretability, not accuracy, is its contribution" (Discussion). **Blocking: No.**
The entropy machinery comes from refs 13–15; the candidate new elements are expression-weighted edges w·|z|·|z′|, sign handling with clipping, the CollecTRI prior, and the application arenas. None is shown to be new: the only comparison to another network entropy is to a substituted-scaffold signaling entropy (M4), and against scalar baselines the score loses. With ΔR²=0.0019, no independent prognostic value and failed transfer, "interpretability of a curated prior" is the whole differentiator — legitimate but thin. Not claiming superiority is a virtue, but it leaves novelty open: the paper neither establishes newness against existing sample-specific network entropies nor de-scopes the descriptor claim.

### R2-M2 — The four-test checklist cannot yet support the "reusable evaluation guidance" claim: the tests are generic, two have no decision rule, and the seven-member calibration is near-circular and scalar-only.
**Pointer:** "the checklist's acceptance-direction discrimination resides in its external-system transfer test" and "A simple sum of passed tests therefore did not separate the panel (ROC AUC 0.4)" (SI-N21); Table 2 marks Tests 2 and 4 "no validated gate." **Blocking: Yes.**
(i) Degree-preserving nulls, scalar baselines, purity/depth checks and cross-cohort transfer are individually standard practice, so novelty must lie in packaging and decision rules; but only Tests 1 and 3 carry numeric rules (provisional), and there is no rule for reconciling disagreeing outcomes — summing outcomes gives ROC AUC 0.4. (ii) The two "transfer-positive" calibration members are proliferation and ER signatures whose breast-cancer pCR associations are literature-established in the same arena and readout (GSE25066) used as the test, so sensitivity 1.0 largely re-detects known biology; the five negatives are trivially expected null; with two positives the exact-binomial bounds are 0.16/0.48. (iii) The panel is scalar signatures, so Tests 1 and 2 never exercise the checklist on the class it is meant to govern. (iv) The Test 2 differentiator, directional uniformity (286/286 vs 270/286), is undercut by SI-N14a's finding that 8% of degree-preserving nulls also reach 286/286. Title, abstract and cover letter still promise reusable guidance.

### R2-M3 — The defining construction was selected after inspecting the headline association, so the pass/fail profile and boundary matrix are conditional on a construction tuned to the outcome.
**Pointer:** "The non-normalized form was adopted as the primary construction after observing that contrast" (Results, Definition); SI-N18 "median Spearman ρ = −0.127 with only 4/286 positive"; SI-M4 "direction reversed under the fixed network." **Blocking: No.**
The normalized Laplacian eliminates the drug association entirely; the z-clip threshold moves the median monotonically (0.185 at ±2 → 0.259 unclipped); the earlier reduced construction reversed the GSE25066 direction; 239-gene membership defines the score and association strength tracks TF-set size. "Passes topology-null and confounding tests" (abstract) is thus a property of the chosen construction, not established as intrinsic, and Table 1's boundary matrix mixes positive, null and reversal findings under different constructions. Disclosing this is exemplary, but the abstract and Introduction do not carry the caveat; the paper needs pre-specified or held-out construction evaluation, or systematic "under the adopted construction" qualification.

### R2-M4 — The only head-to-head comparison to an established network entropy is not a comparison to the established method, and the census compares descriptors built on different graphs and gene sets.
**Pointer:** "A STRING v12 high-confidence scaffold was originally intended, but ... the correlation scaffold was used instead" (SI-M3); Fig. S6 legend: "All descriptor values computed on the shared 800-gene correlation scaffold ...; NetITH uses the fixed 239-gene CollecTRI construction." **Blocking: No.**
The signaling-entropy benchmark is a re-implementation on a correlation-derived 800-gene adjacency, so the claims that NetITH is construct-orthogonal to signaling entropy (ρ=0.193) and has the higher drug association (0.217 vs 0.158 on shared lines) compare against a different construction, not the published state of the art. The census then mixes NetITH's 239-gene CollecTRI graph with descriptors on the 800-gene correlation scaffold, confounding formula with graph source, gene-set size and normalisation — serious because NetITH is highly construction-sensitive (M3). The census therefore cannot establish that construct-level tests discriminate descriptor quality rather than construction.

## Minor Comments

None is blocking.

- **R2-m1:** "the von Neumann entropy of a sample-specific signed Laplacian" (Introduction) versus the SI's "clipped spectral entropy on a near-normalized spectrum, not a von Neumann entropy in the strict density-matrix sense" (SI-N18; ε up to 18.26%). The abstract's "von Neumann analogue" is the honest form.
- **R2-m2:** The 239-gene "focused set" derivation is undocumented (Results; SI-M1), although its membership defines the score and "association strength scales with TF-set size"; state the rule and show it was not association-driven.
- **R2-m3:** "no single gene or small panel reconstructs it" (abstract) sits alongside JUN-only R²=0.28 (GDSC) and 4-TF random-forest in-sample R²=0.71; it should say "does not reconstruct it out-of-sample/transferably."
- **R2-m4:** Internal process labels remain in SI-N14: "review-batch-A item 12" and "four-team round-4 gatekeeper." Remove.
- **R2-m5:** "seven-member gold-standard panel" (SI-N21) overstates a two-positive, two-lineage, three-random panel; "control panel" is accurate. Excluding the Buffa hypoxia metagene after observing the opposite association needs fuller justification.
- **R2-m6:** The cover letter says Table 2 tabulates "decision rule and status of each test," but two of four are "no validated gate"; it should not imply four validated rules.

## Technical failings roll-up (only if technically grounded)

1. Benchmark substitution and scaffold confounding (R2-M4): the correlation-scaffold re-implementation stands in for the published signaling-entropy construction, and census descriptors use a different scaffold from NetITH — an evidence confound.
2. Calibration statistics (R2-M2): "sensitivity and specificity 1.0" rests on two positives and five weak negatives; the exact-binomial bounds (0.16/0.48) and ROC AUC 0.4 preclude a strong validity reading.
3. Directional consistency (R2-M2): 286/286 is offered as a differentiator over MAD, but SI-N14a reports 8% of degree-preserving nulls also achieve it.
4. JUN definition (R2-M2/M3): the main text's 0.28→0.126 uses edge-contribution R², whereas SI-N15 reports median 0.028 under the expression-level definition on the fixed construction.
5. Clipped-spectrum normalisation (R2-M3): the construction is "mathematically approximate" (SI-N18; spectrum sums to 1+ε), and renormalisation cuts median ρ from 0.232 to 0.157; this belongs in the main text.

## Five-axis assessment

Ratings 1–5; 3 = adequate for an Original Paper.

- **Originality/novelty: 2/5.** Entropy core published (refs 13–15); the sample-specific weighting over a curated prior is undemonstrated; the checklist is a generic audit list, with no existing-guidance comparison and a calibration circular at the decisive test.
- **Scientific importance: 2/5.** Not better than simple baselines, fails transfer, ΔR²=0.0019, no independent prognostic value; the negatives are honest but concern the authors' own score, construction-conditioned; narrow relevance.
- **Evidence quality/technical soundness: 3/5.** Controls are above average and self-corrections documented; post hoc construction selection, benchmark substitution and census scaffold confound weaken the central claims.
- **Honesty/framing: 4/5.** Strong: nulls and failures are in abstract, boundary matrix and cover letter; residual overstatements are localised (Introduction's "von Neumann entropy," abstract's unqualified "passes," "gold-standard panel," "reusable").
- **Title/abstract/Introduction alignment: 3/5.** Broadly matching and negative-foregrounding, but "evaluation checklist for network-state scores" overstates a calibration on scalar signatures in one arena, and "characterized" omits the post hoc construction caveat.

## Recommendation posture (internal posture; not an editorial decision; no acceptance probability)

In its present form the originality and importance case for an Original Paper is not met: the descriptor is a modest, construction-conditioned variant with no demonstrated advantage, and the checklist — its declared transferable contribution — is not validated for its class. The paper is nevertheless unusually honest. Internally I would posture this as major revision contingent on re-scoping, in one of two shapes: (a) retain the descriptor but establish novelty through a matched comparison against existing sample-specific network entropies, state what it adds beyond interpretability, hold out the construction, and either validate the checklist on network descriptors outside the arena used to label the positives or drop the guidance claim to "an audit list illustrated on one score"; or (b) re-purpose as a methods/cautionary paper whose central claim is that construction choices condition descriptor–outcome associations and transfer tests are stringent — requiring a broader descriptor panel and non-circular calibration.
