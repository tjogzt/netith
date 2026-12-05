# Nature-style review package, NetITH manuscript (combined)

**Review date**: 2026-12-06
**Source state**: commit 1a94789 plus an uncommitted AP-1 bulk cross-validation addendum present in the working tree; reviewers read the working-tree files.
**Skill**: nature-reviewer
**Structure**: review setup, three independent reviewer reports, cross-review synthesis, risk and
unsupported claims.

This is a reviewer-style assessment requested by the corresponding author. It is not an editorial
decision and does not assert actual fit to *Nature*.

---

# Review setup

# Review setup

**Review type**: reviewer-style assessment using the nature-reviewer skill, requested by the
corresponding author. This is not an editorial decision and says nothing settled about actual fit to
*Nature*.

**Review date**: 2026-12-06
**Source commit**: 1a94789
**Target venue context supplied**: the manuscript is positioned for *Patterns* (Cell Press). The
review applies Nature-style criteria as requested.

## Input scope

Full manuscript, full Supplementary Information and cover letter:

- `results/MANUSCRIPT_DRAFT.md`
- `results/submission/Supplementary_Information.md`
- `docs/COVER_LETTER.md`

## Assessment boundary

The reviewers received text only. They could not inspect figure image files, source data, code
repositories, raw datasets, or external literature. They were instructed not to re-run analyses, not
to verify references externally, and not to invent experiments, citations, figure panels or line
numbers. Statements about figures therefore rely on figure legends and rendered table descriptions.
Conclusions that depend on code, raw data or external references are marked as not assessable where
relevant.

## Shared manuscript claim summary

The manuscript introduces NetITH, a clipped spectral entropy of a sample-specific signed Laplacian
built on a 239-gene CollecTRI transcription-factor-to-target prior. It reports a characterization
across GDSC, TCGA, neoadjuvant, immunotherapy, single-cell, spatial and additional pharmacogenomic
panels. The central reported findings are that the GDSC drug association is positive, largely between
lineages, readout-dependent, panel-dependent, not stronger than a same-gene expression-dispersion
baseline, attenuated by growth-rate correction, and construction-dependent. Clinical associations
are weak and construction-dependent. Independent PRISM re-estimation is null. A provisional four-test
audit list is proposed. The authors frame the work as a bounded characterization plus a provisional
audit list rather than a validated biomarker.

## Visible evidence base

The manuscript includes Results sections covering the score definition and construct controls, drug
sensitivity across GDSC, CTRPv2, PRISM and CCLE NP24, clinical associations, single-cell and spatial
analyses, NER hypothesis generation and the audit list. The Supplementary Information includes
methods SI-M1 to SI-M4, notes SI-N0 to SI-N28, discussion SI-D1 to SI-D3, figure legends and table
descriptions. The cover letter states the positioning and claimed contribution.

## Missing materials affecting confidence

- Figure image files and panel-level visual encodings.
- Source data files and code repository, including the pinned environment and checksums.
- Raw pharmacogenomic, TCGA, single-cell and spatial inputs.
- External literature needed to verify prior-work positioning independently.

## Reviewer emphasis briefs (defined before review, identical packet for all)

- **Reviewer 1**: claim-evidence and technical validity of the main quantitative chain. Weighted
  toward technical soundness, statistical rigor, reproducibility and claim moderation.
- **Reviewer 2**: originality, prior-work positioning and conceptual significance. Weighted toward
  originality, scientific importance and claim moderation.
- **Reviewer 3**: interdisciplinary readership and broad scientific significance. Weighted toward
  interdisciplinary readership, scientific importance, readability and data-resource quality.

## Isolation and freeze record

Three separate subagent contexts were used. Each received only the immutable packet, the source
files, the common report skeleton and its own emphasis brief. No reviewer received another report,
a shared concern ledger, or synthesis notes. Each report was returned independently and then saved
verbatim before any comparison:

- `R1_report.md` (Reviewer 1, saved from independent context)
- `R2_report.md` (Reviewer 2, saved from independent context)
- `R3_report.md` (Reviewer 3, saved from independent context)

The synthesis in `CROSS_REVIEW_SYNTHESIS.md` was generated only after all three reports were frozen.

---

# Reviewer 1 report

**Reviewer 1**

## Overall assessment

This is an unusually candid and internally documented manuscript. The authors define a network-state score, NetITH, and then set out to characterize it rather than advocate it. The text reports many construct controls, several response panels, a split-sample selection analysis, null results for an external transfer test, and a proposed four-test audit list. It also explicitly discloses that the primary construction was chosen after inspecting the drug association and that many headline numbers are conditional on that choice. In an area where score papers often overclaim, this degree of disclosure is a genuine strength.

My assessment is nevertheless that the central case is not established at the level the manuscript asserts. Three problems are blocking. First, the “frozen” construction is frozen only in its formula and network prior, while the score is normalized within each cohort, the node coverage differs between cohorts (224 to 266 genes), the single-cell analyses use a different node set, and the external z-score reference is not stated. The external-transfer test therefore compares scores that are not on a common footing. Second, the panel and readout negative conclusions are drawn from non-equivalent comparisons across panels and readouts, from a coefficient-transfer arm whose source model explains about 4% of variance, and from a neoadjuvant test powered only for a moderate-to-large effect. Absence of evidence is repeatedly written as evidence of absence. Third, the audit list, which is the paper’s claimed methodological contribution, has not been calibrated to a standard that shows it discriminates among descriptors. The panel has eleven members and sensitivity 0.5 with an exact-binomial lower bound of 0.10, comparator descriptors are run with different null designs and draw counts, Test 3 was not re-expanded because its input is not reproducible, and the paper itself reports that a simple sum of passed tests did not separate the original panel (ROC AUC 0.4). Several further major concerns affect the quantitative chain, especially the effective-test structure of the 286-drug panel, the near-degenerate normalized construction, the unquantified lineage decomposition, the survival meta-analysis reporting, and the perturbation analyses, which are run on reduced versions of the score.

I also note assessment limits. I read only the manuscript, the Supplementary Information and the cover letter. I could not inspect figure images, source data or code, and I did not verify references or prior work. Statements about figure panels rely on the legends. Some numerical claims in the SI point to external files that were not part of the supplied material. Where a judgment depends on such material, I say so.

The descriptive outline, that the GDSC drug association is lineage-linked, weak within lineage, readout-sensitive, stronger for ln(IC50) than for AUC-type readouts, shared with same-gene dispersion, and absent in PRISM, is broadly consistent with the numbers reported in the text. The problem is that the manuscript moves from this descriptive outline to stronger statements about construction dependence, external-system transfer, and a general audit standard, and those stronger statements are not supported by the analyses as reported.

## Who would be interested in the results, and why

The primary audience is narrow but real. Methodologists who build network-state, graph-spectral or TF-activity descriptors will care about the negative characterization and about the specific control designs, especially the degree-preserving signed null and the amplitude-equalized construction. Pharmacogenomic and functional-genomics groups will care about the ln(IC50) versus AUC contrast, the lineage attenuation, the CTRPv2 and PRISM comparisons, and the growth-rate correction. Benchmarking, meta-research and reproducibility audiences may care about the audit list, but only if it is shown to discriminate, which the present calibration does not establish. Biostatisticians interested in selective inference and post-selection reporting may find the split-sample analysis and the explicit disclosure of outcome-chosen construction useful as a case study.

For a Nature-style broad readership the interest is limited. The score itself is a variation on existing spectral and signaling-entropy constructions, the manuscript itself reports that a matched signaling-entropy functional on the same scaffold reproduces a similar association, and the biological and clinical findings are explicitly bounded to a characterization exercise. The general lesson, that network-state scores should be characterized before cross-system use, is valuable but would need a validated evaluation instrument to be of broad interest.

## Major strengths

- The authors disclose the outcome-dependent construction choice, quantify selection optimism through split-sample resampling, and keep that limitation visible throughout the Results, Discussion and Limitations. This is rare and improves trust.
- The construct-control suite is broad and thoughtfully designed. It includes degree-preserving rewired nulls, signed-permutation nulls, an amplitude-equalized construction, random size-matched sub-networks, purity and depth covariates, and a same-scaffold signaling-entropy comparator.
- The manuscript reports negative and null results at full size. PRISM, the neoadjuvant cohorts, the single-cell outcome association after covariate adjustment, the DrugComb concordance and the NER outputs are all reported with their failures.
- The boundary matrix in Table 1 and the estimand, design, decision-rule and status table in Table 2 are effective communication devices.
- The cross-platform and cross-panel effort is substantial, and the PRISM frozen-construction re-estimation with verified file identity and checksums is a serious attempt at independent re-analysis.
- The reproducibility infrastructure is unusually complete in design, with a tagged code release, an environment file, a code map, checksums, an R re-implementation that agrees with the Python implementation to ρ=0.999999, and an automated consistency check.
- The clinical claims are appropriately disclaimed, and the manuscript does not recommend clinical adoption.
- The writing in the Bigger Picture and in the Limitations is clear, and the self-skeptical framing is a model of claim moderation.

## Major Concerns

R1-M1 [Technical soundness, construct validity]
**Severity** Major
**Blocking** Yes
**Claim pointer** The manuscript presents NetITH as a well-defined, stable graph-spectral quantity and states that the fixed 239-gene focused-set construction is the pre-specified primary construction for all external cohorts.
**Evidence pointer** Results, “A Regulatory-Network Entropy Score”, Definition; Experimental procedures, “NetITH computation”; SI-M4, “NetITH Computation” and “Within-system neoadjuvant chemotherapy validation”; SI-N18, “Clipped-spectrum normalization disclosure”; SI-N11; SI-M1, “Focused-set provenance”; SI-N4.
**Concern** The construction is not a strict von Neumann entropy, as the SI itself states. The trace normalization is approximate, with negative eigenvalue mass discarded in 19.7% of GDSC samples (median discarded proportion 1.97%, maximum 18.26%), and the fully renormalized variant shifts scores by median +0.11 bits and reorders samples at Spearman ρ=0.70. The non-normalized form was adopted after observing the drug association. The score is z-scored within each reference cohort, so its scale depends on cohort composition, and the manuscript states that scores from different cohorts are not on a common scale without calibration. “Frozen” therefore applies to the formula and the curated edge list, not to the score. Node coverage varies (224 in GDSC, 235 in TCGA, 213 in GSE25066, 224 in GSE20194), the single-cell compendium uses a 266-gene set with a different weight rule, and the spatial analyses use a co-expression variant. The focused set was selected on the same multi-cancer compendium later used for the patient-level NetITH_E outcome comparison, which is disclosed but still creates a circularity for that secondary claim. Critically, the z-score reference used for the GSE25066 and GSE20194 recomputations is not stated, so it is unclear whether the “fixed-construction” transfer analyses use frozen GDSC or TCGA moments or cohort-refit z-scores. SI-N4 says external samples use frozen reference quantiles, which conflicts with cohort-wise recomputation as described in SI-M4.
**Why it matters** Every boundary claim is conditional on the identity and comparability of the score. The external-system transfer test and the cross-platform comparisons are not tests of a fixed quantity if normalization and node content differ. The paper’s own glossary defines “construction” as the full tuple of network prior, node set, edge weights, expression transform, Laplacian normalization and spectral transform, so variation across variants cannot be attributed to “construction” as a single dimension.
**Resolution test** Provide a construct-provenance table with each choice, whether it was pre-specified or selected, the data used for selection and whether it is frozen. State the z-score reference for every external cohort and report both frozen-moment and cohort-refit versions. Reconcile the 239-gene and 266-gene sets. Report the renormalized clipped entropy as a co-primary construction for the drug association and for at least the neoadjuvant analyses. Restrict “well-defined” and “frozen construction” to the formula and prior and relabel the external analyses accordingly.

R1-M2 [Statistical rigor, selective inference]
**Severity** Major
**Blocking** No
**Claim pointer** The Summary and cover letter state that the drug association survives split-sample selection across z-clip, sign-handling and normalization variants, with a selection-adjusted p=0.002.
**Evidence pointer** Results, “Construct Controls”, Construction-selection sensitivity; Discussion, Limitations; SI-N28; Experimental procedures, “Statistical analysis and machine-learning reporting”; SI-N18.
**Concern** The six candidates all belong to the same expression-weighted signed-Laplacian family. In 99% of splits the procedure selected the unclipped signed construction, so the reported primary ±3 construction was never the discovery-best candidate and the headline estimate of 0.232 is not the selection-corrected estimate. The selection-adjusted p is one-sided and sits at the resolution floor of the label-permutation procedure (500 null splits). Other degrees of freedom are outside the selection exercise, including the focused gene set selected on the compendium, the ln(IC50) readout, the inclusion thresholds, the lineage-adjustment scheme and the panel choice. The Experimental procedures section still says selection over “five z-clip/sign constructions” while the Results and SI-N28 describe six candidates including the normalized Laplacian, so the analysis as documented cannot be reproduced exactly from the main text. The claim that selection optimism is negligible (mean −0.004) applies to the selected construction, not to the reported primary.
**Why it matters** This is the main support for the claim that the drug association is not an artifact of construction selection. The current evidence supports a narrower statement, that a positive association exists in held-out halves within one construction family. The manuscript’s phrasing implies a broader robustness and post-selection inference than the procedure delivers.
**Resolution test** Run a full multiverse across all documented decisions, or use a genuinely held-out panel. Report the post-selection estimate and interval for the reported ±3 construction as well as for the selected construction. State explicitly that p=0.002 is a test of existence within the six-variant family. Align the Experimental procedures to the six-candidate analysis and pre-specify the decision list.

R1-M3 [Statistical rigor, null models and topology controls]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript reports that NetITH passes Test 1 because its drug association exceeds a degree-preserving topology+sign null, and that the curated topology makes a statistical increment to the association.
**Evidence pointer** Results, “Construct Controls”, first paragraph; Results, “A four-test audit list (proposed)”, Test 1; Table 2, row 1; SI-N14(a),(e); SI-N20, Test 1; SI-N26; Supplementary Fig. 4; Fig. 1D.
**Concern** Two null designs are reported with different centers (directed configuration model mean 0.127, canonical census design mean 0.140), and the canonical null includes the real value within its range (−0.014 to 0.237 against a real 0.232), so the pass is marginal at the 1,000-draw resolution. The amplitude-equalized construction gives 0.158 against 0.102 with 100 draws and p=0.02. The random sub-network control places the focused set at the 96th percentile with p=0.042. Several related null tests are reported without family-wise adjustment, and the text mixes the two null designs across Results, Discussion, Table 2 and SI-N20. The null networks themselves are 281/286 directionally positive and 8% reach 286/286, so direction is not a discriminating property. The same-gene expression MAD (0.274) is stronger than the full NetITH association (0.232), so the topology increment is a small increment around a scaffold-driven association, not a demonstration that the curated topology carries the main signal.
**Why it matters** The only construct-level pass for NetITH and one of the four audit tests depends on these comparisons. If the topology increment is marginal and design-dependent, the claim that the score captures curated regulatory structure rather than generic expression amplitude and degree structure is weaker than the mapping of Test 1 onto a pass suggests.
**Resolution test** Pre-specify one null design, increase draws to at least 10,000, and report exact p, confidence interval and null range. Adjust for the family of null comparisons. Report variance components or a formal decomposition of the association into expression amplitude, degree and topology channels, with the amplitude channel shown alongside. Present Test 1 as marginal or as a descriptive comparison rather than as a robust pass.

R1-M4 [Statistical rigor, multiplicity and dependency]
**Severity** Major
**Blocking** No
**Claim pointer** The Summary, Highlights and Bigger Picture present the GDSC result as an association with drug response for all 286 drugs, statistically significant for 276 of them.
**Evidence pointer** Summary; Highlights; “The bigger picture”; Results, “Drug sensitivity (GDSC)”; Fig. 2B legend; Table 1; SI-N3(iv).
**Concern** The 286 drug-response profiles are highly inter-correlated (median |ρ|=0.43, about 19 effective independent tests). A median correlation across near-identical response vectors is essentially one shared axis, not 286 replications. Benjamini-Hochberg across 286 correlated drug tests does not control the stated drug-level FDR as an independent testing problem, and the Cheverud-Nyholt effective-test reasoning is cited but never applied to the reported FDR counts or to the headline claims. Directional consistency of 286/286 is also a property of the null networks (281/286) and of the scalar baselines (270 to 275/286), so it is not evidence specific to NetITH. The same 276/286 count appears prominently in the Bigger Picture without the effective-test caveat.
**Why it matters** The quantitative weight of the positive drug association is inflated in the most visible parts of the paper. The boundary analyses that follow inherit a mis-specified inferential unit, and the claim that the association is “statistically significant for 276 of 286 drugs” reads as 276 independent successes when it is closer to one or a few drug-class successes.
**Resolution test** Analyze the drug panel with a mixed model containing drug and cell-line random effects, or with an effective-test adjustment applied to the reported inference, and give one inferential statement at the drug-class level. Demote the 276/286 and 286/286 counts to descriptive statistics. Remove the unqualified Bigger Picture and Highlights wording.

R1-M5 [Technical soundness, normalization and scalar-baseline comparisons]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript reports that the normalized Laplacian construction gives a null association, so construction choice is a substantive boundary, and that NetITH does not exceed a same-gene expression-dispersion baseline.
**Evidence pointer** Results, “A Regulatory-Network Entropy Score”, Definition; SI-N18; SI-N14(b),(e); Results, “Construct Controls”, second paragraph; Table 2, row 2; Supplementary Fig. 4.
**Concern** The normalized Laplacian construction has a cross-sample coefficient of variation of 0.0014 and a range of 0.07 bits, meaning it is nearly constant across cell lines. Its null association is therefore plausibly a degeneracy artifact, not evidence of meaningful normalization dependence. The same caution applies to the random-sign construction (median ρ=0.006) and to the SCENT comparator (coefficient of variation 0.0022), whose near-constant ranges could produce low correlations regardless of biology. The scalar-baseline comparison, 0.232 against 0.274, is a comparison of raw medians across differently scaled scores without paired uncertainty, and “directional consistency” is used as NetITH’s differentiator even though it is shared with null networks. The paper therefore cannot conclude from these analyses that a well-behaved alternative normalization would yield a null, nor that NetITH fails to add value over dispersion in a matched sense.
**Why it matters** Two central boundary claims, construction dependence and no advantage over simple dispersion, rest on these comparisons, as does Test 2 of the audit list. If the normalized comparator is degenerate and the scalar baseline is not matched, neither claim is established as stated.
**Resolution test** Report the dispersion and effective range of every construction, interpret null associations from near-constant scores as uninformative, and use standardized or variance-matched comparisons. Add paired confidence intervals or a mixed model for the NetITH versus MAD comparison. Include a matched amplitude and degree baseline so that “adds nothing over dispersion” is a like-for-like statement.

R1-M6 [Claim-evidence, lineage decomposition]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript states that the drug association lies largely between cell lineages and that lineage identity accounts for much of the association.
**Evidence pointer** Summary; Results, “Drug sensitivity (GDSC)”; Discussion, first paragraph and Limitations; SI-N3(i),(ii); Table 1.
**Concern** The evidence is attenuation of the raw median association from 0.232 to a partial median of 0.052, with 5/286 drugs retaining FDR, after rank-residualization on cancer-type dummies. There is no variance decomposition, no mixed model, no intraclass correlation, and no formal test of within-lineage heterogeneity. Lineage here is a 42-level cancer-type label coextensive with tissue of origin and correlated with proliferation and expression structure, so “lineage identity” names a bundle of confounders rather than one measured variable. The within-lineage direction is mixed (positive in 13/25 lineages and negative in 12/25), yet no per-lineage slopes or intervals are reported. The residual partial association of 0.052 is still positive, and “largely” is never quantified.
**Why it matters** Lineage is one of the two central boundary axes, and the Summary makes a quantitative claim (“largely between cell lineages”). Without a decomposition the statement is directionally supported but not established as a quantitative partition, and it could equally describe a shared cell-line viability axis or growth-property bundle.
**Resolution test** Fit a mixed model with cell-line and drug random effects, report the lineage variance component and intraclass correlation, give per-lineage slopes with confidence intervals, and test within-lineage heterogeneity. State the proportion of association attributable to lineage with an uncertainty interval.

R1-M7 [Claim-evidence, panel dependence and external-system transfer]
**Severity** Major
**Blocking** Yes
**Claim pointer** The manuscript states that the GDSC association does not generalize to PRISM, that the association recurs in CTRPv2, that NetITH fails an external-system transfer test, and that its associations are panel-dependent.
**Evidence pointer** Results, “Drug sensitivity (GDSC)”, PRISM paragraph; Discussion; Summary; Highlights; Table 1; Table 2, row 4; SI-N19; SI-N25; SI-N7; SI-N22.
**Concern** Several problems compound. First, the CTRPv2 recurrence uses carried-over GDSC NetITH values, not a recomputed score, so it tests the consistency of drug-response profiles across panels for shared cell lines, not transfer of the construction. The Summary discloses that the values are GDSC-derived, but the Highlights and the “two panels” framing still imply independent replication. Second, the only independent construction re-estimation, in PRISM, is null, but it differs in expression platform, compound set and readout (viability log2 fold change), and although the three-factor attribution assigns most of the collapse to readout, the residual and design differences mean it is not a clean panel test. Third, the coefficient-transfer arm uses a 4-TF model with out-of-fold R-squared of 0.04 in GDSC, so its failure to transfer to GSE25066 (ρ=−0.06, SI-N7 p=0.32) cannot distinguish non-transfer from a source model that was never predictive. Fourth, the fixed-construction neoadjuvant test has about 80% power only for an odds ratio of 1.5 or larger, and the observed confidence interval (0.64 to 1.14 on the odds-ratio scale) cannot exclude modest associations. Fifth, no formal panel-by-score or readout-by-score interaction test is reported, so the comparisons rest on medians and counts across non-identical compounds and cell lines.
**Why it matters** This is the central boundary claim and the basis for the negative characterization. The evidence supports descriptive inconsistency and absence of a detected moderate-or-larger effect, not established absence of transfer.
**Resolution test** Recompute NetITH independently in CTRPv2 and in a larger independent panel under a truly frozen scoring rule, and report those as the panel tests. Use mixed models or equivalence bounds for panel and readout comparisons. Report the source-model fit alongside the transfer correlation, or drop that test arm. Replace “no transfer” and “fails” with bounded statements such as “no evidence of transfer of moderate or larger effects under the tested conditions”. Remove the two-panel claim from the Highlights unless independent recomputation supports it.

R1-M8 [Technical soundness, calibration of the four-test audit list]
**Severity** Major
**Blocking** Yes
**Claim pointer** The manuscript’s claimed methodological contribution is a provisional four-test audit list, calibrated on an eleven-member control panel, which separates descriptors on construct-level tests where association strength does not.
**Evidence pointer** Results, “Illustration and calibration of the audit list”; Table 2; SI-N20; SI-N21; SI-N23; Introduction; Take-home message; Supplementary Fig. 6.
**Concern** The calibration is underpowered and only partly executed. The expanded panel has four positives and seven negatives. Sensitivity is 0.5 (two of four positives) with an exact-binomial lower bound of 0.10, specificity is 1.0 with a lower bound of 0.65, and the paper itself reports that a simple sum of passed tests did not separate the original seven-member panel (ROC AUC 0.4). The Test 2 fixed threshold had specificity 0.57 among negatives because four of seven passed, including random gene sets. Test 3 was not re-expanded because the purity matrix is not reproducible from the materials present. The two added positives did not transfer and their expected directions are contestable in a chemotherapy-only cohort, so the “sensitivity 0.5” estimate mixes test performance with label uncertainty. The comparator descriptors were run with different null designs and different draw counts (1,000 draws for NetITH, 50 draws for signaling entropy and differential network entropy, and a 500-draw stabilization for the TF-activity aggregate, whose earlier 50-draw pass was called a realization artifact), so “NetITH has the most consistent topology-null signal” compares tests with unequal resolution. The census also compares descriptors computed on different scaffolds, which the manuscript acknowledges but then uses to claim separation. The list omits readout consistency and construction-selection sensitivity, the two axes the paper itself identifies as decisive, and lineage appears only partly under confounding. The list was distilled from NetITH analyses and then illustrated on NetITH, with no independent prospective test. The Take-home message also describes a calibration on “seven expression signatures” while the Results describe an eleven-member panel.
**Why it matters** The audit list is the paper’s stated contribution. As reported, it is a proposal with illustrative discrimination in one cohort, not a demonstrated evaluation instrument. The claim that construct-level tests separate descriptors where association strength does not is not established, and the pass status of NetITH on Tests 1 and 3 is not meaningful if the checklist has no demonstrated discriminating power.
**Resolution test** Pre-specify the checklist and a calibration protocol. Apply identical null designs and draw counts and matched scaffolds to every descriptor. Report sensitivity and specificity with confidence intervals against a null instrument and against simple strength ranking. Re-expand Test 3 or declare it untested. Add readout-consistency and construction-selection tests to the list. Recast the contribution as a proposed checklist with illustrative, not calibrated, discrimination, and reconcile the seven-member and eleven-member descriptions.

R1-M9 [Statistical reporting, survival meta-analysis]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript reports a weak, directionally protective and construction-dependent TCGA survival association, and uses a TMB contrast to describe NetITH as consistently null.
**Evidence pointer** Results, “Multi-cancer survival meta-analysis (TCGA)” and “NetITH vs. TMB”; SI-N27; SI-N22; Fig. 2A legend; Table 1; Discussion, Limitations.
**Concern** Multiple specifications are reported without a pre-specified hierarchy, including per-SD unpenalised Cox, per-unit penalised Cox, tertile coding, DerSimonian-Laird and REML pooling, Hartung-Knapp adjustment, fixed and random effects, 20, 26, 28 and 33 cancer-type sets, and multi-sample versus deduplicated panels. Under the original specification the fixed-effect estimate is nominally significant (HR 0.852, 95% CI 0.742 to 0.978, p=0.023) while the random-effects estimate is not, and the manuscript leads with the random-effects null. The penalised models produce I-squared of 0%, which the manuscript correctly identifies as a shrinkage artifact, yet the TMB contrast uses that artifact to describe NetITH as “consistently null”. Per-cancer significance statements (KIRC, LAML, LGG, LUSC, KIRP) are not adjusted for 20 tests. The subgroup meta-analysis uses archived tertile estimates rather than the primary per-SD estimates and is presented adjacent to the primary result without a clear separation.
**Why it matters** The survival analysis is part of the clinical-association boundary. Specification switching and an artifact-based contrast weaken both the “weak and construction-dependent” claim and the TMB comparison.
**Resolution test** Pre-specify one primary survival specification and tabulate all alternatives. Adjust per-cancer tests for multiplicity. Base any TMB comparison on the same unpenalised framework and drop the I-squared of 0% contrast. Separate the subgroup analysis clearly from the primary result.

R1-M10 [Claim-evidence, perturbation validation]
**Severity** Major
**Blocking** No
**Claim pointer** The Discussion presents three public-data perturbation analyses as mechanistic validation and states that direct CRISPRi of JUN/FOS-family genes leaves NetITH unchanged, consistent with robustness to single-regulon perturbation.
**Evidence pointer** Discussion, paragraph containing “Mechanistic validation now has three public-data steps”; SI-N24(A),(B),(C); SI-N7, “GRN ablation specifications”.
**Concern** The perturbation scores are computed on reduced gene sets, specifically 56, 190, 104 and 54 of the 239 focused genes with 110 to 496 edges, and the essential-gene and Dixit libraries do not target JUN, FOS or ATF3 directly. The genome-wide screen uses per-cell z-scores from global per-cell statistics, not the primary construction. The earlier 100,000-cell subsample result is retracted in the SI as a subsample artifact. Null single-TF effects on a reduced score cannot validate the primary 239-gene score, and the GRN ablation is a computational perturbation rather than a causal manipulation. The phrase “mechanistic validation” overstates what these analyses establish.
**Why it matters** These analyses are presented as strengthening the mechanistic case. They are consistency checks of a different, reduced construction and should not be described as mechanistic validation of NetITH.
**Resolution test** Recompute per-cell NetITH with a single-cell-appropriate construction and report power and effect sizes. State the reduced-gene-set limitation in the main text. Relabel these analyses as perturbation consistency checks and move them fully to the SI.

## Minor Comments

R1-m1 [Readability, terminology]
**Severity** Minor
**Affected element** The name of the central methodological product.
**Evidence pointer** Title (“audit list”); Introduction (“audit list rather than a validated reporting standard”); Table 2 title (“Four-test checklist”); cover letter (“checklist”, “evaluation protocol”); Discussion (“audit list”).
**Issue** The same object is called an audit list, a checklist, a protocol, a reporting standard and an evaluation protocol. A reader cannot tell whether these are the same construct or different levels of validation.
**Required correction** Choose one term, define it once, and use it consistently across the main text, tables, cover letter and SI.

R1-m2 [Reporting consistency]
**Severity** Minor
**Affected element** Consistency of headline numbers across main text, figure legends, SI and tables.
**Evidence pointer** Raw median drug correlation reported as 0.230 in SI-N3, 0.231 in SI-N25, 0.232 in Results and 0.235 in SI-N26; positive counts reported as 276/286, 277/286, 285/286 and 286/286; PRISM reported as 1,448 compounds with 2 FDR calls and as 1,482 compounds with 0 FDR calls; top-1,000-gene Lasso cross-validation R-squared reported as 0.24, 0.237 and 0.21; eleven-member control panel in Results but “seven expression signatures” in the Take-home message; Experimental procedures says five candidate constructions while Results and SI-N28 say six; Supplementary Fig. 6 attributes NetITH Test 1 to an amplitude-matched null while SI-N20 reports a topology null.
**Issue** Some differences reflect pipeline versions and input sets, but the text does not consistently label which version each number belongs to. A reader cannot reconstruct the chain of headline numbers.
**Required correction** Add one results ledger mapping each headline number to its pipeline version, input set, source file and script, and reconcile or explicitly mark superseded values.

R1-m3 [Reporting, definitions]
**Severity** Minor
**Affected element** The cancer-type abbreviation “EL” in the depth-confounding exception.
**Evidence pointer** Results, “Construct Controls”, third control; Table 2, row 3; SI-N14(c) (“only 1/14 significant at FDR<0.05 (EL, ρ = −0.422, p = 4.8×10⁻⁶)”).
**Issue** “EL” is not defined and is not a standard TCGA study abbreviation. The per-cancer exception is the only element that prevents a clean Test 3 pass.
**Required correction** Define or correct the abbreviation and state whether the Test 3 rule is applied in pooled or per-cancer form.

R1-m4 [Reporting, figures]
**Severity** Minor
**Affected element** Figure 2A presents the earlier 26-cancer per-unit specification while the primary per-SD specification is reported in the Results and SI.
**Evidence pointer** Fig. 2A legend (“continuous per-unit NetITH coding, original specification; n=9,633 ... 26 cancer types”; “The primary per-SD specification ... gives pooled RE HR=0.953”); Results, “Multi-cancer survival meta-analysis (TCGA)”.
**Issue** The main display item corresponds to the specification the manuscript elsewhere calls the original or earlier one. A reader may take the figure as the primary result.
**Required correction** Present the primary specification in the main panel, or make the earlier specification an inset, and label both by analysis version.

R1-m5 [Reporting]
**Severity** Minor
**Affected element** The claim that association strength scales with TF-set size.
**Evidence pointer** Results, “A Regulatory-Network Entropy Score”, Definition; SI-M1.
**Issue** SI-M1 reports the 50% TF-subset association and the subset-to-full correlation but does not report the drug association for the full 800-TF construction, which is the endpoint that would test the scaling claim.
**Required correction** Report the full 800-TF construction’s median drug correlation, positive count and null comparison, or drop the scaling claim.

R1-m6 [Terminology]
**Severity** Minor
**Affected element** The label “von Neumann entropy” for a clipped spectral entropy.
**Evidence pointer** SI opening note (“Throughout this file, ‘von Neumann entropy’ denotes the clipped spectral entropy”); SI-N18, “Clipped-spectrum normalization disclosure”; main text Definition; Glossary.
**Issue** The SI label conflicts with its own caveat and with the main text’s “spectral entropy”. The glossary does not define “clipped spectral entropy” or “reference-cohort-normalized”.
**Required correction** Use “clipped spectral entropy” consistently for the constructed score, reserve “von Neumann entropy” for the mathematical object it approximates, and add both terms to the glossary.

R1-m7 [Claim moderation, spatial analyses]
**Severity** Minor
**Affected element** Spatial gradient language and p-values.
**Evidence pointer** Results, “Single-Cell and Spatial Resolution”; SI-N12 (“striking gradient”, “significantly higher NetITH”, “p=1.30×10⁻⁴²”); Results note that the nominal radial gradient does not survive spatial block permutation (empirical p=0.73) and that Moran’s I is about 0.98.
**Issue** The descriptive language and nominal p-values for non-independent spots and cells are stronger than the manuscript’s own spatial-autocorrelation result. “Significantly higher” for Xenium cells is not a valid test of independent units.
**Required correction** Use descriptive wording throughout, label all spot-level and cell-level p-values as descriptive, and state the single-section limitation at each claim.

R1-m8 [Claim moderation, reconstructability]
**Severity** Minor
**Affected element** The claim that no single gene or clinical panel reconstructs NetITH faithfully across contexts.
**Evidence pointer** Discussion, paragraph on limited cross-context reconstructability; Results, “Predictive insufficiency”; SI-N7 and SI-N8.
**Issue** The claim merges two different claims, that expression features do not faithfully reconstruct the score and that clinical panels cannot provide the input genes required to compute it. Moderate predictive signal exists (all focused genes out of fold R-squared 0.263, top-1,000 genes 0.237, all-TF activity linear 0.521), and the 5,000-gene requirement is about input coverage rather than reconstruction.
**Required correction** Separate and reword the two claims, justify the r>0.95 “faithful” threshold, and report the best out-of-fold reconstruction with a confidence interval.

R1-m9 [Reporting]
**Severity** Minor
**Affected element** The coefficient-transfer result for the 4-TF model.
**Evidence pointer** Results, “Predictive insufficiency”; Table 2, row 4; SI-N7 (“GDSC-trained coefficients applied to GSE25066: Spearman ρ=−0.057, p=0.32”).
**Issue** No confidence interval is given in the main text, and the source model has out-of-fold R-squared of 0.04. The comparison cannot distinguish non-transfer from a source model that was never predictive.
**Required correction** Report the confidence interval, the source-model fit and a transfer metric appropriate to a near-null model, or drop this arm of Test 4.

R1-m10 [Data and code availability, reproducibility]
**Severity** Minor
**Affected element** Availability statements and reproducibility of calibration inputs.
**Evidence pointer** Experimental procedures, “Data and code availability”; SI Code Map (“Code Ocean capsule (link to be provided at submission)”); SI-N21 (purity matrix “not reproducible from the materials present”, with a temporary path); SI-N16 (PRISM raw matrix described as a 403 placeholder); SI-N19 (matrix re-obtained later).
**Issue** Some availability commitments are prospective, and some calibration inputs are acknowledged unavailable. Several analyses depend on external files not included in the supplied material, so the full chain cannot be independently checked at review.
**Required correction** Provide persistent identifiers and the complete analysis-to-file map at review, replace temporary paths with archived artifacts, and state exactly which analyses cannot be reproduced and why.

R1-m11 [Statistical reporting]
**Severity** Minor
**Affected element** The claim that NetITH is independent of mutation burden, reported as rho approximately zero.
**Evidence pointer** Results, “Basic properties”; SI-N7, “Mutation independence”.
**Issue** “Approximately zero” is not a reportable statistic. The exact coefficient, n, confidence interval and test are absent from the displayed text.
**Required correction** Report exact values with uncertainty for this and the other “approximately zero” claims.

R1-m12 [Statistical reporting, power]
**Severity** Minor
**Affected element** Post hoc power statement in the neoadjuvant analysis.
**Evidence pointer** Results, “Within-system chemotherapy validation (GSE25066)” (“about 80% power to detect OR≥1.5”); SI-N20 makes the same statement.
**Issue** Post hoc power computed from the observed sample is not informative about the probability of detecting an effect. The confidence interval already conveys which effects are not excluded.
**Required correction** Replace post hoc power with a minimum detectable effect statement at a stated power or with equivalence bounds, and report the confidence interval in the claim sentence.

R1-m13 [Reporting, summary scope]
**Severity** Minor
**Affected element** The Summary sentence attributing construction dependence to the TCGA survival, neoadjuvant and single-cell associations collectively.
**Evidence pointer** Summary (“Its TCGA survival, neoadjuvant and single-cell associations are weak and construction-dependent”); Results and SI-N27.
**Issue** Construction dependence is demonstrated for the neoadjuvant comparison (reduced versus fixed network) and for the single-cell analyses (Shannon versus von Neumann and co-expression), but not for the TCGA survival analysis, where the reported differences are coding and sample-handling specifications rather than constructions.
**Required correction** Scope the construction-dependence clause to the analyses where it was tested and describe the survival association as weak and specification-sensitive.

## Technical failings that need to be addressed before the case is established

- R1-M1. The score is not frozen in the sense required for cross-system comparison. The normalization depends on cohort moments, node coverage and weight rules vary, the single-cell construction uses a different node set, and the external reference moments are not stated. This conditions every boundary claim.
- R1-M7. Panel dependence and external-system transfer are inferred from non-equivalent comparisons, a source model with negligible fit, and an underpowered neoadjuvant null. The negative characterization is a set of bounded descriptions rather than an established absence of transfer.
- R1-M8. The four-test audit list, the paper’s claimed methodological contribution, has not been calibrated to show discrimination. The control panel is small, the comparator tests are asymmetric, a calibration test could not be re-expanded, and the paper reports that summed pass/fail did not separate the original panel.

The remaining major concerns, R1-M2 to R1-M6 and R1-M9 to R1-M10, do not individually block the case but materially affect the strength of the positive sub-claims and the interpretability of the reported boundary analysis. They should be resolved together with the blocking issues.

## Assessment against Nature-style criteria

**Originality.** The score is a variation on established spectral and signaling-entropy constructions, and the manuscript itself reports that a matched signaling-entropy functional on the same scaffold reproduces a similar association. The distinctive elements are the boundary characterization and the four-test audit list. The audit list is a sensible synthesis of familiar benchmarking principles, and its most specific element is the joint topology and sign null, but its calibration is not yet sufficient to establish it as a new evaluation standard. Overall originality is moderate at the level of method and low at the level of biological or conceptual advance.

**Scientific importance.** The manuscript is a careful and useful methodological caution, but it does not reach a conclusion of outstanding importance. The negative characterization is valuable to a specialized audience, and the audit list could become useful if validated, but the paper does not establish a new biological mechanism, a clinical finding or a broadly applicable evaluation instrument. As presented, the work is bounded, descriptive and provisional.

**Interdisciplinary readership.** Interest is concentrated in network biology, computational cancer biology, pharmacogenomics, benchmarking and meta-research. The Bigger Picture argues a general lesson that data-heavy biology should characterize scores before adopting them, but the paper delivers a single-score case study with a preliminary checklist, not a general result. Readers outside the immediate field are unlikely to find the results essential.

**Technical soundness.** The breadth of controls and the level of disclosure are exceptional. However, the technical case is not yet sound at the level of the central claims. The construct is not frozen for the cross-system comparisons, the panel and readout negative inferences are not based on formal tests, the audit list is not calibrated, several sub-claims rest on marginal or asymmetric null tests, and the drug-panel multiplicity is not handled at the inferential unit. The manuscript is strongest where it is descriptive and weakest where it moves from description to establishment.

**Readability for nonspecialists.** The Bigger Picture is well written and the tone is appropriately cautious. The main text is dense, long, and repetitive in its hedging, and a nonspecialist will struggle with the large number of construction variants, the distinction between NetITH, NetITH_cell, NetITH_coexpr and NetITH_E, and the many specification changes. Table 1 and Table 2 are helpful, and the glossary is a good idea, but terminology is inconsistent and the central message is difficult to extract because qualifications accumulate without a single clear statement of what was and was not tested.

On the additional criteria, the reproducibility infrastructure is designed well, but several deposits are prospective and some calibration inputs are not reproducible from the supplied materials. Claim moderation is generally strong in the Limitations section but less so in the Summary, Highlights and Bigger Picture, where the 286/286 and 276/286 counts and the “two panels” framing are presented with less qualification than the evidence supports. Causal language is mostly avoided, with occasional overreach in the perturbation and NER sections. Clinical validity is appropriately disclaimed. The figures and tables cannot be fully assessed without the image files, but their legends are detailed; Figure 2A depicts the earlier specification and some legend values are inconsistent with the text. The ethics and data-governance statements are appropriate for public, de-identified data.

## Recommendation posture

Currently not established from the provided evidence. The manuscript contains a credible descriptive core and an unusually honest account of its own limitations, and the analysis program is far more transparent than is typical for this literature. However, the claimed methodological contribution, the four-test audit list, is not calibrated, the frozen-construction claim and the external-transfer conclusion are not secure, and several supporting sub-claims rest on marginal or asymmetric tests. The broad-interest and broadly applicable methodological case remains underdeveloped. A substantial revision that narrows the claims, freezes and reports the construction comparably across cohorts, applies the checklist to matched comparators, converts absence claims into bounded equivalence statements, and reconciles the internal numerical inconsistencies would materially strengthen the case and could make the paper a useful and durable methodological case study. On the present evidence, the central case is not established.

---

# Reviewer 2 report

# Reviewer 2

## Overall assessment

This is an unusually self-critical and technically ambitious audit of NetITH, a clipped spectral entropy of a sample-specific signed Laplacian built on a 239-gene CollecTRI transcription-factor-to-target prior. Its strongest scientific content is the boundary characterization itself and the adversarial comparisons, especially the matched signaling-entropy functional on the same nodes and edges (SI-N20G) and the published SCENT pipeline reimplementation (SI-N20H). Those comparisons show that the positive GDSC drug association is not unique to the spectral construction and that the sign can reverse on a different scaffold. The authors draw the correct, modest conclusion that the contribution is the boundary characterization rather than the uniqueness of the score.

The manuscript is much less secure when it presents that contribution. As supplied, the work is a careful but bounded single-score audit with a useful cautionary message. It is not a substantiated conceptual or methodological advance, and it is not yet a validated methods resource. The matched comparisons and the authors' own controls undermine the claim that the descriptor adds something distinctive, the four-test audit list is retrospective and only partly specified, and the headline conclusion that NetITH fails an external-system transfer test rests on a design that cannot support it.

I could not inspect the figures, source data, code repository or external literature, so claims that depend on those materials are outside this assessment. The review is grounded only in the manuscript, Supplementary Information and cover letter supplied in the packet.

## Who would be interested in the results, and why

The most likely readers are computational and network biologists who use signaling-entropy, differential-network-entropy or transcription-factor-activity scores, and cancer pharmacogenomics groups interested in why drug-response associations differ across lineages, readouts and panels. Methodologists and data scientists interested in negative results, researcher degrees of freedom and evaluation checklists would also find material here, and the construct controls are a useful worked example for that audience. Clinical and translational readers should be interested mainly as a caution, since the manuscript explicitly disclaims clinical utility and the clinical analyses are inconclusive. General biology readers are unlikely to be drawn in, because the central object is one score, the results are largely negative, and the argument is carried by a dense statistical apparatus. The Bigger Picture and Highlights are pitched more broadly, but the accessible framing is not matched by a broad-interest payload.

## Major strengths

- **An unusually complete construct-control suite.** The analyses include a degree-preserving configuration-model null, a signed-permutation null, unsigned and amplitude-equalized constructions, expression-permutation controls, five purity estimates, a depth proxy and 500 size-matched random sub-networks (Construct Controls; SI-N14; SI-N16; SI-N26). The finding that the null networks are themselves usually directionally positive is a useful decomposition rather than a decorative control.
- **Serious attention to researcher degrees of freedom.** The split-sample construction-selection analysis with a label-permutation null (SI-N28), together with the explicit disclosure that the non-normalized Laplacian was adopted after inspecting the drug association (Definition; Introduction), is a strong practice and an unusual level of transparency.
- **Adversarial external comparisons.** Reimplementing the signaling-entropy rate on the same nodes and edges (SI-N20G) and running the published SCENT pipeline on its own scaffold (SI-N20H) are exactly the comparisons a score paper should make. The authors follow the evidence to the conclusion that the association is not unique and is construction-dependent.
- **Strong readout, panel and lineage controls.** The GDSC AUC, PRISM, CTRPv2 and growth-rate-corrected analyses, the lineage adjustment, the doubling-time check and the independent PRISM frozen-construction re-estimation give a much more complete picture than a single-panel correlation (Drug sensitivity (GDSC); SI-N3; SI-N19; SI-N25).
- **Explicit reporting of null and negative results.** The PRISM null, the AUC collapse, the lack of external replication of the single-cell outcome signal, the spatial block-permutation null and the failure of the earlier pseudotime association are reported rather than buried (Results; SI-N11; SI-N12; SI-N19; SI-N25).
- **Claim moderation in many places.** The manuscript repeatedly states that the score is not a clinical assay, that the association is largely between lineages, and that its predictions require experimental validation (Take-home message; Discussion; SI-D2). The title and cover letter are also unusually candid about the provisional status of the audit list.
- **Traceability and reproducibility intentions.** The Supplemental Information reconciles node and edge counts across datasets, distinguishes pipeline versions, reports checksums and a version audit, and documents cross-language agreement (Experimental procedures; SI-M4; SI-N17; Code Map). The code and archive cannot be inspected here, but the documentation is substantially more detailed than is common.

## Major Concerns

R2-M1 [Originality and prior-work positioning]
**Severity** Major
**Blocking** No
**Claim pointer** The study introduces a new transcription-factor network entropy, and the Introduction positions NetITH as the response to a field-level gap in the mathematical characterization of network-state scores.
**Evidence pointer** Introduction paragraph on prior signaling entropy, differential network entropy, single-cell entropy and TF-activity work [4-11]; Definition paragraph; Construct Controls paragraphs reporting the matched signaling-entropy reimplementation and the random-walk functional; SI-N20G; SI-N20H; cover letter sentence "the paper's contribution is the boundary characterization rather than the uniqueness of the score".
**Concern** The supplied text does not establish what is conceptually or methodologically new relative to the prior work it cites. The score combines graph spectral entropy with a transcription-factor-to-target prior and signed expression weighting, but the text does not state which of these elements is the conceptual advance. The paper's own matched comparison shows that a prior signaling-entropy functional on the same 224-gene, 613-edge set achieves a near-identical drug association (median rho 0.222 versus 0.232, with 286/286 positive in both cases), while the published SCENT pipeline on its HPRD scaffold yields a strong association of opposite sign (median rho -0.263, with 268/286 compounds at FDR below 0.05). The Introduction's gap statement is about the field, but the paper audits one score, the Introduction does not review prior characterizations, and the empirical comparison covers only a small number of prior functionals on scaffolds that differ in several respects at once. The cover letter concedes that uniqueness is not the claim, yet the manuscript's framing still treats the descriptor as the innovation.
**Why it matters** Originality is the first Nature-style criterion, and the paper's case for broad interest depends on there being a new conceptual or methodological contribution. If the association is shared with a prior functional on the same scaffold and reverses on another scaffold, the novel content is the boundary characterization and the checklist, not the descriptor. That relocation is compatible with publication as a case study but not with the current framing of a new score plus a field-level gap.
**Resolution test** Add a focused prior-work section that states the precise mathematical and biological addition of NetITH relative to the cited entropy scores, and support it with construction-matched comparisons that vary one factor at a time. At minimum this should include spectral NetITH on the SCENT scaffold and a signaling-entropy rate on the CollecTRI scaffold under a common expression-weighting rule, so that scaffold, functional and sign handling are not confounded. If the addition cannot be isolated, reframe the Introduction and title around the boundary characterization of one construction and state that no new descriptor class is claimed.

R2-M2 [Scientific importance and claim moderation]
**Severity** Major
**Blocking** No
**Claim pointer** The Summary calls "a provisional four-test audit list" the methodological contribution of the study, and the Bigger Picture says the list "can be run on any proposed network-state score".
**Evidence pointer** Summary; Bigger Picture; Table 2; Illustration and calibration of the audit list; SI-N20; SI-N21; SI-N23; Take-home message.
**Concern** The audit list is a retrospective distillation of checks the authors applied to one score, and the supplied evidence does not establish it as a usable or discriminating protocol. Only two of the four tests have decision rules (Table 2), both rules are described as provisional, and the thresholds are not justified. Tests 2 and 4 are explicitly "Diagnostic (no validated gate)". The calibration is weak. In the expanded eleven-member panel the external-transfer test gives sensitivity 0.5 and specificity 1.0, two added positive controls fail, and the exact-binomial lower bound on sensitivity is 0.10. Summed pass or fail status does not separate the original panel (ROC AUC 0.4), the original Test 3 specificity was 0.2, and the Test 2 strength criterion had specificity 0.57 among negatives (SI-N21). The worked application to an independent descriptor omits Test 4 and uses only 50 rewires (SI-N23). The descriptor census that is said to separate constructs is not matched, because it uses a correlation scaffold different from NetITH's CollecTRI graph, which the manuscript itself notes.
**Why it matters** If the checklist is the paper's stated contribution, its validation is the central scientific claim. As supplied, the checklist is an interesting case-study by-product, not a protocol that can be run on any score. The gap between the evidence and the Summary and cover-letter language is a claim-moderation problem that affects the importance case directly.
**Resolution test** Present the checklist explicitly as a retrospective lesson from one case study, not as a protocol that can be run on any score, and soften the Summary and cover letter accordingly. If the protocol claim is retained, pre-specify the four tests, thresholds and decision rules, validate them on a panel of descriptors with independently known external validity, report sensitivity and specificity with confidence bounds and inter-test dependence, and show that the checklist outperforms a simple strength ranking out of sample.

R2-M3 [Technical soundness and claim moderation]
**Severity** Major
**Blocking** Yes
**Claim pointer** The cover letter states that NetITH fails an external-system transfer test, and the Results say this failure is "the basis for the conclusion that its associations do not transfer".
**Evidence pointer** Results, A four-test audit list (proposed), Test 4 paragraph; Table 2 row 4; Results, "readout-robustness checks, not tests of the network in an independent system"; SI-N7 (four-TF panel in-sample R2 0.052 and out-of-fold 0.039); SI-N22 (GSE20194); SI-M4 (reference-cohort-normalized score); SI-N19 (re-estimated CCLE NetITH correlates with GDSC NetITH at rho 0.43); SI-N25 (carried-over GDSC scores).
**Concern** The transfer test as applied cannot support the conclusion. The transferred model is a four-TF expression model with an out-of-fold R2 of 0.039, so a null transfer result is expected from a model that has no in-system predictive validity. The fixed-construction comparison in the neoadjuvant cohorts changes the endpoint from cell-line ln(IC50) to pathological complete response, so it tests transfer across endpoints, not transfer of an established association. In addition, the score is reference-cohort-normalized, so a recomputation in a new cohort is not the same measurement, and the independently re-estimated PRISM NetITH correlates with the GDSC score at only rho 0.43, which conflates platform and processing differences with assay differences. The statement that the score "fails" transfer therefore combines an uninformative negative, an estimand change and a non-identical measurement.
**Why it matters** The transfer failure is one of the few headline conclusions and the component the calibration says carries the checklist's discriminating power (SI-N21). If the test is ill-posed, the boundary conclusion and the checklist demonstration rest on a weak inference. The substantive conclusion that the in-system associations are not established outside GDSC may still be correct, but it is supported by the separate nulls, not by this test.
**Resolution test** Redefine Test 4 as transfer of a pre-specified association or fitted score that has demonstrated in-system validity, evaluated on the same estimand in the external system, and report the in-system and external effect sizes with a formal test of difference or a pre-specified equivalence margin. Remove "fails an external-system transfer test" from the Summary and cover letter, or replace it with a statement that no counterpart of the in-system drug association has been demonstrated in the external endpoints examined, and explain which nulls support that statement.

R2-M4 [Technical soundness and claim moderation]
**Severity** Major
**Blocking** No
**Claim pointer** The Summary says the drug association "survives split-sample selection across z-clip, sign-handling and normalization variants (selection-adjusted p=0.002)".
**Evidence pointer** Definition paragraph (non-normalized form adopted after observing the contrast); Construction-selection sensitivity paragraph; SI-N18; SI-N28.
**Concern** The selection-adjusted p-value is a valid test that some construction in the six-variant family carries a positive association, but it is not evidence that the declared primary construction survives selection. SI-N28 reports that the procedure selected the unclipped signed construction in 99 percent of splits and never selected the declared plus or minus 3 primary construction or the normalized construction, and that the selected construction's held-out median (0.258) exceeds the primary's (0.231). The normalized construction, which the manuscript calls a co-primary sensitivity construction, is null (median rho -0.124, 4/286 positive). The selection menu covers six variants of one family and not the earlier choices of gene set, weighting, readout or lineage adjustment, and the p-value is described as one-sided in SI-N28 while the Summary does not say so. The sentence therefore reads more reassuringly than the design supports.
**Why it matters** This is the positive result on which the paper's drug-association claim chiefly rests, and its robustness language is central to claim moderation. A reader could reasonably infer that the headline construction's association was protected against selection, when the selection procedure actually chose a different construction. The Summary's juxtaposition of the positive association with the null normalized construction also does not make clear that the normalization choice determines whether the association appears.
**Resolution test** Report the primary construction's held-out evidence separately from the selected construction's, describe the p=0.002 explicitly as a one-sided selection-adjusted test for at least one construction in this six-variant family, and state that the declared primary is not the selected construction and that the normalized construction is null. Rewrite the Summary sentence and the cover-letter sentence accordingly, and either promote the selected construction to the primary analysis with a clear rationale or restrict the association claim to the construction family as a whole.

R2-M5 [Originality and technical soundness]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript concludes that the sign and strength of the drug association depend on the network scaffold, and the cover letter presents this as the basis for the paper's contribution.
**Evidence pointer** Construct Controls paragraphs on the random-walk functional and the Teschendorff signaling-entropy reimplementation; SI-N20F; SI-N20G; SI-N20H; SI-M3; Illustration and calibration paragraph on the correlation scaffold.
**Concern** The comparisons do not isolate scaffold from functional and from sign handling. Within the same paragraph the text says the positive association is "specific to the spectral functional and sign handling rather than generic graph entropy on this scaffold" and also that the association "is shared with a signaling-entropy functional on the same scaffold and is not unique to the spectral-entropy construction". Both statements can be reconciled only by treating sign handling and weighting as separate factors, which the design does not do. The matched comparator shares nodes and edges but, by the authors' own note, not the expression-weighting rule (SI-N20G). The published SCENT comparison differs in scaffold, implementation, expression weighting and gene coverage, and the census comparison uses yet another correlation scaffold. The claim that sign depends on scaffold is therefore broader than the evidence, and the strongest supported statement is that sign and strength are construction-dependent, not scaffold-dependent.
**Why it matters** The paper's central interpretive claim is about what makes the association appear or disappear. If the comparisons cannot attribute the sign to scaffold, then the boundary characterization is less informative and the reason for the inconsistency remains unknown. This weakens the conceptual lesson the paper draws for the descriptor class.
**Resolution test** Run a factorial comparison that varies one factor at a time, for example spectral versus random-walk entropy, signed versus absolute weights, and CollecTRI versus a second scaffold under a common expression weighting, and report which factor is associated with the sign change. Revise the conclusion from "depends on the network scaffold" to "depends on the construction, including scaffold, weighting and sign handling" unless the factorial comparison isolates scaffold.

R2-M6 [Conceptual significance]
**Severity** Major
**Blocking** No
**Claim pointer** The Introduction says the field has expanded faster than the mathematical characterization of network-state scores, and the Take-home message says the study establishes a "well-defined, mathematically characterizable network-state descriptor".
**Evidence pointer** Introduction; Definition paragraph; Basic properties paragraph; Take-home message; SI-M4; SI-N18.
**Concern** The supplied text does not deliver a mathematical characterization in the usual sense. It gives a definition, observed ranges and correlations, but no analytic results on bounds, monotonicity, behavior under sign changes, or the relationship to the standard von Neumann entropy of graphs [13-15]. The defining construction is not a strict von Neumann entropy because the clipped spectrum is divided by the unclipped trace, so the spectrum sums to 1 plus epsilon, with epsilon nonzero in 19.7 percent of GDSC samples and as large as 18.26 percent (SI-N18). The score is also reference-cohort-normalized, so it is not a per-sample absolute quantity (SI-M4). The operational interpretation, that a high value means regulatory influence is distributed across many transcription-factor-to-target pairs, is asserted rather than derived or tested. The paper is therefore an empirical characterization of a non-standard spectral statistic, not a mathematical characterization of a descriptor.
**Why it matters** Conceptual significance is claimed through the language of mathematical characterization and through the interpretation of the score. If the score's mathematical status and biological meaning are not established, the advance is a numerical summary with an unproven interpretation, which is a weaker basis for a broad-interest contribution.
**Resolution test** Either provide analytic results on the score's behavior and its relation to standard spectral entropies, or replace "mathematical characterization" with "empirical characterization" throughout the Introduction and Take-home message. Separate the definition from the biological interpretation, and test the interpretation against a pre-specified prediction rather than presenting it as part of the definition.

R2-M7 [Reproducibility and claim provenance]
**Severity** Major
**Blocking** No
**Claim pointer** The cover letter claims "complete reproducibility infrastructure (versioned code, checksums, reviewer archive)", the Data and code availability statement says "reproducibility from raw data to every figure is documented", and the manuscript presents the audit list as distilled from the analyses.
**Evidence pointer** Cover letter, Why Patterns and Data and code availability; Experimental procedures, Data and code availability; SI-N21 ("not reproducible from the materials present"); SI-N16 ("a 403 placeholder"); SI-N19 ("re-obtained from the Broad cell-health repository"); SI-N25 ("Because the PRISM input matrix was not available on this workstation"); SI-N11; SI-N17; SI-N27; SI-N21 ("added in response to the review"); SI-N22 ("post-review supplement analyses"); Introduction, "From these analyses we distilled a four-test audit list".
**Concern** The supplied text itself documents inputs and analyses that are not reproducible from the materials present. The census Test 3 purity arm cannot be re-expanded because the per-sample purity matrix came from a temporary export that is not reproducible, and the notes are inconsistent about whether the PRISM matrix was available at the time of each analysis, with one stating it was a 403 placeholder and another that it was re-obtained and checksum-verified; the chronology is not explained. Several analyses are described as superseded, earlier erroneous or revised, and the Supplemental Information carries review-response artefacts including "post-review supplement analyses" and "added in response to the review". This transparency is commendable, but the manuscript does not provide an analysis-status accounting that distinguishes pre-specified, post hoc, revised and superseded analyses, and the "complete reproducibility" claim is not supported by the text.
**Why it matters** Reproducibility is a stated strength and a Nature-style criterion. For a methods-oriented contribution, an unreproducible input used in the census and unresolved data-availability statements are material. The lack of an analysis-status account also makes it hard to judge how much of the current framing, including the audit list, is confirmatory versus retrospective.
**Resolution test** Provide a table that classifies each headline result and each audit-list element as pre-specified, post hoc, added in revision or superseded, with the date and rationale. Replace the temporary purity export with a documented public derivation or drop the Test 3 purity arm. Reconcile the PRISM data-availability statements into one accurate account. Scope the reproducibility claim to what can be reproduced from the deposited code and public data, and state explicitly which analyses are internal-only or not reproducible.

## Minor Comments

R2-m1 [Readability and terminology]
**Severity** Minor
**Affected element** The names used for the score, "clipped spectral entropy" and "von Neumann entropy", and the unexplained name NetITH.
**Evidence pointer** Definition paragraph; Introduction; SI preliminary note that "von Neumann entropy" denotes the clipped spectral entropy; SI-N18.
**Issue** The manuscript alternates between "clipped spectral entropy" and "von Neumann entropy" even though SI-N18 says the construction is not a von Neumann entropy in the strict sense. The name NetITH is retained although the text says it does not measure intratumoural heterogeneity. These choices make the object of the paper harder to follow for nonspecialists and invite confusion about what exactly is being characterized.
**Required correction** Use one term, for example "clipped spectral entropy", throughout, and state in the Summary and Definition that the name is historical and not a measurement of intratumoural heterogeneity.

R2-m2 [Claim moderation]
**Severity** Minor
**Affected element** The first Highlight and the Take-home message say the association recurs in a second panel without the carried-over-score caveat.
**Evidence pointer** Highlights; Take-home message; Summary (which does give the carried-over qualification); Results, "readout-robustness checks, not tests of the network in an independent system"; SI-N25.
**Issue** The second panel, CTRPv2, is scored with the same GDSC-derived NetITH values. That is a readout-robustness check, not an independent test of the score. The Results, the cover letter and the Summary give the qualification, but the first Highlight and the Take-home message omit it.
**Required correction** Add the carried-over-score qualifier to the Highlight and the Take-home message, or describe the result as recurrence of the GDSC association against a second response matrix.

R2-m3 [Reporting consistency]
**Severity** Minor
**Affected element** The size of the acceptance-direction calibration panel.
**Evidence pointer** Introduction ("calibrated on an eleven-member control panel"); Illustration and calibration of the audit list ("eleven-member control panel"); Take-home message ("seven expression signatures"); SI-N21 (eleven-member expanded panel with four positive and seven negative members).
**Issue** The Take-home message says the calibration rests on seven expression signatures, while the Introduction, Results and Supplemental Information describe an eleven-member panel with four positive and seven negative members. The seven matches the original seven-member panel described in SI-N21 rather than the current expanded calibration, so the sentence appears to be a version inconsistency.
**Required correction** Reconcile the number and describe the panel consistently, and state which panel is the primary calibration.

R2-m4 [Reporting consistency]
**Severity** Minor
**Affected element** The single-cell network node count and the null-network directional consistency percentage.
**Evidence pointer** SI-M4 (focused set of 239 genes; single-cell compendium row "266 focused genes (53 TFs)"); SI-N11 (266-gene focused CollecTRI GRN); SI-N14(a) ("281.0/286 (98.3%)" and later "98.5%").
**Issue** The single-cell analyses use a 266-gene set while the paper describes a fixed 239-gene focused set, and the Supplemental Information gives two different percentages for the same null-network quantity. These inconsistencies may reflect version changes, but they make it difficult to verify which network and which numbers are current.
**Required correction** Explain the 239-to-266 difference or use the fixed set, and reconcile the two percentages to a single value.

R2-m5 [Technical soundness, secondary analyses]
**Severity** Minor
**Affected element** The patient-level NetITH_E outcome association.
**Evidence pointer** Experimental procedures, NetITH computation ("it was selected on the compendium later used for the patient-level NetITH_E comparison"); SI-M4, Focused-set provenance; Results, Single-Cell and Spatial Resolution; SI-N11.
**Issue** The 239-gene focused set was selected using the same single-cell compendium that is later used as the discovery cohort for the patient-level outcome association. The text discloses this, but it does not quantify or correct for the resulting selection overlap. The single-cell association is already described as exploratory and not robust to adjustment, so this does not affect the main claims, but it weakens the specificity of that analysis.
**Required correction** Report the outcome association using a focused set selected independently of the compendium, or a nested selection on held-out patients, and state the result as a sensitivity analysis.

R2-m6 [Technical soundness and readability]
**Severity** Minor
**Affected element** Very small p-values in the single-cell and spatial analyses.
**Evidence pointer** Results, Single-Cell and Spatial Resolution; SI-N11 (GSE72056 p=2.65x10^-47); SI-N12 (Xenium p=2.07x10^-95 and Visium nominal p=8.6x10^-19).
**Issue** These p-values are computed on non-independent cells or spots and are described as descriptive in places, but the numbers are reported without a uniform marker. For a broad readership, they can be misread as inferential support for the biological claims. The spatial autocorrelation correction is a strength, but the same discipline should be applied to the reported numbers.
**Required correction** Remove cell-level and spot-level p-values where the analysis is descriptive, or print them with a fixed "descriptive, cells not independent" annotation in every occurrence, including figure legends.

R2-m7 [Claim moderation and scope]
**Severity** Minor
**Affected element** The decision-curve and nomogram material.
**Evidence pointer** Results, Quantile normalization paragraph; Supplementary Fig. 15; SI-N5; SI-N13.
**Issue** The manuscript reports apparent C-indices of 0.66 to 0.83 and decision-curve net benefit for some cancers, while the same analyses state that NetITH has no independent prognostic value after clinical adjustment and that calibration and Brier scores were not estimated. The text labels the material exploratory, but its presence in the main Results invites over-reading.
**Required correction** Move the decision-curve and nomogram analyses to the Supplemental Information, or retitle the paragraph and figure to state that these are exploratory calibration examples with no demonstrated clinical utility.

R2-m8 [Readability and scope]
**Severity** Minor
**Affected element** The NER hypothesis-generation material.
**Evidence pointer** Results, Hypothesis Generation for Entropy-Modulating Interventions; Fig. 4; SI-N10.
**Issue** Five NER modules and a main figure are devoted to predictions that are not experimentally tested, are mostly novel to DrugComb, and show no enrichment against the degree-matched null. The material demonstrates a workflow but competes with the boundary characterization for the reader's attention and lengthens an already dense paper.
**Required correction** Condense the NER section to the parts needed for the audit-list argument, move the module details to the Supplemental Information, and state the absence of enrichment in the same sentence as the prediction claim.

R2-m9 [Reproducibility]
**Severity** Minor
**Affected element** The availability statements for code and data.
**Evidence pointer** Experimental procedures, Data and code availability; SI Code Map ("Code Ocean capsule (link to be provided at submission)"); cover letter Data and code availability.
**Issue** The public repository tag and archive are described, but the archive and the Code Ocean capsule are not verifiable from the supplied materials, and the Zenodo DOI is deferred to the formatting stage. A reader cannot verify the reproducibility claims from the text alone.
**Required correction** Provide the permanent archive with a DOI and the exact repository tag at submission, and state which analyses can be reproduced from public data and which use internal intermediate files.

R2-m10 [Readability and editorial]
**Severity** Minor
**Affected element** The Supplemental Information as a submission document.
**Evidence pointer** SI-N14 heading ("reviewer-requested"); SI-N21 ("added in response to the review"); SI-N22 ("post-review supplement analyses"); SI-N11 and SI-N17 (superseded earlier results); SI-N27 (earlier version label).
**Issue** The Supplemental Information reads partly as a revision dossier. It documents internal version history and review-response context, which is valuable for transparency but not appropriate for a standalone submitted document and makes it harder for a reader to identify the current analysis set.
**Required correction** Move version history and review-response material to a separate change log, and keep the Supplemental Information to the current methods, results and provenance needed to reproduce the presented analyses.

R2-m11 [Reporting consistency]
**Severity** Minor
**Affected element** The per-drug coverage of the GDSC drug-association panel.
**Evidence pointer** Figure 2 legend, panel B; SI-N3.
**Issue** The Figure 2B legend says the per-drug correlations use all available matched cell lines, totalling 1,013 lines across the panel, but the number of lines per drug varies and is not summarized there, even though the Supplemental Information says n is reported per drug in the source tables. The FDR calls and the 286/286 directional consistency depend on per-drug coverage.
**Required correction** Add the per-drug n range and the minimum coverage rule to the figure legend, and point to the source table that reports n for each drug.

R2-m12 [Prior-work positioning]
**Severity** Minor
**Affected element** The Introduction's statement of the gap.
**Evidence pointer** Introduction; Bigger Picture ("documented cases of adoption are not assembled here").
**Issue** The Introduction asserts that the field has expanded faster than the mathematical characterization of network-state scores, but the supplied text does not summarize prior characterization or validation attempts, and the Bigger Picture explicitly declines to assemble documented cases of adoption. The gap is therefore asserted rather than demonstrated.
**Required correction** Add a short, referenced account of what prior network-entropy work did and did not characterize, or soften the gap claim to a statement that the authors are not aware of a systematic characterization of this class.

R2-m13 [Claim moderation and interpretation]
**Severity** Minor
**Affected element** The "no single TF carries the drug association" and "limited reconstructability" claims.
**Evidence pointer** Results, Limited Reconstructability and Inconsistent Transfer; SI-N9 (median mediated proportion 0.18, range up to 0.58); SI-N7 (all-TF activity linear cross-validated R2 0.52).
**Issue** The Results say no single TF explains more than 58 percent of any drug's association (median mediated proportion 0.18), and the TF-activity models explain about half of NetITH's variance, yet the narrative emphasizes irreducibility. The statements are qualified in the Results, but the balance can read as stronger than the data.
**Required correction** State the 52 percent TF-activity reconstructability alongside the irreducibility claim, and rephrase "no single TF carries the drug association" as "no single TF explains a majority of the association in the typical drug".

## Technical failings that need to be addressed before the case is established

- R2-M3 is blocking. The external-system transfer test, as described and applied, cannot establish the headline claim that NetITH fails a transfer test. This must be redefined and reanalyzed, or the claim must be removed from the Summary and cover letter and replaced with the qualified statement suggested in R2-M3.
- The other Major Concerns are not separately blocking for the bounded descriptive case, but they must be resolved for the broader significance case. R2-M1 and R2-M5 concern what is new and what determines the sign, R2-M2 concerns the validation status of the checklist that is the stated contribution, R2-M4 concerns the robustness language attached to the positive drug association, and R2-M6 and R2-M7 concern the conceptual and reproducibility claims.

## Assessment against Nature-style criteria

**Originality.** The main results are new as a case study but not as a conceptual or methodological advance. The score is a construction variant, and the manuscript's own matched comparator and published SCENT comparison show that the drug association is shared with a prior functional on the same scaffold and reverses on another scaffold. The Introduction does not clearly distinguish what NetITH adds, and the four-test list is a retrospective synthesis of familiar checks rather than a new evaluation framework. The authors' habit of following the evidence to a modest conclusion is a strength, but the originality case as written is partial and below the level implied by the framing.

**Scientific importance.** The work is a careful but bounded characterization of one network-state score in one main arena. It does not reach a conclusion of outstanding importance to the field, and it does not deliver a validated methods standard. Its value is cautionary and methodological, with a useful boundary map for this descriptor class and a checklist that may guide future evaluations. That is a legitimate contribution for a specialist or data-science readership, but it is not an advance that changes how the field measures regulatory state or drug response.

**Interdisciplinary readership.** The Bigger Picture is accessible and the negative-result message has broad rhetorical appeal, but the actual results are narrow and technical. The primary audiences are network biology, cancer pharmacogenomics, and computational methods and reproducibility. Scientists outside those areas would find the central object and the statistical apparatus hard to engage with, and the clinical relevance is explicitly disclaimed. The appeal to data scientists is real but would be stronger if the checklist were validated.

**Technical soundness.** The construct-control suite, the selection analysis, the lineage and readout checks, and the adversarial comparisons are technically strong and unusually transparent. The weak points are the transfer test (R2-M3), the interpretation of the construction-selection p-value (R2-M4), the attribution of sign changes to scaffold rather than to construction more broadly (R2-M5), the non-standard normalization and the missing mathematical characterization (R2-M6), and the gap between the reproducibility claims and the admissions in the Supplemental Information (R2-M7). The technical core is credible, but the inferential chain from the positive drug association to the transfer conclusion has weak links.

**Readability for nonspecialists.** The Bigger Picture and Highlights are clear, and the Summary is readable for a scientific audience, although it is dense with statistics. The main text is difficult for nonspecialists, with long sentences, frequent Supplemental Information cross-references and specialized terms such as Laplacian, clipped spectral entropy, partial correlation, REML and Hartung-Knapp. The terminology is not fully stable, because "clipped spectral entropy" and "von Neumann entropy" are used interchangeably despite the authors' own caveat. The tables help, and the Discussion is unusually candid, but a broad reader would struggle to follow the evidence chain without the Supplemental Information.

## Recommendation posture

Promising but broad-interest case remains underdeveloped. The bounded descriptive case is largely supported, and the manuscript is unusually honest about its limitations. The originality and importance claims are not established from the supplied evidence, and the headline transfer-test conclusion requires correction before the methodological contribution can be accepted. I would be supportive of a revision that reframes the paper around the boundary characterization and a retrospective checklist, corrects the Test 4 and construction-selection claims, and supplies the missing provenance and reproducibility accounting. I do not regard the current evidence as establishing a conceptual advance or a validated audit protocol.

---

# Reviewer 3 report

Reviewer 3

**Overall assessment**

The manuscript is a long, carefully executed and unusually candid characterization of NetITH, a clipped spectral entropy of a sample-specific signed Laplacian built on a 239-gene CollecTRI transcription-factor prior. Its most valuable content is negative and boundary-oriented. In GDSC the drug association is positive in raw form and largely disappears after lineage adjustment, is near-null on the AUC readout, does not generalize to PRISM, is weaker or lineage-fragile in CTRPv2 and CCLE NP24, does not exceed a same-gene dispersion baseline, is attenuated by growth-rate correction, and is conditional on a Laplacian construction that was selected after the association had been observed. The authors then propose a provisional four-test audit list for network-state descriptors.

Judged against Nature-style criteria, this is a careful bounded characterization rather than an outstanding advance. The technical care is high and the transparency is notable. However, the field-level premise that motivates broad relevance is asserted rather than demonstrated, the audit list is a thoughtful proposal that is neither operational nor validated beyond illustration, the clinical analyses are uniformly null and appropriately hedged but they enlarge the apparent scope without adding translational content, the main text is not readable for nonspecialists, and the public code and processed data release is promised rather than delivered. The negative-result positioning will likely persuade specialists who value methodological care, but a broad readership is more likely to read the paper as a specialized methodological caution. The manuscript is valuable as a data-science and methods contribution; a Nature-style interdisciplinary case remains underdeveloped.

This assessment is based on the manuscript text, the Supplementary Information and the cover letter only. I did not have the figure image files, the code repository, the processed data or the source data, so I could not verify the figures, the numerical claims or the reproducibility infrastructure. Conclusions that depend on those materials are identified below.

**Who would be interested in the results, and why**

- Network-science and spectral-graph researchers will find the construction-level analyses directly relevant. The paper shows how Laplacian normalization, sign handling, z-clipping and amplitude equalization change a spectral-entropy score and its external associations. The null-model suite and the demonstration that a published signaling-entropy pipeline can give an opposite-sign association on a different scaffold are useful to this audience.
- Cancer pharmacogenomics and drug-response researchers will care about the boundary matrix. Lineage confounding, readout dependence between ln(IC50) and AUC-type summaries, growth-rate correction, panel inconsistency between GDSC, CTRPv2 and PRISM, and the proliferation component of IC50 all recur in this literature. The manuscript provides a concrete worked example of how a plausible descriptor can look strong for all 286 compounds and still fail these checks.
- Computational biologists and statistical geneticists who build network-state, TF-activity or GRN-derived scores are the closest match for the proposed audit list. They would want to know which tests to run and what counts as passing. The checklist is the most transferable product in the manuscript, and Table 2 is a useful starting point.
- Methodologists, meta-researchers and data scientists interested in reproducibility and construct validity are a secondary audience. The manuscript is an unusually transparent negative case study and the documented analytic degrees of freedom are instructive. However, the paper does not assemble evidence that this failure mode is common in the field, so this audience would need to accept the premise from the introduction.
- A broad Nature-style readership would care about this work only if it delivered one of two things. Either it would need to show, with a systematic survey or a curated set of published scores, that network-state descriptors are in fact proposed as biomarkers before being characterized and that the proposed tests would change published conclusions. Or it would need to deliver a validated and operational decision procedure that nonspecialists can apply to other scores. The current manuscript asserts the first and illustrates the second without validating it.
- Clinical and translational readers will find little actionable here. The clinical associations are null or not robust, the decision-curve and nomogram analyses are exploratory, the NER outputs are hypotheses, and the spatial gradients are single-section observations. The manuscript is appropriately cautious, but the clinical content does not support a clinical readership.

My reading of the negative-result positioning is that it will persuade specialist referees because the disclosures and controls are much more thorough than usual. Outside the specialty it is likely to be seen as a methodological caution about one bespoke score rather than a general scientific result. The key sentence in this respect is the admission in The bigger picture that "documented cases of adoption are not assembled here". That admission undercuts the field-level problem statement, because the paper's broad value depends on that problem being real and consequential.

**Major strengths**

- The transparency about analytic choices and their influence on the result is exceptional. The Definition subsection states that the non-normalized construction was adopted after observing its drug association and that all headline statistics are conditional on that choice. The Construction-selection sensitivity subsection quantifies selection optimism across six candidate constructions with a label-permutation null. SI-N28 records the split-sample procedure in detail. This is the kind of disclosure that is often missing from score-development papers and it is a substantial strength.
- The construct-control suite is unusually comprehensive. It includes directed configuration-model nulls, signed-permutation nulls, an amplitude-equalized construction, random size-matched CollecTRI sub-networks, purity and depth covariates, candidate comparisons with signaling entropy and differential network entropy, a matched signaling-entropy functional on the same graph, and the published SCENT pipeline on its own scaffold. The manuscript reports enough detail in SI-N14, SI-N20, SI-N26 and SI-N23 for a reader to understand what each control does.
- The negative results are reported at full size. The PRISM null, the AUC null, the lineage-adjusted attenuation, the GSE25066 and GSE20194 nulls, the IMvigor210 null after adjustment, the single-cell signal that does not survive covariate adjustment, and the spatial gradient that does not survive block permutation are all reported with effect sizes and uncertainty. This is a genuine contribution to the descriptor-evaluation literature.
- The four-test audit list is a constructive response to the negative result. It defines estimands, designs, decision rules and reported statuses in Table 2, and it is explicitly described as provisional and illustrated rather than validated. The worked application to Teschendorff signaling entropy in SI-N23 and the six-descriptor census in SI-N20 show how the list can be used to generate a differentiated verdict profile.
- The public-data validation steps are valuable. The independent PRISM frozen-construction re-estimation, the CTRPv2 growth-rate metrics, the CCLE NP24 direction-consistency check, the external SCENT pipeline and the Perturb-seq and CRISPRi follow-ups in SI-N24 are more adversarial than most score-validation studies attempt.
- The clinical framing is restrained. The manuscript explicitly calls the score a research tool rather than a clinical assay and states that clinical adoption is not recommended at this stage. The boundary matrix in Table 1 is a useful summary for specialist readers.
- The data-resource intentions are good in design. The manuscript describes checksummed tables, a tagged code release, an environment lock, a dual Python and R implementation, consistency tests, a reproducibility report and a frozen reviewer archive. These are the right elements even though, as discussed below, they are not yet in place publicly.
- The writing is precise within individual sections and the glossary is helpful. The boundary matrix and checklist tables are clear, and the figure legends are detailed enough to indicate what each panel contains.

**Major Concerns**

R3-M1 [scientific importance / interdisciplinary readership]
**Severity** Major
**Blocking** No
**Claim pointer** The study motivates itself with a field-level claim that network-state scores are routinely proposed as biomarkers before their behaviour is characterized, and that a documented negative result plus a provisional four-test audit list has broad value for data-heavy biology.
**Evidence pointer** Manuscript, The bigger picture, first paragraph and the clause "documented cases of adoption are not assembled here"; Introduction, sentence beginning "The field has expanded faster than the mathematical characterization of these scores" and the phrase "most are proposed as biomarkers before their behaviour is characterized"; Summary final sentence; cover letter, Why Patterns.
**Concern** The broad significance rests on a premise that is asserted rather than assembled. The manuscript offers no survey, prevalence estimate or curated set of published network-state scores with documented biomarker use, and no evidence that the failure modes documented here have affected published claims or research practice. The evidence in the paper is one bespoke score, supported by a six-descriptor census and one additional published descriptor in SI-N23. The phrase "most are proposed as biomarkers" and the statement that computational biology is "full of scores" of this kind are unsupported generalizations. The paper does establish a boundary characterization of NetITH. It does not establish the field-level problem that gives the negative result its intended broad importance.
**Why it matters** Nature-style scientific importance and interdisciplinary readership depend on the paper addressing a problem that extends beyond its own score. As written, a broad reader has no evidence-based reason to care about this particular descriptor or to change practice, and the paper risks reading as a specialist methodological caution.
**Resolution test** Add a short systematic survey or curated case set of published network-state descriptors, for example five to ten scores, with evidence about how each was proposed and used. Show that the audit list changes the interpretation of at least some published claims. Alternatively, narrow the claims to the descriptor class and present the paper explicitly as a methodological case study, removing the sweeping statements about the field. If the field-level premise cannot be supported, the broad-interest case should not be retained.

R3-M2 [interdisciplinary readership / technical soundness]
**Severity** Major
**Blocking** No
**Claim pointer** The four-test audit list is presented as the study's main methodological contribution and as a protocol that "can be run on any proposed network-state score".
**Evidence pointer** Manuscript, Discussion, subsection "A four-test audit list (proposed)" and Table 2; The bigger picture, sentence introducing the audit list; SI-N20, SI-N21, SI-N23; cover letter, The proposed contribution; Table 2 labels Tests 2 and 4 as "Diagnostic (no validated gate)".
**Concern** The list is a good starting point but it is not yet operational or validated. Two of the four tests are explicitly labelled diagnostic rather than gates. The acceptance-direction calibration is weak. The expanded eleven-member panel gives sensitivity 0.5 and specificity 1.0, with an exact-binomial 95% lower bound of 0.10 on sensitivity, and the two added literature-positive controls do not reach the expected direction. The original seven-member panel separated perfectly but did not survive expansion, and a simple sum of passed tests gave a ROC AUC of 0.4. The Test 2 strength criterion had specificity 0.57 and the Test 3 calibration had specificity 0.2. The one published-descriptor worked application in SI-N23 leaves Test 4 unassessed and yields a different verdict profile. There is no guidance on how to choose the null construction, how many draws are sufficient, how to handle the approximately 19 effective drug tests, what effect-size or power thresholds apply, or how to combine the two screening rules and two diagnostics into a decision for a new descriptor. The Test 1 comparison may also be too easy to pass, because the rewired null networks preserve degree structure and expression weights and 98.3% of them are directionally positive, so a pass mainly shows that the curated topology contributes association strength rather than that the descriptor is valid.
**Why it matters** The transferable product is the basis for the manuscript's broad-interest claim. If nonspecialists cannot apply the list reliably and its discrimination is weak, the main contribution remains a NetITH-specific caution.
**Resolution test** Provide a full protocol with estimand, null design, draw counts, multiplicity handling, effect-size and power thresholds, and a reporting template. Validate the protocol on a larger pre-registered descriptor panel with known ground-truth positives and negatives, report sensitivity and specificity with uncertainty for each test and for the combined decision, and demonstrate it on several published scores in more than one arena. Alternatively, demote the list to an illustrative checklist and remove the claim that it is a general audit protocol from the title, summary and cover letter.

R3-M3 [technical soundness / claim moderation]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript presents a positive NetITH drug association as a characterized result, even though the association is conditional on an outcome-chosen construction and the authors' own analyses show no robust positive core.
**Evidence pointer** Manuscript, Definition, sentences reporting the normalized construction result median rho of -0.124 with 4 of 286 positive and the adoption of the non-normalized form after observing the contrast; Construction-selection sensitivity; Discussion, Limitations, first paragraph and the phrase "All headline statistics are conditional on the adopted (outcome-chosen) construction". SI-N18, SI-N28, SI-N26, SI-N20G and SI-N20H, SI-N3. Title, Highlights and Summary all retain positive-association language.
**Concern** The split-sample selection analysis addresses six construction variants, and it reports a selection-adjusted p of 0.002. It does not address the many other analytic choices that determine the headline value, including the 239-gene set, the drug panel, the cell-line inclusion set, the choice of GDSC ln(IC50) as the primary readout and the choice of the median per-drug correlation as the summary statistic. Moreover the selection procedure usually chose the unclipped signed construction in 99% of splits, not the primary plus or minus three construction, so the analysis demonstrates that some signed construction retains an association rather than that the primary construction is stable. The paper's own evidence shows the following. The normalized construction is null. The lineage-adjusted median association is 0.052 with 5 of 286 FDR-significant. The same-gene MAD baseline is stronger at 0.274 versus 0.232. The amplitude-equalized construction retains only 0.158. The focused set sits at the 96th percentile in a random sub-network null with empirical p of 0.042, and NetITH exceeds its same-set MAD in only 13.2% of draws. A matched signaling-entropy functional on the same scaffold gives median 0.222 with 286 of 286 positive, and the published SCENT pipeline on its own scaffold gives the opposite sign at -0.263. Together these observations support the boundary characterization but not a robust positive core. The statement that "NetITH passes Tests 1 and 3" can therefore be read as stronger evidence of validity than the authors intend.
**Why it matters** Nature-style claim moderation matters for a paper whose main selling point is honesty about limits. A broad reader may take the positive association as a real biological signal while the paper elsewhere concludes that it is not established. Framing that is more positive than the evidence allows is a major concern even when every numerical statement is correct.
**Resolution test** Rewrite the title, Summary, Highlights and section headings so that the robust conclusion is the boundary and construction dependence, with the positive association identified as a conditional observation. Extend the analytic-degrees-of-freedom accounting to the gene-set and readout choices and state the full candidate space. Provide a genuinely pre-specified, frozen-construction external test that isolates the residual positive signal, or drop the positive-association language entirely.

R3-M4 [readability for nonspecialists]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript is written for a broad interdisciplinary readership, as its front matter and cover letter state, but the main text is organized as a dense technical audit.
**Evidence pointer** Title; Summary; Results subsections "A Regulatory-Network Entropy Score" and "Drug sensitivity (GDSC)"; Discussion paragraphs; figure legends; cover letter, Why Patterns. The Results section runs to roughly 6,500 words of largely statistical prose.
**Concern** A nonspecialist cannot follow the argument. Key concepts such as spectral entropy of a signed Laplacian, eigenvalue clipping, trace normalization, cohort-level z-scoring, lineage residualization and effective independent drug tests are introduced without intuition or a worked example. The text moves rapidly among GDSC, TCGA, CTRPv2, PRISM, CCLE NP24, GSE25066, GSE20194, IMvigor210, single-cell compendia and spatial sections, and many paragraphs contain a dozen or more statistics. The central question and answer are hard to extract. The four-test audit list, which is the most transferable product, occupies one dense paragraph and Table 2 and has no conceptual workflow figure or Box. Exploratory clinical, NER and spatial analyses are interleaved with core claims, so the reader cannot easily tell what is central. The title is long and jargon-heavy, and the Highlights use technical terms such as transcription-factor network entropy and same-gene expression-dispersion baseline without explanation. The repeated hedging is honest but it further obscures the take-home message.
**Why it matters** Readability for nonspecialists is an explicit Nature-style criterion. A broad-interest claim cannot be carried by a text that is accessible only to specialists in network entropy or pharmacogenomics.
**Resolution test** Restructure the main text around three or four explicit questions and answers, move most numerical detail to the SI, add a plain-language Box or Figure explaining spectral entropy and a second explaining the four-test workflow, define the core terms once, give each section a one-sentence take-home message, shorten the title, and state clearly which analyses are core and which are exploratory. Present the boundary matrix and the audit list as the central displays rather than burying them in prose.

R3-M5 [data-resource quality / reproducibility / public-data governance]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript states that all datasets are public and cited with accessions, that custom code is available in a public repository, and that processed NetITH matrices and calibrated values are released as a community resource.
**Evidence pointer** Manuscript, Data and code availability, including the statements that dataset entries "will be finalised in the reference list at the formatting stage", that processed matrices and calibrated values "will be deposited with the final article", that the repository "will additionally be archived at Zenodo and the DOI inserted in the availability statement at the formatting stage", and that the frozen reviewer archive is available to editors and reviewers; Data sources, entry "10x Visium (BRCA, OV) and Xenium (breast IDC) public sections"; SI, Supplementary Tables preface and Code Map, including "Code Ocean capsule (link to be provided at submission)"; Data science maturity, phrase "with open code and archived inputs"; Experimental procedures, environment.yml; SI, ENVIRONMENT.txt.
**Concern** The public release is promised rather than delivered. There is no persistent identifier for the code, no license, no public access to the processed matrices or calibrated values at the time of this review, and the reviewer archive cannot be inspected in this assessment. The claim that all datasets are cited with accessions or identifiers is contradicted by the spatial datasets, which are named only by cancer type and platform. Data-use and redistribution terms for third-party resources are not specified, including the CollecTRI snapshot archived in the code repository, the IMvigor210 companion data, the CELLxGENE compendium and the GPL-3 SCENT resources that the SI says are not redistributed. The environment file is named environment.yml in the manuscript and ENVIRONMENT.txt in the SI. The manuscript also documents several superseded or erroneous earlier values in SI-N11, SI-N17 and SI-N18, which raises the premium on a clean, public, end-to-end reproduction and on a reconciliation table of superseded versus current numbers. Because the boundary characterization and the audit list are the products, stable public release is part of the scientific contribution, not an administrative afterthought.
**Why it matters** Nature-style criteria include data and code availability and reproducibility. A negative or methodological contribution is only as useful as its replicability, and public de-identified data still require clear governance statements about access terms and redistribution of derived data.
**Resolution test** Deposit the tagged code, the processed NetITH matrices, the calibrated values and the figure source data at Zenodo or another DOI-issuing repository with a license and a figure-to-command README before resubmission. Add accessions, URLs, versions and processing details for every dataset including the spatial sections. State data-use agreements and redistribution permissions for each third-party resource and confirm that no controlled-access data were used. Align all availability statements with what is actually public and reconcile environment.yml with ENVIRONMENT.txt.

R3-M6 [scientific importance / clinical and translational framing]
**Severity** Major
**Blocking** No
**Claim pointer** The manuscript presents clinical and translational analyses, including TCGA survival, neoadjuvant and immunotherapy response, nomograms, decision-curve analysis, NER intervention hypotheses and spatial gradients, as part of its central case and in its abstract.
**Evidence pointer** Manuscript, Associations with Survival and Treatment Response, including the pooled HR of 0.953 with p of 0.118, the neoadjuvant p values of 0.29 and 0.66, the IMvigor210 response OR of 0.88 with p of 0.36 and the univariable OS HR of 1.14 with p of 0.036; the nomogram and decision-curve paragraph with the phrase "a research tool, not a clinical assay"; Hypothesis Generation for Entropy-Modulating Interventions, including the DrugComb concordance of 6 of 11 permissive and 1 of 11 strict with no enrichment at p of 0.75; Single-Cell and Spatial Resolution, including the block-permutation empirical p of 0.726 and the single-section core-to-margin inversion; Discussion, translational implications paragraph.
**Concern** The clinical and translational framing is honest but it yields no validated clinical finding and does not meet clinical validation standards. There is no independent uniformly treated time-to-event cohort, no calibration slope or Brier score, no prospective validation, and the nomogram and decision-curve analyses are exploratory and driven largely by clinical variables. The NER intervention hypotheses and the spatial gradients are speculative and the manuscript says so. The large clinical content nonetheless enlarges the apparent scope of the paper and makes it less focused, while adding little for either clinical or broad scientific readers. The manuscript is right to state the caveats, but those caveats are evidence that the clinical material belongs in a clearly bounded transfer section rather than in the central claims.
**Why it matters** Interdisciplinary readership and scientific importance depend on a clear and defensible claim. Clinical readers may see an overlong null clinical study, and methods readers may see distractors from the boundary characterization and audit list.
**Resolution test** Consolidate the clinical and translational analyses into a clearly labelled transfer-probes section, keep the null result in one place, and move the nomogram, decision-curve and NER material to the SI or remove it. Reserve the abstract and Discussion for the boundary characterization and the audit list. If clinical translation is intended as a central claim, add an independent validation cohort and a proper clinical-validation framework. Otherwise, do not frame the paper around clinical relevance.

**Minor Comments**

R3-m1 [readability]
**Severity** Minor
**Affected element** Title and Highlights.
**Evidence pointer** Manuscript title and Highlights.
**Issue** The title is a long chain of technical claims and the Highlights use specialist terms such as transcription-factor network entropy and same-gene expression-dispersion baseline without context.
**Required correction** Shorten the title, use plain-language terms in the Highlights, and foreground the general lesson about construct validity and the audit list rather than the score's name.

R3-m2 [reporting]
**Severity** Minor
**Affected element** Provenance language in the SI.
**Evidence pointer** SI-N14 heading "(reviewer-requested)"; SI-N21 sentence "The expanded panel was added in response to the review"; SI-N17 sentence reporting that an earlier erroneous draft value is superseded; SI-N22 statement that the analyses were "pre-specified before execution" and were performed "in response to reviewer requests"; SI-N11 and SI-N18 statements that earlier analyses have been superseded; SI-N28 note that the earlier five-candidate run is retained.
**Issue** These statements read as revision artefacts and expose prior review history. They are scientifically useful disclosures but they belong in a provenance table rather than in the narrative of the SI.
**Required correction** Replace review-history references with neutral wording, for example "a previous analysis in this study", and add a short table that lists pre-specified, post hoc, superseded and current analyses. Keep the scientific disclosures and remove the process history.

R3-m3 [reporting]
**Severity** Minor
**Affected element** The two PRISM analyses.
**Evidence pointer** Manuscript, Drug sensitivity (GDSC), sentences reporting median rho of 0.007 for the frozen-construction re-estimation with 2 of 1,448 compounds at FDR below 0.05 and median rho of 0.002 for the earlier log2AUC analysis with 0 of 1,482 compounds at FDR below 0.05; Discussion sentence describing an "independent PRISM screen" with median rho of 0.002 and 0 of 1,482; Table 1 PRISM row reporting a median rho of approximately 0; SI-N19.
**Issue** The paper contains two distinct PRISM analyses, one archived log2AUC analysis and one frozen-construction re-estimation, and the Discussion's phrase "independent PRISM screen" is attached to the archived analysis. The Summary and cover letter mix the two values.
**Required correction** Label each analysis explicitly, describe the frozen re-estimation as the independent test, and use consistent summary values across the Summary, Results, Discussion, Table 1 and cover letter.

R3-m4 [claim precision]
**Severity** Minor
**Affected element** The claim of genomic independence.
**Evidence pointer** Manuscript, Limited Reconstructability and Inconsistent Transfer, first bullet "Genomic independence", including the phrase "shows no single-gene CRISPR or expression dependency" and the reported 109 of 18,435 genes with FDR below 0.05 and the largest effect FERMT2 with d of -0.64; SI-N7 and Supplementary Fig. 8.
**Issue** The absolute wording "no single-gene dependency" is not consistent with 109 genes differing and with the reported effect sizes. The supported claim is that no single gene explains a large share of NetITH.
**Required correction** Rephrase as limited single-gene dependence, report the 109 genes and the largest effect sizes, and state the reconstruction criterion explicitly, for example that no single gene or small panel reaches faithful reconstruction.

R3-m5 [data and code availability]
**Severity** Minor
**Affected element** Accessions for the spatial datasets.
**Evidence pointer** Manuscript, Data and code availability, entry "10x Visium (BRCA, OV) and Xenium (breast IDC) public sections"; Data sources, same entry; SI-N12.
**Issue** The spatial datasets are not identified by accession, URL, version or section identifier, so the analyses cannot be traced or reproduced from the availability statement.
**Required correction** Add the accessions or stable URLs, the versions or download dates, and the section identifiers for the Visium and Xenium datasets, and state how the spatial panels were processed.

R3-m6 [data and code availability]
**Severity** Minor
**Affected element** Repository metadata and environment specification.
**Evidence pointer** Manuscript, Data and code availability, including the tagged release and the statement that Zenodo archiving will occur at the formatting stage; SI, Code Map, including the Code Ocean capsule whose link is "to be provided at submission"; Experimental procedures, environment.yml; SI, ENVIRONMENT.txt.
**Issue** There is no persistent identifier or license for the code at the time of review, the Code Ocean link is a placeholder, and the environment file is named inconsistently.
**Required correction** Deposit the code and processed data with a DOI and a license before resubmission, remove placeholder links, and reconcile the environment file names and versions in the manuscript and SI.

R3-m7 [data governance]
**Severity** Minor
**Affected element** Ethics and data-use statement.
**Evidence pointer** Manuscript, Ethics; cover letter, Declarations; Data and code availability. The statement is that all analyses used publicly available de-identified data under their respective data-use agreements and that no new human or animal data were generated.
**Issue** The statement is generic. It does not distinguish open from controlled access, does not identify which datasets carry data-use agreements, does not address redistribution of derived data or third-party network snapshots, and does not say explicitly that no re-identification or linkage was attempted.
**Required correction** Add a short data-governance paragraph with dataset-level access status, data-use terms, redistribution permissions and a statement that no re-identification or linkage was attempted.

R3-m8 [statistics reporting]
**Severity** Minor
**Affected element** One-sided empirical and selection-adjusted p-values.
**Evidence pointer** Experimental procedures, Statistical analysis and machine-learning reporting, sentence "All p-values are two-sided unless stated"; SI-N28 statement "selection-adjusted p=0.002 (one-sided, 500 null splits)"; Table 2 and Results empirical p-values for the null tests; SI-N20 empirical p-values for the census.
**Issue** Several key null-model and selection-adjusted p-values are one-sided, but the main text does not consistently label them or state the direction of the test. The blanket two-sided statement is therefore incomplete.
**Required correction** Label one-sided empirical and selection-adjusted p-values explicitly in the Results and Table 2, state the null and alternative direction for each, and qualify the blanket two-sided statement.

R3-m9 [reporting]
**Severity** Minor
**Affected element** Interpretation of the split-sample selection analysis.
**Evidence pointer** Manuscript, Summary sentence beginning "survives split-sample selection across z-clip, sign-handling and normalization variants"; Construction-selection sensitivity; SI-N28, including the statement that the procedure chose the unclipped signed construction in 99% of splits and the plus or minus four construction in 1 percent.
**Issue** The Summary can be read as saying that the primary plus or minus three construction survived a robustness test. In fact the selection procedure moved to the unclipped construction in almost every split. The analysis addresses search over a candidate set, not the stability of the primary construction.
**Required correction** State the selected construction explicitly, explain that the analysis bounds candidate-set search rather than primary-construction stability, and adjust the Summary wording accordingly.

R3-m10 [clinical reporting]
**Severity** Minor
**Affected element** The IMvigor210 OS result.
**Evidence pointer** Manuscript, Immunotherapy (IMvigor210) and Table 1 row for anti-PD-L1, including the univariable OS HR of 1.14 with nominal p of 0.036; SI-D2.
**Issue** The OS hazard ratio is univariable, not multiplicity-controlled across the reported analyses, and the manuscript itself says it is reported for transparency and not interpreted as treatment benefit or harm. It nevertheless appears in the boundary matrix as a resistance-consistent trend and may attract more weight than its design supports.
**Required correction** Keep the result in the Results and SI as an exploratory univariable observation, remove it from the boundary-matrix summary or mark it clearly as unadjusted and non-inferential, and avoid using it to support a resistance-consistent conclusion.

R3-m11 [readability and figures]
**Severity** Minor
**Affected element** Presentation of the two central products, the boundary matrix and the four-test audit list.
**Evidence pointer** Table 1, Table 2 and main Figure 4; Discussion subsection "A four-test audit list (proposed)" and "Illustration and calibration of the audit list".
**Issue** The two most transferable outputs are a table and a dense paragraph, while the main figures are NetITH-specific panels. A broad reader is unlikely to find or retain the boundary result or the checklist.
**Required correction** Promote the boundary matrix and the audit list to a main figure or Box, add a summary figure showing the raw versus lineage-adjusted and readout-specific association, and add a schematic of the four-test workflow.

**Technical failings that need to be addressed before the case is established**

No Major Concern is assessed as blocking for the bounded-characterization case from the supplied material. The negative and boundary claims are supported by the reported controls and the manuscript is explicit about their limits. The concerns that would need to be resolved before a broad-interest Nature-style case can be established are R3-M1 and R3-M2, with R3-M3 and R3-M5 required to make the framing and the data-resource claims match the evidence. R3-M4 and R3-M6 affect accessibility and scope rather than the technical case.

**Assessment against Nature-style criteria**

**Originality.** The descriptor itself is a composite of existing ideas, namely a signed Laplacian built on a curated TF prior, a clipped spectral entropy, and cohort-level expression weighting. The manuscript is candid that the positive association is not unique to this construction. A matched signaling-entropy functional on the same graph reproduces a similar association, and the published SCENT pipeline on its own scaffold gives an opposite-sign association. The conceptual advance therefore has to be the boundary characterization and the audit list. That advance is not sharply distinguished from prior methodological good practice, and the manuscript does not compare its four tests with existing reporting or benchmarking frameworks for prediction models or tumor-marker studies. The most original element is the explicit accounting of construction search and the systematic negative characterization. Originality is moderate rather than high.

**Scientific importance.** The work reaches a careful and useful conclusion for the specific descriptor and for the pharmacology literature, namely that the association is a boundary phenomenon rather than a transferable biomarker signal. It does not reach a conclusion of outstanding importance to a broad field. The audit list could become important if it were validated and adopted, but as a provisional and illustrated list its current importance is prospective. The manuscript's own evidence that a scalar dispersion baseline matches or exceeds the score, and that the positive association is shared with a matched signaling-entropy functional, makes the specific descriptor less important than the boundary lesson. Scientific importance is therefore field-level and moderate.

**Interdisciplinary readership.** There is a plausible broad audience for a rigorous treatment of how network-state scores acquire apparent validity and how to test them. The manuscript does not yet reach that audience. It needs a demonstrated field-level problem, a validated and operational protocol, and a readable main text. The boundary matrix and the audit list are the right products for interdisciplinary readers, but they are currently presented as specialist tables and dense prose. As written, the natural readership is network science, cancer pharmacogenomics, TF-activity methods and reproducibility research.

**Technical soundness.** The technical effort is considerable and the disclosure is excellent. The construct controls, the external-panel checks, the split-sample selection analysis and the public perturbation follow-ups are all appropriate and mostly well reported. The remaining technical weaknesses are the narrow scope of the selection correction, the incomplete operationalization of the audit list, the weak calibration of that list, the missing accessions and public release, and the residual ambiguity between the two PRISM analyses. For the bounded negative claims the technical case is largely sound. For the general methodological claims it is not yet established.

**Readability for nonspecialists.** This is the weakest axis. The Bigger Picture statement is accessible but too vague to carry the paper. The Summary is dense. The Results are a long statistical audit. Terms are not introduced at an appropriate level and the central message is buried. A broad reader cannot follow the argument without specialist knowledge, and the manuscript would need substantial restructuring to meet a Nature-style readability expectation.

**Further criteria.** Reproducibility and data and code availability are asserted but cannot be verified from the supplied material; the public release should be completed with a DOI, a license and dataset accessions. Claim moderation is generally good but the positive-association framing in the title, Summary, Highlights and "passes Tests 1 and 3" language needs to be reconciled with the paper's own conclusion that no robust positive core was demonstrated. Causal language is appropriately restrained. Clinical validity is not claimed and the manuscript explicitly recommends against clinical adoption at this stage. Figures and tables can only be judged from the legends and rendered table descriptions, and those descriptions indicate that the core displays are the boundary matrix and the checklist rather than the figure panels. Ethical and governance statements are present but generic and should be made dataset-specific.

**Recommendation posture**

Promising but the broad-interest case remains underdeveloped. I would be supportive of a revised manuscript as a careful, useful boundary characterization and a provisional audit list, provided the technical and data-release concerns are resolved and the positive-association framing is moderated. I would not regard a Nature-style interdisciplinary case as established until the field-level problem is supported by assembled evidence, the audit list is operationalized and validated on more than one score, the main text is rewritten for nonspecialists, and the code and processed data are publicly released with stable identifiers and a license. The manuscript's transparency and construct-control work are notable strengths and should be preserved through revision. This is not an editorial decision.

---

# Cross-review synthesis (post-review; not shown to reviewers)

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

---

# Risk / unsupported claims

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

---

# Post-review QA

# Post-review QA

## Context isolation

- Three separate subagent contexts were created, one per reviewer, with distinct names
  `nr3-r1`, `nr3-r2` and `nr3-r3`.
- Each received the same immutable packet (`/tmp/nature_review_packet_2026-12-06.md`), the same
  three source files and the same report skeleton. The only variation was the declared emphasis
  brief.
- Each report was returned independently. No reviewer received another report, a shared ledger, a
  synthesis draft, or any hint about the other reviewers' concerns.
- The three reports were saved verbatim in separate files before any comparison. The synthesis was
  written only after all three files were frozen.

## Report freeze and preservation

| Report | Reviewer | Saved file | Size |
|---|---|---|---|
| Reviewer 1 | claim-evidence and technical validity | `R1_report.md` | 45 KB |
| Reviewer 2 | originality and prior-work positioning | `R2_report.md` | 39 KB |
| Reviewer 3 | interdisciplinary readership and significance | `R3_report.md` | 40 KB |

The reports were not edited after comparison. Duplication and disagreement were retained as
evidence of independent review.

## Severity and blocking calibration

- Reviewer 1: 10 Major Concerns, 3 of them blocking (R1-M1, R1-M7, R1-M8), and 13 Minor Comments.
- Reviewer 2: 7 Major Concerns, 1 of them blocking (R2-M3), and 13 Minor Comments.
- Reviewer 3: 6 Major Concerns, none blocking, and 11 Minor Comments.
- Minor Comments are not marked blocking in any report.
- The synthesis treats CB1 (external-system transfer and cross-cohort construction comparability)
  as the only consensus blocking concern. It records R1's blocking audit-list calibration as a
  non-consensus blocking judgment and explains the disagreement explicitly.
- The reports disagree about whether the bounded descriptive case remains viable without the broad
  transfer framing. The synthesis preserves this disagreement rather than averaging it away.

## Evidence anchoring and spot checks

- Every Major Concern and Minor Comment in the three reports carries a claim pointer and an
  evidence pointer to a manuscript section, figure, table or short quotation. References to figure
  images rely on legends and rendered table descriptions and are bounded accordingly.
- The synthesis was asked to ground itself in the frozen reports plus the supplied source files.
  Several reviewer-flagged internal inconsistencies were spot-checked in the current files and
  confirmed present, including the take-home message's "seven expression signatures" against the
  eleven-member panel, "five z-clip/sign constructions" against six candidates, the PRISM 403
  placeholder in SI-N16 against the re-obtained PRISM matrix in SI-N19, the Code Ocean placeholder
  link, the "reviewer-requested" and "post-review supplement analyses" labels in the SI, and the
  prospective Zenodo and code-release statements.
- Other flagged numeric variants may reflect different subsets, contexts or pipeline versions and
  are labelled in the risk table as reporting-integrity risks rather than as proven contradictions.
- The reviewers were instructed not to invent locations, experiments, citations, datasets or
  figure panels. No such inventions are intended in the synthesis.

## Coverage

- All three reports explicitly assess originality, scientific importance, interdisciplinary
  readership, technical soundness and readability for nonspecialists.
- The twelve-axis technical taxonomy was used as an internal coverage checklist rather than as an
  output quota. Not every axis is applicable or assessable, and the reports say so where relevant.
- No concern quota was imposed. Reviewer 3 legitimately reports no blocking concern for the bounded
  descriptive claims, and Reviewer 2 legitimately reports only one blocking concern.

## Non-invention and boundaries

- Figure image files, raw data, source data, code and external literature were not supplied.
  Assessment of those elements is marked not assessable.
- No reviewer was asked to draft a rebuttal or an editorial decision letter.
- The package does not assert a final decision or a settled fit to *Nature*.

## Style

- The reports follow the required skeleton and use stable concern IDs.
- Where a report retains dash punctuation in ordinary prose, it was left unedited to preserve the
  frozen report. The synthesis follows the packet style rules.
