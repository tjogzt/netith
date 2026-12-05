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
