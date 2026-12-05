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
