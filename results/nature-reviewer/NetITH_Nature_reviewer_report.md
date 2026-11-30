---
title: "NetITH manuscript, Nature-style mock peer review package"
subtitle: "nature-reviewer skill output, 2026-11-28"
date: "2026-11-28"
documentclass: article
papersize: a4
fontsize: 11pt
geometry: "margin=2.2cm"
mainfont: "STIX Two Text"
header-includes:
  - \usepackage{booktabs}
  - \usepackage{longtable}
  - \usepackage{array}
  - \setlength{\parskip}{0.6ex}
---

# NetITH manuscript, Nature-style mock peer review package

This package was produced with the `nature-reviewer` skill on 2026-11-28. Three reviewer reports were generated sequentially in one working context with distinct preassigned emphasis briefs and frozen before any comparison. Mutual blindness across separate processes cannot be guaranteed in this environment; this limitation is disclosed rather than hidden. The forensic consistency audit was run afterwards as a separate editorial pass and its findings were not fed back into the reviewer reports.

# Review setup

- **Input scope** Full manuscript draft (`results/MANUSCRIPT_DRAFT.md`), Supplementary Information (`results/submission/Supplementary_Information.md`), cover letter (`docs/COVER_LETTER.md`), supporting inventories and the archived submission tables referenced in the text.
- **Assessment boundary** Figures were not rendered in this pass. Assessment of figure content rests on the supplied legends and captions only. Code was inspected at the level of script names and inline file references, not re-executed. Data availability is treated as claimed unless the local archive contradicts the claim.
- **Shared manuscript claim summary** NetITH is defined as the von Neumann entropy of a sample-specific Laplacian over a curated, signed CollecTRI transcription-factor target network, computed from cohort-standardized expression. The authors evaluate it in 1,013 GDSC cell lines, 11,069 TCGA samples, two neoadjuvant cohorts, an immunotherapy cohort, single-cell compendia, and spatial transcriptomics. The central claims are (1) the descriptor is mathematically well defined and construct-validated, (2) its associations are context-dependent, readout-specific, and largely non-transferable, so it is a characterized network-state descriptor rather than a biomarker, and (3) the four-test reporting protocol, topology null, scalar baseline, confounding, fixed-network transfer, is proposed as a standard for network-state descriptors.
- **Visible evidence base** Abstract and main text with quantitative results, Online Methods, the four-test protocol paragraph, limitations, SI notes SI-M1 to SI-N20, the cover letter claim set, and the post-review supplement protocol under `results/P01_supplement/P01_PROTOCOL.md`.
- **Missing materials affecting confidence** Rendered figures and their source data were not inspected. The reviewer-accessible code capsule and reproducibility report are promised in the cover letter but were not part of the local reading packet.

Preassigned emphasis briefs, set before any report was generated

- Reviewer 1 foregrounds technical soundness and technical failings.
- Reviewer 2 foregrounds originality and scientific importance.
- Reviewer 3 foregrounds interdisciplinary readership interest and readability for nonspecialists.

All three reviewers cover all five axes briefly; the brief changes weight, not coverage.

---

# Reviewer 1

Emphasis brief: technical soundness and technical failings.

- **Overall assessment** This is an unusually transparent and self-critical computational biology manuscript. The construction controls are strong, the fixed-network recomputation story is reported honestly, and the authors have already corrected their own prior construction artifact. The weakness is structural rather than numerical. The manuscript repeatedly shows that NetITH adds little measurable predictive signal over cheap baselines, and it does not yet present a single context in which NetITH uniquely succeeds. The authors argue the contribution is interpretability and a reporting protocol, which is defensible, but the central case then rests on claims the current text under-specifies.
- **Who would be interested in the results, and why** Computational biologists who build sample-level network descriptors, drug-response modellers who use GDSC-derived features, and reproducibility-minded editors who value negative characterization. The four-test protocol is directly reusable by any group proposing a network-state score.
- **Major strengths** Construct controls with pre-specified criteria, transparent artifact correction for GSE25066, honest reporting of PRISM non-replication and AUC readout specificity, quantitative decomposition of the association into sign, topology, and expression contributions, and the explicit refusal to overclaim clinical utility.
- **Major Concerns**

**Concern ID** R1-M1
- **Severity** Major
- **Blocking** Yes
- **Axis** technical soundness, novelty-significance
- **Claim pointer** The four-test protocol states NetITH "passes Tests 1 and 3, only partially satisfies Test 2, and fails Test 4", and the paper still presents the GDSC association as its main empirical anchor (manuscript, four-test reporting protocol paragraph).
- **Evidence pointer** Manuscript, Results, "Drug sensitivity (GDSC)" and "A four-test reporting protocol". The numbers are 0.232 versus 0.130 for Test 1, 0.232 versus 0.274 for Test 2, and 0.002 with 0 of 1,482 compounds for Test 4.
- **Concern** The descriptor's one strong positive association fails its own transfer test, is comparable to a scalar dispersion baseline, and carries a small incremental R-squared of 0.003. Under this evidence, the manuscript has not stated what measurable, pre-specified quantity NetITH uniquely carries. The null-model test shows topology contributes beyond a degree-preserving null, but that is a property of the construction, not a demonstrated scientific use.
- **Why it matters** The central case, a characterized descriptor worth adopting, needs at least one context where NetITH answers a question that existing baselines cannot answer. Without it, the paper is a cautionary characterization of a score that may not need to exist.
- **Resolution test** Provide one pre-specified analysis in which NetITH provides unique information, for example a conditional-independence or partial-information decomposition against expression MAD and TF-activity aggregates, or a specific treatment-response context where the network prior changes the conclusion. Alternatively, narrow the framing so the paper explicitly claims only the protocol and the cautionary lesson.

**Concern ID** R1-M2
- **Severity** Major
- **Blocking** No
- **Axis** experimental-design, reproducibility
- **Claim pointer** The manuscript reports that an earlier reduced construction of GSE25066 gave OR=1.27 per SD and that the fixed-network recomputation reversed this to OR=0.86 per SD, described as a construction artifact (Results, "Within-system chemotherapy validation").
- **Evidence pointer** Results paragraph for GSE25066, which names the two constructions, top-300 variable genes with 62 edges versus fixed 239-gene network with 213 genes and 567 edges.
- **Concern** The text explains why the fixed construction is preferred, but it does not state the selection rule that decides, before data are seen, which construction governs a new cohort. A reader cannot tell whether the fixed-network result survived a pre-specified construction or whether the construction was chosen after seeing both outcomes.
- **Why it matters** Construction-dependent sign reversal is the most consequential empirical fact in the paper. The credibility of the artifact claim depends on the selection rule being external to the outcome.
- **Resolution test** State in Methods a pre-specified construction-selection rule, and report both constructions for every neoadjuvant cohort, including the new GSE20194 analysis, with both effect estimates side by side.

**Concern ID** R1-M3
- **Severity** Major
- **Blocking** No
- **Axis** statistical-rigor
- **Claim pointer** The single-cell compendium reports patient-level NetITH_E distinguishing outcome with d=0.69, p=0.017 (Results, "Single-Cell and Spatial Resolution"), while SI-N20 reports the unadjusted logistic OR of 1.68 with p=0.027 collapsing to 1.26 with p=0.58 after adjusting for per-patient cell count.
- **Evidence pointer** Manuscript single-cell paragraph and SI-N20 section D.
- **Concern** Two different effect parameterizations, d and OR, and two different p values, 0.017 and 0.027, describe the same unadjusted comparison, and the test behind d is not named in the main text. The count-adjusted null result is one sentence in SI while the unadjusted signal remains the headline number in Results.
- **Why it matters** A reader comparing sections will see the signal and the null as conflicting unless the parameterizations and tests are reconciled and given equal prominence.
- **Resolution test** Name the exact test for d, align the unadjusted p values across parameterizations or explain the coding difference, and move the adjusted OR into the Results paragraph so the caveat carries the same weight as the signal.

**Concern ID** R1-M4
- **Severity** Major
- **Blocking** No
- **Axis** mechanism-evidence, causal-vs-correlative
- **Claim pointer** Cell-line drivers attenuate in tumours, with JUN-only R-squared falling from 0.28 in GDSC to 0.126 in TCGA under the fixed network (Results, "Limited Reconstructability and Failed Transfer").
- **Evidence pointer** Manuscript Results section "Cell-line drivers attenuate in tumours" and SI-N15.
- **Concern** The attenuation is attributed to selective environments, serum-driven growth in vitro versus hypoxia and immune pressure in situ, but the manuscript presents no discriminating evidence for that attribution. Cohort-level normalization differences, expression-measurement technology, and tumor purity could produce the same attenuation without any biological change in regulation.
- **Why it matters** The interpretive claim about transferability is the third pillar of the paper. Its stated cause currently exceeds the evidence.
- **Resolution test** Either add a discriminating analysis, such as recomputation with joint or rank-based normalization and purity adjustment on shared genes, or moderate the causal wording to an unexplained attenuation with candidate explanations.

**Concern ID** R1-M5
- **Severity** Major
- **Blocking** No
- **Axis** mechanism-evidence
- **Claim pointer** The manuscript states that GRN ablation moves NetITH by less than 1 percent for any TF while the JUN regulon explains R-squared of 0.28 in GDSC (Results, "Topology contribution, not single-gene reconstruction" and "Cell-line drivers attenuate in tumours").
- **Evidence pointer** The two Results bullets named above.
- **Concern** A reader can be confused because a TF whose regulon explains 28 percent of entropy variance should be expected to perturb the entropy when removed. The text says the relationship is inverse, JUN edge contribution and NetITH are inversely related, but the arithmetic link between the 0.28 explained variance and the sub-1-percent ablation is not shown.
- **Why it matters** Without the reconciliation, the two most prominent numbers about the same regulator appear contradictory.
- **Resolution test** Add a sentence or a supplementary derivation connecting ablation magnitude to explained variance under the inverse relationship, or rephrase the explained-variance claim so the two statements are visibly compatible.

- **Minor Comments**

**Concern ID** R1-m1
- **Severity** Minor
- **Axis** statistical-rigor
- **Affected element** Four-test protocol paragraph, Test 2 application.
- **Evidence pointer** Manuscript, four-test reporting protocol paragraph, TF-activity aggregates.
- **Issue** The protocol paragraph reports the TF-activity median drug correlation as negative 0.098 with 7 of 286 positive, while SI-N16 reports a range of negative 0.11 to negative 0.19 across three estimators. The paragraph does not say which estimator produced the 0.098.
- **Required correction** Name the estimator behind the 0.098 value or report the estimator range.

**Concern ID** R1-m2
- **Severity** Minor
- **Axis** reproducibility
- **Affected element** SI-N20 section B and the main-text meta-analysis.
- **Evidence pointer** SI-N20 section B states the decomposition covers 20 cancers while the primary meta-analysis reports 26.
- **Issue** The six-cancer difference is attributed to archived per-cancer tables, but the main text states heterogeneity was attributable to tissue lineage using the 20-cancer subset without restating this restriction in Results.
- **Required correction** Restate the k=20 restriction at the point of use in Results, or add the missing per-cancer rows to the archive and rerun.

**Concern ID** R1-m3
- **Severity** Minor
- **Axis** claim-moderation
- **Affected element** Cover letter, manuscript information section.
- **Evidence pointer** Cover letter states the paper follows a computational-discovery structure including systematic benchmarking versus 5 ITH metrics.
- **Issue** The main text shows the 5-metric benchmark mainly in a figure legend, not as a systematic Results section. The claim is stronger than the visible text.
- **Required correction** Align the cover letter with the actual depth of the benchmark or expand the Results text.

- **Technical failings that need to be addressed before the case is established** R1-M1, R1-M2, R1-M3, R1-M4.
- **Assessment against Nature-style criteria** Originality is moderate; the signed curated prior plus the protocol is a real contribution, but the descriptor class is established. Scientific importance is currently field-local because no unique use is demonstrated. Interdisciplinary readership exists for the protocol. Technical soundness is high in controls and reporting but the inference chain has the gaps listed above. Readability is good.
- **Recommendation posture** Supportive if the technical concerns are resolved. The transparency is a genuine strength, but the manuscript has not yet stated what NetITH uniquely does, and the transferability interpretation currently exceeds the evidence.

---

# Reviewer 2

Emphasis brief: originality and scientific importance.

- **Overall assessment** This is a carefully executed negative characterization of a network-state descriptor, and its honesty is exceptional. The most original element is not the entropy score, which follows established spectral-entropy practice, but the four-test reporting protocol and the demonstration that a plausible, carefully constructed descriptor can fail its own transfer test. Whether that amounts to a paper of broad significance depends on how much the community values a reusable protocol and a cautionary lesson, and the manuscript has not yet made that case sharply enough.
- **Who would be interested in the results, and why** Network scientists and computational biologists who design sample-level scores, pharmacogenomics groups who rely on GDSC-derived features, and method developers who need a worked template for construct controls. The protocol is the portable asset.
- **Major strengths** The signed permutation and degree-preserving nulls, the fixed-network artifact correction, the pre-specified post-review supplements including a second independent neoadjuvant cohort, and the disciplined claim moderation throughout the Discussion.
- **Major Concerns**

**Concern ID** R2-M1
- **Severity** Major
- **Blocking** No
- **Axis** novelty-significance
- **Claim pointer** The manuscript claims its contribution is the descriptor itself and a four-test reporting protocol for any network-state score (Introduction, final paragraph).
- **Evidence pointer** Introduction final paragraph and Discussion take-home message.
- **Concern** The protocol is asserted as a standard, but its only complete demonstration is on NetITH itself, which is circular for validation purposes. The application to TF-activity aggregates is partial, and the application to Teschendorff signaling entropy is explicitly deferred because cached files are insufficient.
- **Why it matters** The single most novel and generalizable claim of the paper is the protocol, and it is currently demonstrated on one self-selected case plus one partial case.
- **Resolution test** Complete the four tests for at least one independent published descriptor, Teschendorff signaling entropy being the natural candidate, and report all four verdicts. Or narrow the claim from a standard to a proposed template.

**Concern ID** R2-M2
- **Severity** Major
- **Blocking** No
- **Axis** novelty-significance, claim-moderation
- **Claim pointer** NetITH is presented as distinct from prior network-entropy methods through a curated, signed TF-target prior and per-sample construction (Introduction, contrast paragraph).
- **Evidence pointer** Introduction paragraph contrasting NetITH with differential network entropy, signaling entropy, differentiation-potential entropy, and SCENT.
- **Concern** The contrast is asserted but not quantified against the most relevant competitor. The manuscript does report a head-to-head with Teschendorff signaling entropy on 507 cell lines, median drug correlation 0.217 versus 0.158, but this comparison appears inside a control section rather than as a systematic benchmark, and the difference is small.
- **Why it matters** For a descriptor paper, a quantified and visible head-to-head against the closest prior method is the core originality evidence. Its current placement understates the strongest available support.
- **Resolution test** Promote the head-to-head comparison to a Results subsection with paired statistics, effect sizes, and per-drug distributions, and state explicitly which contexts, if any, NetITH wins.

**Concern ID** R2-M3
- **Severity** Major
- **Blocking** No
- **Axis** mechanism-evidence
- **Claim pointer** The Discussion states future priorities include mechanistic perturbation validation, CRISPRa and CRISPRi of JUN and FOS, and cites public Perturb-seq screens as a path (Discussion, future priorities).
- **Evidence pointer** Discussion future-priorities sentence and SI-D3 item 9.
- **Concern** All mechanistic statements in the paper are observational, and the authors acknowledge this. For a descriptor whose AP-1 dependence is a central biological claim, the absence of any perturbation-level evidence, even from public CRISPRi or Perturb-seq resources, leaves the mechanism entirely unvalidated.
- **Why it matters** Reviewers at a Nature-family journal will likely ask for at least public perturbation data before accepting the regulatory claims.
- **Resolution test** Add a public perturbation-data analysis, such as Replogle Perturb-seq or DepMap CRISPRi signatures, testing whether JUN or FOS perturbation changes the entropy-relevant expression programs in the predicted direction, or downgrade all mechanistic language to hypothesis.

**Concern ID** R2-M4
- **Severity** Major
- **Blocking** No
- **Axis** novelty-significance
- **Claim pointer** The manuscript concludes NetITH is a characterized network-state descriptor, not a biomarker (Abstract and Discussion).
- **Evidence pointer** Abstract final sentences and Discussion.
- **Concern** A paper whose primary positive association, the GDSC drug correlation, does not replicate in an independent screen and whose clinical associations are null or inconclusive must articulate a positive reuse story to matter. The current text offers interpretability and a protocol, but does not show a downstream task where the interpretability changes a decision.
- **Why it matters** Broad scientific importance requires a reader who cannot use the score to still learn something actionable. The cautionary lesson is real, but it needs to be stated as the deliverable if that is the deliverable.
- **Resolution test** Reframe the take-home around the protocol and the negative result, with a concrete example of a decision the four tests would have changed, or demonstrate one positive use case.

- **Minor Comments**

**Concern ID** R2-m1
- **Severity** Minor
- **Axis** writing-clarity
- **Affected element** Title.
- **Evidence pointer** Title, "partly transferable clinical associations".
- **Issue** The title promises clinical associations that the paper then shows to be largely absent or non-transferable. The phrase is defensible but invites a reading the manuscript itself contradicts.
- **Required correction** Consider "context-dependent and non-transferable associations" or similar, so the title matches the conclusion.

**Concern ID** R2-m2
- **Severity** Minor
- **Axis** novelty-significance
- **Affected element** Introduction contrast paragraph.
- **Evidence pointer** Introduction paragraph listing prior methods.
- **Issue** The manuscript does not cite or discuss the most recent spectral-entropy descriptor work beyond the cited classical references, which makes the novelty boundary look older than it may be.
- **Required correction** Add a short paragraph on recent descriptor-characterization literature and state the exact incremental difference.

- **Technical failings that need to be addressed before the case is established** R2-M1, R2-M2, R2-M3.
- **Assessment against Nature-style criteria** Originality is moderate to good, highest in the protocol and the negative characterization, lowest in the score itself. Scientific importance is promising but not yet demonstrated beyond the field. Interdisciplinary readership is plausible for the protocol and the cell-line transfer warning. Technical soundness is strong in controls. Readability is good.
- **Recommendation posture** Promising, but the broad-interest case remains underdeveloped. The manuscript needs either a completed protocol demonstration on an independent descriptor or an explicit reframing around the cautionary negative result.

---

# Reviewer 3

Emphasis brief: interdisciplinary readership interest and readability for nonspecialists.

- **Overall assessment** This manuscript is written with unusual clarity and intellectual honesty. A nonspecialist can follow the construction, the controls, and the conclusion that the score is a descriptor rather than a biomarker. The framing still underuses its most broadly interesting message, which is that a carefully built, mathematically clean descriptor can fail its own transfer test, and that the field needs standardized tests for network-state scores. That message currently sits in the Discussion instead of leading the paper.
- **Who would be interested in the results, and why** Beyond computational biology, anyone working on feature construction for machine learning in biology, clinical-translation reviewers, and reproducibility-focused readers. The four-test protocol reads like a checklist that could migrate into other quantitative fields.
- **Major strengths** The abstract is dense but accurate. The artifact-correction narrative is presented without defensiveness. The Discussion explicitly declines clinical adoption, which is rare and refreshing. The post-review supplement analyses show the authors pre-specify and report negative results even at their own expense.
- **Major Concerns**

**Concern ID** R3-M1
- **Severity** Major
- **Blocking** No
- **Axis** readability for nonspecialists, writing-clarity
- **Claim pointer** The Introduction opens with tumor heterogeneity and regulatory wiring, then moves to the descriptor definition, and only late in the Discussion states the general lesson (Introduction and Discussion).
- **Evidence pointer** Introduction paragraphs and Discussion take-home message.
- **Concern** A broad reader meets the mathematics before the question the mathematics answers. The most portable message, the four-test protocol and the cell-line transfer warning, is buried after fifteen sections of technical detail.
- **Why it matters** Interdisciplinary significance depends on the broad reader finding the lesson. The current ordering makes the paper look narrower than its content.
- **Resolution test** Add an opening paragraph stating the two general lessons, effective-dimensionality measurement is hard to validate, and standardized tests are needed, before the technical definition. Move the protocol summary from the end of the Discussion into the Introduction or the first Results paragraph.

**Concern ID** R3-M2
- **Severity** Major
- **Blocking** No
- **Axis** figures-and-tables, readability
- **Claim pointer** The paper reports main Figures 1 to 4, Extended Data Figures 1 to 10, and supplementary figures, and the quantitative claims depend on these displays (cover letter display-item list).
- **Evidence pointer** Figure legends and the cover letter display list. Figures were not rendered for this review.
- **Concern** Several key claims, such as the null-model contrasts, the meta-analysis forest, and the fixed-network reversal, are only evaluable through figures that were not assessable here, and the main text compresses some numbers into legends.
- **Why it matters** If the figures do not carry the denominators and intervals the text implies, the readability advantage disappears. This is flagged as a verification need rather than an identified defect.
- **Resolution test** Verify each display shows sample size, units, and uncertainty, and consider moving at least the meta-analysis forest values into a main table.

**Concern ID** R3-M3
- **Severity** Major
- **Blocking** No
- **Axis** readability, writing-clarity
- **Claim pointer** Results paragraphs carry long chains of parenthetical statistics, for example the construct-controls paragraph and the single-cell paragraph (Results).
- **Evidence pointer** Results sections "Construct Controls" and "Single-Cell and Spatial Resolution".
- **Concern** The density of inline numbers makes the prose hard to follow even for a technically literate reader, and the most important numbers, the baseline comparisons, are embedded in the middle of long sentences.
- **Why it matters** Readability for nonspecialists is a stated Nature-family criterion, and this manuscript trades it away in the Results.
- **Resolution test** Create one consolidated baseline-comparison table, MAD, TF-activity, signaling entropy, null models, and reference it from shortened prose, keeping only the headline comparisons inline.

- **Minor Comments**

**Concern ID** R3-m1
- **Severity** Minor
- **Axis** writing-clarity
- **Affected element** Terminology for entropy variants.
- **Evidence pointer** Results single-cell paragraph and SI-N15.
- **Issue** NetITH, NetITH_E, NetITH_cell, NetITH_coexpr, and Phospho-NetITH appear with a nomenclature sentence in Methods, but the variants re-enter the Results without a reminder of their definitions.
- **Required correction** Add a one-line glossary at first use in Results, or a small table of variants with their formulas.

**Concern ID** R3-m2
- **Severity** Minor
- **Axis** claim-moderation
- **Affected element** Abstract and cover letter.
- **Evidence pointer** Abstract and cover letter first paragraph.
- **Issue** The abstract says the association matches an expression-dispersion baseline in strength, while the cover letter says the baseline comparison is a limit. Both are true but the emphasis differs, and a broad reader may read them inconsistently.
- **Required correction** Harmonize the baseline-comparison wording between abstract and cover letter.

- **Technical failings that need to be addressed before the case is established** R3-M1, R3-M2, R3-M3, with the figures caveat.
- **Assessment against Nature-style criteria** Originality is moderate. Scientific importance is latent, and would surface if the framing moves to the protocol and the cautionary lesson. Interdisciplinary readership is good once the opening is fixed. Technical soundness is strong. Readability is above average but the Results density undercuts it.
- **Recommendation posture** Well written and honest. Recommend major textual restructuring around the two general lessons, with the figure verification caveat.

---

# Cross-review synthesis (post-review; not shown to reviewers)

- **Consensus strengths** Exceptional transparency and claim moderation, strong construct controls, honest artifact correction, pre-specified post-review supplements with negative results reported at the authors' own expense, and a clearly articulated four-test protocol.
- **Consensus blocking concerns** R1-M1 is the only blocking concern, and it is a single-reviewer blocking concern rather than consensus. The manuscript has not stated a measurable quantity that NetITH uniquely carries, and its one strong association fails its own transfer test. The synthesis view is that this can be resolved either by one positive use case or by an explicit reframing around the protocol and the cautionary lesson.
- **Other consensus major concerns** The protocol demonstration is incomplete on independent descriptors, raised by Reviewer 1 in minor form and by Reviewer 2 as R2-M1. The mechanistic attribution exceeds the evidence, raised by Reviewer 1 as R1-M4 and by Reviewer 2 as R2-M3. The single-cell parameterization inconsistency, R1-M3, is single-reviewer but technically consequential. The positive-use-case gap appears in R1-M1 and R2-M4 and is therefore a two-reviewer consensus concern.
- **Where emphasis differs across reviewers** Reviewer 1 weighs inference-chain integrity most heavily. Reviewer 2 weighs the novelty and significance of the protocol versus the score. Reviewer 3 weighs framing and readability. They converge on the same underlying problems from different angles, which supports treating them as real rather than stylistic.
- **Forensic consistency findings** These are editorial-pass findings, not reviewer consensus. Confirmed internal error, the construct-controls paragraph states the signed construction accounts for most of the association strength while its own chain, sign-null 0.016, unsigned 0.174, signed 0.232, attributes only 0.058 of the 0.216 total gain to the sign step, about 27 percent, with topology and expression accounting for the remaining 0.158. Unresolved input needed, the manuscript states 239 nodes and 64 plus 175 focused genes, but the archived focused-gene list contains 238 lines, and GSE20194 reports 224 of 238 while GSE25066 reports 213 of 239. Aggregation ambiguity, the subgroup meta-analysis decomposes 20 cancers while the primary meta-analysis reports 26, and the six-cancer difference is only partially explained. Provenance gap, the test behind the single-cell d of 0.69 with p of 0.017 is not named in the main text, and the unadjusted p differs from the logistic p of 0.027 without explanation. Provenance gap, the single-cell paragraph reports 113 patients while the outcome-annotated analysis uses 105, with the drop explained only in SI. Passed, pooled fixed-network OR arithmetic, JUN R-squared values across main text and SI-N15, GSE25066 counts, and the panel-surrogate numbers reconcile.
- **Minor revision checklist** Name the estimator behind the negative 0.098 TF-activity value. Restate the 20-cancer restriction at the point of use. Align the cover letter benchmark claim with the visible Results. Harmonize baseline-comparison wording between abstract and cover letter. Add a glossary of entropy variants at first use. Reconsider the title phrase "partly transferable clinical associations". Add a recent-literature paragraph for descriptor characterization. Verify figure denominators, intervals, and units when figures are rendered.
- **Broad-interest / significance readout** The protocol and the cell-line transfer warning are the portable assets. With the framing moved to these two items and one unique-value demonstration or explicit reframing, the paper becomes a genuinely useful cautionary contribution. Without them, it reads as a careful characterization of a descriptor the field may not need.
- **Most important issues to resolve before a strong Nature-style case is established** Resolve R1-M1 by unique-value evidence or reframing. Complete the four-test demonstration on Teschendorff signaling entropy. Reconcile the single-cell effect parameterizations and prominence. Moderate the transferability causal attribution. Move the general lessons to the opening for broad readership.

# Risk / unsupported claims

- The claim that regulatory attenuation reflects selective environments, hypoxia and immune pressure, is unsupported by discriminating evidence and is an interpretive overreach.
- The statement that tissue lineage explains meta-analysis heterogeneity rests on a 20-cancer decomposition of a 26-cancer primary analysis, and is therefore provisional until the archive covers all 26 cancers.
- The four-test protocol is called a proposed standard, but its independent-descriptor demonstration is incomplete.
- Figure-dependent claims were not assessable because figures were not rendered in this pass.
- Reviewer reports were generated sequentially in one context. Mutual blindness across separate processes cannot be guaranteed and is disclosed here rather than asserted.

*Report generated with the `nature-reviewer` skill. This is a mock peer review for pre-submission self-assessment, not an editorial decision, and it does not state that the manuscript belongs in Nature.*
