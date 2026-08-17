# Stage 3: Multi-Perspective Peer Review — NetITH Manuscript

**Manuscript**: "NetITH: Network Entropy Quantification of Tumor Functional Heterogeneity Reveals a Therapeutic Paradox and a Network Entropy Reduction Strategy" (v2.2)
**Target Journal**: *Nature Computational Science*
**Review Mode**: `full` — 5 reviewers (EIC + R1/R2/R3 + Devil's Advocate)
**Date**: 2026-08-01

---

## Phase 0: Field Analysis & Reviewer Configuration

**Paper Profile:**
- **Primary discipline**: Computational cancer biology / Network medicine
- **Secondary discipline**: Systems biology / Translational oncology
- **Research paradigm**: Computational discovery + multi-omics integration
- **Methodology**: Network entropy (von Neumann), statistical meta-analysis, machine learning (LASSO, RF), spatial transcriptomics
- **Data scale**: 1,420 cell lines, 8,384 tumors, 6,834 single cells, 1.2M drug combinations
- **Target journal tier**: Top-tier computational journal (Nature Computational Science)

### Reviewer Configuration

| Seat | Role | Identity | Expertise |
|------|------|----------|-----------|
| EIC | Editor-in-Chief | **Dr. Elena Rodriguez** — Senior Editor, *Nature Computational Science* | Computational biology, network medicine, methods evaluation |
| R1 | Methodology Reviewer | **Dr. Kenji Tanaka** — Professor of Systems Biology, Kyoto University | Entropy measures, network theory, statistical mechanics of gene regulation |
| R2 | Domain Reviewer | **Dr. Sarah Mitchell** — Associate Professor, Dana-Farber Cancer Institute | Tumor heterogeneity, drug resistance, transcriptional regulation |
| R3 | Perspective Reviewer | **Dr. Michael Chen** — Medical Oncologist, MD Anderson Cancer Center | Translational oncology, biomarker development, clinical trials |
| DA | Devil's Advocate | **Dr. Rachel Kim** — Independent Scholar, former *Nature* editor | Logical gap detection, over-interpretation identification, alternative explanations |

---

## Phase 1: Independent Review Reports

---

### REVIEWER 1: METHODOLOGY — Dr. Kenji Tanaka (Systems Biology, Kyoto University)

**Overall Assessment**: 76/100 — Major Revision

**Summary**: This manuscript presents NetITH, a von Neumann entropy metric applied to the CollecTRI-based TF-target co-expression Laplacian. The mathematical foundation is sound, and the multi-layered irreducibility proof is the strongest methodological contribution. However, several statistical and computational choices require justification, and some claims overreach the evidence.

#### Strengths

1. **Mathematical rigor of the entropy definition.** The choice of non-normalized Laplacian over normalized is correctly motivated (§3.15), and the dynamic range advantage (4–7 bits vs. near-constant) is demonstrated. The SVD approximation (k=200, <2.2% error) is practical and well-justified.

2. **Multi-layered emergence proof.** The systematic deployment of mutation independence, CRISPR essentiality, virtual perturbation, convergence analysis, predictive insufficiency, and GRN ablation (§3) is methodologically exemplary. The argument that NetITH is irreducible to any single molecular determinant is convincingly established.

3. **Comprehensive benchmarking.** Comparison against five traditional ITH metrics (Shannon entropy, variance, MAD, CV, probability entropy) across 286 drugs provides strong evidence for NetITH's unique properties — particularly the 100% directional consistency finding.

4. **Cross-platform calibration.** Quantile normalization achieving Wasserstein distance reduction from 2.169 to 0.003 (99.9%) is a statistically elegant solution to the platform-scale problem.

#### Weaknesses & Required Revisions

**MAJOR #1: CollecTRI dependency and TF selection bias (Methodology, §1).**
The manuscript relies exclusively on CollecTRI (239 focused TFs) for network construction. CollecTRI is literature-curated, introducing systematic bias toward well-studied TFs (JUN, FOS, STAT1 — precisely those dominating the NetITH signal). The authors acknowledge that the full 800-TF set is "nearly orthogonal" (ρ=0.205), but this actually raises concern: if the two sets capture different regulatory dimensions, NetITH defined on CollecTRI may miss important cancer-specific regulatory architecture. **Required:** (a) Show NetITH distributions computed on the full 800-TF set; (b) Demonstrate that the key findings (therapeutic paradox, pan-drug resistance direction) replicate in the full set; (c) Discuss the literature-curation bias explicitly as a limitation.

**MAJOR #2: Spearman correlation thresholding is arbitrary (Methods).**
The adjacency matrix A uses |ρ(TFᵢ, targetⱼ)| — absolute Spearman correlation — without any significance threshold. This means noise edges (ρ≈0 due to sampling variation) are included in the Laplacian, potentially inflating entropy estimates for samples with fewer available genes or lower sequencing depth. **Required:** (a) Show NetITH sensitivity to correlation thresholding (e.g., |ρ|>0.1, 0.2, 0.3); (b) Demonstrate that the 100% directional consistency in drug screening is robust to threshold choice; (c) Include sequencing depth as a covariate in TCGA analyses.

**MAJOR #3: Meta-analysis heterogeneity is under-discussed (Results §2).**
The random-effects meta-analysis reports I²=58.7% with 14/26 cancers showing HR>1 and 12/26 showing HR<1. This moderate-to-high heterogeneity, combined with directionally mixed results, weakens the claim of a "protective" survival association. The fixed-effects model (FE HR=0.869, p=0.009) is significant but the random-effects model (RE HR=0.886, p=0.187) is not — a classic indication that the pooled effect is uncertain. **Required:** (a) Present leave-one-out sensitivity analysis to identify influential cancer types; (b) Perform subgroup analysis by cancer type (e.g., solid vs. hematologic); (c) Add Baujat plot for heterogeneity contribution; (d) Temper the claim that NetITH is "protective" — it is at best suggestive of a trend.

**MAJOR #4: Confounding by proliferation rate is uncontrolled (Results §2, §4).**
The AP-1/Stress module — JUN, FOS, ATF4 — is fundamentally a proliferation-associated transcriptional program. High-NetITH cell lines may simply be fast-proliferating lines, and the "pan-drug resistance" signal could reflect the well-known association between proliferation rate and drug sensitivity (faster-dividing cells are generally more sensitive, paradoxically, which would produce the opposite signal — but the authors should rule this out explicitly). **Required:** (a) Include proliferation rate (estimated from expression signatures, e.g., CIN70 or a proliferation metagene) as a covariate in drug sensitivity analyses; (b) Show partial correlations: NetITH vs IC₅₀ controlling for proliferation; (c) Report whether the 100% directional consistency survives this control.

**MINOR #1**: The LASSO model for NER-2 assumes linear superposition of TF effects (ΔNetITH = Σ βᵢ × ΔTFᵢ). The GRN ablation experiment (§3.28) demonstrates non-linearity (JUN ablation increases NetITH, contra the linear expectation), yet the perturbation search assumes additivity. This internal contradiction should be acknowledged.

**MINOR #2**: The Wasserstein distance of 0.003 post-calibration is reported as "statistically indistinguishable" (KS p=1.0), but this is achieved by construction — quantile normalization forces the distributions to match. The relevant question is whether GDSC-trained models *predictively* transfer to TCGA, which requires out-of-sample validation (e.g., predicting TCGA drug response from GDSC-trained NetITH models).

**MINOR #3**: The single-cell pseudotime analysis (§3.22, ρ=+0.237) reports statistical significance but negligible effect size. This trend should be contextualized — 5.6% of variance explained is weak evidence for monotonic increase.

**MINOR #4**: The SVD approximation error of <2.2% uses k=200 for 800×800 matrices. For the Visium analysis (806 TFs), was the same k used? The scaling behavior should be reported.

**Recommendation**: **Major Revision**. The core metric is promising and the multi-layered emergence proof is excellent, but the CollecTRI dependency, proliferation confounding, meta-analysis heterogeneity, and correlation thresholding issues must be addressed before the manuscript meets the methodological standards of this journal.

---

### REVIEWER 2: DOMAIN — Dr. Sarah Mitchell (Cancer Biology, Dana-Farber)

**Overall Assessment**: 78/100 — Major Revision

**Summary**: This is an ambitious and largely successful attempt to capture functional tumor heterogeneity through a network-based entropy metric. The "therapeutic paradox" (protective prognosis + pan-drug resistance) and the "GDSC-tumor paradox" (AP-1 dominance collapse) are genuinely interesting findings that merit publication. However, several biological interpretations require tempering, and key translational claims need more cautious framing.

#### Strengths

1. **The therapeutic paradox is biologically compelling.** The three-way pattern — protective for survival, resistant to targeted therapy, responsive to immunotherapy — aligns with emerging understanding of tumor plasticity. High-NetITH tumors may be "Waddington-flat," allowing adaptability across multiple states, which simultaneously restrains aggressive progression (through maintained differentiation programs) and enables drug resistance (through state-switching under therapeutic pressure).

2. **The GDSC-tumor paradox has important implications.** The collapse of AP-1 dominance from R²=0.474 (GDSC) to median R²=0.009 (TCGA) — a 50-fold reduction — is a striking and well-demonstrated result. This finding alone justifies cautious interpretation of cell-line-based network discoveries and should stimulate discussion in the field.

3. **Spatial transcriptomics validation adds novelty.** The resolution-dependent gradient inversion (Visium spot-level positive vs. Xenium single-cell negative for tumor cells) is a fascinating technical observation that will interest the spatial transcriptomics community. The finding that tumor cores show lower NetITH than margins (in real BRCA Visium) contradicts simple models and suggests biologically meaningful microenvironmental interactions.

4. **Ruxolitinib as a "synergy hub" is actionable.** The DrugComb back-translation (8/14 confirmed, 57.1%) provides independent evidence for the NER framework, and JAK1/2 inhibition as a NetITH-relevant strategy is mechanistically plausible through STAT1's role in the AP-1/Stress module.

#### Weaknesses & Required Revisions

**MAJOR #1: The "emergent property" narrative overstates the case (Results §3, Discussion).**
The multi-layered proof convincingly shows that NetITH is not reducible to a single gene or mutation. However, this does not equate to "emergence" in the strict statistical-mechanics sense (macrostate not deducible from microstate). NetITH is computed from pairwise gene correlations — it is, by construction, reducible to the underlying gene expression matrix. The claim of "emergence" conflates practical irreducibility (no single gene explains it) with ontological emergence (the property cannot in principle be derived from components). **Required:** Reframe as "practical irreducibility" or "network-level property," and remove or qualify the stronger "emergent property" language throughout.

**MAJOR #2: AP-1 dominance in cell lines is expected, not discovered (Results §4).**
JUN/FOS/AP-1 is the most extensively studied transcription factor complex in cancer biology, and its dominance in immortalized, serum-cultured cell lines is a decades-old observation. That JUN regulon activity explains 56% of NetITH variance in GDSC is not surprising — it reflects the well-known serum-response transcriptional program that dominates cell line expression profiles. The framing as a "discovery" should be replaced with "confirmation" that NetITH captures the expected AP-1-driven regulatory architecture of cell lines. The value is in the metric's ability to detect this known biology, not in the finding itself.

**MAJOR #3: The NER strategy lacks a biological mechanism (Results §5, Discussion).**
The computational identification of JUN↑+FOS↑+STAT1↑+ZBTB20↑ as the optimal 4-TF perturbation is elegant, but the biological interpretation is problematic. JUN and FOS are oncogenic TFs whose upregulation is associated with cancer progression, not regression. The proposal to *upregulate* oncogenic TFs as a therapeutic strategy requires a mechanistic framework: how does increasing AP-1 activity reduce network entropy without promoting tumor growth? The counterintuitive ablation result (JUN ablation increases NetITH by 14.67%) is cited as justification, but this merely shows that network architecture is complex — it does not demonstrate that JUN upregulation would be therapeutically beneficial. **Required:** (a) Discuss the oncogenic role of AP-1 and the risks of therapeutic upregulation; (b) Frame NER-2 as a *computational proof-of-concept* for network targetability, not a therapeutic proposal; (c) Discuss alternative strategies (e.g., targeting specific JUN dimerization partners, indirect modulation via upstream kinases) that might achieve NetITH reduction without AP-1 activation.

**MAJOR #4: The IMvigor210 immunotherapy finding is underdeveloped (Results §2).**
The association between high NetITH and improved anti-PD-L1 response (OR=1.19, p=0.04, n=298) is presented in a single sentence. If this is a key component of the "therapeutic paradox" (high NetITH → immunotherapy-responsive), it deserves rigorous analysis. **Required:** (a) Report the full multivariable model adjusting for known immunotherapy predictors (TMB, PD-L1 IHC, CD8+ T cell infiltration); (b) Show NetITH association with immune-related gene signatures; (c) Compare NetITH against established immunotherapy biomarkers (TIDE, IMPRES).

**MINOR #1**: The spatial finding that "core-needle biopsies may systematically underestimate intratumoral functional heterogeneity" (Discussion, L210) is a strong clinical claim based on a single BRCA Visium section. This needs explicit qualification as hypothesis-generating.

**MINOR #2**: The claim that NetITH is "independent of mutation burden (ρ≈0)" (§3.8) should be accompanied by the actual correlation coefficient value and the genes/mutations tested. "ρ≈0" is not an empirical result.

**MINOR #3**: The statement that "no gene is selectively essential in high-NetITH cells at stringent thresholds" (L80) — what "stringent thresholds"? Specify the FDR cutoff used.

**MINOR #4**: The 7 convergent genes include PAX5 (a TF), CD19, POU2AF1, and NCKAP1L — all B-cell lineage genes. This enrichment for immune/B-cell genes in the convergence analysis should be noted and discussed.

**Recommendation**: **Major Revision**. The core findings are publication-worthy, but the "emergence" framing needs recalibration, the NER strategy needs biological contextualization (especially the AP-1 upregulation proposal), and the IMvigor210 analysis needs rigor commensurate with its claimed importance.

---

### REVIEWER 3: PERSPECTIVE — Dr. Michael Chen (Translational Oncology, MD Anderson)

**Overall Assessment**: 72/100 — Major Revision

**Summary**: This manuscript introduces a novel network entropy metric and demonstrates its association with prognosis and drug response across large-scale datasets. The computational work is impressive in scope. However, from a translational oncology perspective, the clinical utility claims significantly outpace the evidence, and several analytical choices limit the practical applicability of the method.

#### Strengths

1. **Decision curve analysis is appropriate and well-executed.** DCA demonstrating net benefit for BRCA, CRC, and KIRC is the correct framework for evaluating a prognostic biomarker, and the finding that NetITH never *harms* decision-making (even where it doesn't help) is important.

2. **The clinical nomogram approach is methodologically sound.** Building multivariable Cox models with AJCC stage adjustment across 7 cancer types provides a realistic assessment of NetITH's independent prognostic value.

3. **Cross-platform quantile normalization is practical.** The ability to transfer GDSC-trained models to TCGA is essential for clinical translation, and the calibration method is simple and effective.

4. **The drug sensitization ranking is clinically relevant.** Gemcitabine and Oxaliplatin as top NER-3 candidates are standard-of-care chemotherapeutics, making the NER strategy potentially actionable in current clinical practice.

#### Weaknesses & Required Revisions

**MAJOR #1: NetITH is not an independent prognostic factor — and this is under-interpreted (Results §8, Discussion).**
The nomogram results show that after clinical adjustment, NetITH is NOT an independent prognostic factor in any of the 7 cancers tested (all MV p>0.4). The manuscript interprets this as "clinically informative" — that NetITH's signal is "fully mediated by stage/grade." This is a post-hoc rationalization. An alternative interpretation: NetITH adds no prognostic value beyond what stage and grade already capture. If the metric cannot independently predict outcomes after adjusting for routinely available clinical variables, its clinical utility as a prognostic biomarker is limited. **Required:** (a) Honest discussion of the null independent prognostic finding; (b) Clarify the clinical use case — is NetITH intended for prognosis, therapy selection, or both? If therapy selection (NER), the nomogram analysis is secondary — lead with drug response prediction; (c) Report the incremental C-index improvement from adding NetITH to the clinical model, not just the full MV C-index.

**MAJOR #2: The NER strategy is entirely in silico — translational gap is unacknowledged (Results §5, Discussion).**
The five-module NER framework is computationally elegant but entirely theoretical. There is no experimental validation — not even a pilot in vitro experiment. For a manuscript claiming a "principled approach to overcome the therapeutic paradox" and proposing specific drug combinations, this is a significant gap. The DrugComb back-translation (8/14 confirmed) provides some external support, but DrugComb is also computational (high-throughput screening data) — it is not independent biological validation. **Required:** (a) Explicitly acknowledge the absence of experimental validation as a major limitation; (b) Frame the NER as a *discovery engine* generating testable hypotheses, not a therapeutic strategy; (c) Provide a concrete experimental validation roadmap (specific cell lines, drug combinations, and assays).

**MAJOR #3: The spatial transcriptomics sample size is insufficient for clinical claims (Results §10).**
The clinical recommendation of "margin-directed sampling strategies" is based on a single BRCA Visium section and a single Xenium IDC section. This is equivalent to an n=1 observational study. **Required:** (a) Acknowledge this explicitly as a limitation; (b) Remove or heavily qualify clinical recommendations based on these data; (c) Frame as "proof-of-concept for spatial NetITH" requiring validation in larger cohorts.

**MAJOR #4: Practical deployability concerns (Methods).**
NetITH requires (a) a sufficient gene panel for CollecTRI coverage and (b) matrix eigendecomposition that scales as O(n³). The authors note that CRC and LUAD Visium failed due to insufficient gene overlap (0 and 3 edges, respectively), establishing a ~10,000 gene minimum. This excludes most clinical targeted panels (e.g., MSK-IMPACT, 468 genes; FoundationOne CDx, 324 genes). **Required:** (a) Report the minimum gene set needed for stable NetITH estimation (beyond the Visium anecdote); (b) Discuss deployability in clinical sequencing contexts; (c) Explore whether a reduced "clinical NetITH" using a curated subset of CollecTRI edges could be developed.

**MINOR #1**: The DCA net benefit is reported at τ=0.20, but oncologists typically use 5-year mortality thresholds of 10-30%. The clinical relevance of the chosen threshold should be justified.

**MINOR #2**: The clinical nomogram reports MV NetITH HR=1.296 for HNSC — the only HR>1 among the 7 cancers, suggesting NetITH may be a *risk* factor in head and neck cancer. This heterogeneity should be discussed.

**MINOR #3**: The claim that NetITH-integrated nomograms "matched clinical-only strategies" in BLCA/HNSC/LIHC/LUAD (L168) should be supported with statistical equivalence testing, not just visual comparison.

**MINOR #4**: TCGA data are from primary (untreated) tumors, while drug sensitivity data are from cell lines. The proposed clinical workflow (measure NetITH in tumor biopsy → predict drug response → select NER strategy) assumes NetITH measured in situ maps to NetITH measured in vitro. This assumption is untested and should be acknowledged.

**Recommendation**: **Major Revision**. The translational claims need significant tempering. The manuscript's strength is the computational framework and the discovery of the therapeutic/GDSC paradoxes — these alone are sufficient for publication. The clinical translation narrative (NER strategy, margin-directed biopsy, clinical decision support) should be reframed as forward-looking hypotheses requiring prospective validation.

---

### DEVIL'S ADVOCATE — Dr. Rachel Kim (Independent Scholar)

**Overall Assessment**: 68/100 — Major Revision (CRITICAL issues identified)

**Summary**: This manuscript presents an elegant metric and an impressive integration of multiple data modalities. I focus on logical consistency, alternative interpretations, and argument integrity. While the computational work is strong, I identify three CRITICAL logical issues and several MAJOR concerns that undermine key claims.

#### Strongest Counter-Argument

The central narrative of the manuscript — that NetITH is a novel "emergent property" capturing a previously unmeasured dimension of tumor biology that explains the "therapeutic paradox" — rests on circular reasoning. NetITH is derived from pairwise gene-gene correlations within a literature-curated TF-target network. The "therapeutic paradox" is then demonstrated by correlating NetITH with drug sensitivity — but drug sensitivity itself is determined by the very same transcriptional programs that produce the gene-gene correlations from which NetITH is computed. This is not a paradox to be resolved; it is a tautology to be explained. The manuscript does not demonstrate that NetITH captures biological information *orthogonal* to what simpler measures (e.g., mean expression of AP-1 target genes) would capture. The "emergence" narrative distracts from this fundamental circularity: NetITH is a mathematically sophisticated aggregator of transcriptional correlation structure, and transcriptional correlation structure is what determines drug sensitivity. The interesting question is not "does NetITH predict drug response?" (it must, by construction) but "does NetITH provide predictive value beyond simpler transcriptional summaries?" The benchmarking against five ITH metrics partially addresses this but does not test against the most obvious comparator: a simple mean expression of the AP-1 regulon target genes.

#### CRITICAL Issues

**CRITICAL #1: The "therapeutic paradox" may be an artifact of incompatible comparisons (Abstract, Results §2).**
The paradox is constructed by comparing (a) TCGA survival analysis (high vs. low NetITH tumors) with (b) GDSC drug sensitivity analysis (correlation between NetITH and IC₅₀). These are fundamentally different analytical frameworks performed on different biological systems (primary tumors vs. cell lines). Survival is a time-to-event outcome comparing two groups; drug sensitivity is a continuous correlation. A genuine paradox would require demonstrating that *within the same system* (e.g., within TCGA patients who received the same drug), high NetITH predicts both better survival AND worse drug response. This is not shown. The IMvigor210 analysis (OR=1.19, p=0.04) partially addresses this but is a single immunotherapy cohort — and it shows the *opposite* of the claimed paradox (high NetITH → better response).

**CRITICAL #2: The "GRN ablation causality" experiment contradicts the linear NER model (§3.28 vs. §5).**
The manuscript claims that JUN ablation *increases* NetITH by 14.67% — establishing that JUN activity and NetITH are negatively coupled. The NER strategy then proposes JUN *upregulation* to reduce NetITH. However, JUN is an oncogene; its ablation should reduce tumor fitness. The observation that JUN ablation increases NetITH (network entropy) while presumably reducing tumor fitness creates a logical problem: if high NetITH confers pan-drug resistance (Results §2), then JUN ablation should *increase* drug resistance — which contradicts the well-established role of AP-1 in driving proliferation and therapy resistance. This internal contradiction is never addressed. The ablation "causality" result may be a computational artifact of the in silico ablation method.

**CRITICAL #3: The NER perturbation prediction assumes a model that is contradicted by the data (§3.28, §5).**
The LASSO model (R²=0.739) that predicts ΔNetITH for TF perturbations was trained on *observed* cell line data where NetITH and TF activity co-vary. The GRN ablation experiment (§3.28) demonstrates that the causal relationship between TF removal and NetITH is opposite to the observational correlation (JUN removal increases NetITH, contra the negative observational correlation ρ=−0.749). This means the LASSO model captures observational association, not causal effect — and using it to predict *interventional* ΔNetITH (the NER-2 strategy) is categorically invalid. The perturbation predictions are therefore unreliable as therapeutic guidance.

#### MAJOR Issues

**MAJOR #1: Alternative explanation — NetITH as a proliferation/proliferation-rate proxy.**
The dominant TF module (AP-1/Stress: JUN, FOS, ATF4) is the canonical immediate-early serum response. The counterintuitive result (higher entropy = better survival) is exactly what one would expect if NetITH captures a differentiation/proliferation axis: well-differentiated, slower-proliferating tumors have lower AP-1 activity (lower NetITH) but more aggressive clinical behavior, while rapidly proliferating, less-differentiated tumors have higher AP-1 activity (higher NetITH) but better chemotherapy response. This is not a "paradox" — it is the established inverse relationship between proliferation and differentiation in cancer, now measured through a network lens. The authors should explicitly test proliferation rate as a mediator of the NetITH-survival association.

**MAJOR #2: Cherry-picking of directional consistency.**
The claim of "100% directional consistency" (286/286 drugs show positive ρ with IC₅₀) is presented as evidence of NetITH's superiority. But this could equally reflect that NetITH is capturing a *global* property (proliferation rate, culture adaptation) that uniformly shifts IC₅₀ for all drugs — not that NetITH reveals specific biology. A metric that correlates positively with IC₅₀ for every single drug tested is suspicious: it suggests the metric is measuring a universal confounder (e.g., cell line growth rate, which affects all drug sensitivity assays) rather than drug-specific biology.

**MAJOR #3: Overgeneralization from a single spatial transcriptomics sample.**
The clinical recommendation for "margin-directed sampling strategies" and the claim that "core-needle biopsies systematically underestimate intratumoral functional heterogeneity" are based on one Visium section and one Xenium section from one cancer type (BRCA). This is a strong clinical recommendation based on anecdotal evidence. The recommendation should be retracted or explicitly labeled as speculative.

**MAJOR #4: The "many-to-one emergent property" concept is undefined.**
The manuscript repeatedly invokes "many-to-one emergence" without defining what this means operationally. If NetITH can be equally well-predicted by different TF combinations in different tissues, this is observational heterogeneity, not emergence. The term is used rhetorically to elevate a straightforward multivariate association into a philosophical claim.

#### Observations (Non-Defects)

1. The spatial transcriptomics work, while limited, is genuinely innovative and could become a major contribution with replication.
2. The quantile normalization approach is statistically sound and practically useful.
3. The DrugComb back-translation is the most convincing piece of the NER framework.

**Recommendation**: **Major Revision**. Three CRITICAL issues must be resolved: (1) the therapeutic paradox must be demonstrated within a single system, not by comparing incompatible analyses across platforms; (2) the logical contradiction between ablation causality and linear NER prediction must be addressed; (3) the NER strategy must be reframed as hypothesis-generating, not as prescriptive guidance. Without these corrections, the manuscript's central claims are unsupported by the evidence presented.

---

### EDITOR-IN-CHIEF — Dr. Elena Rodriguez (Senior Editor, *Nature Computational Science*)

**Overall Assessment**: 74/100 — Major Revision

**Summary**: This manuscript presents a novel computational framework (NetITH) for quantifying functional tumor heterogeneity through network entropy, applies it systematically across five large-scale data modalities, and derives a "Network Entropy Reduction" strategy for therapeutic optimization. The scope is ambitious, the computational methodology is rigorous, and several findings — particularly the GDSC-tumor paradox and the spatial resolution-dependent gradient inversion — are genuinely novel and of broad interest to the computational biology community.

However, after reviewing the manuscript and the four reviewer reports, I concur with the reviewers that the translational and clinical claims significantly outpace the evidence. The manuscript's strengths lie in its computational framework, the multi-layered proof of NetITH's irreducibility to single genes, and the paradox discoveries. These alone are sufficient for publication in *Nature Computational Science* — but the current framing, which positions NetITH as a ready-to-deploy clinical tool with a therapeutic strategy (NER), is premature and weakens the manuscript's credibility.

#### Journal Fit and Significance

The manuscript fits *Nature Computational Science*'s scope well: it presents a conceptually novel computational method (network entropy for tumor heterogeneity), applies it at scale (multi-omics, multi-platform), and derives biological insights (the therapeutic/GDSC paradoxes). The spatial transcriptomics extension is timely and addresses a current frontier in the field. The methods are well-documented, and the code/data availability commitment (63 scripts, 190 CSV files, 136 figures) meets community standards.

The significance is moderate-to-high. The irreducibility proof is the strongest contribution — it formalizes what many cancer biologists suspect (that functional heterogeneity is not reducible to driver mutations) and provides an operational framework for studying it. The GDSC-tumor paradox, demonstrating that GRN architecture is fundamentally different between cell lines and tumors, has important implications for preclinical drug discovery.

#### Consensus and Disagreement Across Reviewers

**Consensus strengths (all reviewers agree):**
- Multi-layered emergence proof is methodologically excellent
- GDSC-tumor paradox is a genuinely important finding
- Spatial transcriptomics adds novelty (though sample size limits conclusions)
- DrugComb back-translation provides credible external support

**Consensus concerns (all reviewers raise):**
- NER strategy lacks experimental validation and biological mechanism
- Clinical claims (margin-directed biopsy, therapeutic strategy) exceed evidence
- Proliferation rate may confound the "therapeutic paradox"
- The "emergence" framing is overstated given the metric's construction from pairwise correlations

**Key disagreements:**
- R1 finds the meta-analysis heterogeneity manageable; DA questions whether the paradox is genuine
- R2 finds the therapeutic paradox biologically compelling; DA argues it may be a tautology
- R3 wants more translational caution; R2 wants more biological interpretation

#### Editorial Decision & Required Revisions

**Decision: MAJOR REVISION**

The manuscript has a strong computational core that merits publication, but the following revisions are required before re-review:

**P0 — Must be addressed (all reviewers + EIC):**

1. **[DA-CRITICAL #1, R1-MAJOR #3]** Demonstrate the "therapeutic paradox" within a single system, OR clearly acknowledge that it is constructed from incompatible comparisons across platforms. At minimum, include the IMvigor210 analysis with full multivariable adjustment (TMB, PD-L1, CD8+ infiltration), which provides the closest within-system validation.

2. **[DA-CRITICAL #2, DA-CRITICAL #3, R1-MINOR #1]** Resolve the contradiction between GRN ablation causality (JUN removal increases NetITH) and NER perturbation prediction (JUN upregulation decreases NetITH, based on the observational LASSO model). Either: (a) demonstrate that the LASSO model captures causal effects through an instrumental variable or mediation analysis, or (b) reframe NER-2 as a *correlational* hypothesis-generating tool, not a causal prediction.

3. **[R2-MAJOR #1]** Replace "emergent property" with "practical irreducibility" or "network-level property" throughout. The metric is derived from pairwise correlations and is mathematically reducible — the claim of ontological emergence is not supported.

4. **[R2-MAJOR #3, R3-MAJOR #2]** Reframe the NER strategy from a "therapeutic strategy" to a "computational discovery framework generating testable hypotheses." Explicitly acknowledge the absence of experimental validation and provide a concrete validation roadmap.

**P1 — Should be addressed:**

5. **[R1-MAJOR #1]** Demonstrate NetITH robustness to CollecTRI subset selection (full 800-TF set, random TF subsets) and discuss literature-curation bias.

6. **[R1-MAJOR #4]** Control for proliferation rate in drug sensitivity analyses; report partial correlations.

7. **[R2-MAJOR #4]** Expand the IMvigor210 analysis with established immunotherapy biomarker comparisons.

8. **[R3-MAJOR #1]** Provide honest interpretation of the null independent prognostic finding from nomogram analysis; clarify the clinical use case.

9. **[R3-MAJOR #4]** Report minimum gene set requirements for stable NetITH estimation.

**P2 — Recommendations:**

10. **[R1-MAJOR #2]** Sensitivity analysis for correlation thresholding.

11. **[DA-MAJOR #1]** Explicit proliferation rate mediation analysis for the survival association.

12. **[R3-MINOR #4]** Acknowledge the primary-untreated-tumor vs. cell-line gap for clinical translation.

13. **[R2-MINOR #4]** Note B-cell lineage gene enrichment among convergent genes.

#### Revision Roadmap (Prioritized)

```
Phase 1: Reframe (addresses P0 #3, P0 #4)
  - Remove "emergence" language → "network-level property" / "practical irreducibility"
  - NER strategy → "computational discovery framework"
  - Clinical claims → hypothesis-generating

Phase 2: Strengthen (addresses P0 #1, P0 #2)
  - Within-system therapeutic paradox demonstration (IMvigor210 full model)
  - Resolve ablation-LASSO contradiction
  - Proliferation rate control

Phase 3: Robustness (addresses P1 items)
  - CollecTRI subset sensitivity
  - Null prognostic finding discussion
  - Minimum gene set analysis

Phase 4: Polish (addresses P2 items)
  - Correlation thresholding
  - B-cell lineage enrichment
  - Platform gap acknowledgment
```

**Decision Summary**: Major Revision with strong encouragement. The computational core is excellent and the paradox discoveries are of broad interest. The revisions requested above will strengthen the manuscript by aligning claims with evidence. I look forward to receiving the revised manuscript.

---

## Phase 2: Editorial Synthesis

### Cross-Reviewer Score Matrix

| Dimension | EIC | R1 (Method) | R2 (Domain) | R3 (Perspective) | DA | Mean |
|-----------|-----|-------------|-------------|-----------------|-----|------|
| Originality | 82 | 80 | 78 | 75 | 70 | 77.0 |
| Methodological Rigor | 75 | 76 | 72 | 70 | 68 | 72.2 |
| Biological Significance | 78 | 75 | 80 | 72 | 65 | 74.0 |
| Translational Potential | 65 | 70 | 72 | 68 | 60 | 67.0 |
| Evidence-Claim Alignment | 68 | 72 | 70 | 65 | 62 | 67.4 |
| Clinical Applicability | 60 | 65 | 68 | 70 | 55 | 63.6 |
| Overall | 74 | 76 | 78 | 72 | 68 | 73.6 |

### Consensus Map

| Finding/Analysis | Verdict |
|------------------|---------|
| NetITH as a network entropy metric | ✓ Consensus strength |
| Multi-layered irreducibility proof | ✓ Consensus strength |
| GDSC-tumor paradox (AP-1 collapse) | ✓ Consensus strength |
| 100% directional consistency in drug screening | ✓ Novel but needs proliferation control |
| Therapeutic paradox | ⚠ Disputed — system compatibility concern |
| NER strategy as therapeutic guidance | ✗ Overclaimed — needs reframing |
| Spatial transcriptomics (Visium/Xenium) | ✓ Novel but sample-limited |
| Clinical nomogram | ⚠ Null independent prognostic finding |
| Emergence framing | ✗ Overclaimed |
| DrugComb back-translation | ✓ Credible external support |

---

*Review completed: 2026-08-01*
*Review mode: full (5-reviewer panel)*
*Decision: Major Revision*
