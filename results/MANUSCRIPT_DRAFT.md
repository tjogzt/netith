# Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state


---

**Authors**: Tao Zhu

**Correspondence**: zhutao@tjh.tjmu.edu.cn

**Affiliations**:
1. Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
2. Key Laboratory of Cancer Invasion and Metastasis (Ministry of Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China

**ORCID**: 0009-0001-0779-2245



---

## ABSTRACT

Tumour transcriptomes differ not only in abundance but in how transcription-factor–target interactions are engaged. We define NetITH as the von Neumann entropy of a sample-specific Laplacian on a CollecTRI TF–target graph (239 nodes) with cohort-level expression weights, and evaluate it in 1,013 cell lines, 11,069 tumours and 31,777 single cells. NetITH is independent of mutation burden. It tracks higher drug IC50 for all 286 GDSC compounds (276 with FDR<0.05), yet the effect size matches an expression-dispersion baseline and incremental R² is 0.003. In TCGA the survival association is directionally protective but inconclusive (HR=0.83, p=0.12); a neoadjuvant cohort trends in the opposite direction to cell-line resistance. Cell-line TF coefficients do not transfer to tumours (*JUN*-only R² 0.28→0.007). Predicted drug combinations show no DrugComb enrichment (p=0.75). NetITH is therefore a characterized network-state descriptor, not a biomarker. We distill a four-test reporting protocol for such descriptors.
---

Tumour heterogeneity — the coexistence of distinct cellular states within a single neoplasm — has been a recognized challenge in oncology since Nowell's clonal evolution model [1]. The genomic dimension of heterogeneity (point mutations, copy-number alterations, structural variants) has been extensively mapped by large-scale initiatives such as TCGA [2], yet genomic measures do not fully explain the functional states that determine therapy response; genetic and non-genetic diversity jointly shape tumour evolution [3]. Two tumours with similar mutational landscapes can follow different clinical trajectories, implying that regulatory organization — how genes are wired into transcription-factor (TF)–target networks and how those networks are engaged — carries independent information.

Existing transcriptome-based measures capture only part of this functional dimension, and each has a specific limitation. Expression variance and Shannon-entropy descriptors treat genes as independent entities, ignoring network structure. Network-entropy methods incorporate structure but typically scaffold it on generic protein-interaction or expression-derived graphs. Three contrasts with our quantity are immediate: (i) object — differential network entropy [4], intra-tumour signalling entropy [5], differentiation-potential entropy [6] and signal-transduction entropy [7] measure network-level dispersion or cell potency, whereas NetITH is a sample-level regulatory-state descriptor; (ii) scaffold — they use general PPI or co-expression graphs, NetITH uses a curated, signed TF–target prior; (iii) level — single-cell entropy (SCENT) [8] is a per-cell potency score, not a sample-level score. Expression dispersion metrics such as the median absolute deviation (MAD) capture overall transcriptional noise but are structurally blind; we report both the null-model topology contribution and the simple-baseline comparison rather than claiming superiority over either. Dynamic GRN-inference approaches (CellOracle [9]; Dictys [10]) reconstruct regulatory programs from single-cell data but are not designed as sample-level regulatory-state descriptors, and are seldom evaluated across bulk, single-cell, and spatial platforms; TF-activity estimators built on the same prior (decoupleR [11]; CollecTRI [12]) summarise per-TF activity but do not provide a graph-level state descriptor — and, as we show, activity aggregates point in the opposite direction for drug response (median ρ=−0.10 vs +0.23; SI-N16) — which is the quantity we target. Genomic ITH, expression heterogeneity, cell-state diversity, and regulatory-network entropy are distinct, often conflated constructs; our target quantity is the effective dimensionality of a sample's regulatory graph.

The gap we address is a curated, TF–target-prior-based spectral measure that can be computed per sample and whose mathematical properties, clinical associations, and cross-system stability are characterized explicitly. We introduce NetITH, the von Neumann entropy of a sample-specific, CollecTRI-informed [12] TF–target regulatory-graph Laplacian, and address three pre-specified questions: (i) does NetITH have mathematical and construct validity — is it a well-defined graph-spectral quantity, stable under network definitions, and irreducible to simple expression statistics? (ii) is NetITH associated with drug response and clinical outcome, and are these associations context-dependent? (iii) do the regulatory determinants of NetITH transfer across models (cell lines, tumours, single cells, spatial sections)? Network Entropy Reduction (NER) and spatial transcriptomics are presented as secondary extensions that generate testable hypotheses rather than as core claims. Our contribution is the descriptor itself and a four-test reporting protocol (null-model, scalar-baseline, confounding, fixed-network) for any network-state score.

## RESULTS
Results are organized by the three pre-specified questions above: construct validity (first section), context-dependent associations (second), and transferability (third); hypothesis generation and spatial extensions follow. In brief, NetITH is mathematically well defined but context-dependent: its regulatory determinants and clinical associations do not transfer across systems, no single gene or small panel reconstructs it, and it adds only modest signal over simple dispersion baselines.

### A Regulatory-Network Entropy Score
**Definition.** NetITH is the von Neumann entropy [13] of the non-normalized Laplacian[14] [15]  of a CollecTRI-informed [12], sample-specific TF–target weighted graph. For each sample, every curated TF→target interaction contributes the edge weight |w|·|z(TF)|·|z(target)|, where w is the signed CollecTRI interaction weight and z is the standardized expression (z-scored across samples within the reference cohort — GDSC or TCGA — clipped to [−3, 3] to bound outliers; NetITH is therefore a reference-cohort-normalized score, not an absolute biological quantity, and cross-cohort comparison requires calibration, below); **L** = **D** − **A**, and the entropy is H = −Σ λ̃ᵢ log₂ λ̃ᵢ over eigenvalues normalized by the trace (equation (1); Extended Data Table 1). The absolute value |w| is taken because von Neumann entropy requires non-negative weights on the (symmetrized, undirected) Laplacian; the signed direction of the curated prior is therefore not encoded in the entropy itself (a signed-edge sensitivity analysis is in SI-N16). The non-normalized Laplacian was chosen over its normalized counterpart for its superior dynamic range (4–7 bits vs near-constant values) and because, on degree-heterogeneous regulatory graphs, the normalized Laplacian shows reduced cross-sample variation (CV 0.019 vs 0.039) and no drug association (median ρ=−0.13 vs +0.23 across the 286 compounds; SI-N18). A focused set of 239 CollecTRI genes (64 TF-role and 175 target-role genes; present and variably expressed in the assayed transcriptomes) was used for primary analyses; the full 800-TF set is weakly correlated with it (ρ=0.205) — different network definitions capture distinct constructs rather than serving as interchangeable robustness checks; within a fixed definition, directionality was largely preserved under random 50% TF subsets and across correlation thresholds (|ρ| = 0–0.3), although association strength and absolute values scale with TF-set size (SI-M1). SVD approximation (k=200, <2.2% reconstruction error; entropy error ≤0.022 bits) enables scaling beyond 1,000 genes; normalized entropy H/log₂n (log₂r maximum with r the effective rank) is reported where cross-platform comparison is attempted (Online Methods). Spatial analyses use a co-expression variant of the same entropy (Aᵢⱼ = |ρ(TFᵢ, targetⱼ)| over spatial neighbors; **W** = **AA**ᵀ; SI-M2). We use an explicit nomenclature (Online Methods, Extended Data Table 1): NetITH_bulk (sample-level |w|·|z|·|z′| Laplacian), NetITH_coexpr (|ρ| co-expression, W=AAᵀ, spatial), NetITH_cell (per-cell |z|·|z′|), patient-level NetITH_E (Shannon entropy of the within-patient NetITH_cell distribution), and Phospho-NetITH (bulk construction on phosphoproteomics). The constructions are related but distinct statistics; absolute values are not directly comparable across constructions. Fig. 1 summarizes the construction, the cohort distributions, the tumour-versus-normal positive control, and the null-model contrast — establishing at the outset that the score is computable, discriminating, and topology-sensitive.

**Basic properties.** NetITH spans 5.05–6.73 (median 5.70) in GDSC (n=1,013) and 1.71–3.63 (median 2.96) in TCGA (n=11,069); the ~1.9-fold scale difference motivates cross-platform calibration (below). NetITH is independent of mutation burden (ρ≈0), of CNV entropy (TCGA ρ=0.088; GDSC ≈0.11), of methylation entropy (TCGA ρ=−0.108), and of all 170 COSMIC Cancer Gene Census genes (FDR<0.05) — it is not a proxy for genomic instability. Proliferation controls attenuate but do not abolish the drug-sensitivity association (SI-N3). Phospho-NetITH correlates moderately with expression NetITH (ρ=0.52) but does not improve drug-sensitivity prediction (SI-N1).


### Construct Controls
NetITH's associations survive four construct-level controls. First, a degree-preserving random-network null model (50 rewired networks with identical degree sequences) gives median drug-association ρ=0.130 (range 0.049–0.199) versus 0.232 for the curated CollecTRI topology (empirical p=0.000, z=3.45, p=5.7×10⁻⁴; Fig. 1d) — the edge set, not degree or expression magnitude alone, carries the association (SI-N14). Second, a simple dispersion baseline: NetITH correlates moderately with expression MAD (ρ=0.335 GDSC; 0.225 TCGA), and its drug associations remain directionally positive for 284/286 compounds after MAD partial adjustment (261 FDR<0.05), but incremental prediction over lineage and expression features is small (ΔR²=0.003) — the network prior contributes interpretability, not accuracy (SI-N14). Third, no confounding by tumour purity or sequencing depth: NetITH is orthogonal to five published purity estimates (|ρ|≤0.093) and to a depth proxy (ρ=−0.114; median per-cancer −0.025; SI-N14). Fourth, construct orthogonality: NetITH is weakly correlated with STRING-based signaling entropy [7] (ρ=0.193, n=507 GDSC lines; Extended Data Fig. 6) and with the 800-TF formulation (ρ=0.205), confirming distinct constructs rather than interchangeable robustness checks.

### Context-Dependent Associations with Survival and Treatment Response
To address question (ii), we asked whether NetITH is associated with drug response and clinical outcome, and whether the direction of association depends on the treatment context.
**Multi-cancer survival meta-analysis (TCGA).** A random-effects meta-analysis (DerSimonian-Laird [17]; Fig. 2a) across 26 TCGA cancer types (9,633 patients, 3,073 events) estimated the high-vs-low NetITH hazard ratio at RE HR=0.827 [0.651–1.051] (p=0.121; I²=60.0%) and FE HR=0.852 [0.742–0.978] (p=0.023); direction was protective in 14/26 cancers (significant in KIRC, LAML, LGG, LUSC, KIRP; risk in OV, BRCA, PAAD). The estimate was stable under Hartung–Knapp correction (95% CI 0.645–1.062) and leave-one-cancer-out analysis (HR 0.79–0.89) — directionally protective but inconclusive.

**NetITH vs. TMB.** TMB (MC3 non-silent, 9,104 samples) and NetITH are orthogonal in tumours (ρ=0.026), replicating the GDSC finding (ρ=−0.017). In per-cancer continuous Cox models, the NetITH meta-analysis showed RE HR=0.964 [0.923–1.008] (p=0.109) with zero heterogeneity (I²=0%), whereas TMB yielded RE HR=1.059 [0.958–1.171] (p=0.263) with high heterogeneity (I²=70.2%) and extreme per-cancer swings (KIRC HR=2.38; ACC HR=2.08; BLCA HR=0.71) — NetITH effects are stable across cancers while TMB effects are tissue-dependent. Neither metric was independently prognostic after adjustment for age, stage, and sex (TMB in BLCA, SKCM, KIRC only), consistent with NetITH's signal residing in treatment-response contexts.

**Drug sensitivity (GDSC).** Higher NetITH was associated with higher ln(IC50) for all 286 compounds analysed (median ρ=0.232; 276 with FDR<0.05; Fig. 2b). Effect sizes were largest for DNA-replication inhibitors (temozolomide, d=0.58; oxaliplatin, d=0.63), mitotic inhibitors (BI-2536, d=0.55), and chromatin-modifying agents (CPI-637, d=0.54). The direction persisted within all 20 lineages and after lineage adjustment (264/286 drugs, ρ>0), although residual lineage confounding cannot be excluded [18]. Drugs were highly inter-correlated (median |ρ|=0.43; ≈19 effective independent tests), so the 276 FDR calls reflect drug classes (SI-N3)

**Immunotherapy (IMvigor210).** Among 298 patients with response annotation (Fig. 2d), NetITH trended toward worse anti-PD-L1 response (OR=0.88 per SD [0.39–1.16], p=0.36) and worse survival (HR=1.18 [1.00–1.39], p=0.051; n=348); NetITH was null in multivariable analysis while TMB dominated (Extended Data Table 2).

**Within-system chemotherapy validation (GSE25066).** In the GSE25066 neoadjuvant cohort [19] (508 profiled; 306 with pCR annotation; Fig. 2c), higher NetITH associated with higher pathological complete response: OR=1.27 per SD [0.93–1.74] (p=0.13), significant in the MD Anderson component (OR=1.44, p=0.050); pCR rates rose monotonically across NetITH tertiles (14.7/17.6/23.5%) and DRFS was neutral (HR=1.11, p=0.32; Supplementary Table 26, Extended Data Fig. 9). TCGA treatment-stratified analysis was inconclusive (treated HR=0.845, p=0.081; untreated HR=1.002; interaction p=0.54; SI-N6). These associations are heterogeneous, built on cross-platform comparisons; uniform-treatment cohorts are needed to resolve them (directional analyses under strong assumptions are in SI-N2).


### Limited Reconstructability and Failed Transfer
To address question (iii), we asked whether NetITH can be reconstructed from single genes or small panels, and whether its regulatory determinants transfer across platforms. NetITH is a network-level property that cannot be reduced to any single molecular determinant; four groups of evidence support this practical irreducibility:
- **Genomic independence.** (Fig. 3a) NetITH is uncorrelated with mutation burden (0/170 COSMIC Cancer Gene Census genes FDR<0.05), CNV entropy, and methylation entropy, and shows no single-gene CRISPR or expression dependency: 109/18,435 genes differ between high- and low-NetITH lines (largest *FERMT2* d=−0.64; Fig. 3b), no gene changes NetITH by |Δ|>0.5 under expression stratification (Fig. 3c), and 62 genes are concordant across both perturbation modalities, 11 of which are immune- or B-cell-lineage genes (Fig. 3d; specifications in SI-N7).
- **Predictive insufficiency.** (Fig. 3e) A top-1,000-gene Lasso reaches R²≈0.34 in-sample (CV 0.21) and a 4-TF random forest 0.71, but 4-TF LASSO under nested cross-validation collapses to out-of-fold R²=0.04, and GDSC-trained coefficients do not transfer to GSE25066 (ρ=−0.06, p=0.32); ≥5,000 genes are required for stable estimation, so clinical panels cannot support NetITH (SI-N8).
- **Topology contribution, not single-gene reconstruction.** (Fig. 3f,g) GRN ablation moves NetITH by <1% for any TF (*JUN* +0.74%; *FOS*/*STAT1*/*SPI1* −0.9%), opposing the observational associations; the curated topology contributes beyond a degree-preserving null (Construct Controls).
- **No single TF carries the drug association.** In drug-level mediation analyses no single TF explains more than 58% of any drug's NetITH association (median 0.18), and perturbation effects on NetITH correlate negatively with drug sensitivity for 99.7% of drugs (SI-N9; Supplementary Table 23).


- **Cell-line drivers do not transfer to tumours.** (Fig. 3h) In GDSC the *JUN*/AP-1 regulon [22] dominates NetITH (*JUN*-only R²=0.28, rising to 0.60 with all focused TFs under LASSO and 0.82 under random forest) although *JUN* expression itself is uncorrelated with NetITH (ρ=0.037) — it is the network context of *JUN* activity, not its abundance, that matters; TF–TF correlation clustering identifies three modules (AP-1/Stress, Epigenetic/Developmental, Differentiation) with the AP-1/Stress module contributing a median ~50% of explained variance in TCGA (SI-N15). Across 32 TCGA cancer types, *JUN*-only R² collapses to a median 0.007 (~40-fold) and per-TF coefficients are uncorrelated across platforms (median ρ≈0): module-level shared architecture coexists with TF-level non-transferability, so transfer to tumours requires re-estimating the TF→entropy mapping rather than re-using cell-line coefficients.

### Hypothesis Generation for Entropy-Modulating Interventions
If no single TF reconstructs NetITH, can combinations of TFs or drugs shift it? NER is a five-module hypothesis-prioritization workflow (Fig. 4) ranking candidate interventions from observational GDSC data; all outputs are priorities for experimental testing, not validated strategies (SI-N10):
Within the five-module NER workflow (module definitions in SI-N10; Extended Data Fig. 4), drug-combination stratification was strongest for Bortezomib+Tretinoin (d=1.69) and the TF-combination search ranked *JUN*+*FOS*+*STAT1*+*ZBTB20* top for NetITH lowering. Database concordance (DrugComb v1.4 [23]): of 154 predicted pairs, 11 matched database pairs — 6/11 (54.5%) concordant under a permissive synergy threshold and 1/11 (9.1%) under a strict threshold — but degree-matched permutation and cell-line-level analyses showed no enrichment (p=0.75; p=0.97).

NER-1, NER-3, and NER-4 converge on DNA-replication and chromatin-modifying agents from independent search strategies, strengthening confidence in these classes.


Quantile normalization harmonizes the GDSC–TCGA scale difference (Wasserstein 2.79→0.002; KS p=1.0; Extended Data Fig. 10A) without establishing biological transferability of trained models; calibrated values for 12,687 samples are released as a community resource (Supplementary Table 19; SI-N4). Decision-curve analysis showed net benefit over treat-all in BRCA, CRC, and KIRC but not BLCA, HNSC, or LUAD (cancer-type-dependent utility; Supplementary Table 20; SI-N5), and NetITH-containing nomograms reached apparent C-index 0.66–0.83 across 7 TCGA cancer types without independent prognostic value after clinical adjustment (Extended Data Fig. 10C; SI-N13) — a research tool, not a clinical assay.

### Single-Cell and Spatial Resolution
Bulk NetITH conflates cell types; single-cell data resolve its regulatory architecture. In 900 GSE131907 epithelial cells (lung adenocarcinoma; 6,834 cells after QC, from 58 samples of 44 patients), NetITH shows no overall association with diffusion pseudotime (ρ=−0.015, p=0.66; per-origin associations are directionally mixed: positive in mBrain and lung origins, negative in PE/mLN/tL/B; SI-N11). Edge-level analysis of 656 CollecTRI regulatory edges in high- versus low-NetITH cells showed no qualitative rewiring: zero sign reversals and only 10 group-specific edges (mean Δ|ρ|=0.0105; SI-N11). Across a 7-cancer scRNA-seq compendium (24,943 cells, 113 patients), patient-level NetITH_E distinguished favourable from unfavourable outcome (d=0.69, p=0.017; β≈−0.99), directionally consistent with TCGA; a co-expression formulation (which removes TF–target directionality) reproduced the direction with attenuated, statistically inconclusive signal (d=0.22, p=0.37; ρ=0.34 between formulations; Supplementary Table 25; SI-M2) — the construct is sensitive to network-construction choice, so the two formulations are reported separately rather than as mutual replication.


Spatially, on a BRCA Visium section (3,377 spots; Supplementary Fig. 1a), spot-level NetITH is lowest in the tumour core and peaks at the invasive margin (ρ=+0.152, p=8.6×10⁻¹⁹), inversely correlated with B-cell and CAF scores; at Xenium single-cell resolution the tumour-intrinsic gradient is inverted (core→margin ρ=−0.091), indicating that spot-level signal is dominated by interface microenvironmental cells (SI-N12). These are single-section case studies without biological replication; the ovarian negative control and CRC/LUAD coverage failure (0–3 edges; ≥10,000 genes required) delimit the assay's domain, and the gradient inversion is a hypothesis for multi-section validation, not a tissue-biology conclusion.


## DISCUSSION
The central observation is context dependence: NetITH trends protective for survival in some cancer types and the neoadjuvant cohort, yet is resistance-associated in cell lines and neutral-to-opposite in immunotherapy; the evidence spans platforms: higher NetITH tracked higher pCR in GSE25066 (OR=1.27 per SD; MD Anderson OR=1.44, p=0.050) and better outcome in single cells (d=0.69, p=0.017). IMvigor210 showed non-significant, resistance-consistent trends, and an independent PRISM screen showed no NetITH–sensitivity association (median ρ≈0; SI-N19) — together suggesting the GDSC resistance association is cell-line- and assay-specific. Mechanistically, high-NetITH tumours may preserve differentiation while enabling adaptation; proliferation mediates only a minority of the drug association (SI-D1). NetITH was uncorrelated with EMT (ρ=0.03, p=0.37, GDSC), weakly negatively with stemness [24] (ρ=−0.14, TCGA), and showed no enrichment for persister programs [18,19] (Fisher p=0.96; Extended Data Fig. 7) — it captures effective dimensionality rather than a plasticity pathway (SI-D1; Supplementary Table 15).

Relative to existing heterogeneity metrics, NetITH occupies a distinct axis — orthogonal to genomic ITH and weakly correlated with STRING-based signaling entropy (Construct Controls) — and is more stable across cancers than TMB as a survival predictor (I²=0% versus 70.2%). The network prior changes what the score *means*: interpretability, not accuracy, is its contribution (Construct Controls).

The von Neumann entropy of a regulatory-graph Laplacian offers a transferable template for quantifying the effective dimensionality of any molecular interaction system—protein, chromatin, or metabolic—given a curated interaction backbone and per-sample activity measurements. The CollecTRI-based implementation is deliberately simple and transparent; the trade-offs are curation bias and network-completeness dependence, documented in SI-D2.

Limited cross-context reconstructability acts as a design principle. Nine independent lines of evidence show that no single gene or clinical panel reconstructs NetITH faithfully across contexts. Single-gene biomarkers are unlikely to substitute for network-level descriptors of drug response; NER accordingly targets TF combinations by design.

The limited transferability of cell-line regulatory determinants has translational implications. The collapse of AP-1 dominance from cell lines to tumours (*JUN* R² 0.28→0.007 in TCGA) reflects different selective environments — serum-driven growth in vitro versus hypoxia and immune pressure in situ — and warns that cell-line-derived models, including NER predictions, require tissue-specific recalibration before transfer to in vivo contexts.

NER generates ranked, testable hypotheses (e.g., TF-combination overexpression, sensitization to DNA-damaging agents, chromatin-modifying combinations) with threshold-dependent database concordance in DrugComb (6/11 permissive; 1/11 strict) as computational support; direct CRISPRa *JUN*/*FOS* upregulation is not prioritized for first-line experimental testing because the ablation direction opposes the observational prediction and causal support is lacking. All predictions require prospective experimental validation. NetITH added only modest predictive increment for ln(IC50) beyond lineage and expression features (ΔR²=0.003; SI-N3); we did not analyse the CTRP or PRISM pharmacogenomic panels because their curated response profiles were not accessible under this project's data arrangements, so cross-dataset confirmation of the GDSC associations remains open. Future priorities are within-system clinical-trial validation, panel-compatible surrogate development, and experimental perturbation tests (SI-D3). The spatial gradient inversion (see Spatial Transcriptomics above) is a single-section observation; whether sampling strategy should account for it is an open question that would require paired core-and-margin sampling in prospective cohorts before any biopsy recommendation.

The direction of the NetITH association is system- and context-dependent (Table 2):

| System / context | Association | Evidence |
|---|---|---|
| Cell lines (GDSC) | resistance (higher IC50) | 286/286 positive; 276 FDR<0.05 |
| Cell lines (PRISM) | none | median ρ≈0; 0/1,482 FDR<0.05 |
| Tumours, untreated course (TCGA OS) | directionally protective (n.s.) | RE HR=0.83, p=0.12 |
| Tumours, neoadjuvant chemo (GSE25066) | higher pCR | OR=1.27 per SD, p=0.13 |
| Tumours, anti-PD-L1 (IMvigor210) | neutral-to-resistance (n.s.) | OR=0.88, HR=1.18 |

Cross-system comparisons do not establish within-person causal effects; the GDSC-to-GSE25066 reversal is the strongest such counterexample.

**Limitations.** Three limitations merit emphasis. First, cross-platform and cross-network comparability: NetITH scales differ ~1.9-fold between GDSC and TCGA, and different network definitions (focused versus 800-TF; expression versus co-expression) capture related but distinct constructs; we mitigate by reporting normalized entropy and construction-specific results; a common scale across networks does not exist (SI-D2). Second, limited increment over simple dispersion metrics: NetITH's drug associations are comparable in strength to expression MAD's, and incremental prediction beyond lineage and expression features is small (ΔR²=0.003); the network prior contributes significantly over random networks, yet the practical gain over cheap baselines is modest. Third, no biological replication in single-section spatial and small single-cell cohorts: Visium and Xenium analyses rest on one section each and 13–36 patients per cancer type, so resolution-dependent gradients are hypothesis-generating. Further limitations (CollecTRI curation bias, observational NER, clinical deployability) are detailed in SI-D2.

**Take-home message.** This study establishes a well-defined, mathematically characterizable network-state descriptor together with its sensitivity boundaries; it rules out single-gene reconstruction, cross-system coefficient transfer, and independent prognostic value for NetITH. The general lesson is a transferable four-test protocol — random-network null model, simple-baseline comparison, purity/depth confounding check, and fixed-network cross-platform recomputation — that we propose as a reporting standard for network-state descriptors before cross-system use.


## Online Methods

### Data Sources

Sample-flow diagrams for each dataset (initial → expression → NetITH → clinical/drug annotation → analysis) are shown in Supplementary Fig. 2.

- **GDSC**: Gene expression (RNA-seq, n=1,013 cell lines with matched expression; 1,420 lines in the GDSC2 panel), drug sensitivity (ln(IC50), 286 drugs analyzed with sufficient cell-line coverage), CRISPR dependency (DepMap 26Q1, Chronos gene-effect scores, 18,530 genes), copy number (GISTIC2), mutations (COSMIC v99) [25] [26]
- **TCGA**: RNA-seq (TOIL RSEM TPM, 10,535 samples) [46], clinical data (GDC), CNV (GISTIC2 thresholded[27] ), methylation (Illumina 450K, 9,664 samples) [2]
- **GSE131907**: scRNA-seq (10x Genomics Chromium 3', Illumina HiSeq 2500; 6,834 cells retained after QC subsampling from 208,506 cells across 58 samples from 44 patients; lung adenocarcinoma) [28]
- **Multi-cancer scRNA-seq compendium**: CZ CELLxGENE Discover collection 61e422dd (dataset 134d34af; integrated cancer cell-specific scRNA-seq of immune-checkpoint-treated patients [29]), 355,941 cells, 167 samples from 223 patients, 9 cancer types (TNBC, ER+, BCC, ccRCC, HER2+, Mel, MBM, iCCA, HCC), with outcome annotation (Favourable/Unfavourable; per-study definitions harmonized by the collection curators). Constituent studies: Bassez [30], Yost [31], Tirosh [32], Jerby-Arnon [33], Bi [34], Alvarez-Breckenridge (MBM), Pozniak (melanoma). Pipeline QC was versioned; all reported statistics correspond to the final QC version (24,943 cells, 113 patients), superseding earlier drafts.
- **DrugComb**: v1.4 (Zenodo, NAR 2019, 1,175,220 raw records, 466,033 with drug names, 4,100 drugs) [23]
- **IMvigor210**: Anti-PD-L1 (atezolizumab) trial, bladder cancer, n=348 with RNA-seq (298 with response annotation) [35]

### NetITH Computation

**Extended Data Table 1. NetITH construction variants.**

| Construction | Input matrix | Nodes | Edge weight | Directed? | Symmetric? | Entropy level | Comparable across |
|---|---|---|---|---|---|---|---|
| NetITH_bulk | per-sample expression | focused CollecTRI genes (239) | \|w\|·\|z(TF)\|·\|z(target)\| | yes (symmetrized) | yes after A+Aᵀ | graph Laplacian (sample) | same-cohort samples only |
| NetITH_coexpr | spatial-neighborhood expression | TF–target pairs | \|ρ(TF,target)\| over k=50 neighbors | no | yes (W=AAᵀ) | graph Laplacian (spot) | same platform, same gene panel |
| NetITH_cell | per-cell expression | focused genes | \|z\|·\|z′\| (per-cell) | yes (symmetrized) | yes after A+Aᵀ | graph Laplacian (cell) | within dataset |
| NetITH_E | per-patient NetITH_cell distribution | — | — | — | — | Shannon entropy (patient) | within dataset |
| Phospho-NetITH | per-sample phosphosite | phosphosite network | as NetITH_bulk | yes (symmetrized) | yes | graph Laplacian (sample) | within cohort |


For each sample, the CollecTRI regulon (release used here: 982 TFs with ≥1 curated interaction in the downloaded resource, 21,291 signed interactions; the published collection describes 1,186 TFs [12]) was subset to the 239 focused CollecTRI genes present and variably expressed in each dataset's transcriptome (64 TF-role and 175 target-role genes; 658 edges within the focused set, 613 after restriction to genes expressed in GDSC), with an 800-TF set and random 50% TF subsets used for robustness analyses (SI-M1) to build a square adjacency matrix **A** over the focused genes with edge weights A[tf, target] = |w| × |z(tf)| × |z(target)| for each curated interaction (z-scores computed across the reference cohort — GDSC or TCGA, clipped to [−3, 3]; NetITH is therefore a reference-cohort-normalized score: adding or removing samples changes the cohort moments and hence the score scale, and scores from different cohorts are not on a common scale without calibration (Cross-Platform Calibration); `run_gdsc_drug_sensitivity.py`, `run_tcga_validation.py`). The directed TF→target adjacency was symmetrized before spectral decomposition (**A** ← **A** + **A**ᵀ), yielding a symmetric Laplacian **L** = **D** − **A** with non-negative eigenvalues and zero row sums; H = −Σ (λᵢ/Tr L) log₂(λᵢ/Tr L) was computed via `scipy.linalg.eigvalsh` [36] (valid only for symmetric inputs; verified against `scipy.linalg.eig`, unit test in `scripts/08_tests/test_index_invariance.py`). Spatial analyses used the co-expression variant: for each spot, Aᵢⱼ = |ρ(TFᵢ, targetⱼ)| was computed from Spearman correlations over the k=50 nearest spatial neighbors, and the projected co-regulation matrix **W** = **AA**ᵀ replaced **A** in the Laplacian (`run_spatial_visium_netith.py`, `run_xenium_spatial_netith.py`). The non-normalized form was selected because its entropy values span a 4–7-bit dynamic range across samples, whereas the normalized Laplacian yields near-constant entropy values across samples with no discriminative power (evaluated on the GDSC panel). For matrices >1,000 genes, randomized SVD approximation (k=200) was used (reconstruction error <2.2%). Normalized entropy H/log₂n (n = number of network nodes) is reported alongside raw H in cross-platform comparisons to control for network-size effects. Minimum gene set requirements were assessed by downsampling the GDSC expression matrix: stable NetITH estimation (Pearson r>0.95 with full-gene-set NetITH) required ≥5,000 expressed genes with CollecTRI coverage, while ~10,000 genes were needed for spatial transcriptomics platforms where CollecTRI edge density is lower per spot due to sparser expression measurements.

**Co-expression formulation sensitivity analysis (single-cell).** Patient-level NetITH was recomputed with the co-expression formulation (adjacency |ρ(TFᵢ, targetⱼ)| across a patient's cells; W = AAᵀ Laplacian) on the same 24,943 cells; details in SI-M2.

**Within-system neoadjuvant chemotherapy validation (GSE25066).** GSE25066 (Hatzis et al. [19]; Affymetrix HG-U133A, 508 patients) provides transcriptomes from neoadjuvant taxane-anthracycline-treated breast cancers with pCR and DRFS annotation. Probes were mapped to gene symbols via the GPL96 annotation and collapsed by mean per gene; NetITH was computed exactly as for TCGA (top-300 variable CollecTRI genes; 62 CollecTRI edges; per-sample |z|·|z′| weighted Laplacian entropy). pCR was modeled by logistic regression (OR per SD, z-scored NetITH) with tertile pCR-rate comparisons and source (MD Anderson / I-SPY) stratification; DRFS was modeled by Cox regression (`scripts/06_clinical/run_neoadjuvant_validation.py`; Extended Data Fig. 9).

### Multi-Cancer Meta-Analysis

**TCGA survival analysis.** For each of 26 TCGA cancer types with ≥50 events[37] , Cox proportional hazards models (lifelines 0.30.0, penalizer=0.1) estimated the log hazard ratio for NetITH (top vs. bottom tertile). Standard errors were taken directly from the Cox model (`se(coef)` from lifelines [38]); random-effects meta-analysis (DerSimonian-Laird [17]) was conducted with I² and τ² estimates [39], plus a Hartung–Knapp corrected confidence interval (RE HR=0.827, HK 95% CI 0.645–1.062, p=0.130) and leave-one-cancer-out sensitivity (pooled RE HR range 0.79–0.89, all protective in direction). Egger's regression test [40] assessed publication bias. Note on effect coding: the tertile-based 26-cancer meta-analysis (Context-Dependent Associations) and the continuous-NetITH meta-analysis (TMB comparison) use different effect codings and Z-scoring, which accounts for their different heterogeneity estimates (I²=60.0% vs. 0%): continuous Z-scored coding reduces between-cancer heterogeneity relative to top-vs-bottom tertile contrasts.

**TMB computation.** Per-sample tumour mutation burden was computed as the count of non-silent mutations from the TCGA MC3 v0.2.8 nonsilentGene matrix (9,104 samples × 40,543 genes; Synapse syn7824274). Values were log2(x+1)-transformed and Z-scored for Cox modeling. Head-to-head comparison used parallel univariate (NetITH alone, TMB alone), bivariate (NetITH+TMB), and multivariate (NetITH+TMB+age+AJCC stage+gender) Cox models per cancer type, followed by separate random-effects meta-analyses for each metric.

### Treatment-Stratified Survival Analysis

TCGA patients were classified as treated when the first-course response field recorded a response assessment (Complete Remission/Response, Partial Remission/Response, Progressive Disease, Stable Disease, Persistent Disease, or Normalization of Tumor Markers with Residual Tumor Mass); remaining patients were classified as untreated/unknown. Pan-cancer Cox models (continuous NetITH adjusted for age, stage, and sex) were fit separately per stratum (lifelines, penalizer=0.05), and a NetITH×treatment interaction term was tested in the pooled model. Per-cancer stratified models were fit for cancers with ≥20 analyzable patients per stratum (penalizer=0.1).

### Cross-Platform Calibration

Three calibration methods were evaluated on GDSC (n=1,013) and TCGA (n=11,069) NetITH distributions: (1) quantile normalization via empirical CDF interpolation (`scipy.interpolate.interp1d`); (2) location-scale shift (mean/variance matching); (3) per-cancer-type Z-scoring. Distributional similarity was assessed via Wasserstein distance (`scipy.stats.wasserstein_distance`) and two-sample KS test.

### Decision Curve Analysis

For each of 7 TCGA cancer types with nomogram models, DCA was performed following Vickers & Elkin [41]. The 5-year event indicator was regressed on NetITH+Clinical and Clinical-only risk scores via Cox PH. Net benefit was computed as (TP − w×FP)/N across threshold probabilities τ∈[0.01, 0.50], where w=τ/(1−τ).

### Network Entropy Reduction (NER) Strategy

**NER-1**: For 286 GDSC drugs, NetITH-vs-IC50 effect sizes (Cohen's d) were computed between top/bottom quartile cell lines. For 154 predicted drug combinations, concordant dual-resistance vs. dual-sensitivity stratification was used.

**NER-2**: LASSO coefficients from the GDSC 4-TF model (α selected by 5-fold CV, R²=0.739) capture observational associations between TF expression and NetITH, not causal effects (the GRN ablation analysis reveals that causal TF-NetITH relationships can differ from observational correlations). ΔNetITH was predicted for all 6,175 combinations of 20 key TFs as Σ βᵢ × ΔTFᵢ × sgn(corrected), where ΔTFᵢ is the expression change and βᵢ is the LASSO coefficient. These predictions are hypotheses for experimental testing, not validated therapeutic targets.

**NER-3**: For each drug, the slope of IC50 regressed on NetITH was computed as the sensitization metric.

**NER-4**: ERI_d = w_d × ΔIC50_d / ΔNetITH, where w_d is the drug dynamic range weight. Pathway-level ERI was computed by aggregating drug-level ERI within MSigDB target pathways.

**NER-5**: Predicted drug combinations were matched to DrugComb v1.4 by standardized drug names for external validation.

### CRISPR Perturbation and Irreducibility Analysis

**Expression-stratification analysis**: All 17,201 GDSC genes were stratified into tertiles by expression; NetITH was compared between top and bottom tertiles (Cohen's d, Welch's t-test, BH FDR).

**Differential-dependency analysis**: DepMap 26Q1 Chronos gene-effect scores for 18,435 genes with sufficient variation (std>0.05) were compared between high- and low-NetITH cell lines (median split; Mann-Whitney U, BH FDR).

**Convergence analysis**: Genes significant (FDR<0.05) in both perturbation modalities with concordant direction were identified as convergent.

**Top1K prediction**: The 1,000 most variable genes were used as features for Lasso (α via 5-fold CV) and Ridge regression predicting NetITH.

**Gene subset NetITH**: The 224 CollecTRI-focused genes present in GDSC were ranked by expression variance across 200 randomly sampled cell lines. For gene budgets of 50, 75, 100, 125, 150, 175, 200, and 224, the top-ranked genes were selected; only CollecTRI regulatory edges where both source and target were in the selected set were retained (613 total edges in the full focused set). Per-cell NetITH was computed via eigendecomposition of the non-normalized Laplacian constructed from the reduced adjacency matrix, and Spearman correlation with the full focused-set NetITH was assessed.

### Statistical Analysis

- **Survival**: Cox proportional hazards (lifelines) [38], Kaplan-Meier with log-rank test
- **Drug sensitivity**: Pearson/Spearman correlation, piecewise linear regression for threshold detection
- **CRISPR**: Welch's t-test with BH FDR correction [42]
- **Regression**: LASSO (sklearn, α via 5-fold CV) [43], Random Forest (500 trees, max_depth=10)
- **Module conservation**: Per-cancer OLS regression; coefficient correlation via Pearson r
- **Pseudotime**: Scanpy diffusion pseudotime (DPT) [44] [45]
- **GRN rewiring**: Per-edge Spearman ρ comparison
- **GRN ablation**: In silico removal of individual TFs by zeroing the corresponding rows/columns in the bipartite adjacency and recomputing the Laplacian and von Neumann entropy
- **IMvigor210 multivariable analysis**: Logistic regression (statsmodels) with response (CR/PR vs. SD/PD) as outcome; predictors included NetITH (per SD), TMB (continuous), IC Level (IC0 vs. IC1/IC2+), and immune phenotype (inflamed/excluded/desert)
- **CollecTRI sensitivity**: NetITH was recomputed using the full 800-TF CollecTRI set, random 50% TF subsets, and per-module subsets (AP-1/Stress, Epigenetic/Developmental, Differentiation) to assess robustness to TF selection
- **Proliferation rate control**: A proliferation metagene score was derived from established proliferation markers (*MKI67*, *PCNA*, *MCM2*, *TOP2A*) and included as a covariate in partial correlation analyses between NetITH and drug sensitivity
- **Correlation thresholding sensitivity**: NetITH was recomputed with varying |ρ| thresholds (0, 0.1, 0.2, 0.3) on the adjacency matrix to assess sensitivity to noise edges

### Data Provenance, Quality Control, and Statistical Assumptions

**Data versions and accessions (all downloaded 2026-07-27; details in ENVIRONMENT.txt).** GDSC: GDSC2 panel (expression, IC50: GDSC2_IC50_all.csv, 286 drugs); TCGA: NetITH computed on the Xena pan-cancer RNA-seq matrix (EB++AdjustPANCAN, 11,069 samples including 737 matched normals; TOIL RSEM TPM tumour expression described in Data Sources has 10,535 samples); MC3 v0.2.8 non-silent mutations (Synapse syn7824274)[47] , GISTIC2 CNV, Illumina 450K methylation; DepMap 26Q1 Chronos gene effect (18,530-gene library, 1,208 cell lines; version audit in SI-N17); DrugComb v1.4 (Zenodo release); GSE25066 (GEO, Affymetrix HG-U133A, 508 patients); GSE131907 (GEO, 10x Genomics Chromium 3', 208,506 cells; 6,834 retained after QC); IMvigor210 (NCT02108652 companion RNA-seq, n=348); CollecTRI (data/collectri_network.csv snapshot, 42,990 signed interactions; 982 TFs in our copy; published collection describes 1,186 TFs); 10x Visium (BRCA, OV) and Xenium (breast IDC) public sections.

**Sample inclusion/exclusion and duplicates.** TCGA: NetITH computed on all samples with expression, CNV, methylation, or clinical annotation (11,069; 9,702 primary tumours, 737 matched normals, remainder metastases/other); duplicate aliquots of the same patient were collapsed by sample type (primary preferred). Survival analysis restricted to tumour samples with OS annotation (9,633). GSE25066: 306 of 508 profiled patients had pCR annotation and were analysed. IMvigor210: 298 of 348 with response annotation; 205 complete cases in the multivariable model. Single-cell compendium: patients with <10 cells after QC excluded (final 113 patients, 24,943 cells).

**Missing data.** Drug IC50 missingness was not associated with NetITH in a testable manner (insufficient strata); per-drug correlations used all available cell lines (n reported per drug). Expression z-scores used complete-case moments per gene.

**Statistical assumptions.** All reported p-values are two-sided unless stated. Effect size d denotes Cohen's d for group comparisons (top/bottom quartile or tertile contrasts) and is reported with its 95% CI where estimated. Welch's t-test (unequal variance) used for group comparisons; Spearman correlations for monotone associations. Cox PH: proportional-hazards assumption tested via scaled Schoenfeld residuals (lifelines proportional_hazard_test): 1 of 23 testable cancer types violated PH at p<0.05 (BLCA); penalized Cox (penalizer=0.1) used. LASSO α selected by 5-fold CV; nested cross-validation of the 4-TF model (outer 5-fold, inner α selection) gives out-of-fold R²=0.04, and GDSC-trained coefficients do not transfer to GSE25066 (Spearman ρ=−0.06) — small-model R² values are reported with this caveat. Lineage adjustment: partial correlations residualized on cancer-type dummies (P0-8 analyses). Pseudoreplication: single-cell and spatial p-values are labelled as descriptive where cells/spots within a sample are not independent. Spatial autocorrelation: radial-gradient tests are reported with the caveat that they reflect within-section autocorrelation.

**Degenerate networks.** Networks with trace<10⁻¹⁰ were assigned NetITH=0; eigenvalue spectra were clipped at 0 (negative eigenvalues from numerical noise) before trace normalization; rank-deficient inputs are handled by the pseudoinverse-free trace normalization (H defined on the support of the spectrum).

**Ethics.** All analyses used publicly available, de-identified data from their source consortia under their respective data-use agreements; no new human or animal data were generated.

### Data Availability

All primary data are publicly available from their source consortia (accessions in Data Provenance): GDSC (GDSC2 portal), TCGA (GDC; MC3 via Synapse syn7824274), DepMap 26Q1 (DepMap portal), DrugComb v1.4 (Zenodo), IMvigor210 (NCT02108652 companion data), GSE25066 and GSE131907 (GEO), and 10x Visium/Xenium public sections. Processed NetITH matrices (Tables S1–S2 and calibrated values) are provided as Supplementary Data and will be deposited on Zenodo with a DOI at submission.

### Code Availability

All custom analysis code (Python; complete pipeline runs in ~3 h on a standard workstation) is available in a public GitHub repository (github.com/tjogzt/netith, tagged release v5.7) and archived with a DOI via Zenodo; the environment is locked in `environment.yml`. A reviewer-accessible private archive (with the tagged code, processed data, and expected output checksums) will be provided to editors and reviewers during review, in line with journal policy that custom code central to the conclusions be available to reviewers; if the repository cannot yet be made public, the private archive satisfies this requirement. Reproducibility from raw data to every figure is documented in the repository README with per-figure commands and source-data files.

---

## FIGURE LEGENDS

**Figure 1: NetITH: definition, distributions, and construct controls.**
(A) Schematic of von Neumann entropy computation from the CollecTRI TF–target weighted graph (bulk: edge weights |z|·|z′|; spatial: |ρ| co-expression). Boxes and arrows illustrate the pipeline; no data plotted.
(B) NetITH distributions: GDSC (n=1,013 cell lines) vs. TCGA (n=11,069 tumour samples). Kernel density estimates with medians labeled; n as indicated.
(C) TCGA tumour (n=9,710 primary tumours) vs. matched-normal (n=744) NetITH distributions (Mann-Whitney two-sided). Tumours show higher regulatory entropy than normals.
(D) Drug-association strength of the curated network vs. 50 degree-preserving rewired networks (median Spearman ρ across 286 GDSC drugs; bars: mean; error bar: SD across rewires; z=3.45, two-sided p=5.7×10⁻⁴).

**Figure 2: Drug response and clinical associations.**
(A) TCGA pan-cancer survival meta-analysis: per-cancer Cox hazard ratios (top vs. bottom NetITH tertile; n=9,633 patients, 3,073 events across 26 cancer types; one point per cancer type, ≥50 events per type). Bars: 95% CIs; dark points: p<0.05 (two-sided Wald); diamonds: pooled RE (HR=0.827, p=0.121, I²=60.0%) and FE (HR=0.852, p=0.023) estimates.
(B) GDSC pan-drug resistance: Spearman ρ between NetITH and ln(IC50) for 286 drugs (one bar per drug; one cell line per point in the underlying correlation, n=1,013 cell lines). 276/286 drugs FDR<0.05 (Benjamini–Hochberg). All bars positive: 100% directional consistency.
(C) GSE25066 neoadjuvant chemotherapy (n=306 patients with pCR annotation from 508 profiled): pCR rate by NetITH tertile (Low/Mid/High; one bar per tertile, n per bar labeled). Text annotation: logistic-regression OR=1.27 per SD [0.93–1.74], p=0.13 (two-sided Wald). Error bars not shown (tertile rates are proportions with labeled n).
(D) IMvigor210 anti-PD-L1 (n=298 with response annotation): response rate (CR/PR) by NetITH tertile; annotation: univariable OR=0.88 per SD [0.39–1.16], p=0.36 (two-sided Wald). Bars show proportions with labeled n.

**Figure 3: Robustness, construct validity, and cross-platform drivers.**
(A) Genomic ITH vs. NetITH: Spearman correlations (n=681 TCGA samples with matched TMB and mutation-shannon metrics; subset of the 9,104-sample TMB analysis); one bar per metric.
(B) Differential dependency (DepMap 26Q1; 18,435 genes with sufficient Chronos variation; 605 matched cell lines): distribution of differential dependency; 109/18,435 FDR<0.05 (Mann-Whitney U, BH); one point per gene.
(C) Expression stratification: ΔNetITH from tertile stratification of 17,201 genes (one point per gene); dashed lines mark |Δ|=0.5; max |Δ|=0.23.
(D) CRISPR–expression convergence: 62 genes significant in both modalities with concordant direction (of 3,106 tested); three (*IRF2*, *PAX5*, *SPI1*) are CollecTRI TFs.
(E) Predictive insufficiency: R² of 4-TF models in-sample (RF 0.71) vs. nested-CV LASSO (0.04) and top-1,000-gene Lasso (0.34 in-sample, 0.21 CV).
(F) GRN ablation: in silico TF removal; top 10 TFs by ΔNetITH (%), *JUN* highlighted (+0.74%, p=5.9×10⁻⁴, Wilcoxon); *FOS*/*STAT1*/*SPI1* show −0.9% (all p<10⁻²³); all effects <1%.
(G) Benchmark vs. 5 traditional ITH metrics (286 drugs): drugs with FDR<0.05; NetITH=276/286, expression MAD=272/286; both 100% directional.
(H) *JUN* regulon explanatory power: *JUN*-only R²=0.28 (GDSC, n=1,013) vs. median R²≈0.007 (32 TCGA cancer types).

**Figure 4: NER as hypothesis generation.**
(A) NER five-module workflow schematic (no data plotted): NER-1 (drug landscape) → NER-2 (TF search, 6,175 combinations) → NER-3 (sensitization ranking, 286 drugs) → NER-4 (pathway Entropy Reduction Index) → NER-5 (DrugComb corroboration, 11 matched pairs). All outputs are hypotheses requiring experimental validation.
(B) NER-2: predicted ΔNetITH distribution across 6,175 TF combinations (LASSO observational coefficients; one point per combination).
(C) NER-3: drug sensitization ranking (top 20 of 286 drugs by IC50-to-NetITH slope; one bar per drug).
(D) NER-5: DrugComb v1.4 database concordance of 11 matched predicted pairs: 6/11 (54.5%) concordant under a permissive threshold (any cell line ZIP synergy >10; global 18.1%) and 1/11 (9.1%) under a strict threshold (median ZIP >10; global 13.1%); degree-matched permutation p=0.75; 93% of 154 predictions are novel to DrugComb.

---

## EXTENDED DATA LEGENDS

**Extended Data Fig. 1: Causal signal exploration (DirectLiNGAM).** (A) Directed TF–TF causal graph inferred by DirectLiNGAM on the 239-gene CollecTRI focused-set expression matrix (n=1,013 GDSC cell lines): 15 directed edges, dominated by the AP-1 family (*JUN*→*FOS*, *JUN*→*FOSL1*, *JUN*→*ATF3*; one reverse edge STAT3→*JUN*). (B) Edge confidence distribution. DirectLiNGAM assumes linear non-Gaussian structure with no hidden confounding; because the 239-gene focused set across mixed tissue origins violates these assumptions in principle, results are exploratory directional evidence, not causal validation.

**Extended Data Fig. 2: CRISPR differential dependency (DepMap 26Q1 Chronos).** Volcano plot of differential dependency between high- and low-NetITH GDSC cell lines: 18,435 genes with sufficient Chronos variation tested (18,530-gene library; 605 matched cell lines); 109 genes FDR<0.05 (Mann-Whitney U, Benjamini–Hochberg); largest effects *FERMT2* (d=−0.64) and *PTK2* (d=−0.54). No strongly essential gene is selectively required in high-NetITH cells.

**Extended Data Fig. 3: Proliferation mediation (bootstrap).** (A) Mediated proportion by drug class: bootstrap median 14.8% (IQR 11.9–18.9%) across 286 GDSC drugs; indirect-effect percentile CI excludes zero for 274/286 drugs. (B) Per-drug bootstrap indirect-effect estimates. (C) NetITH–IC50 Spearman ρ before vs. after proliferation adjustment (286 drugs). Proliferation partially attenuates but does not explain the drug association.

**Extended Data Fig. 4: Perturbation landscape and TF mediation.** (A) Virtual perturbation: ΔNetITH from expression-tertile stratification of 17,201 genes (Cohen's d volcano); no gene changes NetITH by |Δ|>0.5 (max *PTK2B*, Δ=−0.23). (B) TF mediation chain: no single TF mediates >58% of any drug's NetITH association (median 0.18; n=57 TFs × 50 drugs). (C) Perturbation–drug signature coherence across 286 drugs (mean ρ=−0.236; 285/286 negative). (D) Combinatorial TF interaction screen (190 TF pairs; 7 significant). All panels: one point/bar per gene/drug/pair.

**Extended Data Fig. 5: Phospho-NetITH (signaling-layer extension).** (A) Phospho-NetITH vs. expression NetITH (n=911 cell lines; Spearman ρ=0.52). (B) Top 20 drugs with largest |ρ| change. (C) Pathway-level phosphosite coverage (kinases per pathway). Phospho-NetITH adds no pharmacologically actionable signal beyond the transcriptomic layer (1/286 drugs improved).

**Extended Data Fig. 6: Teschendorff STRING-based signaling entropy benchmark.** (A) Signaling entropy vs. NetITH (n=507 GDSC cell lines; Spearman ρ=0.193, p=1.2×10⁻⁵) — weakly correlated, distinct construct. (B) Distribution comparison (NetITH vs. signaling entropy). (C) Directional drug-association consistency: NetITH 286/286 drugs ρ≥0 vs. signaling entropy. (D) Benchmark summary statistics. STRING v12 high-confidence PPI scaffold, correlation-weighted adjacency, 800 most variable genes.

**Extended Data Fig. 7: Biological anchoring: EMT, stemness, and drug-tolerant persisters.** (A) EMT score vs. NetITH (GDSC; n=1,013; ρ=0.03, p=0.37). (B) Hallmark EMT (ssGSEA) vs. NetITH (TCGA; ssGSEA scores unavailable in the current data release). (C) mRNAsi stemness vs. NetITH (n=9,547; ρ=−0.14, p=2×10⁻⁴³). (D) DTP-up marker enrichment among NetITH-correlated targets (volcano; Fisher p=0.96). (E) Summary of anchoring correlations (EMT GDSC/TCGA, mRNAsi, *EREG*/*EXPSS* ρ=−0.16). NetITH captures effective dimensionality rather than a plasticity pathway.

**Extended Data Fig. 8: TCGA treatment-stratified survival.** (A) Adjusted NetITH HR by treatment stratum (All/Treated/Untreated). (B) Three-year survival by NetITH median × stratum. (C) Per-cancer treated vs. untreated HR. (D) NetITH distribution by stratum. (E) Treated-patient NetITH HR by cancer. (F) Summary interpretation. Treated HR=0.845 (p=0.081), untreated HR=1.002, interaction p=0.54 — inconclusive.

**Extended Data Fig. 9: Within-system neoadjuvant chemotherapy validation (GSE25066).** (A) NetITH–pCR OR per SD: pooled OR=1.27 [0.93–1.74], p=0.13; MD Anderson OR=1.44, p=0.050; I-SPY OR=0.78, p=0.50 (n=306 patients with pCR annotation of 508 profiled). (B) pCR rate by NetITH tertile (14.7/17.6/23.5%). (C) NetITH distribution by pCR status (Mann-Whitney p=0.108). DRFS neutral (HR=1.11, p=0.32).

**Extended Data Fig. 10: Cross-platform calibration and clinical-decision analyses.** (A) Wasserstein distance before (2.79) vs. after quantile normalization (0.002; KS p=1.0); n=1,013 GDSC + 11,069 TCGA samples. (B) Decision curve analysis: Δ net benefit vs. treat-all at τ=0.20 by cancer type (n per cancer labeled); positive in BRCA/CRC/KIRC, negative in BLCA/HNSC/LUAD. (C) Nomogram discrimination: univariate vs. multivariable C-index across 7 cancer types (n=2,092); NetITH not independently prognostic after clinical adjustment (all MV p>0.19).

**Extended Data Table 2: Multivariable logistic regression for anti-PD-L1 response in IMvigor210 (n=205 complete cases).** NetITH was not associated with response after adjustment (OR=0.91 per SD [0.63–1.32], p=0.62), while TMB remained the dominant predictor (OR=1.11 per mutation/MB [1.06–1.16], p<0.001); IC level and immune phenotype were non-significant. Full model in `tables/Supplementary_Table_21_imvigor210_netith_results.csv`.

## SUPPLEMENTARY INFORMATION

Supplementary Figures S1–S3 (embedded with full legends), Supplementary Tables S1–S26, Supplementary Notes (SI-N1–SI-N19), Supplementary Methods (SI-M1–SI-M2), Supplementary Discussion (SI-D1–SI-D3), and the code map are provided in the self-contained Supplementary Information file. Large data matrices are additionally provided as Supplementary Data (CSV) with checksums in DATA_PACKAGE_MANIFEST.md.

## REFERENCES

1. Nowell, P. C. The clonal evolution of tumour cell populations. *Science* **194**, 23–28 (1976).
2. Weinstein, J. N. et al. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat. Genet.* **45**, 1113–1120 (2013).
3. Black, J. R. M. & McGranahan, N. Genetic and non-genetic clonal diversity in cancer evolution. *Nat. Rev. Cancer* **21**, 379–392 (2021).
4. West, J., Bianconi, G., Severini, S. & Teschendorff, A. E. Differential network entropy reveals cancer system hallmarks. *Sci. Rep.* **2**, 802 (2012).
5. Banerji, C. R. S. et al. Intra-tumour signalling entropy determines clinical outcome in breast and lung cancer. *PLoS Comput. Biol.* **11**, e1004115 (2015).
6. Banerji, C. R. S. et al. Cellular network entropy as the energy potential in Waddington's differentiation landscape. *Sci. Rep.* **3**, 3039 (2013).
7. Teschendorff, A. E. & Severini, S. Increased entropy of signal transduction in the cancer metastasis phenotype. *BMC Syst. Biol.* **4**, 104 (2010).
8. Teschendorff, A. E. & Enver, T. Single-cell entropy for accurate estimation of differentiation potency from a cell's transcriptome. *Nat. Commun.* **8**, 15599 (2017).
9. Kamimoto, K. et al. Dissecting cell identity via network inference and in silico gene perturbation. *Nature* **614**, 742–751 (2023).
10. Wang, L. et al. Dictys: dynamic gene regulatory network dissects developmental continuum with single-cell multiomics. *Nat. Methods* **20**, 1368–1378 (2023).
11. Badia-i-Mompel, P. et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinform. Adv.* **2**, vbac016 (2022).
12. Müller-Dott, S. et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res.* **51**, 10934–10949 (2023).
13. Minello, G., Rossi, L. & Torsello, A. On the von Neumann entropy of graphs. *J. Complex Netw.* **7**, 491–514 (2019).
14. Braunstein, S. L., Ghosh, S. & Severini, S. The Laplacian of a graph as a density matrix: a basic combinatorial approach to the Laplacian. *Ann. Comb.* **10**, 291–317 (2006).
15. De Domenico, M. & Biamonte, J. Spectral entropies as information-theoretic tools for complex network comparison. *Phys. Rev. X* **6**, 041062 (2016).
16. Sobel, M. E. Asymptotic confidence intervals for indirect effects in structural equation models. *Sociol. Methodol.* **13**, 290–312 (1982).
17. DerSimonian, R. & Laird, N. Meta-analysis in clinical trials. *Control. Clin. Trials* **7**, 177–188 (1986).
18. Hafner, M., Niepel, M., Chung, M. & Sorger, P. K. Growth rate inhibition metrics correct for confounders in measuring sensitivity to cancer drugs. *Nat. Methods* **13**, 521–527 (2016).
19. Hatzis, C. et al. A genomic predictor of response and survival following taxane-anthracycline chemotherapy for invasive breast cancer. *JAMA* **305**, 1873–1881 (2011).
20. Shimizu, S. et al. DirectLiNGAM: a direct method for learning a linear non-Gaussian structural equation model. *J. Mach. Learn. Res.* **12**, 1225–1248 (2011).
21. Dempster, J. M. et al. Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. *Genome Biol.* **22**, 343 (2021).
22. Eferl, R. & Wagner, E. F. AP-1: a double-edged sword in tumourigenesis. *Nat. Rev. Cancer* **3**, 859–868 (2003).
23. Zagidullin, B. et al. DrugComb: an integrative cancer drug combination data portal. *Nucleic Acids Res.* **47**, W43–W51 (2019).
24. Malta, T. M. et al. Machine learning identifies stemness features associated with oncogenic dedifferentiation. *Cell* **173**, 338–354 (2018).
25. Iorio, F. et al. A landscape of pharmacogenomic interactions in cancer. *Cell* **166**, 740–754 (2016).
26. Tsherniak, A. et al. Defining a cancer dependency map. *Cell* **170**, 564–576 (2017).
27. Mermel, C. H. et al. GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biol.* **12**, R41 (2011).
28. Kim, N. et al. Single-cell RNA sequencing demonstrates the molecular and cellular reprogramming of metastatic lung adenocarcinoma. *Nat. Commun.* **11**, 2285 (2020).
29. Gondal, M. A. & Cieslik, M. Integrated cancer cell-specific single-cell RNA-seq datasets of immune checkpoint blockade-treated patients. *Sci. Data* **12**, 1–10 (2025).
30. Bassez, A. et al. A single-cell map of intratumoural changes during anti-PD1 treatment of patients with breast cancer. *Nat. Med.* **27**, 820–832 (2021).
31. Yost, K. E. et al. Clonal replacement of tumour-specific T cells following PD-1 blockade. *Nat. Med.* **25**, 1251–1259 (2019).
32. Tirosh, I. et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. *Science* **352**, 189–196 (2016).
33. Jerby-Arnon, L. et al. A cancer cell program promotes T cell exclusion and resistance to PD-1 blockade. *Cell* **175**, 984–997 (2018).
34. Bi, K. et al. Tumour and immune reprogramming during immunotherapy in advanced renal cell carcinoma. *Cancer Cell* **39**, 649–661 (2021).
35. Mariathasan, S. et al. TGFβ attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells. *Nature* **554**, 544–548 (2018).
36. Virtanen, P. et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat. Methods* **17**, 261–272 (2020).
37. Liu, J. et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. *Cell* **173**, 400–416 (2018).
38. Davidson-Pilon, C. lifelines: survival analysis in Python. *J. Open Source Softw.* **4**, 1317 (2019).
39. Higgins, J. P. T. & Thompson, S. G. Quantifying heterogeneity in a meta-analysis. *Stat. Med.* **21**, 1539–1558 (2002).
40. Egger, M. et al. Bias in meta-analysis detected by a simple, graphical test. *BMJ* **315**, 629–634 (1997).
41. Vickers, A. J. & Elkin, E. B. Decision curve analysis: a novel method for evaluating prediction models. *Med. Decis. Mak.* **26**, 565–574 (2006).
42. Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J. R. Stat. Soc. Ser. B* **57**, 289–300 (1995).
43. Pedregosa, F. et al. Scikit-learn: machine learning in Python. *J. Mach. Learn. Res.* **12**, 2825–2830 (2011).
44. Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* **19**, 15 (2018).
45. Haghverdi, L. et al. Diffusion pseudotime robustly reconstructs lineage branching. *Nat. Methods* **13**, 845–848 (2016).
46. Vivian, J. et al. Toil enables reproducible, open source, big biomedical data analyses. *Nat. Biotechnol.* **35**, 314–316 (2017).
47. Ellrott, K. et al. Scalable open science approach for mutation calling of tumour exomes using multiple genomic pipelines. *Cell Syst.* **6**, 271–281 (2018).
48. Nyholt, D. R. A simple correction for multiple testing for single-nucleotide polymorphisms in linkage disequilibrium with each other. *Am. J. Hum. Genet.* **74**, 765–769 (2004).
49. Cheverud, J. M. A simple correction for multiple comparisons in interval mapping genome scans. *Heredity* **87**, 52–58 (2001).
50. Yadav, B., Wennerberg, K., Aittokallio, T. & Tang, J. Searching for drug synergy in complex dose–response landscapes using an interaction potency model. *Comput. Struct. Biotechnol. J.* **13**, 504–513 (2015).
