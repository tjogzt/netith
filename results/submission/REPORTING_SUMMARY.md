# Reporting Summary (Patterns, Cell Press)

**Corresponding author**: Tao Zhu (zhutao@tjh.tjmu.edu.cn; ORCID 0009-0001-0779-2245)
**Authors**: Qingqing Mo (first author), Pingbo Chen, Cheng Xu, Ya Wang, Ting Hu, Qian Sun, Tao Zhu (corresponding author) — Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China; Key Laboratory of Cancer Invasion and Metastasis (Ministry of Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China.
**Funding**: National Natural Science Foundation of China (grant numbers 82403759 to C.X., 82403616 to Y.W. and 82403469 to Q.S.).
**Date of submission**: December 2026 (reporting summary updated 2026-12-06)
**Manuscript**: NetITH, a transcription-factor network entropy score, shows lineage- and readout-dependent drug associations: a boundary characterization and provisional audit checklist

This study analysed only publicly available, de-identified data from their source consortia. No new experimental data, human participants, or animals were involved.

---

## Section 1 — Life Sciences Study Design

**Sample size.**
No a priori power calculation was performed; all analyses used the complete set of samples available in each public cohort after quality control, with sample sizes reported per analysis: GDSC n=1,013 cell lines (expression and drug sensitivity; 286 drugs with sufficient coverage); TCGA pan-cancer n=11,069 samples (9,702 primary tumours, 737 code-11 solid-tissue normals; survival primary analysis restricted to 20 cancer types with ≥50 events, 7,822 patients and 2,742 events; original 26-type specification 9,633 tumour samples and 3,073 events); GSE25066 n=306 of 508 profiled patients with pCR annotation; IMvigor210 n=298 with response annotation of 348 with RNA-seq; single-cell compendium 113 patients / 24,943 cells after QC (7 cancer types with outcome annotation); GSE131907 6,834 cells after QC (58 samples, 44 patients); Visium BRCA 3,377 spots; Xenium breast IDC 30,000-cell random sample (15,000 tumour + 15,000 non-tumour) from 574,852 cells; DepMap 26Q1 605 GDSC-matched cell lines (18,435 genes with sufficient Chronos variation). Statistical power for the pre-specified questions was assessed post hoc via confidence intervals and leave-one-out/permutation analyses (e.g., leave-one-cancer-out HR 0.79–0.89; DrugComb degree-matched permutation p=0.75; bootstrap mediation CIs).

**Data exclusions.**
Pre-specified, analysis-independent QC criteria: single-cell patients with <10 cells after QC were excluded (final 113 patients); GSE25066 restricted to 306 patients with pCR annotation; IMvigor210 restricted to 298 patients with response annotation (205 complete cases in the multivariable model); single-cell compendium outcome-stratified analysis restricted to the 7 cancer types with outcome annotation; Xenium analysis used a 30,000-cell stratified random sample (seed-fixed) for computational tractability; spatial analyses excluded cancer types with <10 CollecTRI edges in the panel (CRC/LUAD Visium). No outlier-based sample exclusion was used in any analysis.

**Replication.**
All analyses were performed on single, publicly available cohorts without biological replication (each dataset measured once). Replication was assessed through: (i) internal robustness — random 50% TF subsets, |ρ| adjacency thresholds 0–0.3, focused vs 800-TF network definitions, (ii) external transfer tests — GDSC-trained models applied to GSE25066 (ρ=−0.057, p=0.32) and TCGA, (iii) cross-platform consistency — after lineage adjustment the median partial drug association is 0.052 (5/286 drugs at FDR<0.05; 267/286 positive; SI-N3), and the GDSC association does not generalize to PRISM: independent frozen-construction re-estimation from CCLE expression gives median ρ=0.007 (2/1,448 compounds at FDR<0.05; SI-N19), (iv) full computational reproducibility — every reported number was recomputed from the deposited scripts and data (24 key results reproduced exactly; see REPRODUCIBILITY_REPORT.md), (v) bootstrap resampling for mediation (B=1,000) and nomogram C-index (.632-corrected, B=1,000).

**Randomization.**
Not applicable. This is an observational analysis of public cohorts; no experimental allocation was performed. Sample stratification (high/low NetITH by median or tertile) was analysis-defined and is reported as such.

**Blinding.**
Not applicable. No experimental interventions or outcome adjudication were involved; all data were collected by the source consortia under their own protocols.

**Did the study involve field work?**
No.

---

## Section 2 — Statistics & Reproducibility

**Software and versions.** Python 3.12.7; scipy (statistical tests, eigvalsh); lifelines (Cox PH, Kaplan–Meier); statsmodels (logistic regression); scikit-learn (LASSO/LassoCV, random forest, nested CV); scanpy (single-cell preprocessing, DPT); statsmodels/statsmodels.stats.multitest or manual Benjamini–Hochberg (FDR); environment locked in `environment.yml` (ENVIRONMENT.txt). DepMap 26Q1 (SHA-256 e610a4ce…5b89e); CollecTRI snapshot (42,990 signed interactions); DrugComb v1.4 (Zenodo 10.5281/zenodo.11102665); Xena pan-cancer RNA-seq (EB++AdjustPANCAN).

**Statistical tests.** All p-values two-sided unless stated. Group comparisons: Welch's t-test or Mann–Whitney U; correlations: Spearman (ρ reported throughout; Pearson r where explicitly noted); survival: Cox PH (primary per-SD unpenalised models; penalised models as sensitivity) with proportional-hazards checked via scaled Schoenfeld residuals (2/20 cancers violated in the primary analysis: BLCA, BRCA; earlier 26-type penalised models: BLCA); meta-analysis: DerSimonian–Laird random effects with Hartung–Knapp correction, leave-one-out, I² and τ² (Higgins–Thompson); multiple testing: Benjamini–Hochberg FDR (e.g., 276/286 drugs; 109/18,435 CRISPR genes); mediation: bootstrap percentile intervals (B=1,000), median mediated proportion 14.8% (IQR 11.9–18.9%); nomogram discrimination: Harrell C-index with .632 bootstrap correction (B=1,000, OOB).

**Effect sizes.** Cohen's d for group contrasts (reported with the contrast), Spearman ρ, hazard/odds ratios with 95% CIs. Effective number of independent drug tests ≈19 (Cheverud–Nyholt).

**Pseudoreplication.** Single-cell and spatial p-values are labelled descriptive where cells/spots within a sample are not independent; patient-level aggregation used for outcome analyses; spatial radial-gradient tests reported with the caveat of within-section autocorrelation.

**Data availability.** All primary data public (accessions in Experimental procedures, Resource availability): GDSC2 portal, TCGA (GDC), MC3 (Synapse syn7824274), DepMap 26Q1 portal, DrugComb v1.4 Zenodo, IMvigor210 (NCT02108652 companion), GSE25066/GSE131907 (GEO), 10x Visium/Xenium public sections, CELLxGENE collection 61e422dd (dataset 134d34af).

**Code availability.** Full pipeline (~3 h on a standard workstation); Code Ocean capsule for review; GitHub + Zenodo DOI on acceptance; reviewer-accessible private archive; full rerun verification report (REPRODUCIBILITY_REPORT.md).

---

## Section 3 — Reporting for Specific Study Types

- [x] Clinical data (public, de-identified; TCGA, GSE25066, IMvigor210 — no ethics approval required for secondary analysis of public de-identified data; original consents held by source consortia)
- [ ] Human research participants (not applicable — no new participant recruitment)
- [ ] Laboratory animals (not applicable)
- [ ] Field work (not applicable)
- [ ] Sequencing data (public single-cell/RNA-seq re-analysis — QC described in Experimental procedures, data sources)
- [ ] Cell lines (public cell-line panels GDSC/DepMap; no new lines established)
- [ ] Other (specify): —

---

## Notes for the authors (internal)

- This is a bullet-point draft: complete each field in the Patterns (Cell Press) submission system; the journal's form requirements are governed by its submission system.
- If double-anonymized review is used, submit the Reporting Summary as a separate file (without author information? follow the system prompts).
- The sample size / exclusions / replication fields are the three most frequently checked by reviewers—keep them fully consistent with the Experimental procedures data-resources section.
