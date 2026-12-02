- **Materials availability.** This study did not generate new unique reagents or datasets beyond the processed matrices released publicly.
- **Data and code availability.** All datasets are public and are cited below with their accessions or identifiers, in the format requested by the journal for data citations; the corresponding [dataset] entries will be finalised in the reference list at the formatting stage.
  - GDSC2 pharmacogenomic screen (gene expression, IC50): https://www.cancerrxgene.org (GDSC2 release; data downloaded 2026-07-27)
  - TCGA pan-cancer RNA-seq, MC3 mutations (Synapse syn7824274), GISTIC2 copy number and Illumina 450K methylation: UCSC Xena / GDC (EB++AdjustPANCAN matrix, 11,069 samples)
  - DepMap 26Q1 CRISPR (Chronos) dependency: https://depmap.org
  - GSE25066 (GEO), GSE20194 (GEO), GSE131907 (GEO), GSE120575 (GEO), GSE72056 (GEO), GSE123139 (GEO), GSE115978 (GEO)
  - IMvigor210 (NCT02108652 companion RNA-seq data)
  - DrugComb v1.4 (Zenodo DOI 10.5281/zenodo.11102665)
  - CZ CELLxGENE Discover collection 61e422dd (dataset 134d34af)
  - CollecTRI signed network (data/collectri_network.csv snapshot; published collection [12])
  - CTRPv2 (PharmacoDB/ORCESTRA PharmacoSet)
  - PRISM 19Q4 (DepMap)
  - CCLE cell-line annotations (https://data.broadinstitute.org/ccle/Cell_lines_annotations_20181226.txt)
  - 10x Visium (BRCA, OV) and Xenium (breast IDC) public sections

  Processed NetITH matrices (Supplementary Tables 1–2) and calibrated values are provided as Supplementary Data and will be deposited with the final article; the frozen reviewer archive contains the same matrices.

  All custom analysis code (Python; complete pipeline runs in ~3 h on a standard workstation) is available in a public GitHub repository (github.com/tjogzt/netith, tagged release v5.7.1), with the environment locked in `environment.yml`. A reviewer-accessible private archive containing the tagged code, processed data and expected-output checksums is provided to editors and reviewers, in line with journal policy that code central to the conclusions be available during review. The repository will additionally be archived at Zenodo and the DOI inserted in the availability statement at the formatting stage; reproducibility from raw data to every figure is documented in the repository README with per-figure commands and source-data files. The revision analyses added for this round (CTRPv2/PRISM readout panels, random size-matched sub-network control, per-SD TCGA meta-analysis, doubling-time adjustment) are implemented in `code/R/19_readout_panels.R`, `20_random_subnetwork_control.R`, `21_tcga_continuous_meta.R` and `22_doubling_time_adjustment.R`.

**Summary.** Full computational protocols, software versions and per-analysis parameters are provided in SI-M4; the main text summarises the design.

**Data sources.** GDSC2 gene expression (Affymetrix CEL files) and ln(IC50) for 286 drugs (1,013 cell lines with matched expression); TCGA pan-cancer RNA-seq (UCSC Xena EB++AdjustPANCAN matrix; 11,069 samples), MC3 mutations, GISTIC2 copy number and Illumina 450K methylation; GSE25066 neoadjuvant breast cancer (Affymetrix HG-U133A; 306 patients with pCR annotation); GSE20194 neoadjuvant breast cancer (Affymetrix HG-U133A; 268 patients with pCR annotation); GSE131907 lung adenocarcinoma (10x Genomics; 6,834 cells after QC); a CZ CELLxGENE multi-cancer single-cell compendium (24,943 cells, 113 patients across seven outcome-annotated cancer types); IMvigor210 (n=348) for anti-PD-L1 analyses; DepMap 26Q1 Chronos dependency (18,530 genes, 1,208 cell lines); DrugComb v1.4; the CollecTRI signed network snapshot (42,990 interactions); CTRPv2 drug response (PharmacoGx PharmacoSet; AAC and IC50; 887 cell lines, 544 compounds) [55]; PRISM Repurposing 19Q4 secondary screen (log2 AUC; 1,482 compounds) [51]; measured cell-line doubling times from the CCLE cell-line annotation table (Doubling.Time.Calculated.hrs); and public 10x Visium (BRCA, OV) and Xenium (breast IDC) sections (sample-flow diagrams in Supplementary Fig. 2).

**NetITH computation.** For each sample, curated TF→target interactions contribute edge weights w·|z(TF)|·|z(target)| with w ∈ {−1,+1}; the non-normalized signed Laplacian L = D − A is formed, negative eigenvalues are clipped and the spectrum trace-normalised, and H = −Σᵢ λ̃ᵢ log₂ λ̃ᵢ over the focused 239-gene CollecTRI network (equation 1; SI-M4). Variants (normalized Laplacian, unsigned/amplitude-equalized, co-expression, Shannon per-cell, phospho) are defined in SI-N18/SI-M1/M2 and labelled throughout. The fixed 239-gene focused-set construction is the pre-specified primary construction for all external cohorts; alternative constructions are computed and reported only as sensitivity analyses. The focused set was fixed before any GDSC analysis, on the multi-cancer single-cell compendium: the 2,000 most variable genes of an 8,000-cell stratified subsample were intersected with CollecTRI, and every gene taking part in a curated edge with both endpoints among those genes was retained (239 genes; SI-M1). It was therefore not selected on drug response, but it was selected on the compendium later used for the patient-level NetITH_E comparison. Re-running the documented rule on the same input data reproduces the set exactly — 239 identical genes, 415 non-default CollecTRI edges (`results/focused_set_check/`; SI-M1).

**Controls.** Degree-preserving rewired nulls (directed configuration model; canonical double-edge swap), signed-permutation and amplitude-equalized nulls, five tumour-purity estimates and a sequencing-depth proxy, random TF subsets and correlation thresholds define the construct-control suite (full designs and draw counts in SI-N14).

**Association analyses.** Drug associations are Spearman correlations of NetITH with ln(IC50) across 286 GDSC compounds with Benjamini–Hochberg FDR, lineage adjustment by partial correlation on cancer-type dummies, and random-effects meta-analysis across cancers (primary: per-SD coding, unpenalised Cox, REML with Hartung–Knapp adjustment; original specification: DerSimonian–Laird); survival analysis uses Cox models with Schoenfeld-residual proportional-hazards checks; A pre-specified subgroup meta-analysis by tissue lineage was performed on the 20 cancers with archived per-cancer results (SI-N22); meta-regression on treatment strata was not attempted because per-cancer treatment records are incomplete and tissue-level immune-context annotations are unavailable for all 26 cancers, and the within-system treated/untreated stratification (SI-N6) is reported as the closest feasible subgroup contrast. Neoadjuvant and immunotherapy analyses use logistic and Cox regression per SD; single-cell pseudotime, outcome and spatial analyses are labelled descriptive where cells within a sample are not independent. NER, mediation, LiNGAM-ordering and instrumental-variable analyses are described in full in SI-N2/SI-N10/SI-D1.

**Statistical analysis and machine-learning reporting.** All p-values are two-sided unless stated; Welch tests and Spearman correlations are used for group comparisons and monotone associations. Regression models (4-TF LASSO/random forest; top-1,000-gene Lasso) were trained with fixed hyperparameters and evaluated by nested cross-validation (outer 5-fold, inner α selection); out-of-fold R²=0.04 is reported with in-sample values to show optimism, no independent test set was constructed, and these models are negative controls rather than deliverables; GSE25066 serves as the external system in which frozen GDSC coefficients fail to transfer (ρ=−0.06). Random seeds: 42 (Python pipeline), 49 (R re-implementation); DrugComb permutation seed 7. The Python and R implementations agree to Spearman ρ=0.999999 across 1,013 cell lines.

**Ethics.** All analyses used publicly available, de-identified data from their source consortia under their respective data-use agreements; no new human or animal data were generated.

### Author Contributions

T.Z. conceived and designed the study, interpreted the results, and supervised the work. Q.M. performed the core analyses, prepared the figures and drafted the manuscript. T.H. contributed to data curation, secondary analyses and figure preparation, and revised the manuscript. P.C., C.X., Y.W. and Q.S. contributed to data curation, validation and clinical interpretation. All authors reviewed and approved the final manuscript.

### Acknowledgements

We thank the GDSC, TCGA, DepMap, DrugComb, GEO and CollecTRI teams for the public resources on which this study depends. Generative AI (large language model) assistance was used for language editing, code drafting and internal consistency checking; all analyses, numerical results, interpretations and the final text were verified by the authors, who take full responsibility for the content.

### Declaration of interests

The authors declare no competing interests.

### Declaration of generative AI

During the preparation of this work, the authors used large-language-model-based tools for internal consistency checking and language review. The authors reviewed and edited all content and take full responsibility for the content of the publication.

### Funding

This work was supported by the National Natural Science Foundation of China (grant numbers 82403759 to C.X., 82403616 to Y.W. and 82403469 to Q.S.).

---

## Figure legends

**Figure 1: NetITH: definition, distributions, and construct controls.**
(A) Schematic of von Neumann entropy computation from the CollecTRI TF–target weighted graph (bulk: edge weights w·|z|·|z′| with w ∈ {−1,+1}; spatial: |ρ| co-expression). Boxes and arrows illustrate the pipeline; no data plotted.
(B) NetITH distributions: GDSC (n=1,013 cell lines) vs. TCGA (n=11,069 samples: primary tumours, matched normals and other). Kernel density estimates with medians labeled; n as indicated.
