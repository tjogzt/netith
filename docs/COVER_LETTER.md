# Cover Letter

**Date**: August 16, 2026

**To**: The Editor, *Nature Computational Science*

---

Dear Editor,

We submit our manuscript, "NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations," for consideration as an **Article** in *Nature Computational Science*. We introduce NetITH, a spectral entropy descriptor of sample-specific transcription-factor–target networks (von Neumann entropy of a CollecTRI-informed TF–target Laplacian), and evaluate its mathematical robustness and biological associations across public bulk (GDSC, 1,013 cell lines; TCGA, 11,069 tumour and matched-normal samples), single-cell (31,777 cells), and spatial transcriptomic datasets.

The central result is not a universally prognostic biomarker, but a **context-dependent network state**: NetITH is consistently associated with drug response in cell-line models (286/286 GDSC drugs directionally positive; 276 FDR<0.05; 264/286 drugs remain ρ>0 after lineage adjustment) — an association that is GDSC-assay-specific, since it did not replicate in the independent PRISM Repurposing screen (median ρ=0.002; 0/1,482 compounds FDR<0.05; reported in the main text) — whereas its clinical associations are heterogeneous (random-effects meta-analysis HR=0.83, inconclusive; neoadjuvant-chemotherapy evidence directionally protective), and the regulatory determinants learned in cell lines transfer poorly to primary tumours (JUN-only R² 0.28→0.007). An exploratory prioritization workflow (NER) generated ranked combination hypotheses; database concordance was threshold-dependent and showed **no enrichment against degree-matched controls (p=0.75)**, which we report as a negative result and treat as a limit on computational corroboration.

**Why Nature Computational Science.** We believe this work offers computational scientists three things. First, a complete characterization of von Neumann graph entropy under a curated, signed prior (edge weights w·|z(TF)|·|z(target)| with w ∈ {−1,+1}; negative eigenvalues clipped before trace normalization) with per-sample activity: exact spectral construction, numerical validation (unit tests; SVD approximation error ≤0.022 bits), and construct controls (degree-preserving random-network null models, a simple dispersion baseline, and purity/depth confounding checks) — answering, for this descriptor class, what the quantity actually measures. Second, a formalized four-test reporting protocol — (1) topology versus a degree-preserving null, (2) scalar dispersion baseline on the same gene set, (3) purity/depth confounding, and (4) fixed-network cross-platform transfer — each test with a pre-specified criterion and applied to two existing descriptors (TF-activity aggregates and Teschendorff signaling entropy), which we propose for any network-state descriptor. Third, a quantified warning about cell-line→tumour transfer: regulatory coefficients learned in one system do not transfer to another (JUN R² 0.28→0.007; per-TF coefficients uncorrelated across platforms), a lesson with direct consequences for computational biology practice. The paper follows the journal's computational-discovery structure: metric definition → mathematical/numerical characterization → systematic benchmarking (vs. 5 ITH metrics) → biological discovery → hypothesis generation.

To our knowledge, NetITH is distinct in combining a curated TF–target prior with a sample-specific spectral entropy formulation and in reporting, with the same rigor as the positive results, the boundary results: limited increment over simple baselines, no DrugComb enrichment, and poor cross-system transferability.

**Declarations.** This manuscript has not been published elsewhere, is not under consideration by another journal, and has not been posted as a preprint. It is not a transfer from another Nature Portfolio journal. We have not previously submitted a presubmission enquiry for this work. All analyses used publicly available, de-identified data under their respective data-use agreements; no ethics approval was required. All authors have approved the submission.

Sincerely,

[Corresponding Author Name]
[Affiliation]
[Email]
[ORCID]

---

## Manuscript Information (for the editorial office)

- **Submission type**: Article (double-anonymized review available on request — we would welcome it)
- **Word count (main text)**: 3,349 (Introduction through Discussion; excludes abstract, Methods, references, figure legends; limit 3,500)
- **Abstract**: 143 words
- **Display items**: Main: 4 figures (within the limit of 6). Extended Data: 10 figures + 2 tables (≤10 figures). Supplementary: 3 figures, 26 tables, Supplementary Data files (CSV).
- **Suggested reviewers** (names/affiliations to be verified by the corresponding author in the submission system). These recommended reviewers include authors of methods we cite (references [9], [11], [12], [15]); we have no ongoing collaborations or shared funding with any of them, and to our knowledge there are no conflicts of interest:
  1. *Network entropy / spectral graph theory*: M. De Domenico (Associate Professor, Department of Physics and Astronomy "Galileo Galilei", University of Padua, Italy; author of the spectral-entropy framework we build on, reference [15]) — method-level evaluation of the entropy construction.
  2. *GRN inference / TF activity (CollecTRI–decoupleR ecosystem)*: a developer of the CollecTRI/decoupleR tooling (e.g., P. Badia-i-Mompel, Universitat Pompeu Fabra) — evaluation of the curated-prior choice and its limits.
  3. *Single-cell GRN reconstruction*: K. Kamimoto (CellOracle) or a SCENIC-team member (S. Aibar, KU Leuven) — assessment of GRN-inference methods as alternatives.
  4. *Pharmacogenomics / drug-response modelling*: F. Iorio (GDSC; Iorio et al., Cell 2016) or a DepMap-affiliated methodologist (e.g., A. Tsherniak, Broad Institute) — assessment of drug-sensitivity analyses and Chronos usage.
  - *Opposed reviewers*: none identified; authors will verify conflicts in the submission system.
- **Code**: a Code Ocean capsule (one-click reproduction of all main figures) will be provided during review, in line with *Nature Computational Science* policy on code sharing for review; capsule executability has been verified in our reproducibility rerun (all scripts run end-to-end; REPRODUCIBILITY_REPORT.md), and the pipeline is additionally available as a reviewer-accessible private archive, with a tagged GitHub release and Zenodo DOI planned upon acceptance.
- **Reproducibility evidence**: a full-rerun verification report (REPRODUCIBILITY_REPORT.md) accompanies the package — every number in the manuscript was recomputed from the deposited scripts and data, with 24 key results reproduced exactly and 18 legacy draft values corrected and traced to their analysis outputs.
- **Supporting documents**: we will provide the Nature Portfolio life-sciences reporting summary and an inventory of supporting information (display items, supplementary notes/figures/tables/data files with legends and checksums; see INVENTORY_OF_SUPPORTING_INFORMATION.md) with the submission.
- **Data version note**: all data were downloaded on 2026-07-27 (see ENVIRONMENT.txt). The analysis uses DepMap 26Q1, the latest stable release at download time (DepMap releases twice yearly; no newer release existed at submission). The CRISPR-based results were recomputed on the 26Q1 Chronos matrix (SHA-256 in ENVIRONMENT.txt) as a version audit; see SI-N17.
