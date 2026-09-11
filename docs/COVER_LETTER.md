# Cover Letter

**Date**: September 10, 2026

**To**: The Editor, *Briefings in Bioinformatics* (Oxford University Press)

---

Dear Editor,

We submit our manuscript, "NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations," for consideration in *Briefings in Bioinformatics*. We introduce NetITH, a spectral entropy descriptor of sample-specific transcription-factor–target networks (von Neumann entropy of a CollecTRI-informed TF–target Laplacian), and evaluate its mathematical robustness and biological associations across public bulk (GDSC, 1,013 cell lines; TCGA, 11,069 tumour and matched-normal samples), single-cell (31,777 cells), and spatial transcriptomic datasets.

The central result is not a universally prognostic biomarker, but a **context-dependent network state**: NetITH is consistently associated with drug response in cell-line models (286/286 GDSC drugs directionally positive; 276 FDR<0.05; 264/286 drugs remain ρ>0 after lineage adjustment) — an association that is GDSC-assay-specific, since it did not replicate in the independent PRISM Repurposing screen (median ρ=0.002; 0/1,482 compounds FDR<0.05; a three-factor attribution in SI-N19 locates most of the cross-screen collapse in the readout: paired shared-drug median ρ 0.236 (GDSC ln(IC50)) → 0.058 (GDSC AUC) → 0.031 (PRISM)) — whereas its clinical associations are heterogeneous (random-effects meta-analysis HR=0.83, inconclusive; no neoadjuvant association under the fixed network, OR=0.86, p=0.29), and the regulatory determinants learned in cell lines attenuate in tumours (JUN-only R² 0.28→0.126 under the fixed network and matched definition). An exploratory prioritization workflow (NER) generated ranked combination hypotheses; database concordance was threshold-dependent and showed **no enrichment against degree-matched controls (p=0.75)**, which we report as a negative result and treat as a limit on computational corroboration.

**Why Briefings in Bioinformatics.** We believe this work offers the journal's readership three things. First, a complete characterization of von Neumann graph entropy under a curated, signed prior (edge weights w·|z(TF)|·|z(target)| with w ∈ {−1,+1}; negative eigenvalues clipped before trace normalization) with per-sample activity: exact spectral construction, numerical validation (unit tests; SVD approximation error ≤0.022 bits), and construct controls (degree-preserving random-network null models, a simple dispersion baseline, an amplitude-matched null that isolates the wiring contribution, and purity/depth confounding checks) — answering, for this descriptor class, what the quantity actually measures. Second, a formalized four-test reporting protocol — (1) topology versus a degree-preserving null, (2) scalar dispersion baseline on the same gene set, (3) purity/depth confounding, and (4) fixed-network cross-platform transfer — each test with a pre-specified criterion, proposed for any network-state descriptor and calibrated on a seven-descriptor census (signaling entropy, differential network entropy, a TF-activity variance aggregate, expression Shannon entropy, expression MAD, and a CytoTRACE proxy; Supplementary Fig. 6): NetITH is the only member whose topology-null pass is robust (real median drug ρ=0.232 versus a 50-draw rewired null, empirical p=1/51, the same double-edge-swap design applied to all network descriptors), it carries the lowest purity confounding (max |ρ|=0.093 across five purity estimates versus 0.19–0.62 for the panel), and it is the only descriptor with 286/286 directionally positive drug associations — while the census also documents, as part of the protocol's calibration, that ln(IC50)-readout specificity is shared by all expression-based descriptors and that scalar baselines lead in raw association strength. Third, a quantified warning about cell-line→tumour transfer: regulatory coefficients learned in one system attenuate in another (JUN R² 0.28→0.126; per-TF coefficients uncorrelated across platforms), a lesson with direct consequences for computational biology practice. The paper is structured as a methods-and-benchmark characterization — metric definition → mathematical/numerical characterization → systematic benchmarking (vs. 5 ITH metrics) → boundary results → a reporting protocol with a calibrated reference panel — matching the journal's original-research methods coverage, which now substantially outnumbers its review articles.

To our knowledge, NetITH is distinct in combining a curated TF–target prior with a sample-specific spectral entropy formulation and in reporting, with the same rigor as the positive results, the boundary results: limited increment over simple baselines, no DrugComb enrichment, and poor cross-system transferability.

**Declarations.** This manuscript has not been published elsewhere, is not under consideration by another journal, and has not been posted as a preprint. All authors have approved the submission. All analyses used publicly available, de-identified data under their respective data-use agreements; no ethics approval was required.

Sincerely,

[Corresponding Author Name]
[Affiliation]
[Email]
[ORCID]

---

## Manuscript Information (for the editorial office)

- **Submission type**: Original Research (methods and benchmark survey)
- **Main text**: Introduction through Discussion (abstract: 143 words; excludes Online Methods, references, and figure legends)
- **Display items**: Main: 4 figures. Extended Data: 10 figures + 2 tables. Supplementary: 6 figures, 26 tables, Supplementary Data files (CSV).
- **Suggested reviewers** (names/affiliations to be verified by the corresponding author in the submission system). These recommended reviewers include authors of methods we cite (references [9], [11], [12], [15]); we have no ongoing collaborations or shared funding with any of them, and to our knowledge there are no conflicts of interest:
  1. *Network entropy / spectral graph theory*: M. De Domenico (Associate Professor, Department of Physics and Astronomy "Galileo Galilei", University of Padua, Italy; author of the spectral-entropy framework we build on, reference [15]) — method-level evaluation of the entropy construction.
  2. *GRN inference / TF activity (CollecTRI–decoupleR ecosystem)*: a developer of the CollecTRI/decoupleR tooling (e.g., P. Badia-i-Mompel, Universitat Pompeu Fabra) — evaluation of the curated-prior choice and its limits.
  3. *Single-cell GRN reconstruction*: K. Kamimoto (CellOracle) or a SCENIC-team member (S. Aibar, KU Leuven) — assessment of GRN-inference methods as alternatives.
  4. *Pharmacogenomics / drug-response modelling*: F. Iorio (GDSC; Iorio et al., Cell 2016) or a DepMap-affiliated methodologist (e.g., A. Tsherniak, Broad Institute) — assessment of drug-sensitivity analyses and Chronos usage.
  - *Opposed reviewers*: none identified; authors will verify conflicts in the submission system.
- **Code**: a Code Ocean capsule (one-click reproduction of all main figures) will be provided during review, in line with the journal's code-sharing expectations; capsule executability has been verified in our reproducibility rerun (all scripts run end-to-end; REPRODUCIBILITY_REPORT.md), and the pipeline is additionally available as a reviewer-accessible private archive, with a tagged GitHub release and Zenodo DOI planned upon acceptance.
- **Reproducibility evidence**: a full-rerun verification report (REPRODUCIBILITY_REPORT.md) accompanies the package — every number in the manuscript was recomputed from the deposited scripts and data, with 24 key results reproduced exactly and 18 legacy draft values corrected and traced to their analysis outputs.
- **Supporting documents**: we will provide a reporting summary and an inventory of supporting information (display items, supplementary notes/figures/tables/data files with legends and checksums; see INVENTORY_OF_SUPPORTING_INFORMATION.md) with the submission.
- **Data version note**: all data were downloaded on 2026-07-27 (see ENVIRONMENT.txt). The analysis uses DepMap 26Q1, the latest stable release at download time (DepMap releases twice yearly; no newer release existed at submission). The CRISPR-based results were recomputed on the 26Q1 Chronos matrix (SHA-256 in ENVIRONMENT.txt) as a version audit; see SI-N17.
