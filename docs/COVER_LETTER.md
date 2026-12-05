# Cover Letter

**Date**: November 30, 2026

**To**: The Editor, *Patterns* (Cell Press)

---

Dear Editor,

We submit our manuscript, "NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list," for consideration in *Patterns* as a **research article**.

**What we did.** We define NetITH as a clipped spectral entropy of a sample-specific Laplacian on a curated CollecTRI TF–target graph (239 nodes; cohort-level expression weights), and characterize it — rather than advocate it as a biomarker — across 1,013 GDSC cell lines, 11,069 TCGA samples, 31,777 single cells and single-section spatial transcriptomics (the single-cell and spatial analyses are secondary/exploratory). Its mathematical properties, construct controls (degree-preserving rewired nulls, sign-permutation and rank-equalized nulls, purity and depth covariates) and sensitivity boundaries are reported alongside its associations.

**What we found, reported at full size.** Under the adopted construction, NetITH passes a topology+sign null and confounding controls, is not stronger than a same-gene expression-dispersion baseline, and fails an external-system transfer test, although the drug association survives split-sample selection across z-clip, sign-handling and normalization variants (selection-adjusted p=0.002); the normalized construction itself gives a null association, so the choice of normalization remains a disclosed degree of freedom rather than a source of the association. Its one drug-response association (higher NetITH with higher ln(IC50) for all 286 GDSC compounds; 276 FDR<0.05) recurs in a second panel scored with the same GDSC-derived NetITH values (CTRPv2: ln(IC50) median ρ=0.194; AAC 0.133 in the resistance direction), is null for the GDSC AUC readout and in PRISM under both the archived log2AUC analysis and an independent frozen-construction re-estimation in the PRISM 19Q4 secondary screen (median ρ=0.007; 2/1,448 compounds at FDR<0.05; carried-over GDSC scores median ρ=−0.017; 0/1,448 FDR<0.05), lies largely between lineages (lineage-adjusted median ρ≤0.06 in every panel), and is not explained by measured doubling time. Clinical associations are lineage-, readout- and construction-dependent and inconclusive (TCGA primary per-SD HR=0.953 [0.896–1.013], p=0.118; original 26-type specification HR=0.83, p=0.12; GSE25066 OR=0.86 under the fixed network; a previously reported opposite-direction trend reflects a construction change — both estimates are null), and predicted drug combinations show no DrugComb enrichment (p=0.75), and cell-line regulatory determinants attenuate substantially in tumours under the fixed network (*JUN*-only R² 0.28→0.126). We report these boundaries as the paper's content, not its appendix.

**The proposed contribution.** From these analyses we distilled a four-test audit list (topology+sign null, scalar baseline, confounding, external-system transfer), with the estimand, design, two provisional screening rules and two diagnostic tests tabulated in the manuscript (Table 2). It is illustrated, not validated: on a six-descriptor census it separates descriptors on construct-level tests where association strength does not, but summing pass/fail status does not separate the panel (ROC AUC 0.4), and the seven-member control panel scores literature-expected directions within one breast-cancer cohort (exact-binomial 95% lower bounds 0.16/0.48) rather than testing frozen-parameter transfer. We therefore position it as a provisional audit list illustrated on this score, not a validated reporting standard, and state how to extend the calibration.

**Why Patterns.** The manuscript's shape — a transparently bounded descriptor characterization, negative and limited results reported at full rigor as a deliberately documented case study, a provisional four-test audit list illustrated on one score and complete reproducibility infrastructure (versioned code, checksums, reviewer archive) — fits *Patterns*' data-science-and-reproducibility audience, where characterizing what a network-state score measures and where it fails, and proposing an evaluation protocol for the descriptor class, are contributions in their own right. The manuscript uses the *Patterns* front-matter framing — a bigger-picture statement for the broad data-science reader, highlights, a 142-word summary (within the journal limit) and a Data Science Maturity Level declaration (DSML 3, development/pre-production).

**Declarations.** This manuscript has not been published elsewhere, is not under consideration by another journal, and has not been posted as a preprint. All authors have approved the submission. All analyses used publicly available, de-identified data under their respective data-use agreements; no ethics approval was required. **Funding.** This work was supported by the National Natural Science Foundation of China (grant numbers 82403759 to C.X., 82403616 to Y.W. and 82403469 to Q.S.). The authors declare no competing interests. **Data and code availability.** All datasets are public and are listed with accessions/identifiers in the Data Availability section; custom code is available at https://github.com/tjogzt/netith (tagged release v5.7.1), and a reviewer-accessible archive with processed data and expected-output checksums is provided. **Generative AI.** Language-model assistance was used for language editing, code drafting and internal consistency checking; all analyses, numerical results, interpretations and the final text were verified by the authors, who take full responsibility for the content.

The initial submission follows the journal's format-free policy; a journal-formatted version can be supplied at the revision stage. The summary is 142 words.

Sincerely,

Tao Zhu, M.D., Ph.D.
Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology,
Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
zhutao@tjh.tjmu.edu.cn
ORCID: 0009-0001-0779-2245

---

## Manuscript Information (for the editorial office)

- **Authors**: Qingqing Mo¹,² (first author), Pingbo Chen¹,², Cheng Xu¹,², Ya Wang¹,², Ting Hu¹,², Qian Sun¹,², Tao Zhu¹,²,* (corresponding author; zhutao@tjh.tjmu.edu.cn). All authors share both affiliations: (1) Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China; (2) Key Laboratory of Cancer Invasion and Metastasis (Ministry of Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China. ORCIDs: Qingqing Mo 0009-0000-2946-2362; Pingbo Chen 0009-0009-2520-1697; Cheng Xu 0009-0009-8304-5290; Ya Wang 0000-0002-8295-0784; Ting Hu 0000-0002-9693-4697; Qian Sun 0000-0002-9313-8986; Tao Zhu 0009-0001-0779-2245.
- **Article type**: Research article
- **Main text**: Introduction through Discussion, with an Experimental procedures section including the Resource availability block; full computational details are in Supplementary Methods SI-M4. Front matter: bigger-picture statement, 4 highlights, 142-word summary, DSML-3 declaration. Main text (Introduction, Results, Discussion and Experimental procedures) is approximately 7,900 words excluding declarations, figure legends and references.
- **Display items**: 4 main figures and 2 main tables; Supplemental information: 15 figures, 30 rendered tables, 28 notes and Supplementary Data files (CSV).
- **Suggested reviewers** (names/affiliations to be verified by the corresponding author in the submission system). These recommended reviewers include authors of methods we cite (references [9], [11], [12], [15]); we have no ongoing collaborations or shared funding with any of them, and to our knowledge there are no conflicts of interest:
  1. *Network entropy / spectral graph theory*: M. De Domenico (Associate Professor, Department of Physics and Astronomy "Galileo Galilei", University of Padua, Italy; author of the spectral-entropy framework we build on, reference [15]) — method-level evaluation of the entropy construction.
  2. *GRN inference / TF activity (CollecTRI–decoupleR ecosystem)*: a developer of the CollecTRI/decoupleR tooling (e.g., P. Badia-i-Mompel, Universitat Pompeu Fabra) — evaluation of the curated-prior choice and its limits.
  3. *Single-cell GRN reconstruction*: K. Kamimoto (CellOracle) or a SCENIC-team member (S. Aibar, KU Leuven) — assessment of GRN-inference methods as alternatives.
