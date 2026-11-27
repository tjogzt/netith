# Cover Letter

**Date**: November 27, 2026

**To**: The Editor, *Bioinformatics* (Oxford University Press)

---

Dear Editor,

We submit our manuscript, "NetITH: a characterized spectral-entropy descriptor of transcription-factor networks, with a four-test reporting protocol for network-state scores," for consideration in *Bioinformatics* as a Methods paper.

**What we did.** We define NetITH as a clipped spectral entropy of a sample-specific Laplacian on a curated CollecTRI TF–target graph (239 nodes, signed weights w·|z(TF)|·|z(target)|, w ∈ {−1,+1}) with cohort-level expression weights, and characterize it — rather than advocate it as a biomarker — across bulk (GDSC, 1,013 cell lines; TCGA, 11,069 tumour and matched-normal samples), single-cell (31,777 cells) and spatial transcriptomic data. Its mathematical properties, construct controls and sensitivity boundaries are reported with the same rigor as its associations.

**What we found — honestly.** NetITH passes the topology-null and confounding tests, only partially satisfies the scalar-baseline test, and does not transfer under the fixed-network test. Its one drug-response association (higher NetITH with higher ln(IC50) for all 286 GDSC compounds; 276 FDR<0.05) is readout-specific and matches an expression-dispersion baseline in strength (mean incremental R²=0.0019). Clinical associations are inconclusive (TCGA HR=0.83, p=0.12; GSE25066 OR=0.86, p=0.29 under the fixed network; a previously reported opposite-direction trend reflects a construction change), and predicted drug combinations show no DrugComb enrichment (p=0.75). We report these boundaries as the paper's content, not its appendix.

**The transferable contribution.** The four-test reporting protocol we distill (topology null, scalar baseline, confounding, fixed-network transfer) is calibrated on a six-descriptor census and a seven-member gold-standard panel: its fixed-network transfer test separates descriptors with literature-established cross-system associations (sensitivity and specificity 1.0), whereas fixed in-system thresholds do not (specificity 0.2–0.4). We propose it as a reporting standard for any network-state descriptor before cross-system use — the deliverable we believe most valuable to the journal's readership.

**Why Bioinformatics.** The manuscript's shape — a transparently bounded descriptor characterization, negative results reported at full rigor, a reusable evaluation protocol and complete reproducibility infrastructure (versioned code, checksums, a private reviewer archive) — matches the journal's Methods scope, where characterization of a network-state score and an evaluation protocol for the descriptor class are contributions in their own right.

**Declarations.** This manuscript has not been published elsewhere, is not under consideration by another journal, and has not been posted as a preprint. All authors have approved the submission. All analyses used publicly available, de-identified data under their respective data-use agreements; no ethics approval was required. **Funding.** This work was supported by the National Natural Science Foundation of China (grant numbers 82403759 to C.X. and 82403616 to Y.W.). The authors declare no competing interests. **Generative AI.** Language-model assistance was used for language editing, code drafting and internal consistency checking; all analyses, numerical results, interpretations and the final text were verified by the authors, who take full responsibility for the content.

Sincerely,

Tao Zhu, M.D., Ph.D.
Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology,
Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
zhutao@tjh.tjmu.edu.cn
ORCID: 0009-0001-0779-2245

---

## Manuscript Information (for the editorial office)

- **Authors**: Ting Hu¹,² (first author), Qingqing Mo¹,², Pingbo Chen¹,², Cheng Xu¹,², Ya Wang¹,², Qian Sun¹,², Tao Zhu¹,²,* (corresponding author). All authors share both affiliations: (1) Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China; (2) Key Laboratory of Cancer Invasion and Metastasis (Ministry of Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China. ORCID (Tao Zhu): 0009-0001-0779-2245.
- **Submission type**: Methods
- **Main text**: Introduction through Discussion (abstract: 204 words; excludes Online Methods, references, and figure legends)
- **Display items**: Main: 4 figures. Supplementary: 15 figures, 28 tables, Supplementary Data files (CSV).
- **Suggested reviewers** (names/affiliations to be verified by the corresponding author in the submission system). These recommended reviewers include authors of methods we cite (references [9], [11], [12], [15]); we have no ongoing collaborations or shared funding with any of them, and to our knowledge there are no conflicts of interest:
  1. *Network entropy / spectral graph theory*: M. De Domenico (Associate Professor, Department of Physics and Astronomy "Galileo Galilei", University of Padua, Italy; author of the spectral-entropy framework we build on, reference [15]) — method-level evaluation of the entropy construction.
  2. *GRN inference / TF activity (CollecTRI–decoupleR ecosystem)*: a developer of the CollecTRI/decoupleR tooling (e.g., P. Badia-i-Mompel, Universitat Pompeu Fabra) — evaluation of the curated-prior choice and its limits.
  3. *Single-cell GRN reconstruction*: K. Kamimoto (CellOracle) or a SCENIC-team member (S. Aibar, KU Leuven) — assessment of GRN-inference methods as alternatives.
