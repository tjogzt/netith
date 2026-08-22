To: The Editor, Nature Computational Science (verify the current editorial contact address on the journal's website before sending)
Subject: Presubmission enquiry: spectral entropy of transcription-factor networks — is this framing within scope?

Dear Editor,

We are considering submitting an Article to Nature Computational Science and would value your guidance on scope before formal submission.

We introduce NetITH, the von Neumann entropy of a sample-specific transcription-factor–target graph (curated, signed CollecTRI prior; per-sample expression z-scores), and benchmark it systematically across 1,013 cell lines, 11,069 tumour samples, 31,777 single cells, and spatial sections. The central, deliberately negative finding is limited transferability: drug-response associations are consistent in cell lines (286/286 directional; 276 FDR<0.05) yet comparable to a simple dispersion baseline; regulatory determinants collapse in tumours (JUN R² 0.28→0.007); survival associations are inconclusive; and predicted drug combinations show no enrichment against degree-matched controls. We complement this with degree-preserving random-network null models, baseline, purity/depth confounding controls, and numerical spectral characterization, and we distill these into a four-test reporting protocol for network-state descriptors.

Does this framing — a rigorous characterization of what a network-state descriptor measures and where it fails, rather than a positive biomarker claim — fit Nature Computational Science's scope? A complete manuscript is ready; we would proceed immediately upon your encouragement.

Sincerely,

Tao Zhu
1. Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
2. Key Laboratory of Cancer Invasion and Metastasis (Ministry of Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
Email: zhutao@tjh.tjmu.edu.cn
ORCID: 0009-0001-0779-2245

---

Attached / pasted below for reference:

Title: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations

Abstract: Tumour transcriptomes differ not only in abundance but in how transcription-factor–target interactions are engaged. We define NetITH as the von Neumann entropy of a sample-specific Laplacian on a CollecTRI TF–target graph (239 nodes) with cohort-level expression weights, and evaluate it in 1,013 cell lines, 11,069 tumours and 31,777 single cells. NetITH is independent of mutation burden. It tracks higher drug IC50 for all 286 GDSC compounds (276 with FDR<0.05), yet the effect size matches an expression-dispersion baseline and incremental R² is 0.003. In TCGA the survival association is directionally protective but inconclusive (HR=0.83, p=0.12); a neoadjuvant cohort trends in the opposite direction to cell-line resistance. Cell-line TF coefficients do not transfer to tumours (*JUN*-only R² 0.28→0.007). Predicted drug combinations show no DrugComb enrichment (p=0.75). NetITH is therefore a characterized network-state descriptor, not a biomarker. We distill a four-test reporting protocol for such descriptors.
---