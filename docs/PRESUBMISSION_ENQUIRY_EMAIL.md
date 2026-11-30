To: The Editor, Briefings in Bioinformatics (Oxford University Press; verify the current editorial contact address on the journal's website before sending)
Subject: Presubmission enquiry: spectral entropy of transcription-factor networks — is this framing within scope?

Dear Editor,

We are considering submitting an Original Research (methods and benchmark survey) to Briefings in Bioinformatics and would value your guidance on scope before formal submission.

We introduce NetITH, the von Neumann entropy of a sample-specific transcription-factor–target graph (curated, signed CollecTRI prior; per-sample expression z-scores), and benchmark it systematically across 1,013 cell lines, 11,069 tumour samples, 31,777 single cells, and spatial sections. The central, deliberately honest finding is bounded transferability: drug-response associations are consistent in cell lines (286/286 directional; 276 FDR<0.05) yet comparable to a simple dispersion baseline; regulatory determinants attenuate in tumours (JUN R² 0.28→0.126 under the fixed network and matched definition); survival associations are inconclusive; and predicted drug combinations show no enrichment against degree-matched controls. We complement this with degree-preserving random-network null models, an amplitude-matched null, baseline, purity/depth confounding controls, and numerical spectral characterization, and we distill these into a four-test reporting protocol for network-state descriptors.

Does this framing — a rigorous characterization of what a network-state descriptor measures and where it fails, rather than a positive biomarker claim — fit Briefings in Bioinformatics' scope? A complete manuscript is ready; we would proceed immediately upon your encouragement.

Sincerely,

Tao Zhu
1. Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
2. Key Laboratory of Cancer Invasion and Metastasis (Ministry of Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
Email: zhutao@tjh.tjmu.edu.cn
ORCID: 0009-0001-0779-2245

---

Attached / pasted below for reference:

Title: NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list

Abstract: Tumour transcriptomes differ not only in abundance but in how transcription-factor–target interactions are engaged. We define NetITH as the von Neumann entropy of a sample-specific Laplacian on a CollecTRI TF–target graph (239 nodes) with cohort-level expression weights, and evaluate it in 1,013 cell lines, 11,069 tumour and matched-normal samples and 31,777 single cells. NetITH is independent of mutation burden. It tracks higher ln(IC50) for all 286 GDSC compounds (276 with FDR<0.05) — an association that recurs in a second panel (CTRPv2: ln(IC50) median ρ=0.19; AAC 0.13 in the resistance direction), is null for GDSC AUC and PRISM, lies largely between lineages, and is not explained by measured doubling time, with incremental R² of 0.0019. In TCGA the survival association is inconclusive (HR=0.95 per SD, p=0.12); a neoadjuvant cohort shows no association under the fixed-network recomputation (OR=0.86 per SD, p=0.29). Cell-line TF coefficients attenuate substantially in tumours under the fixed network (*JUN*-only R² 0.28→0.126). Predicted drug combinations show no DrugComb enrichment (p=0.75). NetITH is therefore a characterized network-state descriptor, not a biomarker. We distill a four-test reporting protocol for such descriptors.
---
