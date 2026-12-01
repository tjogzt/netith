# NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list


---

**Authors**: Qingqing Mo¹,² (first author), Pingbo Chen¹,², Cheng Xu¹,², Ya Wang¹,², Ting Hu¹,², Qian Sun¹,², Tao Zhu¹,²,*

**Correspondence**: Tao Zhu, zhutao@tjh.tjmu.edu.cn

**Affiliations**:
1. Department of Obstetrics and Gynecology, National Clinical Research Center for Obstetrics and Gynecology, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
2. Key Laboratory of Cancer Invasion and Metastasis (Ministry of Education), Hubei Key Laboratory of Tumor Invasion and Metastasis, Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China

**ORCIDs**: Qingqing Mo 0009-0000-2946-2362; Pingbo Chen 0009-0009-2520-1697; Cheng Xu 0009-0009-8304-5290; Ya Wang 0000-0002-8295-0784; Ting Hu 0000-0002-9693-4697; Qian Sun 0000-0002-9313-8986; Tao Zhu 0009-0001-0779-2245

*Corresponding author.


---

## The bigger picture

Computational biology is full of scores that promise to summarize the state of a cell's regulatory wiring in a single number, and such scores are often adopted as biomarkers before anyone has checked what they actually measure. This study takes one such score — the entropy of a transcription-factor network — and puts it through a systematic audit across drug-response screens, tumour cohorts, single-cell and spatial data.

The results are a cautionary tale. The score looks impressive at first, correlating with drug resistance for every drug in one screening panel. But the correlation largely comes from which tissue a cell line happens to be from, disappears when the response is read differently, transfers inconsistently to other panels, and does not beat a much simpler baseline. Its clinical associations are similarly weak. The useful product of the study is the audit itself: a four-test checklist (network-null model, scalar baseline, confounding control, and external-system transfer) that can be run on any proposed network-state score. The broader message for data-heavy biology is that a well-documented negative result — knowing exactly where a score works and where it fails — is as valuable as a positive one.

## Highlights

- A transcription-factor network entropy associates with drug response in two panels
- The association is largely between lineages and absent on other readouts
- Neither proliferation rate nor expression dispersion explains the score
- A provisional four-test audit list is proposed for network-state scores

## Summary

Network-state scores summarize how transcription factors are wired to their targets, but most are proposed as biomarkers before their behaviour is characterized. NetITH is a spectral entropy of a curated transcription-factor network, computed for each sample. Across pharmacogenomic panels its drug-response association recurs (median Spearman rho=0.23 in GDSC; 0.19 in CTRPv2) yet lies largely between cell lineages, is absent for GDSC AUC and PRISM readouts, does not exceed same-gene expression dispersion, and is unchanged by doubling-time adjustment. Its TCGA survival, neoadjuvant and single-cell associations are weak and construction-dependent. The transferable contribution of this study is a provisional four-test audit list — topology+sign null, scalar baseline, confounding control, external-system transfer — for evaluating any network-state descriptor before cross-system use.

## Data science maturity

DSML 3 — Development/pre-production: the descriptor and the audit list have been evaluated across multiple datasets and problem domains (pharmacogenomic panels, pan-cancer survival, neoadjuvant and immunotherapy cohorts, single-cell and spatial data), with open code and archived inputs.

## Introduction

Tumour transcriptomes differ not only in the abundance of individual genes but in how transcription factors (TFs) are wired to their targets. Genetic and non-genetic tumour heterogeneity [1,3] and clone-to-clone rewiring of regulatory programs can change that wiring, yet standard expression summaries collapse it into a few genes or pathways. Network-state descriptors — spectral entropies of regulatory graphs — were proposed to capture this dimension: signalling entropy and differential network entropy derive a system-level entropy from expression-derived graphs [4–7], single-cell entropy estimates differentiation potency from a cell's transcriptome [8], and network-inference and TF-activity frameworks reconstruct regulatory states from expression [9–11]. The field has expanded faster than the mathematical characterization of these scores: a descriptor intended for cross-system use should be defined unambiguously, tested against explicit null expectations, and have its associations reported with their boundaries of validity; without such characterization a score can appear predictive for reasons unrelated to the biology it claims to summarize.

