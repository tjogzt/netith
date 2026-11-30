# Presubmission Enquiry — *Bioinformatics*, Oxford University Press

> **Status note (2026-09-14)**: superseded — the submission decision is now a direct submission to *Bioinformatics* (OUP) without a presubmission enquiry; this text is retained for the record and re-targeted below.

**To**: Editor, Bioinformatics
**From**: Tao Zhu (zhutao@tjh.tjmu.edu.cn), Tongji Hospital, Tongji Medical College, Huazhong University of Science and Technology
**Date**: 2026-09-08
**Manuscript title**: *NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list*

---

## Enquiry

I am writing to enquire whether *Bioinformatics* would consider a methodological-protocol manuscript that characterises a network-state descriptor and formalises a reporting standard for such descriptors, rather than claiming a positive biomarker.

**What we did.** We define NetITH, the von Neumann entropy of a sample-specific Laplacian built on the curated, signed CollecTRI TF–target prior (239-gene focused set; edge weight w·|z(TF)|·|z(target)|, w ∈ {−1,+1}; negative eigenvalues clipped, spectrum trace-normalised). We evaluate it across 1,013 cell lines (286-drug screen), 11,069 TCGA tumours (26-cancer survival meta-analysis), a neoadjuvant cohort (GSE25066, n=306), an immunotherapy cohort (IMvigor210, n=298), DepMap 26Q1 CRISPR, 31,777 single cells and three spatial platforms, and we formalise a **four-test reporting protocol** for network-state descriptors: (1) topology versus a degree-preserving null; (2) scalar dispersion baseline on the same gene set; (3) purity/depth confounding; (4) fixed-network cross-platform transfer. The protocol is applied to two existing descriptors (TF-activity aggregates, which fail Test 2; Teschendorff STRING signaling entropy).

**What we found.** NetITH tracks higher ln(IC50) for all 286 GDSC compounds (276 BH-FDR<0.05), but the association recurs in CTRPv2 (ln(IC50) median ρ=0.194; AAC 0.133 in the resistance direction), is null for GDSC AUC and in PRISM (0/1,482 compounds FDR<0.05), lies largely between lineages (lineage-adjusted median ρ≤0.06), and is not explained by measured doubling time, and its raw strength is comparable to a same-gene-set dispersion baseline (median ρ=0.232 versus focused-MAD 0.274) with higher directional consistency (286/286 versus 270/286 drugs); a signed-permutation null (median ρ=0.006) quantifies the information gain attributable to edge signs. TCGA survival is directionally protective but inconclusive (RE HR=0.827, p=0.12, I²=60%), with no independent prognostic value after clinical adjustment. *JUN*-regulon explanatory power attenuates ~2-fold across platforms under the fixed network (R² 0.28→0.126), and predicted drug combinations show no DrugComb enrichment (p=0.75). In single cells, patient-level NetITH_E (Shannon entropy of the within-patient per-cell entropy distribution) distinguished outcome (d=0.62, p=0.017; not robust to cell-count adjustment, SI-N22) in a 113-patient compendium — a signal that is Shannon-construction-specific (all von-Neumann variants null) and, across two independent cohorts, localises to the tumour-cell compartment (GSE72056 tumour vs immune d=0.57, p=2.7×10⁻⁴⁷) rather than an immune-intrinsic property (GSE120575 d=0.09, n.s.). NetITH is therefore a characterised network-state descriptor whose determinants and clinical associations are partly attenuated and vary by readout and panel across systems — not a biomarker.

**Why Bioinformatics.** The manuscript's contribution is a rigorous, methods-oriented characterisation of what a network-state descriptor measures and where it fails, packaged as a formalised four-test reporting protocol applicable to any network-state descriptor — tool-plus-limited-validation work of the kind published in the journal's methods and benchmark coverage. All numbers are reproducible (R/Python dual implementation, core agreement to six decimals; 23-item consistency checker; code at github.com/tjogzt/netith).

May I enquire whether this framing fits the journal's scope before submission?
