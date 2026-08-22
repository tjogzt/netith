# NetITH Review Packet(共享评审包)

**Title**: Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state
**Author**: Tao Zhu (Tongji Hospital, Tongji Medical College, HUST)
**Target venue (planned)**: Nature Computational Science (Article; presubmission enquiry first)
**Route stage**: pre-submission; manuscript complete (3,349 words main text, 143-word abstract, 4 main figures + 10 ED figures + 3 SI figures, 26 supplementary tables, 19 supplementary notes)

## 1. Abstract (verbatim)
Tumour transcriptomes differ not only in abundance but in how transcription-factor–target interactions are engaged. We define NetITH as the von Neumann entropy of a sample-specific Laplacian on a CollecTRI TF–target graph (239 nodes) with cohort-level expression weights, and evaluate it in 1,013 cell lines, 11,069 tumours and 31,777 single cells. NetITH is independent of mutation burden. It tracks higher drug IC50 for all 286 GDSC compounds (276 with FDR<0.05), yet the effect size matches an expression-dispersion baseline and incremental R² is 0.003. In TCGA the survival association is directionally protective but inconclusive (HR=0.83, p=0.12); a neoadjuvant cohort trends in the opposite direction to cell-line resistance. Cell-line TF coefficients do not transfer to tumours (JUN-only R² 0.28→0.007). Predicted drug combinations show no DrugComb enrichment (p=0.75). NetITH is therefore a characterized network-state descriptor, not a biomarker. We distill a four-test reporting protocol for such descriptors.

## 2. Core method (NetITH)
- von Neumann entropy of the **non-normalised graph Laplacian L = D − A** of a per-sample weighted adjacency A built from the CollecTRI TF–target prior (42,990 edges curated; focused set 239 genes: 64 TF-role + 175 target-role; 613 edges used in GDSC).
- Edge weight per sample: |w| · |z(TF)| · |z(target)|, z = cohort-level expression z-score clipped [−3, 3]; A symmetrised (A+A^T) before eigendecomposition; entropy H = −Σ ρᵢ log₂ ρᵢ with ρᵢ = λᵢ/tr(L).
- Evaluated on: GDSC 1,013 cell lines (RNA + IC50 for 286 drugs); TCGA pan-cancer 11,069 tumours (survival, TMB, treatment strata); GSE25066 neoadjuvant (n=306 with pCR); IMvigor210 immunotherapy (n=298); DepMap 26Q1 CRISPR (18,435 genes); single-cell (31,777 cells, 7 cancer types); spatial (Visium BRCA 3,377 spots, Xenium 30,000-cell sample, ovarian Visium 4,205 spots negative control); DrugComb v1.4 (11/154 matched pairs).
- R re-implementation cross-validated vs Python: NetITH ρ=0.999999; drug ρ=0.999993 (276 BH-FDR); TCGA median 2.96.

## 3. Key results (with numbers)
1. **Drug sensitivity (GDSC)**: higher NetITH ↔ higher ln(IC50) for all 286 drugs (median ρ=+0.232; 276/286 BH-FDR<0.05). But effect size matches expression-MAD baseline; after MAD rank-partial adjustment 261/286 remain FDR<0.05 (median ρ 0.232→0.155); incremental R² over MAD is 0.003. Degree-preserving null: real median ρ=0.232 vs null 0.130 (z=3.45, p=5.7×10⁻⁴).
2. **Survival (TCGA)**: RE meta HR=0.827 [0.651–1.051], p=0.121, I²=60.0% (26 cancers, 9,633 patients, 3,073 events); FE HR=0.852 p=0.023; direction protective in 14/26; inconclusive. Treatment-stratified interaction p=0.54. Nomogram C-index 0.66–0.83 but no independent value after clinical adjustment (MV p>0.19). TMB retains independent value in BLCA/SKCM/KIRC, NetITH does not.
3. **No transfer**: JUN-only R² 0.28 (GDSC) → 0.007 (TCGA median); 4-TF model in-sample RF 0.71 vs nested-CV 0.04; GDSC-trained coefficients on GSE25066 ρ=−0.057 (p=0.32).
4. **Neoadjuvant (GSE25066)**: OR=1.27/SD (p=0.13), trend OPPOSITE to cell-line resistance (higher NetITH → higher pCR); MD Anderson OR=1.44 (p=0.050).
5. **Immunotherapy (IMvigor210)**: OR=0.87/SD (p=0.36), non-significant.
6. **Hypothesis generation (NER)**: NER-2 top combo JUN+FOS+STAT1+ZBTB20; NER-3 Tozasertib top slope; NER-5 DrugComb: 6/11 permissive (global 18.1%), 1/11 strict (global 13.1%), permutation p=0.75 → no enrichment; 93% predictions novel.
7. **Construct validity**: genomic ITH ~0 (0/170 CGC genes FDR<0.05); CRISPR differential dependency 109/18,435 genes (FERMT2 d=−0.64); expression stratification max |Δ|=0.23 < 0.5; 62 genes concordant in both modalities (11 immune/B-cell related, 3 CollecTRI TFs); GRN ablation all TFs <±1% (JUN +0.74%, p=5.9×10⁻⁴).
8. **Anchoring**: EMT ρ=0.03 (n.s.); mRNAsi ρ=−0.14 (p=2×10⁻⁴³); EREG ρ=−0.16; DTP Fisher p=0.96 — NetITH is not a plasticity pathway.
9. **Spatial**: Visium BRCA core→margin ρ=+0.152 (p=8.6×10⁻¹⁹), inversely with B-cell/CAF scores; Xenium single-cell gradient INVERTED (core→margin ρ=−0.091); ovarian negative control ρ=−0.017 (p=0.28). Single-section case studies.
10. **Baselines**: STRING-PPI signaling entropy (Teschendorff) ρ=0.193 with NetITH; TF-activity baselines do not reproduce drug associations (median ρ −0.11 to −0.19 vs +0.232).

## 4. Structure (main text, 6 Results sections)
A Regulatory-Network Entropy Score / Construct Controls / Context-Dependent Associations / Limited Reconstructability and Failed Transfer / Hypothesis Generation / Single-Cell and Spatial Resolution → Discussion (incl. four-test reporting protocol for network-state descriptors) → Methods → References (≤50).

## 5. Figures
Fig1 definition/distribution (4 panels); Fig2 drug+clinical (4); Fig3 robustness/construct validity (8); Fig4 NER hypothesis generation (4); ED Figs 1–10; SI Figs 1–3. All regenerated in R/ggplot2 (180 mm, ≥7 pt, 300 dpi PNG, per-panel exports) and numbers cross-checked against cached results.

## 6. Progress/reproducibility status
- Python pipeline (scripts/) + R re-analysis (code/R/) both complete; R vs Python core numbers match to 6 decimals.
- 22-item consistency checker passes; three documents build to PDF (22/21/3 pages) with 0 missing characters.
- Data availability: github.com/tjogzt/netith (repo ready, not yet pushed); Zenodo DOI and Code Ocean capsule pending.
- Pending author items: Reporting Summary finalization, funding/acknowledgments, reviewer email verification, presubmission enquiry to NCS.
- REVISION_CHECKLIST records 54 decision entries (D-01 … D-54) covering the full audit trail: 8 review rounds, 21+14+24 numerical truth-table checks, figure overhaul (17/17 pass), panel exports, R re-implementation.

## 7. What the author wants from this review council
1. Theme/topic positioning: is "a characterized network-state descriptor, NOT a biomarker" a viable Nature Computational Science story, and is the negative-result framing defensible?
2. Methods: any statistical or design flaw in the core analysis chain?
3. Progress: is the manuscript complete enough for presubmission enquiry?
4. Results/conclusions: over- or under-claiming anywhere?
5. Narrative: is the six-section Results flow compelling; what to cut/merge?
6. Journal recommendation with latest impact factors and article processing charges.
