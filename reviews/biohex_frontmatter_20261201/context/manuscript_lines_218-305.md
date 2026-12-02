**Figure 2: Drug response and clinical associations.**
(A) TCGA pan-cancer survival meta-analysis: per-cancer Cox hazard ratios (continuous per-unit NetITH coding, original specification; n=9,633 samples, 3,073 events across 26 cancer types; one point per cancer type, ≥10 events per type). Bars: 95% CIs; dark points: p<0.05 (two-sided Wald); diamonds: pooled RE (HR=0.827, p=0.121, I²=60.0%) and FE (HR=0.852, p=0.023) estimates. The primary per-SD specification (20 cancer types, ≥50 events, one tumour per patient) gives pooled RE HR=0.953 (Results; Table 1; SI-N27).
(B) GDSC pan-drug resistance: Spearman ρ between NetITH and ln(IC50) for 286 drugs (one bar per drug; per-drug correlations use all available matched cell lines, totalling 1,013 lines across the panel). 276/286 drugs FDR<0.05 (Benjamini–Hochberg; ≈19 effective independent tests, drug-class level; SI-N3). All bars positive: 100% directional consistency.
(C) GSE25066 neoadjuvant chemotherapy (n=306 patients with pCR annotation from 508 profiled): pCR rate by NetITH tertile (Low/Mid/High; one bar per tertile, n per bar labelled). Text annotation: fixed-network logistic-regression OR=0.86 per SD [0.64–1.14], p=0.29 (two-sided Wald); an earlier top-300-gene/62-edge variant gave OR=1.27 (p=0.13), a construction change (see Results). Error bars not shown (tertile rates are proportions with labeled n).
(D) IMvigor210 anti-PD-L1 (n=298 with response annotation): response rate (CR/PR) by NetITH tertile; annotation: univariable OR=0.88 per SD [0.66–1.16], p=0.36 (two-sided Wald). Bars show proportions with labelled n.

**Figure 3: Robustness, construct validity, and cross-platform drivers.**
(A) Genomic ITH vs. NetITH: Spearman correlations (n=681 TCGA samples with matched TMB and mutation-shannon metrics; subset of the 9,104-sample TMB analysis); one bar per metric.
(B) Differential dependency (DepMap 26Q1; 18,435 genes with sufficient Chronos variation; 605 matched cell lines): distribution of differential dependency; 109/18,435 FDR<0.05 (Mann-Whitney U, BH).
(C) Expression stratification: ΔNetITH from tertile stratification of 17,201 genes (histogram); dashed lines mark |Δ|=0.5; max |Δ|=0.23.
(D) CRISPR–expression convergence: 62 genes significant in both modalities with concordant direction (of 3,106 tested); three (*IRF2*, *PAX5*, *SPI1*) are CollecTRI TFs.
(E) Predictive insufficiency: R² of 4-TF models in-sample (RF 0.71) vs. nested-CV LASSO (0.04) and top-1,000-gene Lasso (0.34 in-sample, 0.21 CV).
(F) GRN ablation: in silico TF removal; top 10 TFs by ΔNetITH (%), *JUN* highlighted (+0.74%, p=5.9×10⁻⁴, Wilcoxon); *FOS*/*STAT1*/*SPI1* show −0.9% (all p<10⁻²³); all effects <1%.
(G) Benchmark vs. 5 traditional ITH metrics (286 drugs): drugs with FDR<0.05; NetITH=276/286, expression MAD (benchmark definition)=272/286; both 100% directional.
(H) *JUN* edge-contribution R² under the fixed 239-gene network (matched definition). GDSC in-sample R²=0.28 (n=1,013 cell lines; full-data linear fit); TCGA pan-cancer R²=0.126 (n=11,069 tumours; 235/239 focused genes expressed; 641 CollecTRI edges), with one point per cancer type across the 33 evaluable cancer types (dashed line: median 0.173). Both quantities are within-cohort refits under the same definition, not a cross-cohort transfer R²; the earlier expression-level comparison (median 0.007 across 32 cancer types; ~40-fold) is definition-mismatched and is no longer shown (Results; SI-N15).

**Figure 4: NER as hypothesis generation.**
(A) NER five-module workflow schematic (no data plotted): NER-1 (drug landscape) → NER-2 (TF search, 6,175 combinations) → NER-3 (sensitization ranking, 286 drugs) → NER-4 (pathway Entropy Reduction Index) → NER-5 (DrugComb corroboration, 11 matched pairs). All outputs are hypotheses requiring experimental validation.
(B) NER-2: predicted ΔNetITH distribution across 6,175 TF combinations (LASSO observational coefficients; one point per combination).
(C) NER-3: drug sensitization ranking (top 20 of 286 drugs by IC50-to-NetITH slope; one bar per drug).
(D) NER-5: DrugComb v1.4 database concordance of 11 matched predicted pairs: 6/11 (54.5%) concordant under a permissive threshold (any cell-line ZIP synergy [50] >10; global 18.1%) and 1/11 (9.1%) under a strict threshold (median ZIP >10; global 13.1%); degree-matched permutation p=0.75; 93% of 154 predictions are novel to DrugComb.

---

## Supplemental information

Supplemental information (27 notes, 31 tables, 15 figures) can be found online alongside this article.

## REFERENCES

1. Nowell, P. C. The clonal evolution of tumour cell populations. *Science* **194**, 23–28 (1976).
2. Weinstein, J. N. et al. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat. Genet.* **45**, 1113–1120 (2013).
3. Black, J. R. M. & McGranahan, N. Genetic and non-genetic clonal diversity in cancer evolution. *Nat. Rev. Cancer* **21**, 379–392 (2021).
4. West, J., Bianconi, G., Severini, S. & Teschendorff, A. E. Differential network entropy reveals cancer system hallmarks. *Sci. Rep.* **2**, 802 (2012).
5. Banerji, C. R. S. et al. Intra-tumour signalling entropy determines clinical outcome in breast and lung cancer. *PLoS Comput. Biol.* **11**, e1004115 (2015).
6. Banerji, C. R. S. et al. Cellular network entropy as the energy potential in Waddington's differentiation landscape. *Sci. Rep.* **3**, 3039 (2013).
7. Teschendorff, A. E. & Severini, S. Increased entropy of signal transduction in the cancer metastasis phenotype. *BMC Syst. Biol.* **4**, 104 (2010).
8. Teschendorff, A. E. & Enver, T. Single-cell entropy for accurate estimation of differentiation potency from a cell's transcriptome. *Nat. Commun.* **8**, 15599 (2017).
9. Kamimoto, K. et al. Dissecting cell identity via network inference and in silico gene perturbation. *Nature* **614**, 742–751 (2023).
10. Wang, L. et al. Dictys: dynamic gene regulatory network dissects developmental continuum with single-cell multiomics. *Nat. Methods* **20**, 1368–1378 (2023).
11. Badia-i-Mompel, P. et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinform. Adv.* **2**, vbac016 (2022).
12. Müller-Dott, S. et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res.* **51**, 10934–10949 (2023).
13. Minello, G., Rossi, L. & Torsello, A. On the von Neumann entropy of graphs. *J. Complex Netw.* **7**, 491–514 (2019).
14. Braunstein, S. L., Ghosh, S. & Severini, S. The Laplacian of a graph as a density matrix: a basic combinatorial approach to the Laplacian. *Ann. Comb.* **10**, 291–317 (2006).
15. De Domenico, M. & Biamonte, J. Spectral entropies as information-theoretic tools for complex network comparison. *Phys. Rev. X* **6**, 041062 (2016).
16. Sobel, M. E. Asymptotic confidence intervals for indirect effects in structural equation models. *Sociol. Methodol.* **13**, 290–312 (1982).
17. DerSimonian, R. & Laird, N. Meta-analysis in clinical trials. *Control. Clin. Trials* **7**, 177–188 (1986).
18. Hafner, M., Niepel, M., Chung, M. & Sorger, P. K. Growth rate inhibition metrics correct for confounders in measuring sensitivity to cancer drugs. *Nat. Methods* **13**, 521–527 (2016).
19. Hatzis, C. et al. A genomic predictor of response and survival following taxane-anthracycline chemotherapy for invasive breast cancer. *JAMA* **305**, 1873–1881 (2011).
20. Shimizu, S. et al. DirectLiNGAM: a direct method for learning a linear non-Gaussian structural equation model. *J. Mach. Learn. Res.* **12**, 1225–1248 (2011).
21. Dempster, J. M. et al. Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. *Genome Biol.* **22**, 343 (2021).
22. Eferl, R. & Wagner, E. F. AP-1: a double-edged sword in tumourigenesis. *Nat. Rev. Cancer* **3**, 859–868 (2003).
23. Zagidullin, B. et al. DrugComb: an integrative cancer drug combination data portal. *Nucleic Acids Res.* **47**, W43–W51 (2019).
24. Malta, T. M. et al. Machine learning identifies stemness features associated with oncogenic dedifferentiation. *Cell* **173**, 338–354 (2018).
25. Iorio, F. et al. A landscape of pharmacogenomic interactions in cancer. *Cell* **166**, 740–754 (2016).
26. Tsherniak, A. et al. Defining a cancer dependency map. *Cell* **170**, 564–576 (2017).
27. Mermel, C. H. et al. GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. *Genome Biol.* **12**, R41 (2011).
28. Kim, N. et al. Single-cell RNA sequencing demonstrates the molecular and cellular reprogramming of metastatic lung adenocarcinoma. *Nat. Commun.* **11**, 2285 (2020).
29. Gondal, M. A. & Cieslik, M. Integrated cancer cell-specific single-cell RNA-seq datasets of immune checkpoint blockade-treated patients. *Sci. Data* **12**, 1–10 (2025).
30. Bassez, A. et al. A single-cell map of intratumoural changes during anti-PD1 treatment of patients with breast cancer. *Nat. Med.* **27**, 820–832 (2021).
31. Yost, K. E. et al. Clonal replacement of tumour-specific T cells following PD-1 blockade. *Nat. Med.* **25**, 1251–1259 (2019).
32. Tirosh, I. et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. *Science* **352**, 189–196 (2016).
33. Jerby-Arnon, L. et al. A cancer cell program promotes T cell exclusion and resistance to PD-1 blockade. *Cell* **175**, 984–997 (2018).
34. Bi, K. et al. Tumour and immune reprogramming during immunotherapy in advanced renal cell carcinoma. *Cancer Cell* **39**, 649–661 (2021).
35. Mariathasan, S. et al. TGFβ attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells. *Nature* **554**, 544–548 (2018).
36. Virtanen, P. et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat. Methods* **17**, 261–272 (2020).
37. Liu, J. et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. *Cell* **173**, 400–416 (2018).
38. Davidson-Pilon, C. lifelines: survival analysis in Python. *J. Open Source Softw.* **4**, 1317 (2019).
39. Higgins, J. P. T. & Thompson, S. G. Quantifying heterogeneity in a meta-analysis. *Stat. Med.* **21**, 1539–1558 (2002).
40. Egger, M. et al. Bias in meta-analysis detected by a simple, graphical test. *BMJ* **315**, 629–634 (1997).
41. Vickers, A. J. & Elkin, E. B. Decision curve analysis: a novel method for evaluating prediction models. *Med. Decis. Mak.* **26**, 565–574 (2006).
42. Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J. R. Stat. Soc. Ser. B* **57**, 289–300 (1995).
43. Pedregosa, F. et al. Scikit-learn: machine learning in Python. *J. Mach. Learn. Res.* **12**, 2825–2830 (2011).
44. Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol.* **19**, 15 (2018).
45. Haghverdi, L. et al. Diffusion pseudotime robustly reconstructs lineage branching. *Nat. Methods* **13**, 845–848 (2016).
46. Vivian, J. et al. Toil enables reproducible, open source, big biomedical data analyses. *Nat. Biotechnol.* **35**, 314–316 (2017).
47. Ellrott, K. et al. Scalable open science approach for mutation calling of tumour exomes using multiple genomic pipelines. *Cell Syst.* **6**, 271–281 (2018).
48. Nyholt, D. R. A simple correction for multiple testing for single-nucleotide polymorphisms in linkage disequilibrium with each other. *Am. J. Hum. Genet.* **74**, 765–769 (2004).
49. Cheverud, J. M. A simple correction for multiple comparisons in interval mapping genome scans. *Heredity* **87**, 52–58 (2001).
50. Yadav, B., Wennerberg, K., Aittokallio, T. & Tang, J. Searching for drug synergy in complex dose–response landscapes using an interaction potency model. *Comput. Struct. Biotechnol. J.* **13**, 504–513 (2015).
51. Corsello, S. M. et al. Discovering the anticancer potential of non-oncology drugs by systematic viability profiling. *Nat. Cancer* **1**, 235–248 (2020).
52. Gulati, G. S. et al. Single-cell transcriptional diversity is a hallmark of developmental potential. *Science* **367**, 405–411 (2020).
53. Aran, D., Sirota, M. & Butte, A. J. Systematic pan-cancer analysis of tumour purity. *Nat. Commun.* **6**, 8971 (2015).
54. Haibe-Kains, B. et al. Inconsistency in large pharmacogenomic studies. *Nature* **504**, 389–393 (2013).
55. Rees, M. G. et al. Correlating chemical sensitivity and basal gene expression reveals mechanism of action. *Nat. Chem. Biol.* **12**, 109–116 (2016).
56. Sade-Feldman, M. et al. Defining T cell states associated with response to checkpoint immunotherapy in melanoma. *Cell* **175**, 998–1013 (2018).
57. Pozniak, J. et al. A TCF4-dependent gene regulatory network confers resistance to immunotherapy in melanoma. *Cell* **187**, 166–183 (2024).
58. Xue, R. et al. Liver tumour immune microenvironment subtypes and neutrophil heterogeneity. *Nature* **612**, 141–147 (2022).
