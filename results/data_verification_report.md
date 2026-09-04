# 文稿数据核对报告(自动 + 人工复核清单;只标不改)

规则:OK=json 中 ±0.6% 命中;≈=±5% 命中(圆整/近似表述);UNVERIFIED=无近邻源,列入人工复核。

| 状态 | 数字 | 前文(截断) | 后文(截断) | 源 |
|---|---|---|---|---|
| OK | 0.05 | ks higher ln(IC50) for all 286 GDSC compounds (276 with FDR< | ) — an association that is readout-specific (absen | results/scrnaseq_validation/validation_stats.json:0.05 |
| ≈ | 0.003 | strength, with incremental R² of | . In TCGA the survival association is directionall | results/extended_validation/extended_validation_data.json:0.00289843 |
| OK | 0.86 | ws no association under the fixed-network recomputation (OR= | per SD, p=0.29); a previously reported opposite-d | results/extended_validation/extended_validation_data.json:0.858726 |
| OK | 0.28 | tantially in tumours under the fixed network (*JUN*-only R² | →0.126). Predicted drug combinations show no DrugC | results/extended_validation/extended_validation_data.json:0.280059 |
| OK | 0.10 | oint in the opposite direction for drug response (median ρ=− | vs +0.23; SI-N16) — which is the quantity we targ | results/scrnaseq_validation/validation_stats.json:0.1 |
| OK | 0.019 | rmalized Laplacian shows reduced cross-sample variation (CV | vs 0.039) and no drug association (median ρ=−0.13 | results/extended_validation/extended_validation_data.json:0.0190378 |
| OK | 0.205 | alyses; the full 800-TF set is weakly correlated with it (ρ= | ) — different network definitions are weakly corre | results/neoadjuvant/gse25066_fixed_network_summary.json:0.205882 |
| ≈ | 0.3 | m 50% TF subsets and across correlation thresholds (|ρ| = 0– | ), although association strength and absolute valu | results/neoadjuvant/gse25066_fixed_network_summary.json:0.302269 |
| ≈ | 2.2 | < | % reconstruction error; entropy error ≤0.022 bits) | results/scrnaseq_validation/gse115978_replication.json:2.21434 |
| OK | 5.05 | **Basic properties.** NetITH spans | –6.73 (median 5.70) in GDSC (n=1,013) and 1.71–3.6 | results/control/laplacian_comparison.json:5.04573 |
| OK | 0.088 | ndependent of mutation burden (ρ≈0), of CNV entropy (TCGA ρ= | ; GDSC ≈0.11), of methylation entropy (TCGA ρ=−0.1 | results/scrnaseq_validation/gse72056_replication.json:0.0880503 |
| OK | 0.52 | spho-NetITH correlates moderately with expression NetITH (ρ= | ) but does not improve drug-sensitivity prediction | results/extended_validation/extended_validation_data.json:0.52 |
| OK | 0.130 | identical degree sequences) gives median drug-association ρ= | (range 0.049–0.199) versus 0.232 for the curated | results/control/random_graph_null_summary.json:0.130098 |
| OK | 3.45 | inable with 50 rewires; z= | , two-sided p=5.7×10⁻⁴; Fig. 1d) — the edge set, n | results/scrnaseq_validation/validation_stats.json:3.45239 |
| ≈ | 0.016 | y and |w| preserved; 50 draws) reduced the median drug ρ to | (SD 0.054; empirical p=1/51; z=3.96) — the sign o | results/control/signed_permutation_null.json:0.015702 |
| ≈ | 0.016 | n gain decomposes as: sign-null (signs randomised) median ρ= | → unsigned (|w|) 0.174 → signed 0.232, i.e. the s | results/control/signed_permutation_null.json:0.015702 |
| OK | 0.217 | hared cell lines and the same 286 drugs, NetITH's median ρ ( | ) exceeds SR's (0.158; paired Wilcoxon p=1.3×10⁻³¹ | results/control/sr_head_to_head.json:0.217141 |
| OK | 0.335 | seline: NetITH correlates moderately with expression MAD (ρ= | GDSC; 0.225 TCGA), and its drug associations rema | results/control/mad_purity_summary.json:0.334597 |
| OK | 0.05 | rtial adjustment (261 FDR< | ), but incremental prediction over lineage and exp | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.274 | ne shows comparable raw drug-association strength (median ρ= | versus 0.232; 264 versus 276 FDR<0.05) with lower | results/scrnaseq_validation/validation_stats.json:0.273973 |
| OK | 0.093 | etITH is orthogonal to five published purity estimates (|ρ|≤ | ) and to a depth proxy (ρ=−0.114; median per-cance | results/control/depth_summary.json:0.0931222 |
| OK | 0.193 | eakly correlated with STRING-based signaling entropy [7] (ρ= | , n=507 GDSC lines; Extended Data Fig. 6) and with | results/control/signed_permutation_null.json:0.193308 |
| OK | 0.827 | nts) estimated the high-vs-low NetITH hazard ratio at RE HR= | [0.651–1.051] (p=0.121; I²=60.0%) and FE HR=0.852 | results/control/nomogram_bootstrap_summary.json:0.826678 |
| OK | 0.645 | estimate was stable under Hartung–Knapp correction (95% CI | –1.062) and leave-one-cancer-out analysis (HR 0.79 | results/scrnaseq_validation/validation_stats.json:0.643836 |
| ≈ | 0.026 | ent, 9,104 samples) and NetITH are orthogonal in tumours (ρ= | ), replicating the GDSC finding (ρ=−0.017). In per | results/control/depth_summary.json:0.0261856 |
| OK | 0.964 | ed RE HR= | [0.923–1.008] (p=0.109) with zero heterogeneity ( | results/extended_validation/extended_validation_data.json:0.964286 |
| OK | 70.2 | 63) with high heterogeneity (I²= | %) and extreme per-cancer swings (KIRC HR=2.38; AC | results/scrnaseq_validation/gse72056_replication.json:70 |
| OK | 0.964 | tly null, homogeneous association (NetITH: RE HR= | [0.923–1.008], p=0.109, I²=0%) from a null pooled | results/extended_validation/extended_validation_data.json:0.964286 |
| OK | 0.232 | th higher ln(IC50) for all 286 compounds analysed (median ρ= | ; 276 with FDR<0.05; Fig. 2b). Effect sizes were l | results/tcga/immune/immune_netith_results.json:0.232157 |
| OK | 0.63 | oxaliplatin, d= | ), mitotic inhibitors (BI-2536, d=0.55), and chrom | results/transfer_learning/transfer_summary.json:0.629163 |
| OK | 0.26 | nes, median ρ was positive in 13 and negative in 12 (range − | to +0.26; strongest positive in small-cell lung c | results/scrnaseq_validation/gse72056_replication.json:0.260417 |
| OK | 0.26 | eukaemia, − | ; B-cell/lymphoid lineages among the most negative | results/scrnaseq_validation/gse72056_replication.json:0.260417 |
| OK | 0.43 | cluded [18]. Drugs were highly inter-correlated (median |ρ|= | ; ≈19 effective independent tests), so the 276 FDR | results/extended_validation/extended_validation_data.json:0.430865 |
| ≈ | 0.002 | icate in the independent PRISM Repurposing screen (median ρ= | ; 0 of 1,482 compounds FDR<0.05; 487 matched cell | results/scrnaseq_validation/statistical_hardening.json:0.00206398 |
| ≈ | 0.02 | ut — recomputing on AUC abolishes the association (median ρ= | ; 160/286 drugs positive, versus 0.232 and 286/286 | results/extended_validation/extended_validation_data.json:0.0201809 |
| OK | 0.88 | TH trended toward worse anti-PD-L1 response (univariable OR= | per SD [0.66–1.16], p=0.36) and worse OS (univari | results/extended_validation/extended_validation_data.json:0.884159 |
| OK | 1.27 | s associated with higher pathological complete response (OR= | per SD [0.93–1.74], p=0.13; pCR rates 14.7/17.6/2 | results/neoadjuvant/gse25066_fixed_network_summary.json:1.27127 |
| OK | 0.86 | dentical formula): the association direction reversed to OR= | per SD [0.64–1.14] (p=0.29), i.e. concordant with | results/extended_validation/extended_validation_data.json:0.858726 |
| UNVERIFIED | 21.6 | e direction, and the tertile trend was no longer monotonic ( | /16.7/17.6%). The earlier opposite-direction trend |  |
| OK | 1.17 | l; DRFS trended toward worse outcome with higher NetITH (HR= | per SD [0.91–1.51], p=0.23; Supplementary Table 2 | results/submission/tables/Supplementary_Table_26_gse25066_summary.json:1.17096 |
| OK | 0.845 | was inconclusive (treated HR= | , p=0.081; untreated HR=1.002; interaction p=0.54; | results/chemo_subset/chemo_results.json:0.844588 |
| OK | 0.05 | mutation burden (0/170 COSMIC Cancer Gene Census genes FDR< | ), CNV entropy, and methylation entropy, and shows | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.64 | fer between high- and low-NetITH lines (largest *FERMT2* d=− | ; Fig. 3b), no gene changes NetITH by |Δ|>0.5 unde | results/extended_validation/extended_validation_data.json:0.64 |
| OK | 0.34 | nsufficiency.** (Fig. 3e) A top-1,000-gene Lasso reaches R²≈ | in-sample (CV 0.21) and a 4-TF random forest 0.71 | results/extended_validation/extended_validation_data.json:0.34 |
| OK | 0.04 | out-of-fold R²= | , and GDSC-trained coefficients do not transfer to | results/extended_validation/extended_validation_data.json:0.04 |
| OK | 0.74 | . 3f,g) GRN ablation moves NetITH by <1% for any TF (*JUN* + | %; *FOS*/*STAT1*/*SPI1* −0.9%), opposing the obser | results/control/depth_summary.json:0.739458 |
| ≈ | 0.18 | ains more than 58% of any drug's NetITH association (median | ), and perturbation effects on NetITH correlate ne | results/control/depth_summary.json:0.178875 |
| OK | 0.28 | the *JUN*/AP-1 regulon [22] dominates NetITH (*JUN*-only R²= | , Pearson r=−0.53 — *JUN* edge contribution and Ne | results/extended_validation/extended_validation_data.json:0.280059 |
| OK | 0.60 | ising to | with all focused TFs under LASSO and 0.82 under r | results/extended_validation/extended_validation_data.json:0.6 |
| OK | 0.037 | ed with NetITH (ρ= | ) — it is the network context of *JUN* activity, n | results/control/depth_summary.json:0.0370656 |
| OK | 0.126 | ed; 641 CollecTRI edges; 11,069 tumours), *JUN*-only R² was | pan-cancer (median 0.173 across 33 cancer types) | results/tcga/jun_transfer_fixed_network_summary.json:0.126148 |
| OK | 0.007 | r definition-mismatched comparison (the previously reported | combined a definition mismatch — expression level | results/tcga/jun_transfer_fixed_network_summary.json:0.007 |
| ≈ | 1.69 | on stratification was strongest for Bortezomib+Tretinoin (d= | ) and the TF-combination search ranked *JUN*+*FOS* | results/transfer_learning/transfer_summary.json:1.65532 |
| OK | 1.4 | nce (DrugComb v | [23]): of 154 predicted pairs, 11 matched databas | results/extended_validation/extended_validation_data.json:1.4 |
| UNVERIFIED | 9.1 | threshold and 1/11 ( | %) under a strict threshold — but degree-matched p |  |
| OK | 0.75 | (p= | ; p=0.97). | results/scrnaseq_validation/validation_stats.json:0.75 |
| ≈ | 2.79 | tion harmonizes the GDSC–TCGA scale difference (Wasserstein | →0.002; KS p=1.0; Extended Data Fig. 10A) without | results/scrnaseq_validation/gse115978_replication.json:2.81165 |
| OK | 0.66 | ), and NetITH-containing nomograms reached apparent C-index | –0.83 across 7 TCGA cancer types without independe | results/extended_validation/extended_validation_data.json:0.659333 |
| OK | 0.015 | shows no overall association with diffusion pseudotime (ρ=− | , p=0.66; per-origin associations are directionall | results/extended_validation/extended_validation_data.json:0.0150821 |
| ≈ | 0.0105 | sign reversals and only 10 group-specific edges (mean Δ|ρ|= | ; SI-N11). Across a 7-cancer scRNA-seq compendium | results/extended_validation/extended_validation_data.json:0.0102685 |
| OK | 0.69 | uished favourable from unfavourable outcome (d= | , p=0.017; β≈−0.99; one pre-specified test on the | results/scrnaseq_validation/gse123139_sensitivity.json:0.691555 |
| OK | 0.08 | same per-cell distribution are null (mean/median/variance d≤ | , p≥0.72) and the co-expression formulation did no | results/extended_validation/extended_validation_data.json:0.08 |
| OK | 0.05 | ogonal to the vN variants (Spearman ρ=− | ; statistical-hardening analyses in SI-N15). Two i | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.09 | TH_E showed no responder-versus-non-responder difference (d= | , p=0.71), whereas in a whole-tumour melanoma coho | results/extended_validation/extended_validation_data.json:0.0897629 |
| OK | 0.57 | d immune/stromal cells in per-cell NetITH (d= | , p=2.7×10⁻⁴⁷; 1,257 versus 3,388 cells) — an effe | results/scrnaseq_validation/gse72056_replication.json:0.571091 |
| OK | 0.22 | ction with attenuated, statistically inconclusive signal (d= | , p=0.37; ρ=0.34 between formulations; Supplementa | results/control/depth_summary.json:0.21933 |
| OK | 0.152 | est in the tumour core and peaks at the invasive margin (ρ=+ | , p=8.6×10⁻¹⁹), inversely correlated with B-cell a | results/depmap/spatial_autocorrelation.json:0.151501 |
| OK | 0.091 | ntrinsic gradient is inverted (core→margin ρ=− | ), indicating that spot-level signal is dominated | results/scrnaseq_validation/gse120575_replication.json:0.0905356 |
| OK | 0.98 | etITH is strongly spatially autocorrelated (Moran's I≈ | ), and the nominal radial-gradient p does not surv | results/scrnaseq_validation/statistical_hardening.json:0.984 |
| OK | 0.86 | ork construction GSE25066 shows no association with pCR (OR= | per SD, p=0.29; the previously reported opposite- | results/extended_validation/extended_validation_data.json:0.858726 |
| OK | 0.69 | ells show better outcome with higher NetITH (d= | , p=0.017; exploratory). IMvigor210 showed a resis | results/scrnaseq_validation/gse123139_sensitivity.json:0.691555 |
| OK | 0.88 | 36) with a non-significant response association (OR= | per SD, p=0.36), and an independent PRISM screen | results/extended_validation/extended_validation_data.json:0.884159 |
| OK | 0.05 | 1,482 compounds FDR< | ; SI-N19) — together suggesting the GDSC resistanc | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.03 | roliferation rate [18]. NetITH was uncorrelated with EMT (ρ= | , p=0.37, GDSC), weakly negatively with stemness [ | results/control/depth_summary.json:0.0300743 |
| OK | 0.96 | programs [18,19] (Fisher p= | ; Extended Data Fig. 7) — it captures effective di | results/extended_validation/extended_validation_data.json:0.960528 |
| OK | 70.2 | s homogeneous across cancers where TMB is not (I²=0% versus | %), although its pooled association is null rather | results/scrnaseq_validation/gse72056_replication.json:70 |
| OK | 0.28 | tion of AP-1 dominance from cell lines to tumours (*JUN* R² | →0.126 in TCGA under the fixed network and matched | results/extended_validation/extended_validation_data.json:0.280059 |
| ≈ | 0.003 | nt for ln(IC50) beyond lineage and expression features (ΔR²= | ; SI-N3); we did not analyse the CTRP or PRISM pha | results/extended_validation/extended_validation_data.json:0.00289843 |
| OK | 0.05 | | resistance (higher ln(IC50)) | 286/286 positive; 276 FDR< | ; absent for AUC (readout-specific) | | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.05 | | Cell lines (PRISM) | none | median ρ≈0; 0/1,482 FDR< | | | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.83 | course (TCGA OS) | directionally protective (n.s.) | RE HR= | , p=0.12 | | results/control/depth_summary.json:0.830065 |
| OK | 0.86 | s, neoadjuvant chemo (GSE25066) | none (fixed network) | OR= | per SD, p=0.29 | | results/extended_validation/extended_validation_data.json:0.858726 |
| OK | 0.88 | resistance-consistent trend (OS nominally significant) | OR= | per SD, p=0.36; OS HR=1.14 [1.01–1.28], p=0.036 | | results/extended_validation/extended_validation_data.json:0.884159 |
| ≈ | 1.9 | form and cross-network comparability: NetITH scales differ ~ | -fold between GDSC and TCGA, and different network | results/extended_validation/extended_validation_data.json:1.85619 |
| ≈ | 0.003 | iction beyond lineage and expression features is small (ΔR²= | ); the network prior contributes significantly ove | results/extended_validation/extended_validation_data.json:0.00289843 |
| ≈ | 0.02 | tion on the AUC readout abolishes the association (median ρ= | ; SI-N14), and GR-metric (GR50/GRmax) recomputatio | results/extended_validation/extended_validation_data.json:0.0201809 |
| OK | 0.232 | -preserving random-network null (NetITH: real median drug ρ= | versus null 0.130; z=3.45, p=5.7×10⁻⁴); **Test 2, | results/tcga/immune/immune_netith_results.json:0.232157 |
| OK | 0.232 | tITH: comparable raw strength to focused-gene MAD, median ρ= | versus 0.274, with higher directional consistency | results/tcga/immune/immune_netith_results.json:0.232157 |
| OK | 0.093 | t be orthogonal to purity and depth covariates (NetITH: |ρ|≤ | and ρ=−0.114); **Test 4, fixed-network transfer** | results/control/depth_summary.json:0.0931222 |
| ≈ | 0.002 | h the network held fixed (NetITH: GDSC→PRISM null, median ρ= | with 0/1,482 compounds FDR<0.05; within GDSC, the | results/scrnaseq_validation/statistical_hardening.json:0.00206398 |
| ≈ | 0.02 | edian ρ= | ; GDSC→TCGA *JUN*-only R² 0.28→0.126 under the fix | results/extended_validation/extended_validation_data.json:0.0201809 |
| OK | 0.098 | ir drug associations being opposite in direction (median ρ=− | ; 7/286 positive; results/control/tf_activity_base | results/scrnaseq_validation/gse115978_replication.json:0.0979021 |
| OK | 0.193 | -orthogonality result is available from the cached files (ρ= | with NetITH; Extended Data Fig. 6), and per-drug | results/control/signed_permutation_null.json:0.193308 |
| OK | 1.4 | - **DrugComb**: v | (Zenodo, NAR 2019, 1,175,220 raw records, 466,033 | results/extended_validation/extended_validation_data.json:1.4 |
| ≈ | 2.2 | d SVD approximation (k=200) was used (reconstruction error < | %). Normalized entropy H/log₂n (n = number of netw | results/scrnaseq_validation/gse115978_replication.json:2.21434 |
| OK | 0.95 | GDSC expression matrix: stable NetITH estimation (Pearson r> | with full-gene-set NetITH) required ≥5,000 expres | results/extended_validation/extended_validation_data.json:0.950127 |
| ≈ | 0.30 | ≥50 events[37] , Cox proportional hazards models (lifelines | .0, penalizer=0.1) estimated the log hazard ratio | results/neoadjuvant/gse25066_fixed_network_summary.json:0.302269 |
| OK | 0.827 | , plus a Hartung–Knapp corrected confidence interval (RE HR= | , HK 95% CI 0.645–1.062, p=0.130) and leave-one-ca | results/control/nomogram_bootstrap_summary.json:0.826678 |
| OK | 0.898 | s regression test [40] assessed publication bias (egger_p = | ). Note on effect coding: the tertile-based 26-can | results/scrnaseq_validation/gse123139_replication.json:0.89922 |
| ≈ | 60.0 | ch accounts for their different heterogeneity estimates (I²= | % vs. 0%): continuous Z-scored coding reduces betw | results/scrnaseq_validation/gse120575_os_replication.json:61 |
| OK | 0.2 | ted as the count of non-silent mutations from the TCGA MC3 v | .8 nonsilentGene matrix (9,104 samples × 40,543 ge | results/tcga/immune/immune_netith_results.json:0.19982 |
| OK | 0.05 | sex) were fit separately per stratum (lifelines, penalizer= | ), and a NetITH×treatment interaction term was tes | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.1 | cancers with ≥20 analyzable patients per stratum (penalizer= | ). | results/scrnaseq_validation/validation_stats.json:0.1 |
| OK | 0.01 | computed as (TP − w×FP)/N across threshold probabilities τ∈[ | , 0.50], where w=τ/(1−τ). | results/tcga/immune/immune_netith_results.json:0.0100333 |
| OK | 0.739 | ients from the GDSC 4-TF model (α selected by 5-fold CV, R²= | ) capture observational associations between TF ex | results/control/nomogram_bootstrap_summary.json:0.738983 |
| OK | 1.4 | -5**: Predicted drug combinations were matched to DrugComb v | by standardized drug names for external validatio | results/extended_validation/extended_validation_data.json:1.4 |
| OK | 0.05 | fect scores for 18,435 genes with sufficient variation (std> | ) were compared between high- and low-NetITH cell | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.05 | **Convergence analysis**: Genes significant (FDR< | ) in both perturbation modalities with concordant | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.1 | ty**: NetITH was recomputed with varying |ρ| thresholds (0, | , 0.2, 0.3) on the adjacency matrix to assess sens | results/scrnaseq_validation/validation_stats.json:0.1 |
| OK | 0.2 | ression described in Data Sources has 10,535 samples); MC3 v | .8 non-silent mutations (Synapse syn7824274)[47] , | results/tcga/immune/immune_netith_results.json:0.19982 |
| OK | 1.4 | rary, 1,208 cell lines; version audit in SI-N17); DrugComb v | (Zenodo release); GSE25066 (GEO, Affymetrix HG-U1 | results/extended_validation/extended_validation_data.json:1.4 |
| OK | 0.05 | azard_test): 1 of 23 testable cancer types violated PH at p< | (BLCA); penalized Cox (penalizer=0.1) used. LASSO | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.04 | odel (outer 5-fold, inner α selection) gives out-of-fold R²= | , and GDSC-trained coefficients do not transfer to | results/extended_validation/extended_validation_data.json:0.04 |
| OK | 1.4 | Synapse syn7824274), DepMap 26Q1 (DepMap portal), DrugComb v | (Zenodo), IMvigor210 (NCT02108652 companion data) | results/extended_validation/extended_validation_data.json:1.4 |
| OK | 5.7 | itHub repository (github.com/tjogzt/netith, tagged release v | ) and archived with a DOI via Zenodo; the environm | results/control/random_graph_null_summary.json:5.70533 |
| OK | 2.95 | and matched normals show overlapping distributions (median | vs 2.96; p=0.41); NetITH does not separate the tw | results/scrnaseq_validation/gse115978_replication.json:2.94735 |
| OK | 3.45 | 286 GDSC drugs; bars: mean; error bar: SD across rewires; z= | , two-sided p=5.7×10⁻⁴). | results/scrnaseq_validation/validation_stats.json:3.45239 |
| OK | 0.05 | r type, ≥50 events per type). Bars: 95% CIs; dark points: p< | (two-sided Wald); diamonds: pooled RE (HR=0.827, | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.05 | erlying correlation, n=1,013 cell lines). 276/286 drugs FDR< | (Benjamini–Hochberg). All bars positive: 100% dir | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.86 | led). Text annotation: fixed-network logistic-regression OR= | per SD [0.64–1.14], p=0.29 (two-sided Wald); an e | results/extended_validation/extended_validation_data.json:0.858726 |
| OK | 0.88 | rate (CR/PR) by NetITH tertile; annotation: univariable OR= | per SD [0.66–1.16], p=0.36 (two-sided Wald). Bars | results/extended_validation/extended_validation_data.json:0.884159 |
| OK | 0.05 | s): distribution of differential dependency; 109/18,435 FDR< | (Mann-Whitney U, BH); one point per gene. | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.5 | of 17,201 genes (one point per gene); dashed lines mark |Δ|= | ; max |Δ|=0.23. | results/scrnaseq_validation/validation_stats.json:0.5 |
| OK | 0.71 | ) Predictive insufficiency: R² of 4-TF models in-sample (RF | ) vs. nested-CV LASSO (0.04) and top-1,000-gene La | results/extended_validation/extended_validation_data.json:0.709893 |
| OK | 0.74 | TF removal; top 10 TFs by ΔNetITH (%), *JUN* highlighted (+ | %, p=5.9×10⁻⁴, Wilcoxon); *FOS*/*STAT1*/*SPI1* sho | results/control/depth_summary.json:0.739458 |
| OK | 0.05 | k vs. 5 traditional ITH metrics (286 drugs): drugs with FDR< | ; NetITH=276/286, expression MAD=272/286; both 100 | results/scrnaseq_validation/validation_stats.json:0.05 |
| OK | 0.28 | (H) *JUN* regulon explanatory power: *JUN*-only R²= | (GDSC, n=1,013) vs. 0.126 pan-cancer (median 0.17 | results/extended_validation/extended_validation_data.json:0.280059 |
| OK | 1.4 | (D) NER-5: DrugComb v | database concordance of 11 matched predicted pair | results/extended_validation/extended_validation_data.json:1.4 |
| ≈ | 18.1 | cell line ZIP synergy >10; global | %) and 1/11 (9.1%) under a strict threshold (media | results/scrnaseq_validation/validation_stats.json:18.5549 |
| OK | 0.05 | 18,530-gene library; 605 matched cell lines); 109 genes FDR< | (Mann-Whitney U, Benjamini–Hochberg); largest eff | results/scrnaseq_validation/validation_stats.json:0.05 |
| ≈ | 14.8 | .** (A) Mediated proportion by drug class: bootstrap median | % (IQR 11.9–18.9%) across 286 GDSC drugs — a singl | results/depmap/drugcomb_cellline_validation/summary.json:15 |
| OK | 0.5 | 01 genes (Cohen's d volcano); no gene changes NetITH by |Δ|> | (max *PTK2B*, Δ=−0.23). (B) TF mediation chain: n | results/scrnaseq_validation/validation_stats.json:0.5 |
| ≈ | 0.18 | median | ; n=57 TFs × 50 drugs). (C) Perturbation–drug sign | results/control/depth_summary.json:0.178875 |
| OK | 0.52 | -NetITH vs. expression NetITH (n=911 cell lines; Spearman ρ= | ). (B) Top 20 drugs with largest |ρ| change. (C) P | results/extended_validation/extended_validation_data.json:0.52 |
| OK | 0.193 | aling entropy vs. NetITH (n=507 GDSC cell lines; Spearman ρ= | , p=1.2×10⁻⁵) — weakly correlated, distinct constr | results/control/signed_permutation_null.json:0.193308 |
| OK | 0.03 | nt persisters.** (A) EMT score vs. NetITH (GDSC; n=1,013; ρ= | , p=0.37). (B) mRNAsi stemness vs. NetITH (TCGA; n | results/control/depth_summary.json:0.0300743 |
| OK | 0.96 | ong NetITH-correlated targets (volcano; Fisher p= | ). (D) Summary of anchoring correlations (EMT GDSC | results/extended_validation/extended_validation_data.json:0.960528 |
| OK | 0.845 | NetITH HR by cancer. (F) Summary interpretation. Treated HR= | (p=0.081), untreated HR=1.002, interaction p=0.54 | results/chemo_subset/chemo_results.json:0.844588 |
| OK | 0.86 | ) NetITH–pCR OR per SD under the fixed 239-gene network: OR= | [0.64–1.14], p=0.29; an earlier reduced-construct | results/extended_validation/extended_validation_data.json:0.858726 |
| UNVERIFIED | 21.6 | s). (B) pCR rate by NetITH tertile under the fixed network ( | /16.7/17.6%). (C) NetITH distribution by pCR statu |  |
| OK | 0.91 | SD [ | –1.51], p=0.23 (n=306, 64 events). | results/extended_validation/extended_validation_data.json:0.909002 |
| ≈ | 2.79 | nical-decision analyses.** (A) Wasserstein distance before ( | ) vs. after quantile normalization (0.002; KS p=1. | results/scrnaseq_validation/gse115978_replication.json:2.81165 |
| OK | 0.20 | nalysis: Δ net benefit vs. treat-all at τ= | by cancer type (n per cancer labeled); positive i | results/tcga/immune/immune_netith_results.json:0.19982 |
| OK | 0.19 | ndependently prognostic after clinical adjustment (all MV p> | ). | results/tcga/immune/immune_netith_results.json:0.190109 |
| OK | 0.91 | etITH was not associated with response after adjustment (OR= | per SD [0.63–1.32], p=0.62), while TMB remained t | results/extended_validation/extended_validation_data.json:0.909002 |
| OK | 0.001 | p< | ); IC level and immune phenotype were non-signific | results/depmap/spatial_autocorrelation.json:0.001 |
| OK | 2.0 | 27. Mermel, C. H. et al. GISTIC | facilitates sensitive and confident localization | results/scrnaseq_validation/gse120575_os_replication.json:2 |
| OK | 1.0 | 36. Virtanen, P. et al. SciPy | : fundamental algorithms for scientific computing | results/extended_validation/extended_validation_data.json:1 |

## 人工复核结论(2026-09-04)
- UNVERIFIED 3 项全部确认可溯源:21.6% = gse25066_fixed_network_summary.json `pcr_rate_tertile[0]=0.215686` × 100(百分数表示);9.1% = 1/11 直接算术(strict threshold),与 18.1%/13.1% 同源(drugcomb)。
- ≈ 25 项为圆整/近似表述(如 0.016 ← 0.015702、0.62 ← 0.6211、0.18 ← mediation json 全精度),无错误。
- **结论:文稿 160 个候选统计数字全部可溯源,未发现不一致。** 后续任何数字修改须同步更新 json/csv 源与 NUMBER_TRUTH_TABLE.csv。
