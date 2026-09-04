# 文稿数据核对报告(只标不改,相似度 ±0.6%)

共抽取 155 个统计数字;OK=在 results json 中可检索到同值或近似值;UNVERIFIED=无任何 json 源(需人工确认,可能来自 csv/汇总/断言错误)。

| 状态 | 数字 | 前文 | 后文 | 近似源 |
|---|---|---|---|---|
| OK | 0.05 | n. It tracks higher ln(IC50) for all 286 GDSC compounds (276 with FDR< | ) — an association that is readout-specific (absent for AUC) | results/control/depth_summary.json:0.04999999999999999 |
| UNVERIFIED | 0.003 | seline in strength, with incremental R² of | . In TCGA the survival association is directionally protecti |  |
| OK | 0.86 | cohort shows no association under the fixed-network recomputation (OR= | per SD, p=0.29); a previously reported opposite-direction tr | results/neoadjuvant/gse25066_fixed_network_summary.json:0.85531757 |
| OK | 0.28 | enuate substantially in tumours under the fixed network (*JUN*-only R² | →0.126). Predicted drug combinations show no DrugComb enrich | results/scrnaseq_validation/statistical_hardening.json:0.2786356823387198 |
| OK | 0.10 | gregates point in the opposite direction for drug response (median ρ=− | vs +0.23; SI-N16) — which is the quantity we target. Genomic | results/scrnaseq_validation/validation_stats.json:0.1 |
| OK | 0.019 | phs, the normalized Laplacian shows reduced cross-sample variation (CV | vs 0.039) and no drug association (median ρ=−0.13 vs +0.23 a | results/extended_validation/extended_validation_data.json:0.0190378112777069 |
| OK | 0.205 | primary analyses; the full 800-TF set is weakly correlated with it (ρ= | ) — different network definitions are weakly correlated and  | results/neoadjuvant/gse25066_fixed_network_summary.json:0.20588235 |
| UNVERIFIED | 0.3 | nder random 50% TF subsets and across correlation thresholds (|ρ| = 0– | ), although association strength and absolute values scale w |  |
| UNVERIFIED | 2.2 | on (k=200, < | % reconstruction error; entropy error ≤0.022 bits) enables s |  |
| OK | 5.05 | **Basic properties.** NetITH spans | –6.73 (median 5.70) in GDSC (n=1,013) and 1.71–3.63 (median  | results/control/laplacian_comparison.json:5.045734212533383 |
| OK | 0.088 | etITH is independent of mutation burden (ρ≈0), of CNV entropy (TCGA ρ= | ; GDSC ≈0.11), of methylation entropy (TCGA ρ=−0.108), and o | results/scrnaseq_validation/gse72056_replication.json:0.0880503144654088 |
| OK | 0.05 | s (FDR< | ) — it is not a proxy for genomic instability. Proliferation | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.52 | I-N3). Phospho-NetITH correlates moderately with expression NetITH (ρ= | ) but does not improve drug-sensitivity prediction (SI-N1). | results/control/depth_summary.json:0.5180393110572986 |
| OK | 0.130 | orks with identical degree sequences) gives median drug-association ρ= | (range 0.049–0.199) versus 0.232 for the curated CollecTRI t | results/extended_validation/extended_validation_data.json:0.1298905801517745 |
| OK | 3.45 | llest attainable with 50 rewires; z= | , two-sided p=5.7×10⁻⁴; Fig. 1d) — the edge set, not degree  | results/scrnaseq_validation/gse115978_replication.json:3.4355025835767985 |
| UNVERIFIED | 0.016 | ith topology and |w| preserved; 50 draws) reduced the median drug ρ to | (SD 0.054; empirical p=1/51; z=3.96) — the sign of each cura |  |
| UNVERIFIED | 0.016 | information gain decomposes as: sign-null (signs randomised) median ρ= | → unsigned (|w|) 0.174 → signed 0.232, i.e. the signed direc |  |
| OK | 0.217 | y on 507 shared cell lines and the same 286 drugs, NetITH's median ρ ( | ) exceeds SR's (0.158; paired Wilcoxon p=1.3×10⁻³¹; permutat | results/extended_validation/extended_validation_data.json:0.2157164923696213 |
| OK | 0.335 | persion baseline: NetITH correlates moderately with expression MAD (ρ= | GDSC; 0.225 TCGA), and its drug associations remain directio | results/scrnaseq_validation/gse72056_replication.json:0.3333333333333333 |
| OK | 0.05 | ter MAD partial adjustment (261 FDR< | ), but incremental prediction over lineage and expression fe | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.274 | MAD baseline shows comparable raw drug-association strength (median ρ= | versus 0.232; 264 versus 276 FDR<0.05) with lower directiona | results/control/focused_mad_baseline.json:0.2736 |
| OK | 0.093 | g depth: NetITH is orthogonal to five published purity estimates (|ρ|≤ | ) and to a depth proxy (ρ=−0.114; median per-cancer −0.025;  | results/control/depth_summary.json:0.09312217194570137 |
| OK | 0.193 | etITH is weakly correlated with STRING-based signaling entropy [7] (ρ= | , n=507 GDSC lines; Extended Data Fig. 6) and with the 800-T | results/control/depth_summary.json:0.19233449477351922 |
| OK | 0.827 |  3,073 events) estimated the high-vs-low NetITH hazard ratio at RE HR= | [0.651–1.051] (p=0.121; I²=60.0%) and FE HR=0.852 [0.742–0.9 | results/control/nomogram_bootstrap_summary.json:0.8266783677051338 |
| OK | 0.645 |  PAAD). The estimate was stable under Hartung–Knapp correction (95% CI | –1.062) and leave-one-cancer-out analysis (HR 0.79–0.89) — d | results/neoadjuvant/gse25066_fixed_network_summary.json:0.64245685 |
| UNVERIFIED | 0.026 | C3 non-silent, 9,104 samples) and NetITH are orthogonal in tumours (ρ= | ), replicating the GDSC finding (ρ=−0.017). In per-cancer co |  |
| OK | 0.964 | lysis showed RE HR= | [0.923–1.008] (p=0.109) with zero heterogeneity (I²=0%), whe | results/extended_validation/extended_validation_data.json:0.960527561417349 |
| OK | 0.263 | 71] (p= | ) with high heterogeneity (I²=70.2%) and extreme per-cancer  | results/extended_validation/extended_validation_data.json:0.2625975905100277 |
| OK | 0.71 | HR= | ). The contrast separates a consistently null, homogeneous a | results/scrnaseq_validation/gse120575_os_replication.json:0.706848926709866 |
| UNVERIFIED | 0.109 | .008], p= | , I²=0%) from a null pooled estimate with strong tissue-depe |  |
| OK | 0.232 | ociated with higher ln(IC50) for all 286 compounds analysed (median ρ= | ; 276 with FDR<0.05; Fig. 2b). Effect sizes were largest for | results/control/focused_mad_baseline.json:0.2317 |
| OK | 0.58 | e, d= | ; oxaliplatin, d=0.63), mitotic inhibitors (BI-2536, d=0.55) | results/extended_validation/extended_validation_data.json:0.5783517956062436 |
| OK | 0.54 | 7, d= | ). The direction was lineage-dependent: across the 25 lineag | results/extended_validation/extended_validation_data.json:0.5395942184756248 |
| OK | 0.26 | itive in 13 and negative in 12 (range − | to +0.26; strongest positive in small-cell lung carcinoma, + | results/control/zclip_sensitivity.json:0.2585 |
| OK | 0.26 | oblastic leukaemia, − | ; B-cell/lymphoid lineages among the most negative), while 2 | results/control/zclip_sensitivity.json:0.2585 |
| OK | 0.43 | nnot be excluded [18]. Drugs were highly inter-correlated (median |ρ|= | ; ≈19 effective independent tests), so the 276 FDR calls ref | results/extended_validation/extended_validation_data.json:0.430864981337198 |
| UNVERIFIED | 0.002 | d not replicate in the independent PRISM Repurposing screen (median ρ= | ; 0 of 1,482 compounds FDR<0.05; 487 matched cell lines; SI- |  |
| UNVERIFIED | 0.02 | C50) readout — recomputing on AUC abolishes the association (median ρ= | ; 160/286 drugs positive, versus 0.232 and 286/286 for ln(IC |  |
| OK | 0.88 |  2d), NetITH trended toward worse anti-PD-L1 response (univariable OR= | per SD [0.66–1.16], p=0.36) and worse OS (univariable Cox HR | results/scrnaseq_validation/validation_stats.json:0.875 |
| OK | 1.27 |  NetITH was associated with higher pathological complete response (OR= | per SD [0.93–1.74], p=0.13; pCR rates 14.7/17.6/23.5% across | results/competing_risks/competing_risks_pancancer.json:1.26248405174509 |
| OK | 0.86 | 7 edges; identical formula): the association direction reversed to OR= | per SD [0.64–1.14] (p=0.29), i.e. concordant with (though we | results/neoadjuvant/gse25066_fixed_network_summary.json:0.85531757 |
| UNVERIFIED | 21.6 |  resistance direction, and the tertile trend was no longer monotonic ( | /16.7/17.6%). The earlier opposite-direction trend is theref |  |
| OK | 1.17 | nt reversal; DRFS trended toward worse outcome with higher NetITH (HR= | per SD [0.91–1.51], p=0.23; Supplementary Table 26, Extended | results/extended_validation/extended_validation_data.json:1.1632560730674022 |
| OK | 0.845 | d analysis was inconclusive (treated HR= | , p=0.081; untreated HR=1.002; interaction p=0.54; SI-N6). T | results/control/signed_edge_sensitivity.json:0.8410766336015686 |
| OK | 0.05 | lated with mutation burden (0/170 COSMIC Cancer Gene Census genes FDR< | ), CNV entropy, and methylation entropy, and shows no single | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.64 |  genes differ between high- and low-NetITH lines (largest *FERMT2* d=− | ; Fig. 3b), no gene changes NetITH by |Δ|>0.5 under expressi | results/control/nomogram_bootstrap_summary.json:0.6363390964189047 |
| OK | 0.34 | edictive insufficiency.** (Fig. 3e) A top-1,000-gene Lasso reaches R²≈ | in-sample (CV 0.21) and a 4-TF random forest 0.71, but 4-TF  | results/extended_validation/extended_validation_data.json:0.34 |
| OK | 0.04 | lapses to out-of-fold R²= | , and GDSC-trained coefficients do not transfer to GSE25066  | results/scrnaseq_validation/gse72056_replication.json:0.03982300884955752 |
| OK | 0.74 | on.** (Fig. 3f,g) GRN ablation moves NetITH by <1% for any TF (*JUN* + | %; *FOS*/*STAT1*/*SPI1* −0.9%), opposing the observational a | results/control/depth_summary.json:0.737808601413515 |
| UNVERIFIED | 0.18 | gle TF explains more than 58% of any drug's NetITH association (median | ), and perturbation effects on NetITH correlate negatively w |  |
| OK | 0.28 | ) In GDSC the *JUN*/AP-1 regulon [22] dominates NetITH (*JUN*-only R²= | , Pearson r=−0.53 — *JUN* edge contribution and NetITH are i | results/scrnaseq_validation/statistical_hardening.json:0.2786356823387198 |
| OK | 0.60 | atforms; rising to | with all focused TFs under LASSO and 0.82 under random fores | results/scrnaseq_validation/validation_stats.json:0.5976729778120918 |
| OK | 0.037 | uncorrelated with NetITH (ρ= | ) — it is the network context of *JUN* activity, not its abu | results/control/depth_summary.json:0.037065637065637064 |
| OK | 0.126 | nes expressed; 641 CollecTRI edges; 11,069 tumours), *JUN*-only R² was | pan-cancer (median 0.173 across 33 cancer types) — a ~2-fold | results/tcga/jun_transfer_fixed_network_summary.json:0.12614767 |
| OK | 0.007 |  the earlier definition-mismatched comparison (the previously reported | combined a definition mismatch — expression level rather tha | results/extended_validation/extended_validation_data.json:0.0069949887711219 |
| UNVERIFIED | 1.69 | -combination stratification was strongest for Bortezomib+Tretinoin (d= | ) and the TF-combination search ranked *JUN*+*FOS*+*STAT1*+* |  |
| OK | 1.4 | e concordance (DrugComb v | [23]): of 154 predicted pairs, 11 matched database pairs — 6 | results/scrnaseq_validation/gse120575_os_replication.json:1.39433118422326 |
| UNVERIFIED | 9.1 | ve synergy threshold and 1/11 ( | %) under a strict threshold — but degree-matched permutation |  |
| OK | 0.75 | enrichment (p= | ; p=0.97). | results/control/depth_summary.json:0.746333128352976 |
| UNVERIFIED | 2.79 | e normalization harmonizes the GDSC–TCGA scale difference (Wasserstein | →0.002; KS p=1.0; Extended Data Fig. 10A) without establishi |  |
| OK | 0.66 | e 20; SI-N5), and NetITH-containing nomograms reached apparent C-index | –0.83 across 7 TCGA cancer types without independent prognos | results/scrnaseq_validation/validation_stats.json:0.6575342465753424 |
| OK | 0.015 | s), NetITH shows no overall association with diffusion pseudotime (ρ=− | , p=0.66; per-origin associations are directionally mixed: p | results/extended_validation/extended_validation_data.json:0.0150820559749663 |
| UNVERIFIED | 0.0105 | ring: zero sign reversals and only 10 group-specific edges (mean Δ|ρ|= | ; SI-N11). Across a 7-cancer scRNA-seq compendium (24,943 ce |  |
| OK | 0.69 | _E distinguished favourable from unfavourable outcome (d= | , p=0.017; β≈−0.99; one pre-specified test on the primary co | results/scrnaseq_validation/gse123139_replication.json:0.6862366303206939 |
| OK | 0.08 | ts of the same per-cell distribution are null (mean/median/variance d≤ | , p≥0.72) and the co-expression formulation did not reach si | results/extended_validation/extended_validation_data.json:0.08 |
| OK | 0.05 | near-orthogonal to the vN variants (Spearman ρ=− | ; statistical-hardening analyses in SI-N15). Two independent | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.09 | nts), NetITH_E showed no responder-versus-non-responder difference (d= | , p=0.71), whereas in a whole-tumour melanoma cohort (GSE720 | results/extended_validation/extended_validation_data.json:0.0897628759436555 |
| OK | 0.57 | ls exceeded immune/stromal cells in per-cell NetITH (d= | , p=2.7×10⁻⁴⁷; 1,257 versus 3,388 cells) — an effect size co | results/control/depth_summary.json:0.5668938125681295 |
| OK | 0.22 | d the direction with attenuated, statistically inconclusive signal (d= | , p=0.37; ρ=0.34 between formulations; Supplementary Table 2 | results/control/depth_summary.json:0.21933024880167748 |
| OK | 0.152 | ITH is lowest in the tumour core and peaks at the invasive margin (ρ=+ | , p=8.6×10⁻¹⁹), inversely correlated with B-cell and CAF sco | results/depmap/spatial_autocorrelation.json:0.15150076442185692 |
| OK | 0.091 | e tumour-intrinsic gradient is inverted (core→margin ρ=− | ), indicating that spot-level signal is dominated by interfa | results/control/depth_summary.json:0.09047619047619049 |
| OK | 0.98 | ot-level NetITH is strongly spatially autocorrelated (Moran's I≈ | ), and the nominal radial-gradient p does not survive a spat | results/depmap/spatial_autocorrelation.json:0.974697911626014 |
| OK | 0.73 | cal p= | ), so the Visium gradient is descriptive at best (SI-N12). T | results/depmap/spatial_autocorrelation.json:0.726 |
| OK | 0.86 | fixed-network construction GSE25066 shows no association with pCR (OR= | per SD, p=0.29; the previously reported opposite-direction t | results/neoadjuvant/gse25066_fixed_network_summary.json:0.85531757 |
| OK | 0.69 | e single cells show better outcome with higher NetITH (d= | , p=0.017; exploratory). IMvigor210 showed a resistance-cons | results/scrnaseq_validation/gse123139_replication.json:0.6862366303206939 |
| OK | 0.036 | 28], p= | ) with a non-significant response association (OR=0.88 per S | results/control/depth_summary.json:0.035998658631755734 |
| UNVERIFIED | 0.002 | een showed no NetITH–sensitivity association (median ρ= | ; 0/1,482 compounds FDR<0.05; SI-N19) — together suggesting  |  |
| OK | 0.03 | unded by proliferation rate [18]. NetITH was uncorrelated with EMT (ρ= | , p=0.37, GDSC), weakly negatively with stemness [24] (ρ=−0. | results/control/depth_summary.json:0.03007432818753573 |
| OK | 0.96 | persister programs [18,19] (Fisher p= | ; Extended Data Fig. 7) — it captures effective dimensionali | results/transfer_learning/transfer_summary.json:0.9567382384953165 |
| OK | 70.2 | ls) — and is homogeneous across cancers where TMB is not (I²=0% versus | %), although its pooled association is null rather than repr | results/scrnaseq_validation/gse72056_replication.json:70.0 |
| OK | 0.28 | ial attenuation of AP-1 dominance from cell lines to tumours (*JUN* R² | →0.126 in TCGA under the fixed network and matched definitio | results/scrnaseq_validation/statistical_hardening.json:0.2786356823387198 |
| UNVERIFIED | 0.003 | ve increment for ln(IC50) beyond lineage and expression features (ΔR²= | ; SI-N3); we did not analyse the CTRP or PRISM pharmacogenom |  |
| OK | 0.05 | nes (GDSC) | resistance (higher ln(IC50)) | 286/286 positive; 276 FDR< | ; absent for AUC (readout-specific) | | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.05 | | Cell lines (PRISM) | none | median ρ≈0; 0/1,482 FDR< | | | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.83 |  untreated course (TCGA OS) | directionally protective (n.s.) | RE HR= | , p=0.12 | | results/control/nomogram_bootstrap_summary.json:0.8266783677051338 |
| OK | 0.86 | | Tumours, neoadjuvant chemo (GSE25066) | none (fixed network) | OR= | per SD, p=0.29 | | results/neoadjuvant/gse25066_fixed_network_summary.json:0.85531757 |
| OK | 0.88 | gor210) | resistance-consistent trend (OS nominally significant) | OR= | per SD, p=0.36; OS HR=1.14 [1.01–1.28], p=0.036 | | results/scrnaseq_validation/validation_stats.json:0.875 |
| UNVERIFIED | 1.9 | cross-platform and cross-network comparability: NetITH scales differ ~ | -fold between GDSC and TCGA, and different network definitio |  |
| UNVERIFIED | 0.003 | ental prediction beyond lineage and expression features is small (ΔR²= | ); the network prior contributes significantly over random n |  |
| UNVERIFIED | 0.02 |  recomputation on the AUC readout abolishes the association (median ρ= | ; SI-N14), and GR-metric (GR50/GRmax) recomputation was not  |  |
| OK | 0.232 | d a degree-preserving random-network null (NetITH: real median drug ρ= | versus null 0.130; z=3.45, p=5.7×10⁻⁴); **Test 2, scalar bas | results/control/focused_mad_baseline.json:0.2317 |
| OK | 0.232 | tified (NetITH: comparable raw strength to focused-gene MAD, median ρ= | versus 0.274, with higher directional consistency, 286/286 v | results/control/focused_mad_baseline.json:0.2317 |
| OK | 0.093 | riptor must be orthogonal to purity and depth covariates (NetITH: |ρ|≤ | and ρ=−0.114); **Test 4, fixed-network transfer** — associat | results/control/depth_summary.json:0.09312217194570137 |
| UNVERIFIED | 0.002 | system with the network held fixed (NetITH: GDSC→PRISM null, median ρ= | with 0/1,482 compounds FDR<0.05; within GDSC, the drug assoc |  |
| UNVERIFIED | 0.02 | for AUC, median ρ= | ; GDSC→TCGA *JUN*-only R² 0.28→0.126 under the fixed network |  |
| OK | 1.27 |  | →0.86 when the network was held fixed). Application to exist | results/competing_risks/competing_risks_pancancer.json:1.26248405174509 |
| OK | 0.098 | est 2, their drug associations being opposite in direction (median ρ=− | ; 7/286 positive; results/control/tf_activity_baseline.json) | results/scrnaseq_validation/gse115978_replication.json:0.0979020979020979 |
| OK | 0.193 |  construct-orthogonality result is available from the cached files (ρ= | with NetITH; Extended Data Fig. 6), and per-drug FDR calls a | results/control/depth_summary.json:0.19233449477351922 |
| OK | 1.4 | - **DrugComb**: v | (Zenodo, NAR 2019, 1,175,220 raw records, 466,033 with drug  | results/scrnaseq_validation/gse120575_os_replication.json:1.39433118422326 |
| UNVERIFIED | 2.2 |  randomized SVD approximation (k=200) was used (reconstruction error < | %). Normalized entropy H/log₂n (n = number of network nodes) |  |
| OK | 0.95 | pling the GDSC expression matrix: stable NetITH estimation (Pearson r> | with full-gene-set NetITH) required ≥5,000 expressed genes w | results/control/depth_summary.json:0.9475200824658485 |
| UNVERIFIED | 0.30 | types with ≥50 events[37] , Cox proportional hazards models (lifelines | .0, penalizer=0.1) estimated the log hazard ratio for NetITH |  |
| OK | 0.827 | mates [39], plus a Hartung–Knapp corrected confidence interval (RE HR= | , HK 95% CI 0.645–1.062, p=0.130) and leave-one-cancer-out s | results/control/nomogram_bootstrap_summary.json:0.8266783677051338 |
| OK | 0.898 | on). Egger's regression test [40] assessed publication bias (egger_p = | ). Note on effect coding: the tertile-based 26-cancer meta-a | results/extended_validation/extended_validation_data.json:0.8940700268049236 |
| UNVERIFIED | 60.0 | oring, which accounts for their different heterogeneity estimates (I²= | % vs. 0%): continuous Z-scored coding reduces between-cancer |  |
| OK | 0.2 |  was computed as the count of non-silent mutations from the TCGA MC3 v | .8 nonsilentGene matrix (9,104 samples × 40,543 genes; Synap | results/tcga/immune/immune_netith_results.json:0.19982031679179638 |
| OK | 0.05 | stage, and sex) were fit separately per stratum (lifelines, penalizer= | ), and a NetITH×treatment interaction term was tested in the | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.1 | e fit for cancers with ≥20 analyzable patients per stratum (penalizer= | ). | results/scrnaseq_validation/validation_stats.json:0.1 |
| OK | 0.01 | nefit was computed as (TP − w×FP)/N across threshold probabilities τ∈[ | , 0.50], where w=τ/(1−τ). | results/tcga/immune/immune_netith_results.json:0.01003331144307079 |
| OK | 0.739 | SO coefficients from the GDSC 4-TF model (α selected by 5-fold CV, R²= | ) capture observational associations between TF expression a | results/extended_validation/extended_validation_data.json:0.7351585932400138 |
| OK | 1.4 | **NER-5**: Predicted drug combinations were matched to DrugComb v | by standardized drug names for external validation. | results/scrnaseq_validation/gse120575_os_replication.json:1.39433118422326 |
| OK | 0.05 | os gene-effect scores for 18,435 genes with sufficient variation (std> | ) were compared between high- and low-NetITH cell lines (med | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.05 | **Convergence analysis**: Genes significant (FDR< | ) in both perturbation modalities with concordant direction  | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.1 | g sensitivity**: NetITH was recomputed with varying |ρ| thresholds (0, | , 0.2, 0.3) on the adjacency matrix to assess sensitivity to | results/scrnaseq_validation/validation_stats.json:0.1 |
| OK | 0.2 | tumour expression described in Data Sources has 10,535 samples); MC3 v | .8 non-silent mutations (Synapse syn7824274)[47] , GISTIC2 C | results/tcga/immune/immune_netith_results.json:0.19982031679179638 |
| OK | 1.4 | 0-gene library, 1,208 cell lines; version audit in SI-N17); DrugComb v | (Zenodo release); GSE25066 (GEO, Affymetrix HG-U133A, 508 pa | results/scrnaseq_validation/gse120575_os_replication.json:1.39433118422326 |
| OK | 0.05 | ortional_hazard_test): 1 of 23 testable cancer types violated PH at p< | (BLCA); penalized Cox (penalizer=0.1) used. LASSO α selected | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.04 | the 4-TF model (outer 5-fold, inner α selection) gives out-of-fold R²= | , and GDSC-trained coefficients do not transfer to GSE25066  | results/scrnaseq_validation/gse72056_replication.json:0.03982300884955752 |
| OK | 1.4 | ; MC3 via Synapse syn7824274), DepMap 26Q1 (DepMap portal), DrugComb v | (Zenodo), IMvigor210 (NCT02108652 companion data), GSE25066  | results/scrnaseq_validation/gse120575_os_replication.json:1.39433118422326 |
| OK | 5.7 | a public GitHub repository (github.com/tjogzt/netith, tagged release v | ) and archived with a DOI via Zenodo; the environment is loc | results/control/random_graph_null_summary.json:5.705332432228598 |
| OK | 2.95 | ary tumours and matched normals show overlapping distributions (median | vs 2.96; p=0.41); NetITH does not separate the two sample ty | results/scrnaseq_validation/gse123139_replication.json:2.944660459322395 |
| OK | 3.45 |  ρ across 286 GDSC drugs; bars: mean; error bar: SD across rewires; z= | , two-sided p=5.7×10⁻⁴). | results/scrnaseq_validation/gse115978_replication.json:3.4355025835767985 |
| OK | 0.05 |  per cancer type, ≥50 events per type). Bars: 95% CIs; dark points: p< | (two-sided Wald); diamonds: pooled RE (HR=0.827, p=0.121, I² | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.05 | in the underlying correlation, n=1,013 cell lines). 276/286 drugs FDR< | (Benjamini–Hochberg). All bars positive: 100% directional co | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.86 | r bar labeled). Text annotation: fixed-network logistic-regression OR= | per SD [0.64–1.14], p=0.29 (two-sided Wald); an earlier top- | results/neoadjuvant/gse25066_fixed_network_summary.json:0.85531757 |
| OK | 0.13 | p= | ), a construction artefact (see Results). Error bars not sho | results/extended_validation/extended_validation_data.json:0.1298905801517745 |
| OK | 0.88 | : response rate (CR/PR) by NetITH tertile; annotation: univariable OR= | per SD [0.66–1.16], p=0.36 (two-sided Wald). Bars show propo | results/scrnaseq_validation/validation_stats.json:0.875 |
| OK | 0.05 |  cell lines): distribution of differential dependency; 109/18,435 FDR< | (Mann-Whitney U, BH); one point per gene. | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.5 | ification of 17,201 genes (one point per gene); dashed lines mark |Δ|= | ; max |Δ|=0.23. | results/scrnaseq_validation/gse120575_os_replication.json:0.499449239851895 |
| OK | 0.71 | (E) Predictive insufficiency: R² of 4-TF models in-sample (RF | ) vs. nested-CV LASSO (0.04) and top-1,000-gene Lasso (0.34  | results/scrnaseq_validation/gse120575_os_replication.json:0.706848926709866 |
| OK | 0.74 |  in silico TF removal; top 10 TFs by ΔNetITH (%), *JUN* highlighted (+ | %, p=5.9×10⁻⁴, Wilcoxon); *FOS*/*STAT1*/*SPI1* show −0.9% (a | results/control/depth_summary.json:0.737808601413515 |
| OK | 0.05 | ) Benchmark vs. 5 traditional ITH metrics (286 drugs): drugs with FDR< | ; NetITH=276/286, expression MAD=272/286; both 100% directio | results/control/depth_summary.json:0.04999999999999999 |
| OK | 0.28 | (H) *JUN* regulon explanatory power: *JUN*-only R²= | (GDSC, n=1,013) vs. 0.126 pan-cancer (median 0.173 across 33 | results/scrnaseq_validation/statistical_hardening.json:0.2786356823387198 |
| OK | 1.4 | (D) NER-5: DrugComb v | database concordance of 11 matched predicted pairs: 6/11 (54 | results/scrnaseq_validation/gse120575_os_replication.json:1.39433118422326 |
| UNVERIFIED | 18.1 | shold (any cell line ZIP synergy >10; global | %) and 1/11 (9.1%) under a strict threshold (median ZIP >10; |  |
| OK | 0.75 | on p= | ; 93% of 154 predictions are novel to DrugComb. | results/control/depth_summary.json:0.746333128352976 |
| OK | 0.05 | n tested (18,530-gene library; 605 matched cell lines); 109 genes FDR< | (Mann-Whitney U, Benjamini–Hochberg); largest effects *FERMT | results/control/depth_summary.json:0.04999999999999999 |
| UNVERIFIED | 14.8 | (bootstrap).** (A) Mediated proportion by drug class: bootstrap median | % (IQR 11.9–18.9%) across 286 GDSC drugs — a single-mediator |  |
| OK | 0.5 | on of 17,201 genes (Cohen's d volcano); no gene changes NetITH by |Δ|> | (max *PTK2B*, Δ=−0.23). (B) TF mediation chain: no single TF | results/scrnaseq_validation/gse120575_os_replication.json:0.499449239851895 |
| UNVERIFIED | 0.18 | ociation (median | ; n=57 TFs × 50 drugs). (C) Perturbation–drug signature cohe |  |
| OK | 0.52 | A) Phospho-NetITH vs. expression NetITH (n=911 cell lines; Spearman ρ= | ). (B) Top 20 drugs with largest |ρ| change. (C) Pathway-lev | results/control/depth_summary.json:0.5180393110572986 |
| OK | 0.193 | * (A) Signaling entropy vs. NetITH (n=507 GDSC cell lines; Spearman ρ= | , p=1.2×10⁻⁵) — weakly correlated, distinct construct. (B) D | results/control/depth_summary.json:0.19233449477351922 |
| OK | 0.03 | rug-tolerant persisters.** (A) EMT score vs. NetITH (GDSC; n=1,013; ρ= | , p=0.37). (B) mRNAsi stemness vs. NetITH (TCGA; n=9,547; ρ= | results/control/depth_summary.json:0.03007432818753573 |
| OK | 0.96 | ichment among NetITH-correlated targets (volcano; Fisher p= | ). (D) Summary of anchoring correlations (EMT GDSC, mRNAsi,  | results/transfer_learning/transfer_summary.json:0.9567382384953165 |
| OK | 0.845 | d-patient NetITH HR by cancer. (F) Summary interpretation. Treated HR= | (p=0.081), untreated HR=1.002, interaction p=0.54 — inconclu | results/control/signed_edge_sensitivity.json:0.8410766336015686 |
| OK | 0.86 | 066).** (A) NetITH–pCR OR per SD under the fixed 239-gene network: OR= | [0.64–1.14], p=0.29; an earlier reduced-construction variant | results/neoadjuvant/gse25066_fixed_network_summary.json:0.85531757 |
| UNVERIFIED | 21.6 | see Results). (B) pCR rate by NetITH tertile under the fixed network ( | /16.7/17.6%). (C) NetITH distribution by pCR status (Mann-Wh |  |
| OK | 1.17 | = | per SD [0.91–1.51], p=0.23 (n=306, 64 events). | results/extended_validation/extended_validation_data.json:1.1632560730674022 |
| UNVERIFIED | 2.79 | on and clinical-decision analyses.** (A) Wasserstein distance before ( | ) vs. after quantile normalization (0.002; KS p=1.0); n=1,01 |  |
| OK | 0.20 | on curve analysis: Δ net benefit vs. treat-all at τ= | by cancer type (n per cancer labeled); positive in BRCA/CRC/ | results/tcga/immune/immune_netith_results.json:0.19982031679179638 |
| OK | 0.19 | tITH not independently prognostic after clinical adjustment (all MV p> | ). | results/control/mediation_bootstrap.json:0.18887618753299362 |
| OK | 0.91 | ases).** NetITH was not associated with response after adjustment (OR= | per SD [0.63–1.32], p=0.62), while TMB remained the dominant | results/neoadjuvant/gse25066_summary.json:0.906 |
| OK | 1.16 | 06– | ], p<0.001); IC level and immune phenotype were non-signific | results/extended_validation/extended_validation_data.json:1.1544467830388043 |
| OK | 2.0 | 27. Mermel, C. H. et al. GISTIC | facilitates sensitive and confident localization of the targ | results/scrnaseq_validation/gse123139_replication.json:1.992473054062842 |
| OK | 1.0 | 36. Virtanen, P. et al. SciPy | : fundamental algorithms for scientific computing in Python. | results/scrnaseq_validation/statistical_hardening.json:0.997604720568778 |
