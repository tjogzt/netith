# P0/P1 补充分析预指定方案（pre-specified protocol, 2026-11-28）

本方案在分析执行前固定方法与判定标准；对应评审报告 2.3 节的 P0/P1 节点。

## A. 独立新辅助队列验证（P0 补充，观察性）
- 数据集：GSE41998（NCT00455533，MD Anderson 新辅助 AC→ixabepilone/paclitaxel，早期乳腺癌，pCR 标注），与已用 GSE25066 相互独立。
- 构造：固定 239-gene CollecTRI focused set（`results/focused_genes_collectri.txt`）∩ 平台可检测基因；边 w·|z(TF)|·|z(target)|，w∈{−1,+1}，z 裁剪 ±3，对称化拉普拉斯、负特征值截断、迹归一化 von Neumann 熵（与主文固定网络构造一致）。
- 终点：pCR（病理完全缓解）。
- 主检验：logistic 回归 OR per SD（双侧 Wald p）；次要：Mann-Whitney p、NetITH 三分位 pCR 率趋势、ER 分层、DRFS Cox（若可获得）。
- 预先指定判定：报告 OR 与 95% CI，方向与 GDSC 耐药方向（OR<1）是否一致；p≥0.05 时明确报告"未达到名义显著"，不做事后选择。

## B. 荟萃异质性溯源（P1）
- 输入：`results/meta_analysis/cross_cohort_results.csv`（26 癌型 per-cancer logHR/se）。
- 亚组：预先定义的谱系分组：腺癌（BRCA, COAD, LUAD, PAAD, PRAD, STAD, UCEC, OV, READ）、鳞癌/头颈（BLCA, CESC, ESCA, HNSC, LUSC）、血液（DLBC, LAML）、脑（GBM, LGG）、肉瘤/其他（KIRC, KIRP, LIHC, SARC, SKCM, TGCT? 按数据实际癌型调整）。
- 荟萃回归：log(n_events)、log(n)。
- 方法：DerSimonian-Laird 随机效应（与主文一致）；亚组间异质性检验（Q between）。

## C. panel 代理指标开发（P1）
- 输入：GDSC 表达（`/Volumes/thinkplus/network/subject10/data/gdsc/rna_expr.csv`）+ GDSC NetITH（Supplementary_Table_01）；TCGA EB++ Xena 表达 + TCGA NetITH（Supplementary_Table_02）。
- 基因选择：GDSC 内 |Spearman(基因, NetITH)| 排序，k∈{25,50,100,200,500,1000}（基因表达 z 化）。
- 模型：Ridge（alpha 由 5-fold CV 选择）；GDSC 5-fold CV 报告 R²_CV。
- 迁移：以 GDSC 训练模型预测 TCGA；在 TCGA 随机 50% 上重校准（重拟合线性标定），另 50% 报告 Pearson r 与 R²。
- 判定：是否存在 k≤200 的 panel 达到 TCGA 测试集 r≥0.6（预先指定阈值）。

## D. 单细胞预后信号混杂调整（P1）
- 输入：`results/netith_collectri_results.csv`（7 癌种 106 患者）。
- 模型：outcome ~ NetITH_E 的 logistic：M1 未调整；M2 调整 log10(n_cells)；M3 调整 log10(n_cells)+cancer_type（固定效应）。
- 预先指定判定：报告 OR per SD 与 p；若 M3 中信号消失（p≥0.05），结论写为"混杂调整后不显著"。

## E. CRISPR 依赖的观察性机制旁证（P0 补充，观察性）
- 输入：DepMap 26Q1 Chronos（`/Volumes/tjogzt4T/data/CRISPRGeneEffect.csv`）∩ GDSC NetITH 细胞系。
- 检验：AP-1 TFs（JUN, FOS, FOSL1, ATF3）与 STAT3 的 Chronos–NetITH Spearman ρ；按 JUN 依赖（中位划分）分层，比较 NetITH–ln(IC50) 关联方向与强度。
- 判定：仅作为观察性旁证报告，不宣称扰动因果。

## F. 执行与记录
- 随机种子：42。所有输出写入 `results/P01_supplement/`，脚本保留在 `scripts/P01_supplement/`，完成后同步更新 SI（新增 SI-N20–N23 或对应编号）与主文必要引述。

## G. Replogle Perturb-seq screen (addendum, pre-specified 2026-11-28)
- Data: scPerturb-processed ReplogleWeissman2022 K562 essential h5ad (Harvard Dataverse file 10134031; 310,385 cells x 8,563 genes; CRISPR).
- The essential library does not target JUN/FOS/ATF3; therefore the pre-specified test is a screen: for every targeted gene with >=30 cells, compare NetITH_cell (focused-set construction, z across all cells, clip +/-3, negative-eigenvalue clipping) between that gene's cells and non-targeting controls.
- Primary readout: distribution of pooled-SD d across all targeted genes; number of genes FDR<0.05; the hypothesis being tested is the manuscript's GRN-ablation prediction that no single gene moves NetITH materially.
- Secondary: correlation of JUN expression with NetITH across cells; NetITH difference for STAT5A-targeted cells (the only AP-1-adjacent target in the library).

## H. Replogle K562 genome-wide CRISPRi (addendum, pre-specified 2026-11-29)
- Data: ReplogleWeissman2022 K562 gwps mirror, HuggingFace pvd232/k562-gwps-raw, shards 0-1 (100,000 cells, long format; gene_token_id/gene_expression/gene_target/cell_barcode).
- Construction: NetITH_cell on the 239-gene focused set (genes present in the 9,866-token vocabulary); per-cell |z|·|z'|, z across all cells clipped +/-3, symmetric Laplacian, negative-eigenvalue clipping.
- Primary test: for each AP-1-family target with >=30 cells (JUN, FOS, FOSL1, ATF3, STAT3, JUNB, JUND, FOSB), NetITH_cell versus non-targeting controls; Mann-Whitney p and pooled-SD d; BH FDR across the 8 targets.
- Secondary: knockdown-efficacy check, JUN expression in JUN-targeted versus control cells (one-sided MW).

## I. Official bulk-file cross-validation of AP-1 CRISPRi (addendum, executed 2026-12-06)
- Data: official figshare bulk pseudobulk `K562_gwps_normalized_bulk_01.h5ad`
  (figshare 20029387 file 35773217; figshare direct blocked from this host,
  obtained via Zenodo record 14237197 `source_data.zip` Range-extraction;
  CRC32 0x50b55c72 verified against the zip central directory).
- Status: post-hoc corroboration (not pre-specified before 2026-12-06);
  replicates the pre-specified addendum H test at guide-pseudobulk resolution.
- Construction: identical NetITH formula; 54/239 focused genes present in the
  bulk vocabulary (8,248 genes), 104 CollecTRI edges; z per gene across all
  11,258 guide rows, clipped +/-3, negative-eigenvalue clipping.
- Primary: 10 AP-1-family guides (JUN 1, FOS 2, FOSB 2, FOSL1 1, FOSL2 1,
  JUNB 1, JUND 1, ATF3 1, STAT3 1; FOSL2 added to the mirror list) versus the
  585 non-targeting control rows present in the file: pooled-SD d, bootstrap
  95% CI (2,000 resamples), Mann-Whitney p.
- Secondary: per-target d; knockdown-efficacy readout (obs.fold_expr);
  genome-wide calibration of bulk NetITH versus fold_expr across all gene
  guides (Spearman), including the effective-KD subset (fold_expr<0.5).
- Outputs: scripts/P01_supplement/run_gwps_bulk_crossval.py,
  results/P01_supplement/k562_gwps_bulk_netith_crossval.csv,
  k562_gwps_bulk_netith_crossval_summary.json,
  k562_gwps_bulk_kd_calibration.json,
  k562_gwps_normalized_bulk_01.h5ad (+ .PROVENANCE.md).
