# DATA_VERSION_NOTES — 数据版本与口径说明（v5.7 · 2026-08-16）

本文件记录 NetITH 项目中**并存的多版本结果文件**及其口径，明确每项核心声明对应的**规范文件**（canonical source），
避免审稿人或复现者取到废弃版本产生误导。**当前版本：v5.7（2026-08-16）**；主数字与
`results/master_results.yaml`（v5.7-2026-08-16）一致，逐数字溯源见 `NUMBER_TRUTH_TABLE.csv`。
本文件自 2026-08-14 首版以来按 v5.7 数字全量重生成。

## 1. NetITH 主值文件（规范）

| 平台 | 规范文件 | 口径 |
|---|---|---|
| GDSC 细胞系 | `results/gdsc/gdsc_netith_cell_lines.csv`（1,013 系，中位数 5.70） | 聚焦 CollecTRI 基因集（239 基因），每样本边权 = w·\|z(TF)\|·\|z(target)\|（w ∈ {−1,+1} 带符号 CollecTRI 互作；负特征值截断至 0 后按迹归一）→ L=D−A → vN 熵；R 重实现（带符号 w）与 Python 一致 ρ=0.999999 |
| TCGA 肿瘤 | `results/tcga/tcga_netith.csv`（11,069 样本，中位数 2.96） | 同上（R 重实现一致） |
| 单细胞 | `results/scrnaseq_validation/patient_netith.csv`（113 例，d=+0.641） | 最终 QC 版（24,943 细胞）；早期 105 例/d=0.48 已废弃 |
| 空间 | `results/depmap/spatial_visium_netith.csv` / `spatial_xenium_netith.csv` | 真实 Visium/Xenium 数据；合成数据版仅早期探索，文稿不引用 |

## 2. 分析结果文件（规范 vs 并存）—— v5.7 数字

| 声明 | 规范文件（v5.7 数字） | 并存/废弃说明 |
|---|---|---|
| 药物敏感性（GDSC，286 药） | `results/gdsc/gdsc_drug_netith_correlations.csv`；**286/286 ρ>0，median ρ=0.232，276 FDR<0.05（raw BH）** | CSV 内 `fdr` 列为早期 Bonferroni（p×n）误标，247 已废弃；BH 重算 = 276（`scripts/01_core/run_gdsc_drug_sensitivity.py` 已改用 statsmodels fdr_bh，R 重实现一致 FDR=276） |
| PRISM 二次验证 | `results/control/prism_validation.json`：median ρ=0.002，0/1,482 FDR<0.05，487 匹配细胞系（name 级匹配 488，去重后 487） | 已入主文 Results（GDSC-assay-specific）与 Table 2 |
| 聚焦基因集 MAD 基线（新增） | `results/control/focused_mad_baseline.json`：median ρ=0.274，270/286 ρ>0，264 FDR<0.05；vs NetITH 0.232/286/276 | 同 239 基因集、同 286 药、逐药 n 完全一致；正文 Construct Controls 已引用（`results/control/focused_mad_baseline.md`） |
| CRISPR 差异必需性 | `results/depmap/depmap_differential_dependency.csv`（DepMap 26Q1 Chronos）：**18,435 基因测试，109 FDR<0.05**（最大效应 FERMT2 d=−0.64） | 早期 14/3,456（不同分层口径）与 NCKAP1L d=−1.56 已废弃（SI-N17 审计） |
| 虚拟扰动 | `results/depmap/perturbation/virtual_perturbation_genome_wide.csv`（17,201 基因；max \|Δ\|=0.23） | 早期仅 57 TF 版本已废弃 |
| IMvigor210 | `results/imvigor210/imvigor210_netith_results.csv`：响应 **OR=0.875/SD（p=0.36）**；OS **HR=1.138 [1.01–1.28]（p=0.036）**（单变量；文稿四舍五入 OR=0.88/HR=1.14） | v5.1 之前 OR=1.19 结果与数据不符，已废弃（v5.2 更正） |
| 26 癌 meta | `results/tcga/multicancer_meta_analysis.csv`：**RE HR=0.827 [0.651–1.051]（p=0.121，I²=60.0%）**；FE HR=0.852（p=0.023）；HK 95% CI 0.645–1.062；Egger p=0.898 | META_ANALYSIS_REPORT 中 Pan-Cancer HR=0.991 为早期版本，已废弃 |
| GSE25066 新辅助化疗 | `results/neoadjuvant/gse25066_summary.json`：**OR=1.271/SD [0.93–1.74]（p=0.131）**；MDACC OR=1.44（p=0.050）；**三分位 pCR 14.7/17.6/23.5%**；DRFS HR=1.17 [0.91–1.51]（p=0.23） | 与早期 12.7/18.6/24.5% 口径差异来自最终管线重算；以 v5.7 为准 |
| 空间梯度（核心-边缘） | `results/depmap/spatial_visium_radial_profile.csv`：BRCA 核心→边缘 ρ=+0.152（p=8.6×10⁻¹⁹）；Xenium 肿瘤上皮 ρ=−0.091（反转） | 合成数据版结论已被真实数据版取代 |
| 拓扑 null 模型 | `results/control/random_graph_null_summary.json`：真实 median ρ=0.232 vs null 0.130（z=3.45，双侧 p=5.7×10⁻⁴；50 次重连时经验 p=1/51≈0.02 为可达到最小值） | — |
| TF-activity 基线 | `results/control/tf_activity_baseline.json`：activity-variance 药物 median ρ=−0.098，7/286 ρ>0（与 NetITH 反向） | SI-N16 |
| 带符号边敏感性 | `results/control/signed_edge_sensitivity.json`：activation-only（删 99 条抑制边）median ρ=0.170，283/286，263 FDR<0.05，与全构造 ρ=0.841 | SI-N16（主构造现描述为带符号 w） |
| 增殖中介 | `results/control/mediation_bootstrap.json`：bootstrap 中位中介比例 14.8%（IQR 11.9–18.9%），274/286 药间接效应 CI 不含 0 | SI-N3（Sobel 286 药） |

## 3. 使用规则

1. 文稿中每个数字必须能溯源到本表"规范文件"列（逐数字溯源审计，见 `NUMBER_TRUTH_TABLE.csv` 与 COMPREHENSIVE_REVIEW v5.1 §五）。
2. 废弃文件**不删除**（保留复现历史），但在引用前先对照本表。
3. 新增分析时在 DATA_PACKAGE_MANIFEST.md 中登记来源脚本与口径。
4. 本表随版本变更全量重生成；表头版本与日期与 `master_results.yaml` 保持一致。

## 4. 版本变更记录（v5.7，2026-08-16 全量重生成）

- 药物 FDR 定义统一：raw BH = 276（原 CSV fdr 列 Bonferroni 247 已废弃；Python 管线与 R 重实现一致）。
- IMvigor210：OR=0.875/SD、OS HR=1.138 [1.01–1.28]（p=0.036），与主文/Discussion/Table 2 同步。
- GSE25066：OR=1.271、三分位 14.7/17.6/23.5%、DRFS HR=1.17（p=0.23），与主文同步。
- CRISPR：18,435/109（DepMap 26Q1）。
- 新增聚焦基因集 MAD 基线（`results/control/focused_mad_baseline.*`）。
- 定义层统一：正文/Online Methods/Extended Data Table 1 将构造描述为带符号 w（w ∈ {−1,+1}、负特征值截断、迹归一），与 GDSC 实现及 R 重实现一致；SI-N16 相应改写。

*生成: 2026-08-16 · v5.7 · 配套 master_results.yaml / NUMBER_TRUTH_TABLE.csv / COMPREHENSIVE_REVIEW_v5.1_2026.md*
