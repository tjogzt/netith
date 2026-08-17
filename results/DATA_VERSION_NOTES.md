# DATA_VERSION_NOTES — 数据版本与口径说明（2026-08-14）

本文件记录 NetITH 项目中**并存的多版本结果文件**及其口径，明确每项核心声明对应的**规范文件**（canonical source），
避免审稿人或复现者取到废弃版本产生误导。依据：COMPREHENSIVE_REVIEW_v5.1_2026.md 的 P0-7 修改意见。

## 1. NetITH 主值文件（规范）

| 平台 | 规范文件 | 口径 | 已废弃/并存文件 |
|---|---|---|---|
| GDSC 细胞系 | `results/gdsc/gdsc_netith_cell_lines.csv`（1,013 系） | 聚焦 CollecTRI 基因集（239 TF），每样本 \|z(TF)\|×\|z(target)\| 加权邻接 → L=D−A → vN 熵 | `results/depmap/netith_large_800.csv`（800-TF 版，1,013 系，仅用于规模稳健性） |
| TCGA 肿瘤 | `results/tcga/tcga_netith.csv`（11,069 样本） | 同上；`tcga_tri_modal_merged.csv`（8,384）为三模态子集 | — |
| 单细胞 | `results/scrnaseq_validation/patient_netith.csv`（113 例，d=+0.641） | 最终 QC 版 | 早期版本 105 例/d=0.48（FINAL_RESEARCH_REPORT 记载，已废弃） |
| 空间 | `results/depmap/spatial_visium_netith.csv` / `spatial_xenium_netith.csv` | 真实 Visium/Xenium 数据 | `spatial_synthetic_netith.csv`（合成数据，仅早期探索，文稿不引用） |

## 2. 分析结果文件（规范 vs 并存）

| 声明 | 规范文件 | 并存/废弃文件 |
|---|---|---|
| CRISPR 差异必需性 14/3,456 FDR<0.05 | `results/depmap/perturbation/crispr_essentiality.csv`（3,456 基因） | `results/depmap/depmap_differential_dependency.csv`（18,435 基因、不同分层口径、0 个 FDR<0.05——**已废弃，勿引用**） |
| 虚拟扰动 206/17,201（1.2%） | `results/depmap/perturbation/virtual_perturbation_genome_wide.csv` | `expr_perturbation_results.csv`（仅 57 TF，不同口径） |
| 药物敏感性 286/286 正相关、118 FDR<0.05 | `results/gdsc/gdsc_drug_netith_correlations.csv` | 早期版本报告 137/286、284/286（FINAL_RESEARCH_REPORT 记载，已废弃） |
| IMvigor210 | `results/imvigor210/imvigor210_netith_results.csv` | 文稿 v5.1 之前的 OR=1.19 结果（与数据不符，已由 v5.2 更正为 OR=0.91/p=0.52） |
| 26 癌 meta（RE HR=0.886） | `results/tcga/multicancer_meta_analysis.csv` | META_ANALYSIS_REPORT 中 Pan-Cancer HR=0.991 为早期版本，已废弃 |
| 空间梯度（核心-边缘） | `results/depmap/spatial_visium_radial_profile.csv` + 文稿 §9 | 合成数据版结论（核心最高）已被真实数据版（边缘最高）取代 |

## 3. 使用规则

1. 文稿中每个数字必须能溯源到本表"规范文件"列（逐数字溯源审计，见 COMPREHENSIVE_REVIEW v5.1 §五）。
2. 废弃文件**不删除**（保留复现历史），但在引用前先对照本表。
3. 新增分析时在 DATA_PACKAGE_MANIFEST.md 中登记来源脚本与口径。

*生成: 2026-08-14 · 配套 COMPREHENSIVE_REVIEW_v5.1_2026.md*


## 4. a1 共表达公式化补充分析（2026-08-14 新增）

| 文件 | 内容 |
|---|---|
| `results/scrnaseq_validation/coexpr_formulation_patients.csv` | 113 患者：netith_coexpr（共表达版，option a1）+ netith_e/mean_vn（现实现版）+ outcome/cancer |
| `results/scrnaseq_validation/coexpr_formulation_per_cancer.csv` | 跨癌种两种度量的 d 与 p |
| `results/scrnaseq_validation/coexpr_formulation_summary.json` | 汇总：ρ=0.299（p=0.0013）、现版 d=+0.743（p=0.0008）、共表达版 d=+0.224（p=0.373）、方向一致 4/5 |
| `scripts/run_coexpr_formulation_validation.py` | 复现脚本（细胞集与既有管线逐患者核对 0 差异） |

**口径说明**：共表达版边集 = 266 基因内全部 CollecTRI 边（695 条）；文稿 §7 的"511 边"来自原始管线（含边过滤，口径不同）。两版结论方向一致（高 NetITH → 更优预后），但共表达版信号弱且不显著——支持维持现实现版为主度量、共表达版为补充敏感性分析（详见 docs/OPTION_A_DECISION_MEMO.md）。


## 5. 同系统化疗队列验证（GSE25066，2026-08-15 新增）

| 文件 | 内容 |
|---|---|
| `data/external/gse25066/GSE25066_series_matrix.txt.gz` + `GPL96_full.txt` | GEO 原始数据（508 患者，新辅助化疗 + pCR/DRFS） |
| `results/neoadjuvant/gse25066_netith_pcr.csv` | 每患者 NetITH + pCR + ER/source/PAM50 等临床字段 |
| `results/neoadjuvant/gse25066_summary.json` | 汇总：OR=1.28/SD [0.95–1.73] p=0.11；MDACC OR=1.45 p=0.038；ISPY OR=0.79 p=0.49；三分位 pCR 12.7/18.6/24.5%；DRFS HR=1.00 p=0.98 |
| `scripts/run_neoadjuvant_validation.py` | 复现脚本（NetITH 口径 = TCGA 管线：top-300 高变 CollecTRI 基因，62 边） |

**口径说明**：NetITH 计算与 TCGA bulk 完全一致（top-300 可变 CollecTRI 基因、每样本 |z|·|z′| 加权拉普拉斯熵）；探针→符号用 GPL96 官方注释、多探针取均值。**结果方向**：高 NetITH → 更高 pCR（保护臂同向、与 GDSC 耐药臂相反），已写入文稿 §2/Methods/Table S26/Discussion/Limitations。

**图产物**：`results/figures/manuscript/FigS11_neoadjuvant_pcr.pdf/.png`（森林图 + 三分位 pCR 率 + 分布），生成脚本 `scripts/generate_figS11_neoadjuvant.py`（2026-08-15，真实数据）。
