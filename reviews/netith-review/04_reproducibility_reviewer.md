# 第四评审人报告：可重复性与投稿就绪度评审（Reproducibility & Readiness Reviewer）

**稿件**: Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state（作者：Tao Zhu；目标期刊：*Nature Computational Science*, Article）
**评审人**: 可重复性与投稿就绪度评审人
**评审日期**: 2026-08-23（基于 review_packet.md v2026-08-23 快照、MANUSCRIPT_DRAFT.md v5.7、DATA_PACKAGE_MANIFEST.md、REVISION_CHECKLIST.md D-01…D-54、DATA_VERSION_NOTES.md、README.md、code/R/README.md、REPRODUCIBILITY_REPORT.md、REPORTING_SUMMARY.md、ENVIRONMENT.txt、master_results.yaml、GITHUB_README.md、docs/PRESUBMISSION_ENQUIRY.md）

---

## 1. 一句话总结（投稿就绪度评分：**70 / 100**）

科学内容与复现验证的“底子”异常扎实（真实全量重跑、R/Python 双实现交叉验证 ρ=0.999999、22 项一致性检查、详尽审计线索），但**投稿就绪度目前不达 NCS 提交门槛**：Data/Code Availability 声称的 GitHub 仓库与 Zenodo DOI 尚未落地、EDFig7 存在“数据不可用”占位面板、作者自建的 master_results.yaml/规范 CSV/REPRODUCIBILITY_REPORT 中关键数字（药物 FDR 247 vs 276）与稿件互相矛盾、Fig1C 图注样本量错误、稿件缺失 Author Contributions/Competing Interests/Funding 声明——以上均为可在一周内修复的确定性事项，非科学性问题。

---

## 2. 主要优点

1. **双实现交叉验证是罕见的强复现证据**：R 全量重构与 Python 流水线在核心数字上逐位一致——NetITH ρ=0.999999、药物关联 ρ=0.999993（286 药、BH-FDR=276）、TCGA 中位数 2.9619（code/R/02_netith_core.R、03_gdsc_drug_sensitivity.R、04_tcga_validation.R；D-53）。这比单一实现的“能跑通”高一个量级。
2. **真实全量重跑验证**：REPRODUCIBILITY_REPORT.md 记录 24 项关键数字逐位复现、18 项旧孤儿数字修正（如 CRISPR 3,456/14→18,435/109、伪时间 ρ=+0.237→−0.015、IMvigor OR 更新等），且修正链（D-40）同步了主文/SI/图注/表格/封面信。作者诚实保留 `results_backup_rerun_20260817/` 备份。
3. **严重数学 bug 已被发现并闭环**：D-19 记录的有向邻接未对称化即 eigvalsh（静默取下三角）问题——导致此前全部 bulk/单细胞数字失效——已通过 A=A+Aᵀ 补丁 + `test_index_invariance.py` 回归测试修复并全量重算（v5.7）。这种自曝并修复的审计文化值得肯定。
4. **数据溯源基本完整**：GDSC2/TCGA（Xena + MC3 syn7824274）/DepMap 26Q1（含 SHA-256 e610a4ce…5b89e）/DrugComb v1.4（Zenodo DOI）/GSE25066/GSE131907/IMvigor210/CELLxGENE collection 61e422dd（dataset 134d34af）均有来源与版本；CollecTRI 快照入库并注明 982/1,186 TF 的版本差异（Data Provenance, Methods）。
5. **可执行的一致性检查器真实可用**：我实际运行了 `scripts/08_tests/verify_consistency.py`，22 项全部 PASS（exit 0），且覆盖 master_results 可复现、正文/SI/封面数字 needle、图注 n 与源数据行数、manifest 文件存在性。
6. **图表工业化达标**：17 图全部 R/ggplot2 重构，180 mm 直出、字号≥7pt、300 dpi PNG、64 单 panel 导出（`code/R/verify_r_figures.py` 17/17 通过；`results/figures/r/panels/` 128 文件）。
7. **投稿配套基本齐全**：Reporting Summary 要点草稿（875 词）、presubmission enquiry（170 词聚焦版）、AI 使用披露（AI_use_disclosure.md）、cover letter（含 5 位建议审稿人 + 回避声明）、投稿包（figures 34 / tables 44 / source_data 31 / MANUSCRIPT+SI+cover 三件套 docx/tex/pdf）。

---

## 3. 重大关切（问题 → 证据 → 建议）

### M-1. Data/Code Availability 声称的对外资源均未落地，且 Code Availability 目前含事实性失实陈述
- **问题**：稿件 Code Availability 声称代码在“public GitHub repository (github.com/tjogzt/netith, tagged release v5.7)”；Data Availability 声称处理后矩阵“will be deposited on Zenodo with a DOI at submission”；GITHUB_README 还承诺 Code Ocean capsule。三者现状均为“未创建/未推送”（review_packet §6 明确写“repo ready, not yet pushed”；DATA_PACKAGE_MANIFEST §6 勾选状态显示 GitHub 已 [x] 但 Zenodo 仍 [ ]）。
- **证据**：`results/submission/GITHUB_README.md` 第 12 行“Code Ocean capsule: to be created at submission (capsule link placeholder)”；SI 第 241 行“Zenodo DOI placeholder”；稿件 Code Availability 段“will be provided to editors and reviewers during review”的自洽表述与“public GitHub repository”的确定性表述并存。
- **建议**：投稿前二选一：① 立即创建并推送 GitHub 仓库（含 code/R/ 与 renv.lock/DESCRIPTION）＋完成 Zenodo 沉积取得 DOI＋创建 Code Ocean capsule，删除稿件中所有“placeholder/at submission”字样；② 若推送受限，将 Code Availability 改写为“will be made available upon publication; a reviewer-accessible private archive is provided during review”，并明确 Data Availability 中“Supplementary Data 将在接收时以 DOI 提供”。**评审期间必须有可验证的私有归档（代码 + 处理后数据 + 输出 checksum），这是 NCS 审稿流程的硬要求。**

### M-2. 自建“数字溯源系统”内部矛盾：规范 CSV 的 fdr 列、master_results.yaml、REPRODUCIBILITY_REPORT 均为 247，而稿件为 276
- **问题**：这是本课题最核心的自洽性卖点（“每个数字可溯源”）的失效点。稿件全链（摘要/Results/Fig2B/Fig3G/Discussion 表2）为 **276/286 FDR<0.05**；但规范文件 `results/gdsc/gdsc_drug_netith_correlations.csv` 的 `fdr` 列只有 **247** 个 <0.05，master_results.yaml `drugs_fdr: 247`，REPRODUCIBILITY_REPORT 第 12 行“247 FDR”。
- **证据**：我直接重算——对该 CSV 的 `p_spearman` 与 `p_mannwhitney` 分别做 Benjamini–Hochberg，均得 **276**（与稿件/R 实现一致）；说明 CSV 的 `fdr` 列本身是旧口径残留（D-43 记载的“p×N 误标”），而 verify_consistency.py 的 manual 映射只抽查了 `drugs_n`、未抽查 `drugs_fdr`，所以“22 项全过”对这一矛盾是盲的。
- **建议**：① 重新生成规范 CSV 的 `fdr` 列（或新增 `fdr_bh` 规范列并注明旧列弃用）；② master_results.yaml `drugs_fdr` 改为 276（并修正其提取逻辑，使其从 BH 重算而非读旧列）；③ REPRODUCIBILITY_REPORT 第 12 行同步；④ verify_consistency.py 增加第 23 项检查（drugs_fdr 从源文件 BH 重算并与 master/稿件 needle 比对），防止再次漂移。

### M-3. EDFig7 含“数据不可用”占位面板（Panel B），是已提交图表中的实际占位符
- **问题**：Extended Data Fig. 7 的 Panel B 不是数据图，而是占位文字“TCGA EMT (ssGSEA data unavailable)”；稿件 ED 图例 (B) 也如实写着“Hallmark EMT (ssGSEA) vs. NetITH (TCGA; ssGSEA scores unavailable in the current data release)”。NCS 投稿图中不允许存在无数据占位面板。
- **证据**：`code/R/figures/figED7_emt_stemness.R` 第 116–123 行：Panel B 用 `annotate("text", …, label = "TCGA EMT\n(ssGSEA data unavailable)")` 渲染占位；第 252–253 行输出“EMT (TCGA): unavailable (ssGSEA; cached n=…)” 。D-51/D-53 曾记录 EDFig7 依赖数据盘挂载与图注修正，但占位面板本身仍在。
- **建议**：三选一（按推荐序）：① **删去 Panel B 并重排面板**（A/C/D/E → A–D），同时删去图例 (B) 与主文对应句（EMT 的 GDSC 结果 Panel A 保留即可支撑“非可塑性通路”结论）；② 用公开 Hallmark EMT 基因集 + ssGSEA 在现有 Xena 矩阵上实际补算 TCGA EMT（数据均为公开数据，实现成本低）；③ 将 TCGA EMT 明确降为 Limitations 叙述。无论哪种，图、图例、主文、SI-N15 四处在终稿中必须一致。

### M-4. Fig1C 图注样本量与规范数据不符（9,710/744 vs 9,702/737）
- **问题**：Fig1C 图注写“TCGA tumour (n=9,710 primary tumours) vs. matched-normal (n=744)”；而规范文件 `results/tcga/tcga_netith.csv`（11,069 行）实为 9,702 个 -01 样本、737 个 -11 样本、630 个其他；Methods Data Provenance 也写 9,702/737。图注与规范文件/正文互相矛盾。
- **证据**：我直接统计 `results/tcga/tcga_netith.csv` 的 sample barcode 后缀：-01=9,702、-11=737、其他=630（合计 11,069）。verify_consistency.py 只抽查了 Fig2B/Fig2C/FigS12A/FigS12C，未抽查 Fig1C。
- **建议**：图注改为 9,702/737（或按实际图内分组口径核对后统一），重生成 Fig1 并加一条图注-n 检查。

### M-5. DATA_VERSION_NOTES.md 是“反版本混乱”的规范文档，但其自身已过期并与稿件矛盾
- **问题**：该文件（2026-08-14）是为避免并存版本误导而建，但其记录的“规范”数字全部停留在 eigvalsh 修复（D-19, v5.7）与 D-40 全量重跑之前：药物 FDR 写 118（现 276）、IMvigor OR=0.91/p=0.52（现 0.88/p=0.36）、meta RE HR=0.886（现 0.827）、GSE25066 OR=1.28/三分位 12.7/18.6/24.5（现 1.27/14.7/17.6/23.5）、CRISPR 规范文件指向 `perturbation/crispr_essentiality.csv`（3,456 基因/14 FDR，已被 18,435/109 取代并弃用）。DATA_PACKAGE_MANIFEST 第 48 行还引用“D-7”作为弃用依据，而 D-7 正是此过期文档。
- **证据**：DATA_VERSION_NOTES §1–§2 与 master_results.yaml（v5.7-2026-08-16）/稿件数值逐项比对（见上）。
- **建议**：按 master_results.yaml/稿件 v5.7 重新生成 DATA_VERSION_NOTES（或并入 submission 包内的版本说明），将“规范 vs 废弃”表逐项刷新，并在表头标注“版本：v5.7-2026-08-17（对齐全量重跑）”；此后每次数字变更同步更新该文档。

### M-6. 关键参数透明度缺口：随机种子在稿件中零披露，且双实现种子不一致（Python 42 vs R 49）
- **问题**：稿件 Methods/Data Provenance 未出现任何“random seed”字样；而实际代码中 Python 主流为 SEED=42（`run_netith_threshold.py`、`run_tf_subset_50pct.py`、`run_crossplatform_calibration.py` 等 6+ 脚本均 `SEED = 42`，部分硬编码 42，`run_drugcomb_cellline_validation.py` 用 seed=7），R 重构全局 `SEED <- 49L`（`code/R/00_global_config.R` 第 29 行）。README/ENVIRONMENT.txt 只记 42 且只举“e.g.”三个脚本名。
- **证据**：`grep -rn "seed" results/MANUSCRIPT_DRAFT.md` 返回 0 命中；grep 脚本种子（见上）。
- **建议**：Methods “Statistical Analysis” 或 Data Provenance 增加一句种子声明（例：“Random seeds: 42 (Python pipeline), 49 (R re-implementation); DrugComb cell-line permutation seed 7; Xenium 30,000-cell subsample seed-fixed”），并将 ENVIRONMENT.txt 的种子记录补全为逐脚本清单；同时把 42/49 差异在 README 中统一说明（R 版仅影响绘图布局/子采样等非核心数字，核心熵计算为确定性运算，故 0.999999 一致性不受影响——建议在 README 明示此点以免审稿人质疑）。

### M-7. 稿件缺失 Author Contributions / Competing Interests / Funding-Acknowledgements 声明
- **问题**：NCS Article 投稿要求作者贡献、利益冲突、资助/致谢等声明；当前主文（我通读全文）无任何上述小节；COI 仅存在于 cover letter（“no conflicts of interest”），稿件本身没有；REVISION_CHECKLIST C-3/C-4/C-5 状态均为“待作者信息”。
- **证据**：`grep -n -i "competing\|author contribution\|funding\|acknowledg" results/MANUSCRIPT_DRAFT.md` 返回 0 命中；REVISION_CHECKLIST C-3~C-5 未勾选；REPORTING_SUMMARY 页脚注明“作者需按投稿系统表单终稿”。
- **建议**：投稿前补齐 CRediT 式 Author Contributions、Competing Interests（含 cover letter 中已声明的建议审稿人无合作/无共享资助关系）、Funding/Acknowledgements（基金号）；单作者稿件贡献声明较简单，约 0.5 天。

### M-8. “empirical p=0.000” 无数据来源支撑，且与 master_results.yaml 的 0.06 矛盾
- **问题**：正文 Construct Controls 写“50 rewired networks … (empirical p=0.000, z=3.45, p=5.7×10⁻⁴)”；master_results.yaml 的 `null_empirical_p_median: 0.06`（label: “empirical p (real n_pos vs null)”）。即使按“真实 median 0.232 > 全部 50 个 null median（范围 0.049–0.199）”的口径，经验 p 最小也只能是 1/51≈0.02，不可能是 0.000。
- **证据**：master_results.yaml `null_empirical_p_median: 0.06` 与 `null_real_median_rho: 0.2318`、`null_median_rho_mean: 0.130`、`null_median_rho_sd: 0.0295`；稿件“empirical p=0.000”。
- **建议**：与作者确认口径——若为 median-ρ 经验 p 则报 1/51≈0.02（并注明 50 次重连全被真实网络超越）；若为 n_pos 经验 p 则报 0.06 或如实改写为“empirical p<0.06”；z 检验 p=5.7×10⁻⁴ 保留为主统计量。任何情形都不应保留“0.000”。

### M-9. GSE25066 的 NetITH 构造描述自相矛盾（“exactly as for TCGA (top-300 variable genes; 62 edges)”）
- **问题**：Methods 写“NetITH was computed exactly as for TCGA (top-300 variable CollecTRI genes; 62 CollecTRI edges)”；但 TCGA/GDSC 主口径是 239-gene 聚焦集（613–658 边）。“exactly as for TCGA”与括号内完全不同的构造（300 基因/62 边）直接冲突——读者无法判断 GSE25066 用的是哪个网络。
- **证据**：MANUSCRIPT_DRAFT.md “Within-system neoadjuvant chemotherapy validation (GSE25066)” 段；对比 “NetITH Computation” 段 239 基因/613 边口径。
- **建议**：改写为独立构造声明，如“GSE25066 采用与 TCGA 相同管线但在 Affymetrix HG-U133A 可覆盖的 CollecTRI 基因上重算（top-300 高变基因 → 62 条可测边）；该跨平台构造差异属已声明的限制（SI-D2），不支持跨平台系数直接比较”。

### M-10. 部分数据来源的可获取路径不够精确
- **问题**：① 10x Visium/Xenium 仅写“public sections”，无数据集标识（10x Genomics datasets 页面的具体条目/ID）；② IMvigor210 仅写“NCT02108652 companion data”，未给出实际获取路径（如 IMvigor210CoreBiologies 数据包/companion 链接）；③ Data Sources 写 TCGA“TOIL RSEM TPM, 10,535 samples”，而 Data Provenance 写 NetITH 计算于“EB++AdjustPANCAN, 11,069 samples”——两种矩阵并存，正文未明确哪个是 NetITH 的输入。
- **证据**：MANUSCRIPT_DRAFT.md Data Sources 与 Data Provenance 段原文；README.md 数据表。
- **建议**：为每个外部数据集给出最小精确标识（dataset ID/URL/包名）；TCGA 段统一为单一规范矩阵表述（NetITH 输入 = EB++AdjustPANCAN 11,069；TOIL 10,535 如仍被引用需说明用途），并在 Data Provenance 注明下载日期与文件校验和。

---

## 4. 次要关切

1. **脚本计数文档不一致**：README（59 管线脚本）与 DATA_PACKAGE_MANIFEST §5（“82 scripts”）、§1（“92 main pipeline scripts”）、REVISION_CHECKLIST C-1（“82 模块”）互相矛盾；D-47 的最终口径是 59。建议以 59 为规范并统一所有文档（0.5 h）。
2. **R 环境未固定版本**：code/R/README 只列“R ≥ 4.3、ggplot2、dplyr、data.table、patchwork、survival、scales、jsonlite”，无 renv.lock/DESCRIPTION；而稿件全部图表由 R 生成——R 环境不固定意味着“图可复现”打折。建议在仓库中加 renv.lock（0.5–1 天）。
3. **GITHUB_README 的 Code Map 完全未提及 code/R/**：即便本地 git 已跟踪 R 代码（`git ls-files code/R` 有 5+ 文件），仓库 README 只列 Python 脚本；审稿人会以为图由 Python 生成。建议在 Code Map 增加“R re-implementation (figures & core cross-check)”行。
4. **REPRODUCIBILITY_REPORT 遗留旧术语**：第 12 行“247 FDR”（见 M-2）；第 26 行 Xenium 行内嵌的“p=2e-95”与“ρ=−0.0909 (p=7.2e-29)”两个 p 值并存易混淆（应注明前者为梯度检验、后者为逐点检验）。
5. **ENVIRONMENT.txt 写“DepMap 26Q1 (CERES)”**：D-31 已全链 CERES→Chronos，此处仍残留旧词（0.5 h）。
6. **Fig1C 之外的图注核对盲区**：verify_consistency.py 只抽 4 幅图的 n；建议把全部 17 图图注 n 与源数据行数做成表（0.5 天）。
7. **主文“Single-Cell and Spatial Resolution”段首句措辞**：“In 900 GSE131907 epithelial cells (lung adenocarcinoma; 6,834 cells after QC, from 58 samples of 44 patients)”——“900 epithelial cells”与“6,834 cells after QC”的关系未说明（900 是否为上皮细胞子集？），易读性差（1 h 改写）。
8. **标题长度 131 字符（含空格）**：NCS 对 Article 标题通常有字符上限（作者自检清单也列了“title ≈110 characters”待核）；当前标题无副标题且偏长。需以期刊官网为准并考虑压缩（0.5 h）。
9. **ED display item 计数口径**：当前为 10 幅 ED 图 + 2 个 ED 表（ED Table 1 构造变体、ED Table 2 IMvigor）。若 NCS 的“Extended Data 展示项”限额将表与图合计（≤10），则超限；若图/表分开限额则合规。**需以期刊官网为准**，投稿前核实并在 cover letter 中按官方口径陈述。
10. **数据版本注记的“下载日期 2026-07-27”**：Data Provenance 写“all downloaded 2026-07-27”；ENVIRONMENT.txt 生成于 2026-08-16、DepMap SHA 审计于 2026-08-17——需确认各数据集实际下载日期与重跑所用日期一致，避免审稿人质疑时间线。
11. **建议审稿人邮箱未核实**（review_packet §6 “reviewer email verification” pending；C-8 已写入 5 位姓名但邮箱待核）——投稿系统要求有效邮箱，需逐一确认（0.5 天）。
12. **Reporting Summary 为“要点草稿”**：需按 NCS 投稿系统表单逐字段终稿（含 Xenium 30,000-cell seed-fixed 子采样、双盲评审模式下作者信息处理方式），0.5 天。

---

## 5. 投稿前必须完成的清单（Must-fix，按优先级；工作量含作者时间）

| # | 事项 | 依据 | 优先级 | 估计工作量 |
|---|---|---|---|---|
| MF-1 | GitHub 仓库创建并推送（含 code/R/ + renv.lock + GITHUB_README 增补 R 段）；Zenodo 沉积 26 表 + NetITH 矩阵 + 12 图 PDF 并取得 DOI；Code Ocean capsule 创建或明示推迟；替换稿件/SI 中所有“placeholder/at submission”字样 | M-1 | P0-阻塞 | 1–1.5 天 |
| MF-2 | EDFig7 Panel B 占位面板：删除并重排（推荐）或补算 TCGA EMT ssGSEA；同步图、图例、主文、SI | M-3 | P0-阻塞 | 0.5–1 天 |
| MF-3 | 修复药物 FDR 数字链：规范 CSV `fdr` 列重算（276）、master_results.yaml `drugs_fdr=276`、REPRODUCIBILITY_REPORT 同步、verify_consistency.py 增补 drugs_fdr 检查 | M-2 | P0-阻塞 | 0.5 天 |
| MF-4 | Fig1C 图注 n 修正为 9,702/737（与规范 CSV/Data Provenance 一致）并重生成 Fig1 | M-4 | P0 | 0.5–1 天（含图重生成） |
| MF-5 | DATA_VERSION_NOTES.md 按 v5.7/master_results.yaml 全量刷新并标注版本日期 | M-5 | P0 | 0.5 天 |
| MF-6 | 稿件补齐 Author Contributions（CRediT）、Competing Interests、Funding/Acknowledgements；Reporting Summary 按投稿系统表单终稿；审稿人邮箱逐一核实 | M-7 | P0 | 0.5–1 天 |
| MF-7 | Methods 增加随机种子声明（42/49/7 及 Xenium 子采样 seed）；ENVIRONMENT.txt 种子清单补全 | M-6 | P1 | 0.5 h |
| MF-8 | “empirical p=0.000” 与 master_results.yaml(0.06)/1/51 口径对齐并改写 | M-8 | P1 | 2–4 h（含必要重跑） |
| MF-9 | GSE25066 Methods 构造描述改写为独立口径声明（300 基因/62 边），消除“exactly as for TCGA”矛盾 | M-9 | P1 | 1 h |
| MF-10 | 外部数据精确标识：10x 数据集 ID、IMvigor210 获取路径、TCGA 输入矩阵统一为 EB++AdjustPANCAN 单一口径 | M-10 | P1 | 0.5 天 |
| MF-11 | 次要项打包处理：脚本计数 59 统一、R 环境 renv.lock、ENVIRONMENT CERES→Chronos、图注-n 全量核对、标题长度与 ED 项计数按官网核实、“900 epithelial cells”改写 | 次要关切 1–9 | P2 | 0.5–1 天 |

**合计**：P0 约 3.5–4.5 个工作日，P0+P1 约 5–6 个工作日，即可达到可提交（presubmission enquiry 可先行）。

---

## 6. 置信度

- **高（~0.9）**：M-2（FDR 247/276，我亲自重算 BH 得 276）、M-4（Fig1C n，我亲自统计 CSV）、M-6（种子 42/49，grep 实证）、M-3（EDFig7 占位面板，源码实证）、M-7（声明缺失，全文 grep 实证）、22 项检查实测通过、标题 131 字符、TCGA 9,702/737。
- **中高（~0.7）**：M-5（DATA_VERSION_NOTES 过期判断基于逐项比对，但个别口径（如“118 FDR”）可能来自不同过滤定义的并存版本，建议作者复核）；M-8（“empirical p=0.000” 无来源为事实，但正确口径需作者确认）。
- **中（~0.6）**：NCS 格式细节（标题字符上限、ED 表是否计入 10 项限额、参考文献 ≤50 的官方表述）——**以 nature.com/natcomputsci 官网作者须知为准**，本报告未将其作为阻塞项。

---

## 7. 初步建议（针对“投稿就绪度”）

**minor_revision（投稿就绪度视角）**——科学内容与复现证据已达到可投稿的实质标准，但**当前状态不宜直接提交**：MF-1~MF-6 六项 P0 事项（约 3.5–4.5 个工作日）完成后即可投递；建议顺序为“先发 presubmission enquiry（材料已就绪，docs/PRESUBMISSION_ENQUIRY.md 170 词版）→ 同步完成 MF-1~MF-6 → 正式提交”。不构成 major_revision 或 reject：所有阻塞项均为行政/文档性、非方法学缺陷。

---

## 8. 给作者的就绪度问题清单（需逐条书面回答）

1. GitHub 仓库（github.com/tjogzt/netith）与 Zenodo DOI 的确切上线日期？Code Ocean capsule 是否承诺创建（NCS 官方政策对此的具体措辞）？
2. 稿件 Code Availability 中“public GitHub repository (tagged release v5.7)”的表述在仓库未推送期间是否违反你方对 NCS 政策（“custom code central to the conclusions must be available to reviewers”）的理解？私有归档的具体形式（tarball？链接？）与内容（代码+数据+checksum）？
3. 276 vs 247（规范 CSV fdr 列）的确切来源：`fdr` 列是哪个历史口径的残留？为何 D-43/D-44 修正稿件时未同步 master_results.yaml 与 REPRODUCIBILITY_REPORT？
4. EDFig7 Panel B：选择删除重排、补算 ssGSEA、还是降为 Limitations？“ssGSEA scores unavailable”的原因（Hallmark EMT 基因集与 Xena 表达矩阵均为公开数据，不可用性具体指什么）？
5. Fig1C 图注 9,710/744 的来源（规范 CSV 为 9,702/737）？
6. 随机种子策略：42 与 49 的差异是否有意为之？稿件是否需要披露？Xenium 30,000-cell 子采样的种子值是什么？
7. “empirical p=0.000” 的口径与正确值（1/51≈0.02？0.06？）？
8. GSE25066 的 NetITH 构造（top-300 基因/62 边）与 239 基因聚焦集的关系，跨平台可比性声明是否需要强化？
9. TCGA 输入矩阵的单一规范口径（EB++AdjustPANCAN 11,069 vs TOIL 10,535）？
10. Author Contributions / Funding / Acknowledgements / Competing Interests 的最终文本与基金号？
11. 标题 131 字符与 ED 展示项（10 图+2 表）计数是否已对照 NCS 官网核实？
12. DATA_VERSION_NOTES 是否计划纳入投稿包并标注版本日期？

---

## 9. 与 NCS 格式要求的逐项符合性表格

> 注：NCS 官方要求以 nature.com/natcomputsci 作者须知为准；本表基线采用作者自审（D-15/D-45）与常见 Nature Article 格式。标注“⚠️需核实”者请投稿前对照官网。

| 项目 | NCS Article 要求（作者自审基线） | 当前状态 | 符合性 |
|---|---|---|---|
| 主文本字数（不含摘要/Methods/参考文献/图注） | ≤3,500 词 | 3,349 词（review_packet；我实测 Results+Discussion≈2,855 + Introduction≈494） | ✅ 符合 |
| 摘要 | ≤150 词 | 143 词（实测 wc -w=143） | ✅ 符合 |
| 主文 display items | ≤6（图+表合计） | 4 主图 + 0 主表 = 4 | ✅ 符合 |
| Extended Data 展示项 | ≤10（图/表计数口径 ⚠️需核实） | 10 ED 图 + 2 ED 表（ED Table 1 构造变体、ED Table 2 IMvigor）＝12；若表计入限额则超限 | ⚠️ 需核实/可能超限 |
| Supplementary figures | 无硬性限额 | 3 SI 图（S1 空间/S2 样本流/S3 TF 子集） | ✅ 符合 |
| Supplementary tables | 无硬性限额 | 26 表（S1–S26；44 个数据文件） | ✅ 符合 |
| Supplementary Notes/Methods | 无硬性限额 | SI-N1–N19、SI-M1–M2、SI-D1–D3 | ✅ 符合 |
| 参考文献 | ≤50（⚠️需核实官方表述） | 恰好 50 条（1–47 正文、48–50 SI-only，D-38 全链闭环） | ✅ 符合（触顶） |
| 标题 | 字符上限（约 ≤100–110，⚠️需核实） | 131 字符（含空格），无副标题 | ⚠️ 可能超限 |
| 图分辨率/版式 | 矢量 PDF、≥300 dpi、≥7 pt、≤183 mm | 17/17 通过（verify_r_figures.py；180 mm 直出） | ✅ 符合 |
| Data Availability | 主数据 accession 齐全、处理后数据以 DOI 提供 | 主数据齐全（GDSC/TCGA+syn7824274/DepMap 26Q1+SHA/DrugComb DOI/GEO×2/IMvigor/CELLxGENE）；Zenodo DOI 未落地；10x 数据集标识不精确 | ⚠️ DOI 缺失（MF-1/MF-10） |
| Code Availability | 核心结论代码须可审阅/公开 | 声称 public repo 但未推送；R 代码未入 Code Map；R 环境未固定 | ❌ 不符（MF-1） |
| Reporting Summary | 投稿系统随附 | 875 词要点草稿，待终稿 | ⚠️ 待终稿 |
| Competing Interests | 声明须在稿件中 | 仅 cover letter 有，主文无 | ❌ 缺失（MF-6） |
| Author Contributions | CRediT | 缺失 | ❌ 缺失（MF-6） |
| Funding / Acknowledgements | 基金号等 | 缺失 | ❌ 缺失（MF-6） |
| 伦理声明 | 人类数据研究须声明 | Methods “Ethics” 段（公开去标识数据二次分析、无新数据） | ✅ 符合（数据类研究） |
| AI 使用披露 | 按 Green/Amber 分级 | AI_use_disclosure.md 存在 | ✅ 符合 |
| Presubmission enquiry | 建议先询 | 170 词版就绪（docs/PRESUBMISSION_ENQUIRY.md） | ✅ 符合 |
| 随机种子/参数披露 | 关键参数须披露 | clip [−3,3]、BH-FDR、DL 随机效应+H-K、penalizer、LASSO 5-fold、RF 500 树等均已披露；**种子零披露** | ⚠️ 缺口（MF-7） |
| Cover letter | 就绪 | 更新版（444 词、含建议审稿人+回避声明） | ✅ 符合（邮箱待核） |

---

## 10. 附：本次评审实际执行的验证动作（可复核）

- 运行 `scripts/08_tests/verify_consistency.py`：22 项全部 PASS（exit 0）。
- 重算 `results/gdsc/gdsc_drug_netith_correlations.csv` 的 BH-FDR（p_spearman 与 p_mannwhitney 两口径）：均 276；旧 `fdr` 列 247 → 证实 M-2。
- 统计 `results/tcga/tcga_netith.csv` 样本构成：-01=9,702、-11=737、其他=630 → 证实 M-4。
- grep 种子：Python 主口径 42（含 seed=7 的 DrugComb 细胞系置换）、R 全局 49；稿件全文 0 处“seed” → 证实 M-6。
- grep 声明：稿件 0 处 Competing/Contributions/Funding/Acknowledgements → 证实 M-7。
- 读 EDFig7 R 脚本：Panel B 为占位文字 → 证实 M-3。
- 统计文件：git 跟踪 324 文件（含 code/R/）；scripts 主结构 59 个 .py（archive 61）；R 图脚本 17 个；submission 包 figures 34 / tables 44 / source_data 31。
