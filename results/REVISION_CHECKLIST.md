# NetITH 稿件修改清单（可执行版）
## 依据：`PROJECT_EVALUATION_AND_JOURNAL_RECOMMENDATIONS.md` §7 修改意见 + §8 研究方向

**修改对象**: `results/MANUSCRIPT_DRAFT.md`（共 446 行，Draft v5.1）
**清单生成**: 2026-08-14 · 所有行号均已核实；所需数据文件均已确认存在
**优先级**: P0 = 投稿前必须完成（阻塞级）｜P1 = 投稿前强烈建议｜P2 = 可选提升项

> **执行状态（2026-08-14 更新）**: Part A 全部完成（P0-1~P0-8、P1-1~P1-4、P2-1~P2-3）；Part B 完成 Task B-1（化疗亚组分析，结果已写入 §2 与 Fig S10）；Task B-2~B-5 列为审稿后备选；Part C 完成 C-6/C-7/C-8 与 C-1/C-2 的清单准备（实际 GitHub/Zenodo 上传需通讯作者执行）。

---

# Part A —— 稿件文本修改（可直接执行的编辑）

## A-1. P0 级：必须完成的文本修改（共 8 项）

### P0-1 修复补充表格编号重复（L381–L384）
**问题**: Teschendorff 基准表与 NER 扰动搜索表均编号 Table S14；EMT/干性/DTP 表与 NER 增敏排序表均编号 Table S15。
**操作**: 将 L383–L388 的编号整体顺延 2 位，最终为 S1–S24 连续无重复：
- L381 `Table S14: Teschendorff signaling entropy vs. NetITH benchmark (n=507 cell lines)` → **保持不变**
- L382 `Table S15: EMT/stemness/DTP biological anchoring analysis` → **保持不变**
- L383 `Table S14: NER TF perturbation search` → **Table S16**
- L384 `Table S15: NER drug sensitization ranking` → **Table S17**
- L385 `Table S16: Multi-cancer meta-analysis` → **Table S18**
- L386 `Table S17: Cross-platform calibration statistics` → **Table S19**
- L387 `Table S18: DCA net benefit summary` → **Table S20**
- L388 `Table S19: IMvigor210 multivariable logistic regression` → **Table S21**
- L389–390（S20 IV 分析、S21 组合 TF 交互、S22 Phospho）→ **Table S22 / S23 / S24**
**验证**: `grep -c "Table S1[0-9]" MANUSCRIPT_DRAFT.md` 确认 S1–S24 各出现恰好一次；页脚 "24 tables (S1–S24)" 声明（L419）与之一致。

### P0-2 分配三处 "Supp Fig SX" 占位符（L108、L242、L252）
**问题**: 三处引用图号未定；现有图文件止于 FigS7。
**操作**:
- L108（Teschendorff 基准，§3 末段）: `(Spearman ρ=0.067, p=0.13; Supp Fig SX)` → **`(Supp Fig 8)`**
- L242（EMT/干性/DTP 段落，Discussion）: `(Fisher's exact test p=0.74, OR=0.80, top-10% |ρ| threshold)` 后句 `These null results, summarized in Supp Fig SX,` → **`Supp Fig 9`**；同段开头的 `(Spearman ρ=−0.042, p=0.18, n=1,013; Supp Fig SX)` → **`Supp Fig 9`**
- L252（Limitations (2)）: `(Spearman ρ=0.067, p=0.13; Supp Fig SX)` → **`Supp Fig 8`**
- 在 Supplementary Information 图列表中新增两条（插在 L417 Figure S7 之后）:
  - `- **Figure S8**: D7 — Teschendorff signaling entropy benchmark: (A) SR vs. NetITH scatter (n=507, ρ=0.067), (B) directional consistency comparison`
  - `- **Figure S9**: D8 — EMT/stemness/DTP biological anchoring: (A) EMT score vs. NetITH (n=1,013, ρ=−0.042), (B) mRNAsi vs. NetITH (n=9,547, ρ=−0.039), (C) EREG.EXPss vs. NetITH (ρ=−0.123), (D) DTP gene enrichment (Fisher p=0.74)`
**图文件处理**: 现有 PDF 已生成于 `results/gdsc/figures/teschendorff_vs_netith_benchmark.pdf` 与 `results/depmap/figures/emt_stemness_dtp_anchoring.pdf`（均已确认存在），将两份复制/重命名为 `results/figures/manuscript/FigS8_teschendorff_benchmark.pdf`、`FigS9_emt_stemness_dtp.pdf`；若版面允许，将 FigS9 拆为 4 面板（脚本 `analyze_emt_stemness_dtp.py` 已含绘图代码，仅需拆分面板）。
**验证**: `grep -n "Supp Fig SX" MANUSCRIPT_DRAFT.md` 返回空。

### P0-3 统一版本号（L11 vs L415、L426）
**操作**:
- L415 `*Version: 4.0 — Submission-ready...` → **`*Version: 5.0 — Submission-ready...`**
- L426 `- [x] Manuscript v4.0 (this file)` → **`- [x] Manuscript v5.0 (this file)`**
**验证**: `grep -in "4\.0" MANUSCRIPT_DRAFT.md` 仅剩合理的数值引用（如 DrugComb v1.4、TCGA MC3 v0.2.8）。

### P0-4 收紧摘要悖论表述（L21）
**问题**: 摘要报告 RE HR=0.886 及其 CI 未给 p 值；未披露方向一致率 14/26；"demonstrated across independent platforms" 与正文承认的跨平台构建局限存在张力。
**操作**: 将 L21 中括号内文字
`(TCGA; RE HR=0.886, 95% CI [0.740–1.060], I²=58.7%)`
替换为
`(TCGA; random-effects HR=0.886, 95% CI [0.740–1.060], p=0.187, I²=58.7%; fixed-effects HR=0.869, p=0.009; protective direction in 14/26 cancer types)`
并在 `*pan-drug resistance* in GDSC` 前插入跨平台限定语：`yet *pan-drug resistance* in GDSC` → `yet, across platforms, *pan-drug resistance* in GDSC`。
**验证**: 摘要中所有核心数值（0.886、0.869、14/26、0.187）与正文 §2 完全一致。

### P0-5 EMT/干性/DTP 阴性结果在正文落表（L242）
**操作**: 在 L242 段末（"...see Benchmarking below) is warranted." 之前）追加一句交叉引用:
`Full statistics are provided in Table S15 and Supp Fig 9.`
**数据**: `results/depmap/emt_stemness_results.csv` 已存在（emt_gdsc_rho=−0.042, mrnasi_rho=−0.039, ereg_rho=−0.123, dtp_fisher_p=0.736, dtp_odds_ratio=0.799），无需重跑。
**验证**: 正文 EMT ρ=−0.042、mRNAsi ρ=−0.039、EREG ρ=−0.123、DTP p=0.74 四个数值与 CSV 完全一致（已核对 ✓）。

### P0-6 修复过期章节编号引用（共 11 处 §3.x 旧编号）
**问题**: §3.8/§3.13/§3.15/§3.17/§3.22/§3.23/§3.28/§3.28b/§3.30/§3.31/§3.35 是研究阶段的模块编号，与当前 §1–§9 章节体系不对应。
**操作**（统一规则：替换为所在小节名或去掉编号）:
- L58 `(see §3.15)` → `(see Methods)`——并把"非归一化 vs 归一化 Laplacian 的动态范围对比（4–7 bits vs 近常数）"一句在 Methods 的 NetITH Computation 段补上数据来源（该对比数据在项目早期脚本中，如不可追溯则在 Methods 补一句方法描述即可）。
- L94 `Mutation independence (§3.8)` → `**Mutation independence.**`
- L96 `CRISPR essentiality null result (§3.13, §3.17, §3.30)` → `**CRISPR essentiality null result.**`
- L98/L100/L102 `(§3.30)` → 删除编号（这些小节在 §3 内部，直接引用上文小节名: `(see Virtual perturbation landscape above)` 等）
- L104 `(§3.28)` → `(see GRN ablation analysis below)`——注意该段本身就是 GRN ablation 段，改为 `(see below)`
- L112 `TF perturbation mediation chains (§3.28b)` → `**TF perturbation mediation chains.**`
- L114 `Perturbation-drug signature coherence (§3.31)` → `**Perturbation-drug signature coherence.**`
- L110 `Gene subset analysis (§3.35; see Methods)` → `Gene subset analysis (see Methods)`
- L137、L147 两处 `the GRN ablation experiment (§3.28)` → `the GRN ablation experiment (see §3, GRN ablation analysis)`
- L196 `Pseudotime trajectory (§3.22)` → `**Pseudotime trajectory.**`
- L198 `GRN rewiring (§3.23)` → `**GRN rewiring.**`
- L242 `(§3.35)` → `(see §3, Clinical gene panel feasibility)`
- L244 `(max ρ=0.78 vs. full focused-set NetITH at 200 genes, §3.35)` → `(..., see §3)` 
- L252 Limitations(6) 与 L254 Future directions(4) 中两处 `(§3.35)` → `(see §3)`
- L301 `Virtual perturbation (§3.30)` → `**Virtual perturbation.**`；L309 `Gene subset NetITH (§3.35)` → `**Gene subset NetITH.**`
**验证**: `grep -n "§3\.\d" MANUSCRIPT_DRAFT.md` 返回空（保留合法引用 §1–§9）。

### P0-7 提交清单与页脚一致性（L414–L419、L424–L433）
**操作**:
- L419 `*Supplementary: 24 tables (S1–S24); 8 supplementary figures (S3–S8)*` → **`*Supplementary: 24 tables (S1–S24); 9 supplementary figures (S3–S9)*`**
- L426 `- [x] Supplementary Figures S3–S7 (...) FigS3–S7_*.pdf` → **`- [x] Supplementary Figures S3–S9 (... FigS3–S9_*.pdf)`**（待 P0-2 图文件重命名后勾选）
- L417 之后按 P0-2 追加 FigS8/FigS9 图例
**验证**: 页脚、图例列表、提交清单三处图/表计数一致。

### P0-8 检查 "9 figures" 声明（L11）
**问题**: L11 写 "all 9 figures from real data"，但主图仅 4 幅（Fig1–4）+ 补充图 7 幅。
**操作**: 改为 **`all main and supplementary figures generated from real data`**，或直接写 `4 main figures + 9 supplementary figures from real data`。
**验证**: 与 L419/L426 最终计数一致。

---

## A-2. P1 级：叙事加固修改（共 4 项）

### P1-1 悖论机制锚定补强（L246–L248 Discussion 悖论段）
**操作**: 在 Waddington 景观段落之后（L246 段末）增加一段"分化状态锚定"论证，核心是执行 **Task B-1（TCGA 化疗亚组分析）** 并加写 3–4 句结果；若化疗亚组分析结果为阴性，则按预案改写为:
`We further note that NetITH did not associate with canonical plasticity programs (EMT, stemness, DTP; Table S15), suggesting NetITH captures a higher-order GRN organizational property — such as its effective dimensionality — rather than any single characterized transcriptional program. Systematic mapping of the biological programs indexed by NetITH remains a priority (see Future directions).`
**验证**: Discussion 中出现对 EMT/干性/DTP 阴性结果的正面定位句，且与 Table S15 交叉引用。

### P1-2 化疗亚组同系统验证（新结果段，插入 §2 末）
**位置**: 在 §2 "Immunotherapy (IMvigor210)" 之后、"Causal signal validation" 之前插入新小节。
**操作**: 执行 Task B-1 后写入约 6–8 行结果段，标题建议 `**Within-system chemotherapy validation (TCGA treated subsets).**`，报告：治疗信息可得的癌种数、接受化疗的患者数、化疗亚组内 Cox HR 及 95% CI、与全体样本方向的对比。
**验证**: 新结果段与 meta 分析方法的描述在 Methods 增补相应段落。

### P1-3 TMB 对照的独立性预判（L252 Limitations + §2 TMB 段）
**操作**: 在 Limitations 第 (1) 条末尾追加:
`We also note that after clinical adjustment TMB retains independent prognostic value in BLCA, SKCM, and KIRC while NetITH does not — NetITH's contribution lies in its cross-cancer stability (I²=7.9% vs. 70.2%) and its drug-response association rather than in natural-history prognosis.`
**验证**: 该句数值与 §2 TMB 段（BLCA HR=0.68 p=0.0002 等）一致。

### P1-4 图 4(D) 措辞降级（L362）
**操作**: L362 `(D) Proposed NER-guided therapeutic decision framework.` → **`(D) NER as a hypothesis-generating discovery framework (all predictions require experimental validation).`**
**验证**: 全文中 NER 的"假设生成"定位在 Figure legend、Abstract、Discussion 三处一致。

---

## A-3. P2 级：可选提升（共 3 项）

### P2-1 空间分辨率反转写入摘要（L21 末尾）
**操作**: 在摘要末句 `NetITH thus provides a unified framework...` 前追加一句:
`Spatial transcriptomics further revealed a resolution-dependent gradient inversion — Visium spot-level NetITH peaks at the invasive margin, while single-cell Xenium resolves tumor-intrinsic NetITH peaking at the core.`
**验证**: 摘要总词数仍在 Nature 系期刊 150–200 词范围内（当前 ~250 词需顺带压缩其他句子，见 P2-3）。

### P2-2 摘要总长度控制（L15–L21）
**操作**: 当前摘要约 250 词，超出 Nature Computational Science 建议上限（约 150–200 词）。压缩优先级：(1) CRISPR 细节句（14 基因/1.2%/7 基因可并为一句）；(2) 基准测试句（100% 方向一致 + 63% 独立信号保留其一）；(3) NER 五模块只保留 Bortezomib+Tretinoin、Gemcitabine、8/14 三个数字。
**验证**: `wc -w` 目标 ≤200 词。

### P2-3 图 4 布局增补（Fig4_clinical_translation.pdf）
**操作**: 用 `scripts/archive/generate_manuscript_figures.py` 在 Fig4 中增加 (E) 面板：FigS9 的 4 幅 EMT/干性/DTP 图浓缩版（若版面允许）。
**实际执行**: Fig4 由 2×2 扩为 2×3（figsize 12.5×8）——(E) 化疗分层森林图（B-1 结果：All/Treated/Untreated HR）、(F) NER 假设生成框架定位的状态摘要；(D) 标题降级为 "NER-guided discovery framework (hypothesis-generating)"。已重新生成 `results/figures/manuscript/Fig4_clinical_translation.pdf`。
**验证**: 重新生成 Fig4 PDF，检查分辨率 ≥300 dpi（矢量 PDF 无分辨率损失）。

---

# Part B —— 新增分析任务（需运行脚本的计算工作）

## Task B-1 ★★★ TCGA 化疗亚组同系统验证（支撑 P1-1/P1-2）
**目标**: 把"治疗悖论"从跨平台观察升级为同系统证据。
**步骤**:
1. 数据: TCGA 临床治疗信息（GDC `nationwidechildrens.org_clinical_drug`/`clinical_radiation` 表，或 PanCanAtlas 治疗标注；本地 `results/tcga/` 下如无该表需从 GDC 下载）。
2. 匹配: 按 patient barcode 将"接受过化疗"标记与 `results/tcga/tcga_netith.csv` 合并；优先 BRCA（蒽环/紫杉）、LGG（TMZ）、LUSC、HNSC 等化疗密集癌种。
3. 分析: 对每癌种化疗亚组跑单变量 Cox（NetITH 三分位），输出 HR/CI/p；再合并做随机效应 meta 分析。
4. 输出: `results/tcga/chemo_subgroup_netith_survival.csv` + 森林图 `results/figures/manuscript/FigS10_chemo_subgroup.pdf`。
5. 写作: 结果写入 §2 新小节（P1-2），Methods 增补"Within-system chemotherapy analysis"段；若方向与 GDSC 一致（高 NetITH → 化疗耐药），摘要可加半句；若阴性，写入 Limitations 并保持现有措辞。
**工作量**: ~1 天（含 GDC 数据获取）。

## Task B-2 ★★☆ 面板兼容 NetITH 代理模型（支撑未来方向 4b）
**目标**: 用迁移学习检验"500–1,000 基因面板能否代理全转录组 NetITH"。
**步骤**:
1. 特征工程: 在 GDSC 中取 800 个 CollecTRI 边缘覆盖基因（或 MSK-IMPACT 468 基因 ∩ CollecTRI 靶基因），计算其表达相关性特征（成对 Spearman ρ 矩阵的上三角）。
2. 模型: 用全转录组 NetITH（`results/gdsc/gdsc_netith_cell_lines.csv`）为标签，训练 Ridge/RF 代理模型；5 折交叉验证报告 ρ/R²。
3. 验证: 经分位数归一化桥（§6 已有校准参数）在 TCGA 上外推，报告代理 NetITH 与 TCGA 全转录组 NetITH 的 ρ。
4. 判定: 若 TCGA 外推 ρ≥0.85，将结果写入 Limitations(6) 改写段落与 Future directions(4b) 为"已初步实现"；若 <0.85，维持现状表述。
5. 输出: `results/clinical/panel_surrogate_netith.csv` + `results/clinical/panel_surrogate_performance.csv`。
**工作量**: ~1–2 天（纯计算）。

## Task B-3 ★☆☆ 公开 Perturb-seq 数据验证"单 TF 扰动影响 <2%"（支撑不可归约性）
**步骤**:
1. 数据: 下载已发表的 CRISPRi TF 扰动单细胞数据（首选 Replogle et al. 2022 Nature 全基因组 CRISPRi 数据中 TF 子集，或已公开的 JUN/FOS 扰动实验）。
2. 分析: 对每个 TF 扰动样本 vs 对照，重算 239-TF NetITH，报告 ΔNetITH 分布；检验是否支持"无单 TF 扰动 Δ>2%"的预测。
3. 输出: `results/singlecell/perturbseq_tf_netith_validation.csv`；阳性则写入 §3 补一段，阴性则写入 Limitations。
**工作量**: ~2–3 天（数据下载 + 适配管线）。

## Task B-4 ★★☆ DTP 纵向公开数据挖掘（横向零相关的纵向补救）
**步骤**: 检索公开 DTP 时间序列转录组（GSE: 厄洛替尼/奥希替尼 DTP 模型，如 GSE120944 等），计算 NetITH 随耐受建立的时间轨迹。
**工作量**: ~2 天（取决于数据可得性）；阳性结果写入 Discussion 悖论段。

## Task B-5 ★☆☆ 空间/单细胞复核（支撑 Limitation(5) 弱化）
**步骤**: 若时间允许，补 1–2 张公开 Visium 切片（如 10x 官方 demo 数据集的 CRC/肺癌切片）验证核心-边缘梯度是否癌种特异。
**工作量**: ~1 天/切片。

---

# Part C —— 投稿前行政准备

| # | 项目 | 操作 | 状态 |
|---|---|---|---|
| C-1 | 代码沉积 | `scripts/`（82 模块）打包至 GitHub 公开仓库 + Zenodo（获取 DOI），Methods 补 DOI | 清单就绪（`results/submission/DATA_PACKAGE_MANIFEST.md`）；实际推送待通讯作者 |
| C-2 | 数据沉积 | 24 张补充表 + NetITH 值表（S1/S2/S 校准）上传 Zenodo/Figshare | 文件映射清单就绪（同上）；上传待执行 |
| C-3 | 作者列表与贡献 | 补 Author Contributions（CRediT 格式） | 待作者信息（Manuscript 已留占位） |
| C-4 | 通讯信息 | 补 ORCID、通讯邮箱、机构 | 待作者信息 |
| C-5 | 致谢与资助 | 补 Acknowledgments + 基金号 | 待作者信息 |
| C-6 | 利益冲突 | 已有 "no competing interests"，确认无误 | ✓ |
| C-7 | Cover letter | 检查 `docs/COVER_LETTER.md` 与摘要 P0-4 修改后措辞一致 | ✓ 2026-08-14 完成：日期/单细胞数/图表数/字数/治疗分层验证段落/82 模块已更新 |
| C-8 | 推荐审稿人 | 提名 3–5 位（建议：网络熵方法学 Teschendorff 团队成员、GRN 计算生物学、肿瘤异质性空间组学方向） | ✓ 已写入 Cover Letter（Teschendorff、Califano、Sui Huang、Yanai、López-Bigas） |

---

# 执行顺序建议（总工期约 5–7 个工作日）

| 阶段 | 内容 | 工期 |
|---|---|---|
| 第 1 天 | P0-1 ~ P0-8 全部文本修改 + 图文件重命名 + 验证 grep | 1 天 |
| 第 2 天 | Task B-1（化疗亚组）运行 + P1-1/P1-2 写作 | 1–2 天 |
| 第 3–4 天 | Task B-2（面板代理）+ P2-1/P2-2 摘要压缩 | 1–2 天 |
| 第 5 天 | Part C 行政准备（C-1~C-8）+ 全稿一致性终检 | 1 天 |
| 可选 | Task B-3/B-4/B-5（若审稿意见要求补实验证据时再启动） | 2–3 天 |

**投稿门槛**: 完成 P0 全部 + P1-1/P1-2 即可投 Nature Computational Science；P2 与 Task B-2 为增强项，若被拒转投 Nature Communications 前补齐。

---

*清单生成: 2026-08-14 · 与 PROJECT_EVALUATION_AND_JOURNAL_RECOMMENDATIONS.md 配套使用*

---

# Part D —— 数据一致性修订（2026-08-14，依据 COMPREHENSIVE_REVIEW_v5.1_2026.md）

> 状态：**全部完成**（D-1 ~ D-9）。这是独立于 Part A/B 的第二轮修订，针对审查中发现的"文稿-数据-代码"不一致。

| # | 项目 | 操作 | 状态 |
|---|---|---|---|
| D-1 | 样本量与中位数统一 | MANUSCRIPT_DRAFT v5.2：GDSC 1,420→1,013（中位数 6.30→4.53）、TCGA 8,384→11,069（2.13→2.54）；摘要/§1/§2/§6/Methods/图例/Table S1/S2/README/两封封面信同步 | ✓ |
| D-2 | IMvigor210 免疫臂重写 | 按重算结果改写：单变量 OR=0.91/SD [0.68–1.22] p=0.52、OS HR=1.13 [0.98–1.31] p=0.089；Table 1 换为新模型（n=205 完整病例，NetITH OR=0.94 p=0.72、TMB OR=1.11 p<0.001）；删除"免疫排除亚组 OR=1.38"表述（实测 1.06 p=0.81）；摘要/Discussion/Limitations/Fig4F 图例同步 | ✓ |
| D-3 | 公式-实现对齐 | Definition/Methods 重写为实际实现（bulk：每样本 \|z\|·\|z′\| 加权邻接 L=D−A；空间：k 邻域 \|ρ\| 共表达 W=AAᵀ）；补充术语说明（bulk NetITH vs 单细胞 NetITH_E）；图 1A 示意图标签同步 | ✓ |
| D-4 | 图脚本 fail-fast | generate_manuscript_figures.py 28 处随机/硬编码 fallback 全部改为 raise（数据缺失即报错）；Fig2E 改用真实基准 CSV（gdsc_ith_benchmark_summary.csv）；Fig4F 文本更新 | ✓ |
| D-5 | "唯一 100% 方向一致"更正 | 真实基准显示 MAD 亦为 100%；§3 基准段、Teschendorff 段、Limitations、Fig2E 图例、封面信改为如实表述（NetITH 226/286 FDR<0.05、偏相关后 180/286 62.9% 保留） | ✓ |
| D-6 | 其他数字 | Methods 367→286 种药物；GSE131907 19→58 例；CNV ρ=0.15→TCGA 0.088/GDSC≈0.11；单细胞版本说明（113 例最终版）；I² 差异（58.7% vs 7.9%）在 Methods 补解释 | ✓ |
| D-7 | 数据版本说明 | 新建 results/DATA_VERSION_NOTES.md：规范文件 vs 废弃文件对照表（含 depmap_differential_dependency.csv 弃用） | ✓ |
| D-8 | 版本号 | 文稿 v5.1→v5.2（Status/页脚/提交清单） | ✓ |
| D-10 | 共表达版敏感性分析写入 Supp | 在最终单细胞图谱（113 患者）上完成 a1 共表达公式化验证（`scripts/04_singlecell/run_coexpr_formulation_validation.py`；ρ=0.299、方向一致 4/5、d=+0.224 不显著 vs 现版 d=+0.743 显著）；结果写入 §7、Methods、Table S25；术语全文对齐（摘要/引言/§7）；页脚与封面信表计数更新为 S1–S25 | ✓ |
| D-11 | 同系统化疗队列验证 | 新增 GSE25066 新辅助化疗分析（`scripts/06_clinical/run_neoadjuvant_validation.py`）：高 NetITH → 更高 pCR（OR=1.28/SD p=0.11；MDACC OR=1.45 p=0.038；ISPY OR=0.79 NS）；DRFS HR=1.00 NS；写入 §2 新小节、Methods、Table S26、Discussion、Limitations | ✓ |
| D-12 | GSE25066 结果图 + 悖论叙事定位 | 生成 Fig S11（森林图/三分位/分布，真实数据）；摘要与 §2 三点式段最终定位：同系统临床证据（GSE25066 pCR OR=1.28、单细胞 d=+0.74）支持保护方向，耐药臂限定为细胞系层面（GDSC）；页脚/封面信/清单图计数更新为 9 幅（S3–S11） | ✓ |
| D-13 | 风格修订（paper-style） | 按 style 校准着力点与用户「全部采纳」：26 处落稿（v5.3）——开场模板 8→1、consistent with 13→1、破折号 106→102、摘要句长 std 91→68；报告见 manuscript/风格校准报告.md；.paper/ 留痕含采纳记录 | ✓ |
| D-14 | 参考文献表 | 提取正文 13 条行内引用，经 Crossref API（12 条）+ DBLP API（1 条）真实解析生成编号参考文献节（Vancouver 近似）；草稿见 results/submission/references_draft.md；待核项：Hatzis 作者列表/结束页、Sobel 结束页、正文引用编号化；排版按期刊格式 | ✓（草稿） |
| D-15 | NCS 官网要求精确化 | 抓取 nature.com 官方作者须知（Content Types/AIP/AI 政策）并升级投稿清单；实测差距：主文本 7,613→≤3,500 词、摘要 199→≤150 词、Methods→Online Methods、Word/TeX 转换、参考文献编号化、AI 披露按 Green/Amber 分级 | ✓（陈列完成；差距待作者处理） |
| D-16 | 摘要压缩至 NCS 限额 | 199→149 词（v5.4），保留核心声明（悖论/正交性/不可归约性/NER/空间反转），全部可追溯正文 | ✓ |
| D-72 | 四方第4轮裁决执行(gatekeeper两项+文档硬伤+期刊重定向;分支 gatekeeper-2026-09) | ①PRISM三因子归因(code/R/22_prism_root_cause.R):共享97药配对 GDSC-IC50 0.236→GDSC-AUC 0.058→PRISM 0.031(配对Wilcoxon p=1.6e-17/0.003);覆盖分层null稳定(各层0 FDR);GDSC 487线子样本null 0.231±0.020(100次)——读出因子主导、覆盖与细胞系数排除、残差−0.027如实上界;主文L51+SI-N19+Discussion+封面信同步。②E2幅度匹配null(code/R/21_amplitude_equalized_null.R,100次重连):幅度等化构造 median ρ=0.158/285/286正(拓扑+符号通道≈2/3强度),重连null 0.102±0.029(经验p=0.02),与MAD近正交(ρ=−0.098);写入Construct Controls+SI-N14(e)+FigS4新增面板D。③硬伤修复:L95 PRISM/CTRP矛盾句、SI-N3(vi)同款、README(JUN 0.126/新辅助无关联/23检查/Bioinformatics目标)、enquiry(d=0.687+重定向Bioinformatics)、封面信重定向Bioinformatics。④单细胞:7队列森林图 FigS5(85mm单栏,JSON单源+analytic CI)、SI-N15扩写结局复制(GSE115978/GSE123139/GSE120575-OS/Xue2022)+Bonferroni 5重校正 p=0.086 披露、主文单细胞段同步;Sade-Feldman Science→Cell 修正。⑤协议判别力限定入Discussion。⑥工程修复:07/21/22 循环内重置种子缺陷(→sd=0退化)改为循环外set.seed(权威JSON已核验非退化,数字不变)。验证:三文档重编译21/23/3页0缺字、verify 23项全过、19图全过、SHA256清单重生成(141文件) | ✓ |
| D-73 | 四方第5轮裁决执行(期刊辩论+四步协议普查+后续A+稿件整合) | ①期刊辩论(reviews/four-way-team/round5_journal_verdict.md):首选Bioinformatics(2025 JIF 5.5/5yr 7.5,订阅路径零APC),排除Cell Systems;升档BiB(7.3)由后续A门控。②四步协议描述子普查(scripts/02_controls/run_descriptor_census.py):7描述子×4测全完成——SR实现逐位复现缓存基准(max\|Δ\|=1e-12);SR=800基因相关网络回退路径(eigh平稳分布,非STRING v12);IC50:CytoTRACE0.384/MAD0.381/Shannon0.357/NetITH0.232/SR0.180/DNE−0.224/activity−0.238;AUC全体坍缩0.008–0.031(读出普适性);纯度:NetITH max0.093最低(标量0.19–0.62);Test1:SR emp p≈1.0、DNE 0.67、activity 0.33均未过;Test4 GSE25066:Shannon OR1.67 p=0.007唯一显著;FigS6(85mm单栏4面板)+DESCRIPTOR_CENSUS_REPORT.md。③后续A(run_control_netith_census_rewire_null.py):NetITH 239基因图同款无向双边交换重连(50次,权重洗牌)——real 0.232 vs null 0.141[0.055,0.193] emp p=1/51,**通过**(与既有有向配置模型null 0.130一致);顺带修复census rewire_weighted稀疏图丢边bug(573→549–561,新rewire_preserving+边数不变式断言)。④稿件整合:ED Fig6图注与SI-D2/SI-N16的"STRING v12 scaffold"事实错误修正为相关网络回退路径(SI-M3新增计算说明);Discussion four-test段普查校准句+readout普适性+"为何不用Shannon"防守小节+GSE25066 Shannon披露;SI-N20普查注+FigS6嵌入;主文S1–S6/SI-N20/SI-M3列表更新;benchmark_teschendorff_entropy.py docstring回退路径留痕。⑤投稿包锁定:三文档重编译(主稿22页/SI 27页/0缺字;latex_header新增√映射)、INVENTORY图6/注26更新、SHA256清单重生成142文件、verify 23项全过。待作者:风险协商会(后续A已通过→是否冲BiB) | ✓ |
| D-74 | ARS正式5席位面板审稿(academic-paper-reviewer v1.11.1)+编辑决定执行 | ①面板:Phase0领域分析+5席独立报告+编辑综合(产物reviews/netith-review/ars_5seat_panel/,7文件);编辑决定**Minor Revision**,4评分席一致;DA 1项CRITICAL(R2校准措辞过度,经验证为措辞级)。②must_fix×3全部落稿:R1 Fig3g基准主张限定("within that panel"+"MAD-800 277 FDR"平衡句);R2"has now been calibrated"→"stringency is demonstrated on this panel"+acceptance-direction caveat;R3封面信5→6图+SI_MAPPING_TABLE 24→26项(+SI-M3/SI-N20行)。③should_fix落稿:S1规范Test-1 null定义(无向双边交换+权重洗牌50次/regulon洗牌)入协议+单null行门槛差异caveat+多重性预注册条款;S2 Shannon生物学解读(GSE25066实测:Shannon-增殖ρ=0.124 p=0.005 vs NetITH ρ=0.048 p=0.40,results/control/census/gse25066_prolif_power.json);S3摘要NetITH_E限定;S4 activity口径统一(−0.11~−0.19)+普查行改名"TF-activity variance aggregate";S5 four-test段拆两段(Census calibration独立段);S7 GSE25066功效量化(80% power OR≥1.5/SD,模拟774/974/996);S8 SI-M3元叙述删除;S10 SI-D3三项具体设计(I-SPY2型预注册设计/冻结参考分位数评分/靶向捕获)冻结参考入主文。④S9完成:SR/DNE null以rewire_preserving(验证版)重跑50次——SR emp p 0.137(range −0.293~0.275)、DNE 0.059边际(range −0.300~0.254);activity 50抽两流翻转(0.333/0.020)→**500抽稳定化 p=0.114 判未通过**(run_null_activity_500.py,null_activity_500draws.json);SI-N20全链回填+主文"robust pass"限定+普查表更新。⑤收尾:三文档重编译(22/27/3页,0缺字)、verify 23/23、SHA256 147文件。 | ✓ |
| D-75 | 期刊扩选调研+终局选刊BiB+封面信重定向(作者批准) | ①调研(journal_landscape_survey.md):BiB综述疑虑用PubMed实测解除(2025年622篇中综述标签69篇≈11%,原创≈89%;对照Bioinformatics 607篇);2025 JIF核验表(NAR 15.0/GenomeMed 10.8/GenomeBiol 9.2/CellGenomics 8.4/CellReports 7.7/BiB 7.3/MSB 6.7/GenomeRes 6.3/CommBio 5.8/Bioinformatics 5.5/eLife无JIF)。②作者拍板冲BiB。③执行:封面信重定向(Why BiB三段:完整刻画/四测协议+七描述子校准/迁移警告;"Original Research (methods and benchmark survey)"投稿类型);README×2/manifest/reporting×2/GITHUB/enquiry×5/email×3目标期刊全链同步;Cover_Letter重编译3页0缺字;SHA256重生成147文件;round5_journal_verdict补§7终局决定。 | ✓ |
| D-76 | 作者/基金元数据并入投稿包 | 作者7人(胡婷一作,朱涛通讯,两单位全员):主稿Author block+Contributions草稿(缩写格式,待作者确认)+Competing Interests复数化+Funding(NSFC 82403759→C.X./82403616→Y.W.);封面信Manuscript Information作者块+Sincerely实名化(Tao Zhu M.D. Ph.D.+单位+邮箱+ORCID)+Declarations补Funding与COI;REPORTING_SUMMARY作者/基金/日期(September 2026);README×2+GITHUB_README作者署名行更新。重编译主稿22页+封面信3页0缺字;verify 23/23;SHA256重生成。 | ✓ |
| D-71 | 块3:全图数字格式统一审计与执行(commit 待) | 机器全扫 18 脚本 sprintf(区分图内文本/console)+对照文稿图注位数;已改 6 脚本+2 图注(数值不变):fig01 C p=0.41 小数化;fig02 A RE p 硬编码 0.12→meta$re_p 3位 0.121;fig03 D 文本密度单行化(62/3,106 concordant significant genes);figED7 A/B ρ 2位+p阈值格式(0.37/2e-43 各就位);figED8 F interaction p 4→2位(0.54);figED10 A Wasserstein 2.79/0.002 分位数;图注:EDFig8A 补 bars:95% CIs;SI FigS1B 补 median±3 SE。裁决不误伤:ρ/r 保持图注同位数(0.232/0.152/0.126 等 3 位);百分比已 1 位(100% 精确整数与 >100 大数保留);p<0.001 科学计数一致;Fig1D/Fig2A/EDFig9A 误差线含义已声明;EDFig4B CI 标注问题交用户(log §3-2)。受影响 6 图重渲染+verify 18/18+审计报告 results/block3_format_audit.md | ✓ |
| D-70 | 图注-脚本对齐+正文补引(格式/引用修订块2执行,commit 6cfb80d) | EDFig1 图注删幽灵(B)面板并点明图内 9 节点含 NetITH/增殖/药敏表型节点;EDFig2 图注迁就实绘相关火山(17,931 基因;ρ −0.35..+0.28;Bonferroni 2.8×10⁻⁶,21 显著);EDFig4 B/C/D 图注对齐实绘与缓存(PAX5 82.2% top 中介/45 TF 可估路径;mean ρ=−0.311,283/286 负;190 对中 11 显著 5.8%);EDFig5 (B) Top 20→Top 12(最佳 Sepantronium bromide,|ρ| 0.001→0.016,+1,474%);Fig3B/C 图注 histogram 措辞修正(非 one point per gene);Fig3H 图注补量纲:实绘=GDSC R²0.28 vs TCGA 每癌中位 0.007/32 型(表达层),注明固定网络匹配定义估计 0.126 泛癌(中位 0.173/33 型,正文用);正文补引 5 张零引用 ED(Fig.1/2/3/5/8)+EDFig10B+FigS1b/1c+FigS3+FigS4(首个语义锚点);Fig2 引用按 c→d 段序(段落互换);Results 3f/3g bullet 拆为消融(F)+benchmark(G)表述;SI 清单 S1–S3→S1–S4 两处(MANUSCRIPT L298 + SI 目录);SI-N2 边数 14→15(ext_d1_causal_discovery.csv 15 行实证)+去 "TF-TF" 越界措辞;ED 首次出现序非递增(现 3,5,6,1,9,8,2,4,10,7)加 HTML editorial 标记待编辑阶段处理 | ✓ |
| D-69 | 语义色纪律全库清理(图审执行收尾;commit 9e9607a/39b5fa3) | Fig3C 扰动 ΔNetITH 直方 fill COL_TCGA→COL_NETITH、±0.5 阈值线 COL_GDSC→COL_REF(中性参照);Fig3E nested-CV 柱 COL_TCGA→COL_ACCENT(新增无语义强调色,00_config 单源);FigS1C 卵巢 Visium 阴性对照点 COL_TCGA→COL_NETITH;FigS3C 一致性直方 COL_TCGA→COL_NETITH;EDFig1 AP-1 源边(JUN/FOS/ATF,10/15)COL_TCGA→COL_NER(与 Fig3F JUN/AP-1 琥珀强调一致);保留裁决(不误伤):Fig3A(TCGA 源性相关)/3B(DepMap 域)/3H(GDSC vs TCGA 图例)、Fig2C/D 与 EDFig9 Low/Mid/High 三分位色标、FigS1B 肿瘤红/非肿瘤藕荷、EDFig6/FigS4 比较方法红、EDFig7 两面板 lm 红线一致语法=各 panel 图例/轴标签锚定或组别语义,不动;4 脚本重渲染 verify 18/18 全过(8pt/300dpi/尺寸);仓库备份 archive_20260906 之外无二进制跟踪 | ✓ |
| D-68 | 图形系统审查执行(四方辩论裁决+用户批准 1-5;分支 code-review-2026-09) | **P0**:中国风 CVD-safe 配色全库单源替换(黛蓝 #2E6F8E=NetITH/朱砂 #C03A2B=GDSC/竹青 #4A7C59=TCGA/靛青 #374E6E=Sig/琥珀 #D9922E=NER/藕荷 #9C8AA5=NS/赭石 #8A7B6C=Ref,NPG 补位 4 色同步;dichromat deutan/protan 模拟通过,2 弱对 NetITH×TCGA/NetITH×Sig 记录形状辅助规则);**8pt 全校准**(FONT_BASE 7→8 + 16 脚本硬编码 7/.pt→FONT_BASE/.pt + fig03/04 局部 .base_fs→8;verify 阈值 7→8);**Arial family**(实测 cairo 内嵌 ArialMT);**P1 单栏化**(FigS3 竖排 154mm/FigS4 竖排 240mm/EDFig1-2 84.7mm,标题断行修复越界;FigS1 空间图与 FigS2 5 节点流程图保留双栏=技术例外);验证:17/18 通过(全 8pt+/300dpi/无文本越界),Fig2 视觉抽检(菱形 vs 圆点、无红绿同框),figED7 待数据盘挂载后重渲染;备份 archive_20260906 | ✓ |
| D-67 | 代码库系统审查+修改计划执行(四方团队辩论收敛→用户批准;分支 code-review-2026-09) | **P0 五项落地**:①replication_common.py 抽取(熵/shannon/contrast/bootstrap/edges/zscore/IO 收敛,7 复制脚本 11-18 改 import,RC 净减 ~500 行)②10_spatial_autocorrelation.R→.py ③run_all.R 扩全链(R 05-08 + Python 09-18 + figures + pipeline_run_log.csv 容错)④每随机步骤前重置种子(07 R 置换循环 set.seed;09/10 逐函数;rc.contrast 内置 fresh seed)⑤路径参数化(NETITH_DATA_DISK env,默认 /Volumes/tjogzt4T,00_config 集中);**P1**:文稿 160 数字机器核对全部可溯源 0 不一致(data_verification_report.md);文件头补全(14/16/verify)+身份终扫 0 投稿身份信息;**P2**:recompute 脚本标注 one-off 审计;验证:11/12/14/17/18 重跑与基线零差异、15 修 python Cox 数值 bug 改调 R survival(输出=R 权威值)、13 ~1e-3 漂移(2026-08 基线输入漂移,已注记,结论不变)、07/09 待数据盘挂载后重跑;9 commits 于 code-review-2026-09 | ✓ |
| D-66 | 肝癌 OS 结局复制(SexTumorDB 26 例子集;scSurvival CD 2026 训练队列溯源) | 下载 Xue 2022 Nature 肝癌图谱 26 例子集 RDS(2.7GB,Zenodo 限流+续传循环完成);**ID 桥接突破**:SexTumorDB DonorID(HRR#)→ GSA-human runDetail 公开页 → A###_HCC → Nature Table S1a 生存表,26/26 匹配(22 事件);同构管线(223,117 细胞/239 基因/658 边,患者级 NetITH_E Shannon):**Cox HR=1.083 [0.681,1.721] p=0.737、log-rank p=0.382、中位 OS 25.4 vs 26.2 月——OS 复制阴性**;局限:性别平衡子集非随机、事件率 85% 选择偏倚;124 例全矩阵 GSA-human HRA001748 DAC 受控;6 队列图景:全部结局级复制阴性,信号维持单 compendium 探索性,肿瘤细胞驱动假说待大样本检验;产物 xue2022_hcc_replication.{json,md} | ✓ |
| D-65 | GSE115978 全肿瘤队列复制(首个全肿瘤+ICI 结局对比;scSurv Bioinformatics 2026 队列清单深挖) | 子代理发现 GEO 2025-08 更新后 supplementary 可匿名下载(counts 51.5MB/23,686 基因×7,186 细胞+TPM+annotations);Table S1A 响应映射(Post-ICI resistant 15 样品 vs Untreated 14 样品;**OR 仅 1 样品,严格 R/NR 不可行**);同构管线(237/239 基因、带符号 vN 熵、样品/患者级 NetITH_E Shannon):**Resistant vs Untreated d=−0.503 [−1.37,0.19] p=0.198——方向与主信号一致(抵抗组低熵)但不显著**;恶性 d=−0.040 p=0.904、非恶性 d=−0.328 p=0.909(8/11、14/14 功效不足);首个全肿瘤+结局对比,方向支持但未达显著;信号维持单 compendium 探索性定位;产物 gse115978_replication.{json,md} | ✓ |
| D-64 | GSE120575 OS 结局复制(首次 OS 级复制;scSurvival Cancer Discovery 2026 论文发现该队列含 OS 训练标签) | 定位并下载 Cell 2018 Table S1(原记 Science 2018 有误已更正;s1 OS 表 supplement-10.xlsx,32 例 OS 54–1340 天/9 死 23 删失,子代理破解 PMC 下载);同构管线(患者级 NetITH_E Shannon + R survival Cox/log-rank):**患者级 HR=1.394 [0.635,3.063] p=0.408、log-rank p=0.499;采样点级 HR=1.103 p=0.707——OS 复制阴性**(方向与主信号相反但不显著,9 事件功效极低);R/NR 参考复现 d=0.091 p=0.714 一致;免疫细胞队列再添 OS 阴性(3 免疫队列 R/NR+OS 均无关联);产物 gse120575_os_replication.{json,md}+os_clinical_cell2018_TableS1.tsv+sample_to_os_mapping.tsv;Python 手写 Cox 数值发散已用 R 替代 | ✓ |
| D-63 | 三队列图景入稿 + enquiry 终稿(按主编建议) | ① 主文单细胞段+SI-N15 写入三队列图景:主队列 d=0.62(Shannon 特异)+GSE120575 免疫细胞阴性 d=0.09+GSE72056 肿瘤>免疫 d=0.57 p=2.7e-47→信号定位于肿瘤细胞;结局级复制标为未来工作;② docs/PRESUBMISSION_ENQUIRY.md 终稿(Briefings 首选/Bioinformatics MAR 兜底):四步协议框架+读走/测定特异(AUC null、PRISM 0/1,482)+符号置换 null+JUN 衰减+单细胞定位+可复现声明(双实现/23 项检查/github.com/tjogzt/netith);验证 0 缺字/23 项全过 | ✓ |
| D-63 | GSE123139 复制执行(免疫细胞边界第 2 队列,用户协助下载提议后自查网络可行) | 下载 GSE123139(Li 2019 Nat Med MGH 黑色素瘤免疫细胞,204 MARS-seq 板/78,132 细胞/25 例;清单原记"ICI 响应 33 例"有误,实为 25 例且 GEO 无 R/NR 结局,仅治疗状态 IT/N/T)+ 同构管线(236/239 基因、队列 z-clip、带符号 vN 熵、患者级 NetITH_E):**IT vs N(11/8)d=−0.196 [−1.22,0.90] p=0.778——第 2 免疫队列阴性且方向与主信号相反**;敏感性(熵 clip≤7.9: d=0.092 p=1.00;剔除稀疏细胞: d=−0.269 p=0.97)均不显著;MARS-seq 稀疏度极端(中位 11/239 非零)导致熵离群>理论上限,已披露;与 GSE120575(0.091/0.714)合并 → **2 独立免疫队列均无一致信号,边界刻画强化**(信号由肿瘤细胞/混合微环境驱动,呼应 GSE72056 肿瘤 vs 免疫 d=0.571);四方"同构不重复"判定获实证;产物 gse123139_replication.{json,md}+sensitivity.json;信号维持单 compendium 探索性定位 | ✓ |
| D-62 | GSE72056 Table S1 生存数据核查(用户下载全部 15 个 PMC 补充文件) | 逐一检查 supplement-2..16(Table S2-S16)含生存/临床关键词 0 命中;Supp1.doc 为方法文本;Table S1(患者临床)不在任何 xlsx 中,Science 原版被 Cloudflare 拦截;**Tirosh 2016 无正式生存终点**;结论:结局级复制不可行(如实声明),19 例生存检验即使可行也功效不足;已完成的替代复制(肿瘤 vs 免疫 d=0.571 p=2.7e-47)维持;结局复制仍需带明确 OS 的整队列 | ✓ |
| D-61 | GSE72056 第二次复制(四方步骤 1 续) | 下载 Tirosh 2016 全肿瘤黑色素瘤(4,645 细胞/19 例/237 基因);生存表 Table S1 被 Science Cloudflare 拦截(手动下载指引已记录);**替代设计复制成功:肿瘤 vs 免疫 NetITH d=0.571 p=2.7e-47**(与主结局信号 d=0.62 同量级)→ 主信号'肿瘤细胞驱动'假说获独立支持;与 GSE120575 免疫细胞阴性(d=0.09)互补:信号定位于肿瘤细胞;患者级 NetITH_E vs 恶性比例 ρ=−0.30 p=0.21(19 例不显著);结局级复制仍为未来工作 | ✓ |
| D-60 | GSE120575 独立复制执行(四方步骤 1) | 下载 GSE120575(Sade-Feldman **Cell 2018** 黑色素瘤 ICI,16,291 免疫细胞 CD45 分选)+ 完整管线(236/239 基因、per-cell vN 熵、患者级 NetITH_E Shannon、48 采样点 17R/31NR):**d=0.091 [−0.45,0.68] p=0.714——方向一致但不显著**;免疫细胞亚群不携带信号(边界刻画,效应量 7 倍缩小);按四方决策树:信号维持单 compendium 探索性、期刊定位不变、不宣称跨队列复制;GSE123139 同构不重复;后续需全肿瘤+结局队列(scSurv 清单/GSE72056);修复 TPM 流式解析/pid 映射/缓存等 6 处工程问题 | ✓ |
| D-59 | 四方团队执行:步骤1(带结局 scRNA 队列搜索)+步骤3(空间正交验证) | **步骤1**:数据盘 3 个 h5ad 均无患者结局;产出带结局候选队列清单(GSE72056 黑色素瘤 19 例/部分生存、GSE123139 MGH 黑色素瘤免疫细胞 25 例(清单原记"ICI 响应 33 例"有误,实为 25 例且 GEO 无 R/NR 响应标注,仅治疗状态后缀 IT/N/T;已修正)、scSurv AACR CD 2025 六癌种带生存清单优先、GSE176078 结局有限)——需下载后验证,未实际下载; **步骤3(决定性发现)**:Visium BRCA 梯度名义 p=8.6e-19 但 Moran's I=0.975(极强空间自相关),**空间块置换校正后经验 p=0.73——梯度不稳健**;OV 阴性对照确认;正文与 SI-N12 已披露(与'单切片描述性'合并);Xenium 细胞级差异受组成驱动较稳健;结论:空间信号维持 hypothesis-generating,多切片验证是前提 | ✓ |
| D-58 | 四方团队第二轮审核+补强(用户:用四方团队审核修改是否到位) | 四成员 3 轮辩论:①-⑤ 中③④⑤到位、①符号置换 null 部分到位(经验等价物非谱熵信息增益直接量化)、②AUC 替代部分到位(缺 Hill slope);组长裁决补强:①**信息增益分解** sign-null 0.016→unsigned\|w\| 0.174→signed 0.232(符号贡献≈58%,写入 Construct Controls+SI-N14);②SI 如实声明 Hill slope 限制(Iorio 2016,GDSC2 无 slope 字段)与 50 次置换分辨率;③SR 头对头补显著性(NetITH 0.217 vs SR 0.158,配对 Wilcoxon p=1.3e-31、置换 p=0.001);④单细胞独立复制标为未来工作;⑤enquiry 已改目标;裁决:五项补强后全部到位,剩余非阻塞项(特征值分布图/置换≥200/外部复制);产物 reviews/four-way-team/round2_lead_verdict.md | ✓ |
| D-57 | 四方研究团队评审(用户:启动四方团队,主题/方法/学术价值/进度/结果/结论/叙事+扩展方向+期刊推荐) | 四模型(DeepSeek v4-pro 组长/GLM-5.2 审稿/Qwen3.6-27B 编码/MiniMax-M2.5 独立)3 轮辩论收敛(第 3 轮全员一致):**NCS/NC 均不适合**——三处硬验证失败(PRISM 0/1,482 FDR、TCGA p=0.121、DrugComb p=0.75)+ focused-MAD 0.274>0.232 基线未胜;期刊首选 Briefings in Bioinformatics(条件性,3 人)vs Bioinformatics(1 人,codex)→ 组长裁决:Briefings 条件首选+Bioinformatics 兜底,前置两项必做(符号置换 null benchmark、PRISM 失败根因诊断)写入 Results;扩展方向:单细胞 d=0.69 多重校正+大队列验证(唯一正向信号)、PRISM 根因机制诊断;标题保留但正文补构造依赖限定;产物 reviews/four-way-team/(debate_history+final_verdict) | ✓ |
| D-56 | 执行评审委员会全部修复(R1/R2/A批次/R3) | **R1**:\|w\| vs 带符号 w 对比表——两构造 ρ=0.813;决策:保留带符号 w(286/286 正向/276 FDR vs \|w\| 283/267),正文公式改为 w·\|z\|·\|z'\|; **R2(决定叙事)**:GSE25066 固定 239 基因/567 边重算 OR=1.27→**0.855** p=0.29——方向反转是构造伪影;JUN 固定构造+匹配定义 R²=0.28→**0.126**(中位 0.173),原 0.007 是定义+构造双重错配;13 处叙事更新(摘要/正文/Discussion/Table2/四步协议/图注/SI);Fig2C 与 EDFig9 用固定构造重生成; **A 批次 12 项**:247→276 全链、Fig1C 9,702/737、empirical p 1/51、IMvigor OR 0.875/OS 1.14 p=0.036、lineage 12/25 负、SI 表 14/25、Egger、中介 286、GRN Wilcoxon、CollecTRI 计数、DRFS 1.17、z-clip 敏感性; **R3**:PRISM 入主文、GR 限制声明、focused-MAD 基线(0.274 vs 0.232)、EDFig7 删占位面板重排 A-D、四步协议形式化、种子/贡献/COI/资金、DATA_VERSION_NOTES 重生成;验证 17 图/23 项检查/0 缺字全过 | ✓ |
| D-55 | 4-Agent 投稿前评审委员会(用户:主题/方法/进度/结果/结论/学术价值/叙事主线+期刊推荐) | 产物 reviews/netith-review/(评审包+01领域/02方法统计/03怀疑论/04可重复性/05编辑合成);结论:major_revision+3 项决定命运的重算——R1 统一 \|w\| vs 带符号 w 定义-实现矛盾(两构造 ρ=0.813 vs 0.999999)、R2 固定 239 基因/613 边重算 GSE25066 与 JUN 转移(现为 62 边/top-300 不可比)、R3 GR 度量重算药物关联+PRISM(0/1,482)入主文;实锤错误:IMvigor CI[0.39-1.16]不可复现(重算[0.66-1.16])/OS HR 1.14 p=0.036、lineage 12/25 负向、247/276 残留、empirical p 0.000→1/51、Fig1C 9,702/737、JUN R² 0.28 近同义反复;期刊推荐:NCS(IF 18.3,OA £9,390/$12,850/€10,850)→NC(2026 $7,350)→BIB/npj SBA/Bioinformatics | ✓ |
| D-54 | 修正 CRISPR-表达收敛基因数(7→62,数据版本漂移) | 用户询问为何 Python 7 而 R 62:经逐行对比,两边筛选逻辑完全相同(both_sig=FDR<0.05 双侧 & concordant=同向),当前 convergence.csv(2026-08-16)下**都是 62**;'7 genes' 是旧数据残留(Python 图硬编码标题与 SI-N7 手写列表,PARD3 当前 fdr_ceres=0.191 不再双显著);同步更新 4 处:主文正文(7→62,11 个免疫/B 细胞基因)、主文 Fig3d 图注(62/3,106,3 个 CollecTRI TF:IRF2/PAX5/SPI1)、SI-N7(62 基因列表+5 B 细胞标记 PAX5/CD19/CD79B/POU2AF1/BCL2+免疫基因)、SI 表 12 描述;文档重建 22/21/3 页 0 缺字,22 项一致 | ✓ |
| D-53 | R 全量重构(用户:按规范技能用 R 重构课题,图表用 R 生成) | ① 建 code/R/ 规范骨架:00_global_config(NPG 配色/180mm 画布常量/theme_pub/save_fig/save_panels)、01-04 分析链、run_all、README(中文);② **NetITH 核心 R 重算**与 Python ρ=0.999999(中位数 5.6987 一致)、药物关联 ρ=0.999993(286 药、BH FDR=276)、TCGA 中位 2.9619;③ **17 图全部 ggplot2 重构**(Fig1-4/FigS1-3/EDFig1-10):180mm 直出、字号≥7pt、300dpi PNG、每 panel 单独导出(64 个);④ 修复 2 处问题:**EDFig6 的 247→276**(缓存 CSV fdr 列是旧 Bonferroni p×n 误标,R 版用 p.adjust BH 重算);**EDFig7 图注修正**(实际 panel B=TCGA EMT 不可用、C=mRNAsi,此前图注错位);⑤ 数字抽查全部一致(EMT 0.03/mRNAsi −0.14/EREG −0.164/DTP 0.96/SR 0.193/GSE25066 OR1.27/IMvigor OR0.87/meta HR0.827/DrugComb 6/11);⑥ 发现并记录**待用户确认项**:Fig3D/SI-N7 的 '7 genes'(数据现为 62/3,106,PARD3 当前非双显著)为数据版本漂移;⑦ 验证 17/17 通过,文档重建 22/21/3 页,22 项一致性全过 | ✓ |
| D-52 | 组合图拆分单 panel(用户:单独生成单图,方便审查与 patchwork 拼接) | ① 10 个图脚本接入 export_panels():每个 axes 用 get_tightbbox 单独导出 {figure}_panel{字母}.pdf + 300dpi png,组合图本身不变;② 17 图共 64 panel → 128 文件于 results/figures/panels/ + PANELS_INDEX.md 索引;③ 导出过程中发现并修复 2 处图注-图不一致:EDFig6 实际 4 panel(A-D)图注只有 A-B、EDFig7 实际 5 panel(A-E)图注只有 A-D——图注已补齐;④ 三文档重编译 22/21/3 页 0 缺字,verify 22 项全过 | ✓ |
| D-51 | EDFig7 重画完成——图形修复收官 | 数据盘挂载后重画 EDFig7(EMT/干性/DTP):180.0mm 画布、最小字号 8pt、300dpi PNG;数字与论文一致(EMT ρ=0.028≈0.03 p=0.37;mRNAsi ρ=−0.141≈−0.14 p=2e-43;DTP Fisher p=0.96);最终验证 **17/17 全部达标**(宽 175-183mm 双栏内、字号≥7pt、PNG 300dpi);提交 | ✓ |
| D-50 | 图形全面修复(用户:逐一审查图形,期刊要求对照) | ① 数量统计:4 主图(≤6✓)+10 ED 图(≤10✓)+3 SI 图+2 ED 表,58 panel,全部在期刊限制内;② 根因修复——图按 8.5-16in 画布+5.5-6.5pt 字体,出版缩放到 180mm 后实际字号仅 2.7-6.3pt 双重不达标;改为**直接 180mm 真实画布**(figsize=7.0866in,不缩放),字体全部 ≥7pt;③ 修复 mathtext 上标问题(10^n log 轴刻度指数按 0.7× 字号渲染=4.9pt):Fig2 用 ScalarFormatter、EDFig9 禁用 minor 标签;EDFig9 另有 font.size=8→tick 5.6pt 的 rcParams 修复;④ 配色统一 NPG(EDFig6 由 RdBu 改 NPG,EDFig9 netith 色对齐 #4DBBD5);⑤ PNG 全部 300dpi(EDFig6/7/8 原 150dpi 修复,全部从矢量 PDF 渲染+dpi 元数据);⑥ 移除 bbox_inches='tight' 导致超宽(EDFig6/7/8 及 archive 图);⑦ 最终验证:16/17 达标(宽≤183mm、字号≥7pt、dpi≥300),EDFig7 待数据盘挂载重画(脚本已改 180mm 规格);⑧ 提交 51 文件 | ✓ |
| D-49 | 代码注释专项(用户:全面审查代码注释) | ① 59 脚本审计:33 个无 docstring、26 个结构不完整;② 5 个并行子代理 + 我亲自处理,全部补齐统一模板 docstring(Pipeline/Summary/Inputs/Outputs/Usage,IO 从代码真实提取,Usage 修复 .py.py 重复 bug);③ 关键部位注释:数据加载/熵计算/统计检验(注明检验名与零假设)/多重校正/输出写入,全库约 1,300 行注释,逐文件 git diff 验证 0 代码行修改;④ 清理 30 个残留旧 docstring(新 docstring 插入后旧块未删,含 run_tcga_methylation 中文旧块;R 模板等深部合法长字符串保留);⑤ 验证:59 脚本编译全过、verify_consistency 22 项全过、无 docstring 0、双 docstring 0;⑥ 提交 57 文件 +1540/−411 | ✓ |
| D-48 | 合并脚本实跑验证 + 路径机制实测(数据盘挂载后) | ① 合并版 run_tf_activity_baseline.py 实跑成功,4 个输出(tf_activity_baseline.json / _ext.json / _drugs.csv / ulm_true.json)与合并前逐位一致;② 修复 DATA_ROOT 定义位置 bug(原脚本中部定义导致 NameError,已移至顶部);③ 修复 {DATA_ROOT}/data/ 双重路径(42 脚本);④ 实测 NETITH_DATA_ROOT 环境变量机制(/Volumes/tjogzt4T/data 挂载后验证);⑤ 补 true-ulm 可复现缺口:tf_activity_ulm_true.json 原无生成脚本,已并入合并脚本第三阶段(发现需 clip ±3 才与已发布 ρ=−0.28637 一致,逐位复现);⑥ 59 脚本编译全过,verify 22 项全过,双重 data 零残留 | ✓ |
| D-47 | 代码库二次精简(用户:121 太多,能否兼并) | ① 边界重划:32 个探索性/被取代脚本→archive(主结构 92→60),判定依据:真值表 source 列 + SI/主文 corpus 逐脚本核对(修正启发式误判:保留 run_tcga_methylation(ρ=−0.108)、run_gdsc_multiomics(GDSC CNV≈0.11)、run_imvigor210、run_ith_benchmark、ext_d1/d5/d6(ED Fig 数据源)等 33 个);② 同族合并:run_tf_activity_baseline + run_tf_activity_baseline_ext → 1 个(ext 逻辑函数化并入,AST 逐字节验证一致);run_depmap_26q1_audit → archive(differential 正式版取代);③ 文档同步:SI-N16/GITHUB_README/REPRODUCIBILITY_REPORT/README/archive README 引用更新;④ 主结构最终 59 脚本,每个=论文一个分析单元(粒度说明写入 README);⑤ 验证:59 脚本 py_compile 全过,verify_consistency 22 项全过;⑥ 待办:数据盘挂载后重跑合并版 run_tf_activity_baseline.py 对比输出(json 逐位一致);GitHub 远程 push | ✓ |
| D-46 | 代码库全面整理至 GitHub 提交标准 | ① 清理:831 个 ._ AppleDouble + __pycache__ 全项目删除;② 结构:107 脚本按流水线重组为 scripts/00_data~08_tests 九个子目录(核心 92 脚本)+ archive(遗留/探索 30 个,不提交);③ 命名:保留规范 run_/generate_/benchmark_ 前缀,archive README 记录取代关系;④ 注释:13 个脚本中文 docstring/print/注释全部英文化(主结构零中文);⑤ 路径规范化:106 处 /Volumes/...subject10 绝对路径→ROOT(基于 __file__ 三层),74 处 /Volumes/tjogzt4T 数据盘→DATA_ROOT(环境变量 NETITH_DATA_ROOT,默认 <repo>/data),修复 8 处 ROOT=f'{ROOT}' 自引用 bug + 移动后 ROOT 少一层问题(91 脚本);PRISM 路径→PRISM_PATH 环境变量;⑥ GitHub 标准件:README.md(项目/数据/流水线/复现)、LICENSE(MIT)、environment.yml(实测版本锁定)、.gitignore(data/results 输出/内部记录/.aider/.paper)、data/README.md(数据获取说明)、archive/README.md(归档原因表);⑦ 文档同步:50 处 scripts/ 引用更新为新路径(主文/SI/GITHUB_README/MANIFEST),GITHUB_README code map 扩至全流水线;⑧ 验证:121 脚本 py_compile 全过、verify_consistency 22 项全过、ROOT 解析冒烟测试 6/6、三文档重编译 21/21/3 页 0 缺字;⑨ git init + 2 commits(331 文件,35.7MB);⑩ 待办(作者):GitHub 远程仓库创建并 push、Zenodo DOI、Code Ocean 胶囊、报告 URL 占位 | ✓ |
| D-45 | 建议主文目录(六节重组)+ 投稿前自检 11 项 | ① Results 重组为用户目录六节:新增 Construct Controls(null 0.130 vs 0.232/MAD 284:286/纯度 |ρ|≤0.093/STRING ρ=0.193 四控),Limited Reconstructability and Failed Transfer(§3 四组+§4 JUN R²/模块并入第五 bullet),Single-Cell and Spatial Resolution(§7+§9 合并),校准+DCA+nomogram 压缩为一段(ED Fig10);② 词数 3,486→3,349(≤3,350 ✓),摘要 143 ✓,展示项 4 主图 ✓,主表 0 ✓;③ 自检:239 表述合规(239 nodes/64 TF-role,无 239-TF)、CellOracle [9]/Dictys [10] 2023 正式发表、基因符号全斜体(10 行修复)、P 体例统一(全小写 p=)、ED Fig7 补主文引用(EMT 句)、方括号占位清零(Code Availability 改自然语言)、Data/Code Availability 无占位;④ 封面信词数/图计数同步(3,349;3 SI 图);⑤ 三文档重编译 21/21/3 页 0 缺字;verify_consistency 22 项全过;⑥ 待办(作者):Reporting Summary 终稿、基金/致谢/贡献、Zenodo/GitHub/Code Ocean 创建、审稿人邮箱核实、presubmission enquiry 发送 | ✓ |
| D-44 | 写作表达 W1–W9 + 补充文稿适配 S1–S11 + 封面信 CL1–CL7 | ① W 系列 9 条全执行（主文 3,486 词 ≤3,500；摘要 143 词；Discussion 三部分收尾无小标题；Fig1 解读句；reservoir 语言清除）；② S1 SI 逻辑重排（N1–N19 顺序 + SI Discussion 标题移至 N19 后）；S2 表格编号规范化（44 文件重命名 Supplementary_Table_NN_*、SS 错拼 23 处 + Table SN 短格式全部改 Supplementary Table N、SHA256 重算 44 项一致）；S3 每 SI 图单页 + Gin 宽度约束；S4 SI-N7 精简为方法细节（去主文重复 prose）+ 主文补 SI-N7 引用；S5 SI_MAPPING_TABLE.md 生成（24 项 SI 全部 ≥1 引用,补 SI-N17 Methods 引用）；S6 S1/S2 矩阵改 Zenodo 表述 + SHA-256；S7 Code Map → GITHUB_README.md,SI 一行+链接；S8 INVENTORY_OF_SUPPORTING_INFORMATION.md（4 主图/10 ED 图/2 ED 表/2+1 SI 图/24 SI 项/26 表全清单）；S9 50% TF 子集真实重算（50 子集:median ρ=0.168 IQR 0.114–0.199 vs 全集 0.235;方向一致 median 283/286 range 162–286——SI-M1 原 '100% 保持' 声明夸大,已如实修正;FigS3 三面板图+图注）;S10 31,777=6,834+24,943 两来源显式化;S11 SI-D2 分工声明+第(5)条去重复;③ CL1 数字同步（JUN R² 0.28→0.007、词数 3,483→3,486、摘要 143）;CL2+CL7 De Domenico 注明 ref.15 + ORCID 核实当前单位（帕多瓦大学物理与天文系副教授,2021–）;CL3 审稿人声明（引用文献作者+无合作）;CL4 presubmission 声明在位;CL5 Code Ocean 承诺改为已核实版;CL6 reporting summary + inventory 承诺;④ 247→276 FDR 修复（Fig2B 图注、REPORTING_SUMMARY、verify_consistency needle）;⑤ 三文档重编译 22/21/3 页 0 缺字;verify_consistency 22 项全过;⑥ 待办（作者）:Reporting Summary 终稿、基金/致谢/贡献、Zenodo/GitHub/Code Ocean 创建、建议审稿人邮箱核实、presubmission enquiry 发送 | ✓ |
| D-43 | B 系列核心内容维度（P0 数字矛盾 + 逻辑链 + 新分析） | ① 数字真理表（results/NUMBER_TRUTH_TABLE.csv,89 行,主文/SI/cover/图注从此取值）;② D1 术语统一（239-gene scaffold 全链）;③ D2 FDR 三口径定义：raw BH=276（原 247 为 p×N 误标,全链修正含摘要/图注/cover/enquiry）、MAD rank-partial=261、增殖 rank-partial=276;④ D4 图号修正（sample-flow→Supplementary Fig 2;GSE25066→ED Fig 9）;⑤ D7 两种 MAD 控制命名;⑥ L9 SI-N2 改名 Exploratory directional analyses;L10 DirectLiNGAM 移主文只留 SI;⑦ L3 拓扑 vs 实用增量分解;L4 \|w\|理由+signed 敏感性(SI-N16);L5 归一化拉普拉斯对比(SI-N18,CV 0.019 vs 0.039,药敏 ρ −0.13 vs +0.23);L6 z-score reference-cohort 提前定义;L12 2×2 效应表入 Discussion;⑧ 新分析:PRISM 验证（487 系×1,482 药,无关联,SI-N19+Discussion 如实报）、表达置换（B=100,信号消失 p=0.000,SI-N14）、signed 敏感性;⑨ L13/L15 已满足（nomogram/NER 压缩）;⑩ L7 补全：decoupleR mlm/true-ulm/wm 三变体 + activity 熵 + JUN activity 单变量（SI-N16 重写,药敏方向均与 NetITH 相反或无关,仅 JUN-wm 262/286 较弱同向）+ signed-edge 敏感性实测（514/613 激活边,ρ=0.841,药敏 283/286 正/263 FDR）;⑪ 主文 3,499/3,500;重编译 22/20/3 页 0 缺字,verify 22 项全过 | ✓ |
| D-42 | Reporting Summary 要点起草 | results/submission/REPORTING_SUMMARY.md（875 词）:Section 1 研究设计（样本量全队列+QC 后数字、排除标准、复制=稳健性+外部迁移+全量重跑、随机化/盲法 N/A+理由、无野外工作）;Section 2 统计与可复现（软件版本/DepMap 26Q1 SHA、检验清单、效应量、伪重复声明、数据/代码可得性）;Section 3 适用类型勾选（公开临床数据二次分析无需伦理,其余 N/A）;manifest/SHA256 更新;作者需按投稿系统表单终稿 | ✓ |
| D-41 | 可复现性附件装配（按建议） | REPRODUCIBILITY_REPORT.md（24 项复现 + 18 项修正对照表）纳入 submission 包;DATA_PACKAGE_MANIFEST 新增 Repro 章节（8 类 rerun 输出路径）;SHA256_MANIFEST 全包重新生成（131 文件）;cover letter 增加 reproducibility-evidence 声明;verify 22 项全过 | ✓ |
| D-40 | 全量代码重跑验证（用户要求,拒稿风险排查） | 备份 results_backup_rerun_20260817 后分批重跑核心链（GDSC/TCGA NetITH、meta、CRISPR、扰动、GRN、单细胞、共表达、compendium、校准、DCA、GSE25066、DrugComb×2、Visium、甲基化、ITH、中介、phospho、P1 nested CV、tfcomb、rewiring、EMT）；**24 项关键数字完美复现**；**17 项孤儿数字修正**（CRISPR 3,456/14/NCKAP1L→18,435/109/FERMT2；伪时间 0.237→−0.015；IMvigor OR/HR 更新；Teschendorff 0.067→0.193；rewiring 413/94%→656/98.5%；EMT/stemness/DTP 更新；JUN R² 0.474→0.28/0.007；4-TF in-sample 0.74→0.05(LASSO)/0.71(RF)；800-TF ρ 0.181→0.205；模块 52.5%→~50%；NER-1 d 1.29→1.69；oxaliplatin 0.57→0.63 等），全链同步（主文/SI/图注/图脚本/表文件/cover/enquiry）；Xenium 重跑成功（首次并发环境崩溃,复跑后 p=2.07e-95/ρ=−0.0909 与稿件逐位一致,输出 spatial_xenium_netith.csv）；top-1k Lasso 重跑完成（in-sample R²=0.34/CV 0.21,稿件 0.10 已修正;SI 4-TF in-sample 0.05/0.71 修正）;生成 results/RERUN_VERIFICATION_REPORT.md；重编译 21/19/3 页 0 缺字,verify 22 项全过 | ✓ |
| D-39 | DepMap 26Q1 版本审计（稳健性复算） | ① 溯源：分析所用 Chronos 文件（SHA-256 e610a4ce…5b89e）经 paralog_sl 项目 26Q1 清单+配套文件规模（表达 1,673/CNV 1,929 系）证实为 **DepMap 26Q1**（下载时最新稳定版；官方一年两发 26Q1/26Q3），原稿 "23Q4" 标注为历史错误，全稿（主文/SI/cover/manifest/ENVIRONMENT）更正为 26Q1；② 精确复算 differential dependency（中位数切分/Mann-Whitney U/BH FDR/std>0.05）：**605 匹配细胞系、18,435 基因 tested、129 FDR<0.05、最大效应 FERMT2 d=−0.638/PTK2 −0.566**——发现并删除无分析来源的旧稿数字（3,456 tested/14 FDR/NCKAP1L d=−1.56）；③ Table S4 文件错配（实为突变×药物交互）已替换为真实结果；图脚本标题/EDFig2/Fig3B 图注/主文 bullet/Methods/SI-N7 全链同步；④ 新增 SI-N17 版本审计段 + master_results/verify 更新；重编译 21/19/3 页 0 缺字，verify 22 项全过 | ✓ |
| D-38 | NCS 规范核查清单 F1-F16 + C1-C10 全执行 | ① 文献：CellOracle→Nature 614:742-751(2023)、Dictys→Nat Methods 20:1368-1378(2023)、新增 West 2012/Banerji 2015/T&S 2010/decoupleR 2022（46→50 条，全稿重排闭环 1-47 正文+48-50 SI-only）；C3 封面信 De Domenico 姓名修正；② "239-TF"→"239-gene (64 TF + 175 targets)" 全链；③ ED 升格：12 SI 图→ED Fig 1-10 + Supplementary Fig 1-2（空间/样本流），Table 1→ED Table 2（主展示 4 图），ED Legends 入主文，manifest/图脚本同步；④ F1/F2 删 INTRODUCTION 标题+answer-in-brief 移入 Results 首段；⑤ F4 主文 3,559→3,322（nomogram 1 句/空间段/NER 数字精简）；⑥ F9-F12 Fig. 统一/基因斜体/公式(1)；⑦ F13 作者信息（朱涛/单位/ORCID）入主文；⑧ P1 分析：TF activity(decoupleR ulm)基线（药敏 ρ=−0.098 vs NetITH 0.232,SI-N16）+ 中介 bootstrap（median 14.8%,274/286 CI excl 0）替换 Sobel；⑨ C9 compendium 核验（355,941 细胞/167 samples/223 patients/9 型）；⑩ F8 主图图注 99-165 词；重编译 21/18/3 页 0 缺字，verify 22 项全过 | ✓ |
| D-37 | 用户最后两点建议执行 | ① presubmission enquiry 压缩重写为 170 词聚焦版（docs/PRESUBMISSION_ENQUIRY.md）：新指标 + 系统基准 + 核心结论"不可迁移性"负面/边界结果（286/286 方向一致但接近简单基线、JUN R² 0.474→0.009、生存不确定、DrugComb 无富集）+ 已完成刻画（零模型/基线/纯度深度混杂/数值表征）+ four-test 协议 + 直接提问"这一定位是否在 NCS 范围内"；内部 notes 如实声明解析刻画未完成（文本仅声称已完成部分）；② P0 核对：图 4D 冲突（已修复，官方库 6/11、1/11、p=0.75）与 SI 无图表（已重构为自包含 29 页 PDF）均已闭环，可先发 enquiry、待 P0 全清后再投 | ✓ |
| D-36 | D 系列补充文稿适配 + E 系列 Cover Letter + 24 项数字对照 | ① 24 项数字对照逐项核实（数据源重算）：DrugComb 4,100 药（4,520/4,468 均错）、JUN R² 统一 0.474、d=0.69（0.62/0.743 均错）、ρ=0.343、Phospho 0.52、C-index 0.51–0.58、all MV p>0.19（原 0.4/0.5 错）、9,702 肿瘤/737 正常、11,069 表达、Fig4A/Table S6 14→11 matched、93% novel、Fig S4 3,456、Five→Nine、Fig3A 681 限定、断点 4.7 全删、中介 188/153 统一（D-08）、甲基化熵 ρ=−0.108 正交性（D-04 用）；② D-02 断链 7 处修复 + SI-N15 模块节补建；③ D-03 图注升序+去重（SI 自包含重构）；④ D-04 孤儿项补引用（S14/S15/S23/Fig6D）+ 甲基化使用；⑤ D-05 校准/DCA 表加列+表注；⑥ D-06 nomogram bootstrap .632 校正（B=1,000 OOB,7 癌 C 0.637–0.783）+ HR CI + 事件数（TRIPOD 风格）；⑦ D-07 NCKAP1L 泛造血修正；⑧ D-01/D-09 SI 重构为自包含 PDF（封面/TOC/N1-15/M1-2/D1-3/12 图嵌入+完整图注/26 表/Code map），29 页 0 缺字；⑨ E-01~E-08 cover letter 全执行（DrugComb 零富集如实、计算科学定位段、display 计数、4 方向建议审稿人+回避声明、Code Ocean 政策、声明齐备、DepMap 版本理由、E-08 表述精确化）；重编译 20/29/3 页 0 缺字，verify_consistency 22 项全过 | ✓ |
| D-35 | C 系列写作表达 14 条全执行 | C-01 摘要重写（149 词：239-TF scaffold 限定 + MAD 对照 + ≈19 有效检验 + DrugComb 零富集 + four-test 呼应）；C-02 Introduction 5 段重构（点名 SCENT [16]/network entropy [20]/MAD 具体不足 + 缺口精确陈述 + 结论预告）；C-03 删 irreducibility 三重重复（段尾总结句 + Discussion 去数字）；C-04 nomogram 整句重复笔误修复；C-05 SI-N9 重复片段修复；C-06 标点/空格 5 处 + 缺句号 4 处；C-07 术语统一（tumour 全稿、Pearson r、IC50、代码变量自然语言化、Cohen's d 声明）；C-08 药敏段拆句（评审示例改写 + 有效检验数句）；C-09 五处节间过渡句；C-10 图表：Fig1 扩四联图（定义/分布/肿瘤 vs 正常正对照/零模型对照 p=5.7e-4）、Fig3 重排 8 panel 严格对齐 bullet 顺序（E 预测不足/F GRN 消融/G benchmark/H JUN）、图注与正文引用同步；C-11 Discussion 独立局限段（跨平台可比性/简单基线增量有限/无生物学重复，各配应对）；C-12 take-home 结尾段 + four-test protocol（摘要呼应）；C-13 CTRP/PRISM 如实表述（数据获取未落实）；C-14 词数管理：3,579→3,497/3,500（Nomogram/Calibration/NER/Discussion/Single-Cell/Spatial 等 6 处压缩约 280 词）；三文档重编译 22/13/2 页 0 缺字，verify_consistency 22 项全过 | ✓ |
| D-34 | 评审〇三对照执行（NCS 路线） | ① 随机网络零模型（GDSC，50 个配置模型网络，精确度序列/无自环/权重随机置换，混合充分性验证 null-null≈null-original 重叠）：真实 median ρ=0.232、286/286 正 vs 零模型 0.130±0.030、281.7/286（z=3.45 p=5.7×10⁻⁴，经验 p=0.00）——拓扑贡献显著但部分信号源自表达×度序列（SI-N14 如实分解）；② MAD 增量：GDSC ρ=0.335/TCGA ρ=0.225，MAD 偏相关后药敏 284/286 正（median 0.232→0.155）；③ 纯度（Aran 2015 五估计，|ρ|≤0.093）与深度（总 counts 代理 ρ=−0.114，每癌型中位 −0.025）无混杂；④ 主文 Benchmarking 补三对照一句 + §4 编辑残留修复（重复段 −47 词）→ 3,468/3,500；⑤ SI 新增 SI-N14；master_results +21 result id；⑥ 待办：A-10 投稿要件、presubmission enquiry 已起草（docs/PRESUBMISSION_ENQUIRY.md） | ✓ |
| D-33 | A-20 引言动态 GRN 句修复 + 主文本词数达标 | ① 修复 A-20 插入造成的 Introduction 重复/断裂句（CellOracle [4]/Dictys [5] 动态 GRN 重构法并入完整句）；② 主文本 3,517→3,498 词（≤3,500 NCS 限额，5 处无损压缩：GSE25066 句重构 −6、连续效应 I² 限定语删除 −3、More broadly 删 −2、(above) 删 −1、DrugComb 双阈值句压缩 −7）；③ 三文档重编译 MANUSCRIPT_DRAFT 22 页 / SI 12 页 / Cover_Letter 2 页，0 缺字；④ 附图同步（32 文件，._ 清理）；⑤ 待办：A-10 投稿要件（作者/ORCID/Reporting Summary）、A-20 剩余文献（CytoTRACE2/SCENIC+/Sharifi-Noghabi 正式版未确认未引）、B/C 系列 + 评审〇路线决策 | ✓ |
| D-32 | NCS 评审 A 系列第二批（A-01/02/04/07/08） | A-01 投稿类型→Article；A-02 标题定稿（评审建议版）+删副标题/Keywords；A-04 raggedright+IC50 替换；A-07 构造表→Extended Data Table 1；A-08 补充图全链重排 S1–S12（引用/文件/脚本/manifest）+ S14 图注补写 + cover 计数修正；重编译 22/12/2 页 0 缺字；待办 A-09/A-10/A-18/A-20 + B/C 系列 | ✓ |
| D-31 | NCS 评审 A 系列（学术规范 21 条，本轮执行核心项） | Fig4D 图注冲突修复；引文错标 A-11~A-14 修正；CERES→Chronos（A-16）；GSE131907 平台/样本数（A-17）；参考文献重编号 36 条 + Nature 风格转换 + 11 条新增真实 DOI（A-05/A-06/A-12/A-14/A-19 部分）；残留清理（A-03）；删副标题/Keywords（A-02 体例）；共表达重复段压缩（A-21）；待办：A-01/A-04/A-07/A-08/A-09/A-10/A-18/A-20 + B/C 系列 | ✓（部分） |
| D-30 | DrugComb 细胞系级验证 + 置换 bug 修正 | ① 细胞系级匹配（762 共享细胞系/10 对/257 单元）：any>10 观测 5 (1.9%) vs 度数匹配 null 9.68 (3.8%)，p=0.97——无细胞系级富集；② 发现 str.split 正则 bug（" + " 未转义致度数额全 0）：degree permutation 原 null=0/p=0.001 为假象，修正后 null mean=1.23/p=0.75；③ SI-N10 完整写入两级分析，主文稿"no strict-threshold enrichment"表述验证后仍准确；master_results 新增 5 个 result_id | ✓ |
| D-29 | DrugComb v1.4 官方库下载 + 度数匹配置换（审核意见 8 项补全） | 下载 Zenodo DOI 10.5281/zenodo.11102665（summary_table_v1.4.csv，193.2 MB，SHA-256 e08e3d35…037a2f，1,175,220 记录/64,186 对/4,468 药）；度数匹配置换（scripts/03_drugs_ner/run_drugcomb_degree_permutation.py）：154 预测中 11 对匹配，宽松阈值（any ZIP>10）6/11（54.5% vs 18.1% 全局，3.0x）、严格阈值（median ZIP>10）1/11（9.1% vs 13.1% 基线）；**旧 8/14 无法用官方库复现，已撤回**并在 §5/Discussion/SI-N10/cover letter/Fig4D 全部如实修正；置换检验（严格阈值）null mean=0 | ✓ |
| D-28 | P1 稳健性分析执行（④项） | ① PH 检验（scaled Schoenfeld，23 癌可检验，1 癌 BLCA 违反 p=0.013，Methods/SI 更新）；② 4-TF nested CV：GDSC 内 out-of-fold R²=0.041（原 in-sample 0.74 为过拟合），GSE25066 外部验证 ρ=−0.057（p=0.32）不迁移——§3/SI-N7/Discussion 全部如实更新，强化 limited reconstructability 结论；③ DrugComb 度数匹配置换：原始 DrugComb v1.4 库本地不可得，如实声明待下载后执行（SI-N10 已注明数据库重叠性质） | ✓ |
| D-27 | Online Methods 完整性 + Data/Code Availability + Cover letter 重写 + 对照表 | ① Methods 新增 Data Provenance/QC/统计假设节（数据版本/accession/纳入排除/重复处理/缺失/P值侧/Cox PH 未检验声明/LASSO 非嵌套 CV 声明/pseudoreplication/空间自相关/退化网络/伦理）；② Data Availability 与 Code Availability 分开两段（含 reviewer-accessible private archive 声明）；③ Cover letter 重写压缩至 444 词（推荐核心段落、Analysis 类型、RE 表述、database concordance、DCA/nomogram 弱化删除、3,482 词、reviewer archive）；④ MAPPING_TABLE.md 主文-SI-脚本-数据对照表（12 行）+ master_results/verify_consistency/SHA256 引用 | ✓ |
| D-26 | 逐章节修改 7–12（审核意见） | §4：GDSC-tumor paradox→limited transferability of cell-line regulatory determinants，expression/activity/coefficient/variance-explained 四层区分；§5：NER→hypothesis-prioritization workflow、external validation→database concordance、6,175=C(20,2..4) 规则说明、CRISPRa JUN/FOS 降级；校准：harmonizes marginal distributions（删 enabling-trained-models 声称）；单细胞：co-expression "directional but statistically inconclusive"、伪时间细胞非独立声明；空间：single-section case studies、删活检推论（systematically underestimate 删除）、效应量优先；Discussion：删/弱化单基因疗法声称、route-from-paradox、causal contribution、first-of-its-kind（已在 cover letter 早前处理）；"paradox" 全稿 0 处（主文/SI/cover）；主文本 3,482 词、摘要 139 词 | ✓ |
| D-25 | 数据审计工程化（审核意见推荐流程） | ① master_results.yaml（33 个 result_id，全部从源文件自动提取）；② scripts/08_tests/verify_consistency.py 自动一致性测试（22 项全过：master 可复现/正文-SI-cover 数字交叉/图例 n vs source data/manifest 精确路径存在性）；③ SHA256_MANIFEST.txt（105 文件）；④ ENVIRONMENT.txt（Python 3.12.7 + 包版本 + 种子 + 数据版本）；⑤ FigS14 样本流图（GDSC/TCGA/GSE25066/IMvigor210/单细胞各阶段真实数字） | ✓ |
| D-24 | 数据一致性 + 逐章节写作（审核意见第三/四部分） | 一致性：meta n 9,142→9,633/3,073、TCGA 样本构成解释（11,069=9,710 肿瘤+744 正常）、CRISPR 链条（18,530→17,931→3,456）、虚拟扰动统一 17,201、panel 224/5,000 逻辑重定义、单细胞 31,777 构成、S1–S26/S3–S11 统一、ρ>0 核对（min 9e-4 无 0）、PAX5 47.9% 改为可核实统计（median 0.18、rank 19/60）、cover 词数 3,499+口径；写作：摘要重写 150 词（审核意见框架）、引言四段重构（含三项预注册问题）、§2 改名+弱化悖论表述、§3 术语（expression-stratification/limited differential-dependency signal/limited cross-context reconstructability）、§1 补 normalized entropy + SVD 熵误差实测（0.016 bits）+ 800-TF 表述修正 | ✓ |
| D-23 | 标题修改 + P0-8 药敏稳健性分析 | ① 标题采用候选 B："NetITH quantifies context-dependent diversity of tumour regulatory networks"（主文稿/cover letter/manifest 同步）；② P0-8 新分析（scripts/01_core/run_p08_drug_robustness.py）：lineage 分层全部 20 系 median ρ>0、lineage 调整后 264/286 ρ>0、增量预测 ΔR²=0.003（正但小）、药物间 median |ρ|=0.43 / 有效检验数 ~19、CTRP/PRISM 不可得（如实声明为开放验证目标）；已写入 §2/Discussion/SI-N3 | ✓ |
| D-22 | P0 方法学问题十项（审核意见第二部分） | P0-1 已解决（上轮）+ 补充 eigvals 交叉验证与 L=Lᵀ/特征值非负单元测试；P0-2 删除 scale-free 表述（改 H/log₂r 说明）；P0-3 摘要/定义加 bulk proxy 限定（标题候选待作者拍板）；P0-4 命名体系（NetITH_bulk/coexpr/cell/E/Phospho）+ Methods Table S2 构造表；P0-5 reference-cohort 表述 + 校准交叉说明；P0-6 unsigned 声明 + edge-level sign-reversal 限定；P0-7 meta 重算（真实 Cox SE、Hartung-Knapp CI 0.645–1.062 p=0.130、leave-one-out HR 0.79–0.89）、正文表述"方向性保护但不确凿"；P0-8 药敏表述谨慎化（residual confounding 声明，SI-N3 lineage 分析注明）；P0-9 因果章节改名 Exploratory directional analyses、删 49% causal 声称；P0-10 不可约性拆分（计算不可约 vs 统计可预测 vs 跨平台不迁移） | ✓ |
| D-21 | 图表规范 + 参考文献扩充（审核意见第 4/5 部分） | ① 图重组（v2 脚本 generate_manuscript_figures_v2.py）：Fig1 方法/分布、Fig2 临床关联（RE 明确标注）、Fig3 鲁棒性 7 面板、Fig4 NER hypothesis-generation；空间（FigS12 单样本警示）、校准/DCA/nomogram（FigS13）移出主图；正文图引用补全；图注 v3.0 系统化（样本量/误差条/检验/P 值/点含义/重复警示）；② 参考文献 13→28 条（Crossref/DBLP 真实解析：TCGA/GDSC/DepMap/IMvigor210/GSE131907 数据论文、von Neumann 图熵 Minello、Banerji 肿瘤 network entropy、Hartung-Knapp、BH、Scanpy/DPT/scikit-learn/SciPy/lifelines、Eferl AP-1），正文 [1]–[28] 全部闭环（每条被引、每引有表）；CollecTRI 版本说明（982/1,186 TFs、239 筛选）；SI 引用编号化；cover letter 创新性表述按审核意见修改 | ✓ |
| D-20 | 结构规范（审核意见格式项） | Results 9 标题改描述性、Discussion 6 连续段、删全部内部信息（Status/页脚/Checklist/路径）、正文与 SI 的 §N 引用改写、Methods 数据可得性通用化；三文档重编译 18/11/4 页 0 缺字；主文本 3,299 词、摘要 147 词 | ✓ |
| D-19 | eigvalsh 数学定义修复 + 全量重算 + 数字同步（v5.7） | ① 审核确认：有向 TF→target 邻接未对称化即用 eigvalsh（静默取下三角），全部 bulk/单细胞数字失效（EIGVALSH_AUDIT.md）；② 11 脚本补丁 A=A+Aᵀ + 回归测试（test_index_invariance.py）；③ 恢复丢失共享输入（focused_genes_collectri.txt 239 基因、collectri_net.pkl）+ 历史结果备份（results_backup_pre_rerun/）；④ 三批重跑 39 脚本 + 图重生成（26 PDF + FigS11）；⑤ 数字同步：GDSC med 4.53→5.70、TCGA 2.54→2.96、286 药 FDR 118→247、meta RE HR 0.886→0.827 (p=0.121)、FE 0.869→0.852 (p=0.023)、I² 58.7→60.0%、显著癌种（KIRC/LAML/LGG/LUSC/KIRP 保护；OV/BRCA/PAAD 风险）、GSE25066 OR 1.28→1.27、治疗分层叙事重写（treated HR=0.845 p=0.081 / untreated 1.002 / int p=0.54）、单细胞 d 0.743→0.62、共表达 ρ 0.30→0.34、虚拟扰动 206→0 基因、GRN 消融 14.7%→0.74%、Phospho 226/286 结论反转（如实改写）、增殖中介 median 6.7%、DCA（BRCA/CRC/KIRC 正、BLCA/HNSC/LUAD 负）、校准 2.79→0.002、TMB 连续 I² 0% vs 70.2%；⑥ SI 补全 6 处表格 + 数字同步；⑦ cover letter 词数/数字/表述修正；⑧ 版本 v5.7 + 三文档重编译（0 缺字） | ✓ |
| D-18 | 主文本回填至接近 3,500 词 + Methods→Online Methods + Word/TeX 转换 | ① 主文本 1,694→3,425 词（第三轮回填：INTRO 368 / §1 356 / §2 607 / §3 417 / §4 190 / §5 291 / §6 134 / §7 167 / §8 118 / §9 217 / DISC ≈530；仅用已验证数字，SI 不重复，交叉引用保留）；② ## METHODS → ## Online Methods（正文无 "see Methods" 遗留）；③ 版本 v5.5→v5.6（Status/页脚/提交清单）；④ paper-typeset 转换：results/submission/MANUSCRIPT_DRAFT.docx（34,803 B）、MANUSCRIPT_DRAFT.tex（61,296 B）、conversion_record.md（英文文件名；pandoc 3.7.0.2 + xelatex TeX Live 2026；docx 二进制无法字符级校验、tex 英文稿跳过汉字比对，源 md5 未变）；⑤ 稿件全英文：SI 附件 20 处中文标题/说明英文化，主文稿/SI 零中文残留 | ✓ |
| D-17 | 主文本压缩 + SI 下沉 | 主文本 7,612→1,694 词（≤3,500 NCS 限额，全节达标）；新建 results/submission/Supplementary_Information.md（29.9 KB，SI-Methods/SI-Results/SI-Discussion，细节全部搬移）；交叉引用 SI-M1..N13、SI-D1..D3 全部命中 | ✓ |
| D-9 | 待办（作者决策项） | ① 是否按"跨样本 \|ρ\| 共表达"公式重算 bulk NetITH（option a，替代 D-3 的 option b 路线，重算将改变全部数字）；② 免疫队列（POPLAR/OAK、CheckMate）独立复核免疫臂方向；③ 数据/代码沉积（GitHub+Zenodo） | 待作者 |
| D-85 | academic-paper-reviewer 终稿评审后修订(按用户指示执行) | ①新增 lineage 校正分析脚本与结果(raw 0.230/277 FDR → adj 0.052/5 FDR,267/286 正),abstract/Results/Table1/SI-N3/CL 同步。②定位降级为 four-test audit list illustrated on one score(标题/摘要/正文/CL),补 ROC AUC=0.4、control panel 仅校准方向检测;构造 caveat 写入 abstract/Intro/Limitations。③R3 可读性:Definition 操作化(谱分散/最大熵 7.9 bits/范围差异来源)+命名句;摘要与引言重写并补齐引用(58/58 全引,引言不再零引用,11 条原未引 refs 归位)。④R1-M2 单细胞归因 NetITH_E+p/CI 口径;R1-M3 compendium 成员重叠披露;R1-M6 joint topology+sign null / rank-equalized;R2-M4 benchmark/census caveat;minor(S2/S10 引用、IMvigor、Table1、Fig2B、900 子集、SI Contents/SI-N21 位置、流程标签、Hlog₂n、selection-CV caveat 等)。⑤重建 MS 21/SI 43/CL 3 页,0 缺字,consistency 23/23,SHA 170 条;CL 长度口径改为 ~5,470 词,摘要 242 词。存档 `review_package_2026-11-29/POST_REVIEW_FIXES.md`。未做:selection-adjusted null、Test-4 冻结参数重校准、[dataset]/Zenodo DOI(明示在 Limitations/合规表) | ✓ |
| D-84 | academic-paper-reviewer 终稿模拟评审(用户要求) | 冻结 `results/review_package_2026-11-29/`(MS/SI/CL 快照+SHA);三席隔离上下文盲审:R1 技术(2/5,blocking:构造按结局选择/选择未校正推断)、R2 原创与重要性(2/5,blocking:checklist 校准不能支撑 reusable guidance)、R3 可读性(2/5,blocking:descriptor 未操作化/摘要&引言排除读者)。共识:阴性结果如实报告、构造透明、控制与可重复性好、Table 2 结构可用;共识阻断:checklist 校准非 Test-4 且样本/循环(二席)、构造选择使结论条件化(二席);另:R1 单细胞信号实为 NetITH_E、'independent'复现队列是 compendium 成员、lineage 校正只报方向计数/headline FDR 未校正、null 标签错位;R2 benchmark 替代表征与 census scaffold 混淆、gold-standard panel 措辞、8% nulls 达 286/286;R3 术语/缩写/包装。取证审计追加 F1–F5:引言无引用且 11/58 参考文献未被引、正文 5,064 词略超 5,000 指南、S2/S10 未在正文引用、无 [dataset] 引用、Zenodo DOI 未落。建议形态二选一:保留描述子+降级为'audit list illustrated on one score'(R2 route)或改造成方法/警示性论文;先做包装/定义修复再决定主张。报告:review_package_2026-11-29/REVIEW_PACKAGE.md | ✓ |
| D-83 | 作者信息/ORCID/基金/作者贡献更新(用户提供) | ①作者顺序按用户提供清单:Qingqing Mo(第一作者)、Pingbo Chen、Cheng Xu、Ya Wang、Ting Hu、Qian Sun、Tao Zhu(通讯);题名页补 7 位作者 ORCID、通讯邮箱,SI 首页与 Cover Letter 同步。②基金:USFC(NSFC)82403759(C.X.)、82403616(Y.W.)、新增 82403469(Q.S.);正文 Funding 与 CL 同步。③Author Contributions 改为 Q.M. 核心分析/制图/初稿、T.H. 数据整理与次分析、P.C./C.X./Y.W./Q.S. 数据与临床解读、T.Z. 设计/监督。④新建 results/submission/Author_Biosketches.{md,docx}(7 位作者信息表+6 份 biosketch;孙茜条目来源未标名,文件内注明待确认;朱涛未提供 biosketch 注明缺失;用户附图链接未嵌入)。⑤重建 MS 20 页/SI 43 页/CL 2 页,0 缺字,consistency 23/23,SHA 清单 170 条 | ✓ |
| D-82 | 排版:正文两端对齐(用户要求) | ①移除 `results/submission/latex_header.tex` 中的 `\raggedright`(原为审阅可读性禁断词),恢复 LaTeX 默认两端对齐;加 `microtype` + `\emergencystretch=2em` 减少河流/Overfull。②重建三份 canonical PDF:MS 19 页 / SI 43 页 / CL 2 页(两端对齐后各减 1 页),0 缺字、0 Overfull hbox;长行右缘直方图确认正文右缘集中于页边(MS 68%、SI 90%、CL 92% 长行恰好触右边缘),断词生效(17% 长行以连字符结尾)。③`latex_final/README_STATUS.md` 与就绪报告页数/排版说明同步 | ✓ |
| D-81 | BioHex 六合四轮独立一致性审查(用户要求) | ①第1轮(重构后初版):5/6 出席,4×INCONSISTENT+1×minor→确认 SI-M4 旧文本残留/S1–S28 索引/丢失 bullet/SR 0.217→0.232/Equation 缺编号/缺 MAD-800 277、SVD 0.022、JUN r=−0.53/摘要等 27 项。②第2轮(D1–D27 修复后):4×minor+1×INCONSISTENT(kimi 空输出)→修复 R1–R16(temozolomide d=0.85 统一、TF-activity 三重数值分标注、CERES→Chronos、指针/表格/筛选规则措辞、空间统计、SI-M2/SI-N11 边数等)。③第3轮(R1–R16 修复后):2×CONSISTENT+3×minor(glm 无输出)→修复 R17–R21(SI-N12 补 Moran's I=0.975/block-permutation p=0.726、AUC 指针、Table 2 T3 EL 例外、空间指针、persister 引用)。④第4轮(3 席):3×CONSISTENT。共 $2.30/1.72M tokens;全部先回源核验;各轮 final-report/transcript 入库;nvidia TLS、kimi 空输出、glm 无结构输出均记为缺席。最终:包内一致,可投稿;仅余 Zenodo DOI 与 acceptance 后 OUP 模板重排 | ✓ |
| D-80 | 审稿包执行:科学表述重构 + 期刊合规重构(用户授权裁决) | ①定位:标题/摘要/Introduction/Discussion 改为 characterized descriptor + four-test evaluation checklist;协议降级 provisional checklist,新增 Table 2(判据/状态),边界表改 Table 1。②构造:两 Laplacian 共同报告;删 precondition/not-tuning 矛盾;dynamic-range 按 laplacian_comparison.json 重写;符号分解重标为嵌套构造(0.006/0.174/0.232;25%/72% 非可加),SI-N14e/S4 同步。③Test 4 改 external-system transfer;GSE25066 OR 1.27→0.86 与 JUN refit 移出为敏感性;冻结系数迁移 ρ=−0.06。④一致性 20 项(Fig1 positive control/12,687→12,082/MAD-800 277-272/扰动 −0.311 283/4TF R²/compendium 9-7/0.232-0.235/Table28→21/equation 1/S16 注释/占位符/SI-D2 四限/GDSC microarray/31,777 口径)。⑤合规:主文≈4,920 词(≤5,000);Methods→SI-M4(2,463 词);数据可用性改 accession 清单;ML 子节;Original Paper;Cover Letter 重写(210 词/AI/display items)。⑥构建:canonical PDF 19/43/2 页(两端对齐) 0 缺字;consistency 23/23;latex_final 标 style draft;SHA 清单 167 条 | ✓ |
| D-79 | 图方法可追溯性收尾 + 真 DirectLiNGAM 敏感性 | ① **ED Fig 1/SI-N2 方法纠错**(P0):代码实为手写 PC 骨架(Fisher-z 偏相关,α=0.01,条件集≤3)+LiNGAM 风格残差方向规则,非 DirectLiNGAM;变量为 6 个预指定 AP-1/STAT TF + NetITH + 14-gene 增殖 metagene + 50 药 lnIC50 中位(n=572 complete cases),非 239 基因矩阵;15 边 = 7 TF–TF + 7 TF–score + 1 score–score(10/15 AP-1 源);"confidence"→directionality margin;NetITH 确定性函数入射边披露;图内标题(FigS7)/SI-N2 标题与正文/S7 图注全部改写。② **真 DirectLiNGAM 敏感性**(lingam 1.13.0,同 9 变量/n=572):23 条边,15 对骨架全部复现(undirected 15/15),但方向一致仅 6/15(9 条反向,如 JUN→FOS vs FOS→JUN),AP-1 源 10/23;写入 SI-N2 与 S7 图注,明确方向仅作规则依赖的探索性排序;结果 `results/depmap/ext_d1_directlingam_sensitivity.{json,md}`。验证 19/19 图通过;LaTeX(44/59 页)与 legacy(25/40 页)重建,0 缺字(legacy 保留 hyperref 书签警告) | ✓ |
| D-78 | BioHex 六合六席裁决执行(4 项遗留取舍,用户批准) | ① **Fig3H 重画**(P0):面板改为 GDSC in-sample R²=0.28 vs TCGA 匹配定义泛癌 R²=0.126 + 33 癌种逐点(中位 0.173,虚线);撤 0.007 柱;数据源 `results/tcga/jun_transfer_fixed_network_summary.json`、`tcga_jun_activity_r2_per_cancer_fixed.csv`;图注改为"两柱均为队列内同定义重拟合、非跨队列迁移 R²;0.007 为定义不匹配并已不再展示";truth-table 更新(0.007 行退役,新增 MATCHED 0.126/PER_CANCER 0.173/EXPR_FIXED 0.028)。② **ED Fig 4B(今 S10)CI 标注**(P0):面板改为 "PAX5 · strongest of 45 TFs (selection-unadjusted) · 82.2% mediated (indirect 0.158/total 0.192) · bootstrap 95% CI [0.10,0.23] for the indirect effect, not the proportion";图注区分 57 TF×50 drug 药级筛选。③ **SI-N15** 补一句固定构造表达层中位 0.028,说明 40 倍对比主要是定义而非构造差异。④ 六席档案 `results/biohex/runs/20261126-225944-debate-…/{final-report,leader-brief,transcript}.md` 入库 | ✓ |
| D-77 | ap-reviewer 正式5席面板审稿(Major Revision)+36条路线图全执行+null三件套1000抽+D-72复查 | ①面板(academic-paper-reviewer v1.11.1 full):5席独立+编辑合成(reviews/netith-review/ap_reviewer_20260913/,7文件);编辑决定Major Revision+期刊分流(GB转投/Bioinformatics大修);DA三CRITICAL裁决:C1标题partly transferable→validated、C2贡献空心化→adjudicated-and-rejected、C3协议校准循环→validated。②A类8项:A1裁剪谱归一化披露(ε=0于80.3%样本/条件中位1.97%/最大18.3%;重归一化变体0.232→0.157如实报告,SI-N18专段);A2三null全1000抽(重连0.140[−0.014,0.237] p=0.002;符号置换999/1000有效0.006 p=0.001 z=4.24;配置模型0.127±0.031[0.002,0.215] p=0.001 z=3.35,方向一致性p=0.08如实披露);A6全量286药ΔR²=0.0019(中位0.0011,286/286正,Wilcoxon p=1.2e-48;原30药抽样0.003全链替换);A8 R↔Python ρ=0.999999。③信息增益分解纠错58%/42%→25%/72%/3%(主稿+SI+FigS4图注+图件重出)。④B类10项(标题改characterized+four-test protocol/摘要负结果前置/有效维度降格spectral dispersion/构造伪影软化/协议为交付物/so-what段/临床ROI门槛/nomogram-DCA降格/单细胞NetITH_E限定/context-dependent描述性)。⑤C类9项(SI-D2 GSE25066矛盾修复/引用51-59逐条核验补入,Li未核验不加/compendium治疗状态/TCGA溯源统一Xena EB++ 11,069——正文旧写TOIL 10,535与实际管线不符已修/JUN图例复核已同步/Fig2B图注有效检验caveat/构造名标注/IMvigor MV入表/31,777两来源显式化)。⑥D类9项(封面信重写Bioinformatics/标题摘要协议价值句/arena限定/模块改名AP-1-Stress-immune-TF/cohort-referenced/命名错位标注/Laplacian自由度披露/SR correlation-scaffold正文标注/边界知识段)。⑦D-72复查:PRISM归因/E2/L94-95/FigS5/Discussion协议限定/种子修复六项完好;修复3处回归(README×2+release+submission四件套旧标题与新标题同步+BiB→Bioinformatics全链重定向,enquiry标记superseded;SHA256清单重生成145文件)。⑧验证:三文档重编译23/38/3页0缺字、verify 23/23、19图全过;Fig1D/FigS4重出(新null与新分解)。 | ✓ |

---

## 2026-11-28 — 审查报告 §4.1–4.3（P0/P1/P2）修改执行记录

**P0（投稿前必须修复）**
- P0-1 路径一致性：`scripts/08_tests/verify_consistency.py` 全部改为读取 `results/submission/source_data/` 与 `results/submission/tables/`；`results/master_results.yaml` 全部 source 字段更新为新归档路径；`results/submission/DATA_PACKAGE_MANIFEST.md` 的 66 个精确引用全部指向现存文件；`scripts/07_figures/generate_manuscript_figures_v2.py` 数据路径归档化（Fig1/Fig2 已从归档数据重新生成验证），对未归档的原始数据依赖（GRN ablation / Xenium / Visium OV）保持 fail-fast 并给出重生成指令。
- P0-2 统一核心定义：`master_results.yaml` 新增 `primary_definition` 块（bulk 公式 w·|z|·|z′|、z-clip=3、未归一化 Laplacian、ln(IC50) 读出声、敏感性菜单）；`README.md` 新增 "Primary analysis definition (fixed a priori)" 表。
- P0-3 恢复自动化核对：`verify_consistency.py` 24 项检查全部 PASS（含 BH-FDR 重算 276）；新增 `.github/workflows/ci.yml`（pytest + index-invariance 回归 + verify_consistency）；本地 `pytest tests/` 26 passed。

**P1（统计与报告强化）**
- P1-4 效应量透明：正文 Drug sensitivity/Discussion/Limitations 增加"286/286 方向一致 ≠ 临床效用"声明；SI-N5 注明未估计 time-dependent Brier/calibration slope 的原因（需统一治疗的外部随访队列）。
- P1-5 敏感性统一报告：SI 新增 SI-N0 "Primary definition and pre-specified sensitivity menu"（归一化 Laplacian、AUC、activation-only、z-clip、TF 子集、co-expression 六项）。
- P1-6 随机效应与异质性：Methods 补充 meta 亚组/meta 回归未执行的明确范围说明（治疗记录不完整），并交叉引用 SI-N6 同系统分层；现有 LOO/HK/Egger/I² 表述保持。
- P1-7 免疫分析口径：Discussion 固定为 "resistance-direction trend reported for transparency, not interpreted as treatment benefit or harm"。
- P1-8 图质量：`generate_manuscript_figures_v2.py` 统一 `figure.dpi=300`、`savefig.facecolor=white`；图注中的 n/CI/检验名已在此前版本补齐。

**P2（扩展方向落文）**
- 主文 Discussion 未来优先级更新：机制扰动验证（CRISPRa/CRISPRi JUN/FOS）、预注册独立队列（I-SPY2、GeparTrio、POPLAR/OAK）、面板代理、统一熵家族。
- SI-D3 扩展：新增机制扰动验证（含 Replogle 2022 公共 Perturb-seq）、迁移失败分解（平台/纯度/组织异质性）、单细胞因果建模（L-R/velocity/多切片空间）、统一熵家族（vN/Shannon/Rényi/结构熵）四条未来方向。


---

## 2026-12-05 — Nature-style 模拟审稿（nature-reviewer skill）

按用户要求，用 `nature-reviewer` 技能对当前提交包（主文 + SI + cover letter）做三席互盲
Nature-style 模拟审稿，另加冻结后综合。包在 `results/review_package_2026-12-05_nature/`：
`REVIEW_PACKET.md`（冻结输入包）、`MS_SNAPSHOT.md` / `SI_SNAPSHOT.md` / `CL_SNAPSHOT.md`（含
SHA-256 锁）、`R1_report.md` / `R2_report.md` / `R3_report.md`（三席独立报告，冻结于
`REPORTS_SHA256.txt`）、`REVIEW_PACKAGE.md`（setup + 三份全文 + 综合 + risk）、
`REVIEW_SUMMARY.md`（一页摘要）。

结论：三席一致认可阴性/边界刻画可信、构造控制与透明性突出；但认为本文按 Nature-style 标准
未建立 outstanding importance 或 interdisciplinary readership 案例（目标刊为 Patterns，该定位
更合理）。无一议题达到两席共同 Blocking；R1-M1（构造选择范围 + 第二面板独立性，影响唯一
阳性药物关联声明）仅 Reviewer 1 标 Blocking Yes，R2/R3 对同一底层问题标 Major 但非 blocking。
共同主要问题包括：归一化 Laplacian 选择未纳入 selection-adjusted 推断而摘要/CL 称
"survives"；前场/CL 比正文更强、更独立；四测 audit list 校准不足（7 人控制面板、2 阳性、
summed ROC AUC 0.4）；原创性缺乏 matched-construction 对照；广泛读者前提缺证据；非专业可读性
最弱；SI/CL 计数与生存分析口径多处不一致。详细修改清单与 risk/unsupported claims 见
`REVIEW_PACKAGE.md` 与 `REVIEW_SUMMARY.md`。

---

## 2026-12-05 — Nature-style 审稿后 P0 一致性修复

按 `results/review_package_2026-12-05_nature/POST_REVIEW_ACTION_PLAN.md` 执行 P0（不需要新数据/不改变科学结论的）修复：
- 计数与导航：正文/CL 改为 28 notes、30 rendered tables；SI Contents 注明 30 张渲染表与 Table 28 未使用、SI-N0 为导航注；SI-N21 移回 Notes 数字序列（N20→N21→N22）。
- 生存分析口径：SI-M4 改为描述主分析（per-SD、unpenalised、20 癌种、7,822 患者，HR=0.953 [0.896–1.013], p=0.118，PH 违反 2 个 BLCA/BRCA），26-type 旧规范降为敏感性分析；SI-M4 统计假设段同步。
- 预注册时间线：SI-N0 明确 sensitivity menu 先于结果固定，非归一化主构造选择为事后（见 Definition 与 SI-N28）。
- 单细胞措辞：SI-N11 的 "abstract" 交叉引用与 "two independent cohorts" 改为 GSE120575 外部、GSE72056 为 compendium 成员。
- 前场/CL 校准：Summary 补 "survives split-sample selection among z-clip/sign variants … absent under normalized Laplacian" 与 CTRPv2 carry-over 措辞；Highlight 改为 dispersion baseline + growth-rate correction；DSML 拆分 descriptor 与 audit list；CL 统一 127-word summary、改用主分析 HR=0.953、补 normalization 选择在 selection set 之外；CL "transferable contribution" 改为 "proposed contribution"。
- 表格：Table 1 增 n.s. 定义；Table 2 Test 1 拆分 null 与 selection-adjusted 两个 estimand。
- 重建 canonical PDF：MS 24 页 / SI 51 页 / CL 3 页，0 缺字；verify_consistency 32/32；SHA-256 manifest 175 条。
- 未执行（需新分析或用户决策）：normalization 纳入 selection-aware 分析、独立系统验证、audit-list 扩校准/matched comparison、glossary/legend 全量改写、focused-set 计数表、NER 系数、reconstructability 统一 CV、adoption-premise 文献定位与目标刊策略（见 action plan P1/P2）。

---

## 2026-12-05 — Nature 审稿后 P1（术语表/图注/节点边数表）与 P2 normalization 重分析

**P1（无需新数据部分，已执行）**
- 术语表与缩写：Experimental procedures 新增 "Glossary and abbreviations" 段，定义 NetITH 标签来源（非测量量缩写；ITH 仅指项目起源的 intratumoural heterogeneity，NetITH 不直接测量 ITH）、CollecTRI、construction/readout/panel/arena、四个变体及 TMB/CNV/GRN/CV/FDR/AUC/pCR/DRFS/OR/HR/CI/R²/LASSO/ZIP/n.s.；Figure legends 增加总说明并在图注内首次出现处展开缩写。
- 节点/边数核对：SI-M4 新增 "Focused-set accounting" 表，统一列出 focused set 定义（239 genes/658 edges）、GDSC（224/613）、TCGA（235/641）、GSE25066（213/567）、GSE20194（224/619）、单细胞 primary（266 genes/511 edges）与 co-expression（695 edges）、focused-set 选择数据集（239/62 TFs/415 edges）及空间 co-expression 变体（BRCA Visium 8,942；OV 7,081；Xenium 142）；正文 Definition 指向该表。

**P2（normalization 重分析，已执行）**
- 新脚本 `scripts/02_controls/run_laplacian_normalization.py`，用仓库 archived 实现重算两种构造：primary 精确复现（median drug ρ=0.232、286/286 positive、CV 0.039、range 5.05–6.73）；symmetric normalized Laplacian（abs-degree、eigenvalue clipping+renormalization）为 median ρ=−0.124、4/286 positive、CV 0.0014、range 7.68–7.75 bits。旧的 ad hoc 归一化汇总（3.80–7.44；CV 0.019；ρ=−0.127）在 SI-N18/Definition 标为 superseded，保留 provenance。
- 扩展 split-sample selection 至六个候选（原五个 + normalized）：`scripts/02_controls/run_construction_selection_splits_full_menu.py`；normalized 从未被选为 discovery-best（discovery-half median ρ mean −0.121, range −0.177 to −0.058）；selected held-out median ρ=0.258（95% 0.219–0.305）、optimism −0.004、null mean −0.003（95% −0.066 to 0.059）、selection-adjusted p=0.002（与五候选一致）。结论：关联不是上述六种构造选择的 artefact，但仍 conditional on construction family，因为 normalized 本身为 null。
- 文本同步：Results construction-selection 段、Summary、Limitations、Table 2 Test 1、SI-N28（六候选结果与文件指针）、SI-N18、SI-M4、Cover Letter。
- 重建：MS 26 页 / SI 52 页 / CL 3 页，0 missing glyphs，verify_consistency 32/32，SHA-256 manifest 更新。
- 仍未做（需新数据/决策）：独立系统验证、audit-list 扩校准/matched comparison、adoption-premise 文献定位与目标刊决策、NER 系数溯源、reconstructability 统一 CV 指标、GL 全量逐图注版本。

---

## 2026-12-05 — Nature 审稿后 P1 剩余项与 P2 扩展分析

- P1 reconstructability 统一 CV：新增 `scripts/02_controls/run_reconstructability_common_cv.py`，同一 5-fold split 下 expression 模型 OOF R²：JUN 0.030、4-TF 0.039、top-200 0.185、top-1,000 0.237；archived TF-activity 模型：JUN 0.270、all-TF linear 0.521、LASSO 0.525、RF 0.470。SI-N7、Results predictive-insufficiency bullet、statistical-assumptions 文本更新（区分 faithful reconstruction 与 modest predictive signal）。
- P1 NER 溯源：修正 SI-N10/SI-N7，说明为 60-TF TF-activity LASSO（61 非零系数；α 5-fold CV；in-sample R²=0.600、CV 0.525；`results/depmap/tf_lasso_coefficients.csv`），20 个最负系数 TF 的 6,175=C(20,2)+C(20,3)+C(20,4) 组合，ΔNetITH=Σβᵢ·ΔTFᵢ（±1 SD GDSC 表达）；top combo JUN+FOS+STAT1+ZBTB20。
- P1 exploratory 标注：IMvigor210 OS 标 nominal/exploratory；GSE20194 ER+ 已在 SI-N22 标注 nominal。
- P2 独立表达/响应 panel：`scripts/02_controls/run_ccle_independent_panel.py`（CCLE 18Q2 RPKM + NP24 24 compounds；234 genes/639 edges/1,076 lines）。log10(IC50) median ρ=0.065（17/24 正；8/24 FDR<0.05）；ActArea median ρ=−0.061（5/24 抵抗方向；8/24 FDR<0.05）；CCLE 重算 NetITH 与 GDSC NetITH 相关 ρ=0.43（632 lines）。已加入 Results 与 SI-N25，注明小样本/旧 panel 仅方向一致性。
- P2 matched-graph functional comparator：`scripts/02_controls/run_matched_graph_entropy.py`；同权重图上的 signaling-entropy 风格 random-walk entropy median ρ=−0.092（11/286 正；180/286 FDR<0.05 负方向），NetITH +0.232（286/286），构造相关 ρ=−0.31。加入 Construct Controls 与 SI-N20F，说明为同图 functional 比较而非外部算法重实现。
- Bigger picture adoption premise 由 "often adopted" 改为 "often proposed"，并声明未整理 documented adoption cases。
- 决策备忘录 `POST_REVIEW_DECISIONS.md`：PRISM 矩阵本机为 403 placeholder（无法重估）；audit-list 扩校准、adoption 文献检索、venue 选择、外部 prior-score 精确重实现为待决策项。
- 重建 canonical PDF：MS/SI/CL 页数与 0 missing glyphs、consistency、manifest 见构建日志。

---

## 2026-12-05 — PRISM 独立重估（R1-M1 独立系统验证）

- 重新获取 PRISM Repurposing 19Q4 secondary screen replicate-collapsed logfold-change 矩阵与
  treatment metadata（Broad cell-health 仓库 Git LFS；LFS object a358beb9...，91,620,551 bytes，
  SHA-256 校验通过；figshare 镜像 403）。数据位于数据盘 `data/prism/`，不进仓库。
- 新脚本 `scripts/02_controls/run_prism_independent_reevaluation.py`：用 CCLE 18Q2 RNA-seq 按冻结
  239-gene 构造重算 NetITH，与 PRISM 1,448 compounds 关联（554 PRISM rows → CCLE lines；234 genes/
  639 edges；≥30 lines/compound；BH FDR）。结果：独立重估 median ρ=0.007（784/1,448 positive；
  2/1,448 FDR<0.05）；同一响应矩阵上 carried-over GDSC NetITH median ρ=−0.017（560/1,448 positive；
  0/1,448 FDR<0.05）；旧 log2AUC 分析 median ρ=0.002（0/1,482 FDR<0.05）；CCLE 重算 NetITH 与
  GDSC NetITH 相关 ρ=0.43（633 lines）。独立重估确认 PRISM null，移除 carry-over 限制。
- 已更新 Results drug-sensitivity 段、SI-N19（新增独立重估段并修订 three-factor attribution 前言）、
  Cover Letter；`POST_REVIEW_DECISIONS.md` 将 PRISM 从“不可执行”移入“已完成”。
- 重建 canonical PDF：页数/缺字/consistency/manifest 见构建日志。

---

## 2026-12-06 — 剩余决策项逐项处理：audit-list 扩校准、adoption premise、venue、matched prior-score

- **Audit-list 扩校准**：新脚本 `scripts/02_controls/run_acceptance_calibration_expanded.py`，面板 7→11（4 literature-positive: proliferation, ER, immune-cytolytic, HER2-amplicon；7 negative: melanocyte, hepatocyte, adipocyte, keratinocyte + 3 random）。Test 4 sensitivity 0.5、specificity 1.0（exact-binomial 95% 下限 0.10/0.65）；新增 immune（OR 1.30, p=0.073）与 HER2（OR 0.91, p=0.52）未按预期方向 transfer；Test 2 specificity 0.57；Test 3 因缺 per-sample purity matrix 未扩。正文 calibration 段、SI-N21、CL 已如实更新为 11 人面板并报告失败 positive，不再宣称 sensitivity 1.0。
- **Adoption premise**：限定 web 检索未找到可引用 documented-adoption 案例；保留 softened "often proposed" 表述并声明未整理 adoption 案例（Option A）。
- **Venue**：决定保持 *Patterns*：Summary 142 词（≤150），Bigger Picture/Highlights/DSML 齐备，initial submission 允许 format-free；Nature-style 需要更强阳性结果。
- **Matched prior-score**：新脚本 `scripts/02_controls/run_matched_sr_teschendorff.py`，在相同 224-gene/613-edge CollecTRI 图上按存档 benchmark 公式实现 Teschendorff signaling-entropy rate：median drug ρ=0.222（286/286 positive）vs NetITH +0.232，construct Spearman 0.24 → 阳性关联并非 spectral-entropy 构造独有，本文 distinctive contribution 为 boundary characterization + audit list；已写入 Construct Controls 与 SI-N20G。仍余：bit-identical external pipeline replication。

---

## 2026-12-06 — 外部 signaling-entropy pipeline（SCENT）实际运行

- 下载并固定 SCENT v1.2（GitHub aet21/SCENT，commit 149687320240c34d5b4818e1d598730b1634e854，GPL-3，未转存），使用其 `DoIntegPPI.R` + `CompSRana.R` 与 HPRD PPI `net13Jun12.m`（8,434 genes）在 GDSC 表达矩阵上实跑；GDSC→Entrez 映射 17,201 genes、与 PPI 交集 7,864、最大连通子网 7,744 genes / 1,013 lines。
- 结果：SR 0.9029–0.9170（CV 0.0022）；median drug ρ=−0.263（13/286 positive；268/286 FDR<0.05）；SR 与 NetITH Spearman −0.19。即 published external pipeline 在其自身 PPI scaffold 上给出强负相关，而 Teschendorff 公式在 CollecTRI scaffold 上给出 +0.222 → 符号/强度依赖网络 scaffold，NetITH 阳性关联为 scaffold-dependent，非 spectral-entropy 构造独有。
- 脚本/输出：`scripts/02_controls/scent_external/{run_scent_external_pipeline.R,analyze_scent_external.py,README.md}`、`results/control/scent_sr_gdsc.csv`、`scent_sr_drugs.csv`、`scent_external_pipeline.json`。已写入 Construct Controls、SI-N20H、Cover Letter；决定备忘录中该 open item 关闭（caveat：非 matched-graph replication）。
