# Re-review 验证报告（Domain 席位 R2 · re-review 模式）

- **验证对象**：C1–C9（文档一致性与引用修补）＋ D4/D5（期刊适配与呈现调整）
- **比对基准**：首轮 Domain 报告（`domain_report.md`，2026-09-13）+ 修订路线图（`revision_roadmap.md`）
- **核验文件**：
  - 修订后主稿 `results/MANUSCRIPT_DRAFT.md`（330 行）
  - 修订后 SI `results/submission/Supplementary_Information.md`（387 行）
- **验证方式**：逐条回原文核对（引用修订稿原文片段 + 行号），并对新增参考文献 51–59 做了真实性与引用位置核查（含 3 条外部 web 验证）。
- **Calibration status**: `NOT_CALIBRATED`（角色分离不构成独立误差过程声明）。

---

## 一、逐条追溯矩阵

| 条目 | 首轮要求摘要 | 修订稿证据锚点 + 原文引用 | 裁决 |
|---|---|---|---|
| **C1** | 统一 SI-D2 与主文对 GSE25066 的矛盾解释（"构造伪影" vs "cell-line-specific"） | SI L231：*"An early analysis on a reduced construction … suggested higher NetITH with higher pCR (OR=1.27 per SD, p=0.13; MD Anderson subset OR=1.44, p=0.050; Supplementary Table 26); recomputation on the fixed 239-gene network reversed the direction to OR=0.86 per SD (p=0.29). **Both estimates are null, so the early trend reflects the construction change and neither version constitutes evidence for a within-system reversal of the GDSC resistance association** (main text)."* 与主稿 L52 *"The earlier opposite-direction trend therefore reflects the construction change — both estimates are null — and is not evidence of context-dependent reversal"* 一致。旧短语 "cell-line-specific" 全文检索 0 命中（首轮曾出现于 SI L229，现已删除）；摘要 L21 的 "proved to be a construction artifact" 已改为 "reflecting a construction change"（L21）。 | **落实** ✅ |
| **C2** | 补齐缺失引用（PRISM / CytoTRACE / Aran / Haibe-Kains / CTRP / 复现队列） | 9 条新增引用（参考文献 L321–329，均为真实文献）：**[51] Corsello 2020**（PRISM）→ 引于 L50；**[52] Gulati 2020**（CytoTRACE）→ L108；**[53] Aran 2015**（纯度）→ L42 *"NetITH is orthogonal to five published purity estimates [53]"*；**[54] Haibe-Kains 2013** → L50 *"cross-screen inconsistency … documented for large pharmacogenomic studies [54]"*；**[55] Rees 2016**（CTRP）→ L94 *"the CTRP pharmacogenomic panel [55]"*；**[56] Sade-Feldman 2018** → SI L285；**[57] Biermann 2022** → L126；**[58] Pozniak 2024** → L126；**[59] Xue 2022** → SI L285/L291。**但** SI L285/L291 仍引 *"GSE123139 (Li et al., Nat Med 2019)"*，而参考文献表无任何 "Li" 条目（表止于 59）。 | **部分落实** ⚠️ |
| **C3** | 单细胞 compendium 治疗状态/同源性逐一核验 | 主稿 L126 新增披露：*"Several constituent studies profiled pre-treatment tumour samples (Tirosh [32]; Jerby-Arnon [33]); treatment status and outcome harmonization follow the collection curators' definitions [29] (SI-N15)."* 承认治疗前队列存在，并新增 Biermann [57]/Pozniak [58] 两个构成研究。**但**：(i) 交叉引用 "(SI-N15)" 指向错误——SI-N15 是 "TF module structure"（SI L163），单细胞 compendium 实际在 **SI-N11**（SI L109–115）；(ii) 逐研究治疗状态（naive/on-ICI/post-ICI）与 Favourable/Unfavourable 赋值依据在 SI 中**仍未提供**（全文检索 "harmoniz"/"Favourable"/"immune-checkpoint" 均 0 命中），仅委托给 "curators' definitions [29]"；(iii) Biermann 2022 [57] 实为 treatment-naive，却未被列入 "pre-treatment samples" 披露（见新问题 3）。 | **部分落实** ⚠️ |
| **C4** | 样本数口径统一（10,535 vs 11,069；1,013 vs 1,420） | 主稿 L199 已单点调和：*"NetITH computed on the Xena pan-cancer RNA-seq matrix (EB++AdjustPANCAN, **11,069 samples including 737 matched normals**; TOIL RSEM TPM tumour expression described in Data Sources has **10,535 samples**)"*；L123 *"n=1,013 cell lines with matched expression; 1,420 lines in the GDSC2 panel"*。数字口径已统一并说明换算。**残留**：L124 把 11,069 样本矩阵标注为 "Toil RNA-seq Recompute, EB++ RSEMv2"，与 L199 的 "EB++AdjustPANCAN" 矩阵名不一致（见新问题 6）。 | **落实** ✅ |
| **C5** | 图 3h 图例 JUN R² 0.007 → 0.126 | 图 3h 图例 L255 现并列两值并加解释：*"JUN-only R²=0.28 in GDSC … versus the median per-cancer JUN-only R² across 32 TCGA cancer types (0.007; … expression …; SI-N15). Re-estimated under the fixed 239-gene network with the matched edge-contribution definition, TCGA JUN-only R² is **0.126 pan-cancer (median 0.173 across 33 cancer types)**; the expression-level contrast in this panel (0.28→0.007) attenuates to ~2-fold when definitions are matched"*。0.126 已上图例。**残留**：32（L255/SI-N15 L165）vs 33（L65/L255）癌种数不一致（见新问题 5）。 | **落实** ✅ |
| **C6** | 图 2B 图例附加有效独立检验 caveat | 图 2B 图例 L243：*"276/286 drugs FDR<0.05 (Benjamini–Hochberg; **≈19 effective independent tests, drug-class level**; SI-N3)"*。caveat 已上正文图例。 | **落实** ✅ |
| **C7** | 首现处统一标注构造名 | L50 已标注：*"Higher NetITH (**bulk von Neumann construction**; construction labels in SI-N18)"*。**但** "construction labels in SI-N18" 为悬空引用——SI-N18（SI L181）是 "Laplacian normalization comparison"，正文无任何 "construction label(s)" 措辞；构造命名（NetITH_E / NetITH_239 / co-expression）实际散落在 SI-N11（L115）、SI-N20（L203）与图注（L285）（见新问题 2）。 | **部分落实** ⚠️ |
| **C8** | IMvigor210 OS/response 报告对称化 | Table 2 L104 现并列：*"OR=0.88 per SD, p=0.36; OS HR=1.14 [1.01–1.28], p=0.036; **MV OR=0.91, p=0.62** (Supplementary Table 28)"*；主稿 L54 亦同时呈现 univariable response/OS 与 null multivariable。 | **落实** ✅ |
| **C9** | "31,777 single cells" 异质合并说明 | 摘要 L21：*"31,777 single cells across two distinct single-cell analyses (**pseudotime, GSE131907, 6,834 cells; outcome compendium, 24,943 cells, Shannon-entropy construction NetITH_E**; Supplementary Note N15)"*；SI L115：*"The 31,777 single cells reported in the abstract come from two independent sources: the GSE131907 lung-adenocarcinoma cohort (6,834 cells after QC) and the multi-cancer single-cell compendium (24,943 cells after QC)"*。两来源层级/构造差异已明确。 | **落实** ✅ |
| **D4** | signaling entropy 为 correlation-scaffold 变体的 caveat 上正文 | 主稿 L42：*"head-to-head with a **correlation-scaffold implementation of Teschendorff signaling entropy (the canonical PPI-scaffold version could not be reproduced gene-universe-wise; SI-M3)**"*；SI-N20 L195 将 signaling entropy 标注为 "(SI-M3)" 并让 SI-M3（L19，披露 STRING→correlation scaffold 降级）承载该 caveat。caveat 已上正文，SI-N20 经 SI-M3 间接标注（非行内直注，可接受）。 | **落实** ✅ |
| **D5** | 生物学解释精度（模块命名 / immune-composition / AP-1 因果 / matched-normal） | 四个子项：(i) **模块重命名**：改为 "AP-1/Stress/**immune-TF**"（主稿 L65/L192、SI L165），FOXP3/STAT1 归入 "immune-TF" 后命名自洽——落实；(ii) **"immune-composition"→"cell-lineage-identity"**：SI L81 *"consistent with a minor **cell-lineage-identity** component rather than tumour-intrinsic regulation"*，主稿 L59 *"immune- or B-cell-lineage genes"*——落实；(iii) **AP-1 "dominates" 限定为观测性**：因果 caveat 已到位（主稿 L61 GRN ablation *"opposing the observational associations"*；SI L85 *"its direction opposes the observational JUN expression–NetITH association"*；SI-D2 L231 第 (3) 条），但主稿 L65 的 "*the JUN/AP-1 regulon [22] **dominates** NetITH*" 一词仍未被 "observationally" 直接限定——部分落实；(iv) **matched-normal 血源 caveat**：主稿 L238 *"matched normals are predominantly blood-derived; this contrast tests sensitivity to sample type, not tumour-vs-normal biology"*——落实。 | **部分落实** ⚠️ |

---

## 二、新发现问题清单

**N1（重要）— SI-N15 交叉引用系统性错标（4 处）。** 主稿多处把单细胞/compendium 内容指向 "SI-N15"，但 SI-N15 实为 "TF module structure and variance decomposition"（SI L163）；单细胞 compendium 在 **SI-N11**（SI L109）。
- L21（摘要）："…outcome compendium, 24,943 cells, Shannon-entropy construction NetITH_E; **Supplementary Note N15**" → 应为 SI-N11。
- L77：*"statistical-hardening analyses in SI-N15"* 与 *"supporting a tumour-cell-driven interpretation … (SI-N15)"* → 应为 SI-N11（统计硬化/Bonferroni 内容实见于 SI L285）。
- L110：*"pre-specified … (as in the single-cell analysis; SI-N15)"* → 应为 SI-N11。
- L126：*"treatment status … (SI-N15)"* → 应为 SI-N11。
- （对照：L65/L255 指向 TF 模块的 "SI-N15" 是正确的。）疑为 SI 注记重编号后主稿指针未同步更新。

**N2（重要）— "construction labels in SI-N18" 悬空引用。** 主稿 L50 将构造命名指向 SI-N18，但 SI-N18（SI L181）是 "Laplacian normalization comparison"，不含任何构造命名约定；"construction label(s)" 在 SI 全文 0 命中。构造命名（bulk von Neumann / NetITH_E Shannon / co-expression / NetITH_239）散落于 SI-N11（L115）、SI-N20（L203）、图注（L285），无单一可定位处。

**N3（重要）— "Biermann et al. (Alvarez-Breckenridge cohort) [57]" 命名混并。** 主稿 L126 引用 [57]=Biermann 2022 *Cell*（treatment-**naive** 黑色素瘤脑转移），却标注 "(Alvarez-Breckenridge cohort)"。经外部核验：Alvarez-Breckenridge 既是 Biermann 2022 的共同作者，又是另一篇独立论文的第一作者（Alvarez-Breckenridge et al., *Cancer Immunol. Res.* **10**, 996–1012, 2022，"…in Response to Immune Checkpoint Inhibition"，即 ICI-treated MBM 队列）。compendium 自称 "immune-checkpoint-treated patients"，其 MBM 构成研究应指向 ICI-treated 队列；现引用 treatment-naive 的 Biermann 2022 却冠以 "(Alvarez-Breckenridge cohort)"，二者混并。且 Biermann 2022 [57] 为 treatment-naive，却未列入 L126 的 "pre-treatment samples (Tirosh [32]; Jerby-Arnon [33])" 披露——治疗状态披露不完整。

**N4（重要）— C2 残留：孤儿引用 "Li et al., Nat Med 2019"（GSE123139）。** SI L285 与 L291 均引 *"GSE123139 (Li et al., Nat Med 2019; immunotherapy-treated versus naive, 11/8 patients)"*，但参考文献表（止于 59）无任何 "Li" 条目，全文检索 "Li," 亦 0 命中。该复现队列引用仍未进入 reference list。

**N5（轻微）— 癌种数不一致：32 vs 33。** 主稿 L65/L255（fixed-network JUN R²）写 "33 cancer types"（median 0.173），而 SI-N15 L165 与图 3h 图例（expression-level 对比）写 "32 TCGA cancer types"（0.007）。可能因基因覆盖不同而刻意区分，但未加说明，读者易误读为笔误。

**N6（轻微）— TCGA 矩阵命名残留不一致。** 主稿 L124 将 11,069 样本 NetITH 矩阵标注为 "UCSC Xena Toil RNA-seq Recompute, EB++ RSEMv2"，而 L199 标注为 "EB++AdjustPANCAN"，同一矩阵两个名称并存（C4 只统一了样本数，未统一矩阵名）。

**关于新增引用 51–59 的真实性与位置（专项核查）：** 9 条新增引用均为真实文献（其中 57/58/59 经外部检索逐条核验：Biermann 2022 *Cell* 185:2591–2608；Pozniak 2024 *Cell* 187:166–183；Xue 2022 *Nature* 612:141–147，卷页完全吻合；51–56 为领域内公认规范文献，条目字段正确）。引用位置基本正确：[51]/[54] 进 L50 cross-screen 讨论、[53] 进 L42 纯度控制、[52] 进 L108、[55] 进 L94 CTRP、[56]/[59] 进 SI 复现队列、[57]/[58] 进 L126 构成研究表。**唯一位置缺陷即 N3（[57] 命名混并）与 N4（Li 2019 缺条目）。**

---

## 三、总评

C1–C9 与 D4/D5 共 11 条中 **7 条落实（C1/C4/C5/C6/C8/C9/D4）、4 条部分落实（C2/C3/C7/D5）**，无未落实项；作者确实做了实质性修订（SI-D2 矛盾已消除、9/10 缺引已补、样本口径已统一），但修订引入了 SI-N15/SI-N18 交叉引用错标、"Alvarez-Breckenridge cohort" 命名混并等新的文档一致性问题，且 C3（compendium 逐研究治疗状态表）与 C2（Li 2019 孤儿引用）仍未闭合——**Domain 席位结论：修订方向正确、主体缺陷已闭合，但存在 N1–N4 四处需在最终提交前清理的残留/新引入问题，建议以此清单作为"可接受前最后核验"的 check-list，而非退回再审。**
