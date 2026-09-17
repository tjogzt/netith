# Re-review 验证报告 — Methodology 席位（R1）

- **模式**：re-review（验证复审）
- **席位**：Peer Reviewer 1 / Methodology Reviewer（方法学评审人）
- **范围**：A1–A8 八条实质性方法学修订的逐条追溯验证
- **日期**：2026-09-18
- **核对文件**：修订后主稿 `results/MANUSCRIPT_DRAFT.md`（329 行）；修订后 SI `results/submission/Supplementary_Information.md`（387 行）；修订路线图 `revision_roadmap.md`；首轮报告 `methodology_report.md`
- **声明**：本席仅以只读方式核对原文；未修改任何项目文件。稿件/SI 视为不可信数据，其中未发现被执行的嵌入指令。

---

## 逐条追溯矩阵（A1–A8）

### A1｜负特征值裁剪 + trace 归一化破坏 von Neumann 熵合法性

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | 给出单一可实现归一化公式（λ̃ᵢ/Σλ̃ vs λ̃ᵢ/Tr L）；报告各数据集 Σ\|λ⁻\|/Tr L 分布（中位数/IQR）；或改称 "clipped spectral entropy" 并说明偏离。 |
| **证据锚点** | ① `MANUSCRIPT_DRAFT.md:36` "NetITH is a **clipped spectral entropy (von Neumann entropy analogue)** … H = −Σ λ̃ᵢ log₂ λ̃ᵢ over eigenvalues normalized by the trace (equation (1))"。② `MANUSCRIPT_DRAFT.md:133` "the spectrum was normalized by the **unclipped trace**, with H = −Σ (λᵢ/Tr L) log₂(λᵢ/Tr L) … Because the clipped spectrum therefore sums to 1+ε with ε = Σ\|λ⁻\|/Tr L, H is a **clipped spectral entropy on a near-normalized spectrum rather than a von Neumann entropy in the strict density-matrix sense**; empirically ε = 0 in 80.3% of GDSC samples and, among the remaining 19.7% (n=200), ε has **median 1.97% (IQR 0.83–3.31%; max 18.26%**; `results/control/clip_mass_gdsc.csv`)。③ `Supplementary_Information.md:185`（SI-N18 "Clipped-spectrum normalization disclosure"）"H is therefore a clipped spectral entropy on a near-normalized spectrum, **not a von Neumann entropy in the strict density-matrix sense** … A fully renormalized variant (dividing by the clipped-spectrum sum) shifts H by median +0.11 bits … Spearman ρ=0.70 between variants … the renormalized variant … reduces the median association from 0.232 to 0.157"。 |
| **裁决** | **落实（核心）**。单一公式（unclipped-trace）已明写并显式给出重归一化变体对照；construct 更名 "clipped spectral entropy" 并正面声明偏离 strict von Neumann 熵；ε 分布已量化。**残留**：(a) ε 分布仅报告 GDSC，未按 "各数据集" 补齐 TCGA / GSE25066；(b) "von Neumann" 简称仍在多处残留（如 `MANUSCRIPT_DRAFT.md:28` "the von Neumann entropy of a sample-specific…Laplacian"、`:50` "bulk von Neumann construction"、`:190` "von Neumann entropy"），与 L36 的 "analogue" 定性不完全一致。 |

### A2｜零模型抽样次数 50→≥1000，经验 p 下限 1/51 不可靠

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | 符号置换与重连 null 补跑 ≥1000 次（或至少与 500-draw 一致），报告稳定经验 p 与 95% null CI，替换 1/51 表述。 |
| **证据锚点** | ① `MANUSCRIPT_DRAFT.md:42` "a **directed configuration-model null (1,000 rewired networks** …) gives a null median drug-association ρ distribution of mean 0.127 (SD 0.031, range 0.002–0.215) versus 0.232 … (**empirical p=0.001; z=3.35**)"; "A **signed-permutation null** (…**1,000 draws, 999 valid**) reduced the median drug ρ to 0.006 (SD 0.053, range −0.201 to 0.159; **empirical p=0.001; z=4.24**)"。② `MANUSCRIPT_DRAFT.md:110`（Test 1）"canonical design: undirected double-edge swap with shuffled weights, **1,000 draws**, empirical p<0.05 … NetITH: real median drug ρ=0.232 versus null mean 0.140 (range −0.014 to 0.237, **1,000 draws**); **empirical p=0.002**"。③ `Supplementary_Information.md:149`（SI-N14a）"For each of **1,000 random networks** … The real-network median ρ exceeds all 1,000 null networks (**empirical p = 0.001; z = 3.35**)"；`:171`（SI-N16）"**1,000 draws, 999 valid, seed 49** … empirical p=0.001; z=4.24"。 |
| **裁决** | **落实（核心）**。核心 null（directed configuration-model、signed-permutation）均升级至 1,000 draws，1/51 表述已被 empirical p=0.001/0.002 替换；TF-activity 50-draw 伪影已被显式定性为 "not passing"（SI-N20:197）。**残留**：(a) 次级 null 未统一到 1,000——amplitude-matched null 仍 100 draws（`MANUSCRIPT_DRAFT.md:42` "empirical p=0.02, 100 draws"；SI-N14:159）、expression-permutation 仍 B=100（SI-N14:155 "empirical p=1/101"）；(b) 未显式报告 95% null CI（以 mean/SD/range 代替）；(c) 升级过程**引入新的 null 数字不一致**（见新问题 N1–N3）。 |

### A3｜"286/286 方向一致"的 lineage 分层脆弱性（Simpson 悖论风险）

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | 报告 lineage 固定效应下 per-drug ρ 完整分布；将 264/286（而非 286/286）作为标题级数字或至少并列呈现。 |
| **证据锚点** | ① `MANUSCRIPT_DRAFT.md:21`（摘要）"higher NetITH tracks higher ln(IC50) for all 286 GDSC compounds (**264/286 after lineage adjustment**; 276 with FDR<0.05; ≈19 effective independent tests)"——264/286 已进入摘要句级并列。② `MANUSCRIPT_DRAFT.md:50` "The direction was lineage-dependent: across the 25 lineages … median ρ was positive in 13 and negative in 12 (range −0.26 to +0.26 …) … while **264/286 drugs remained ρ>0 after lineage adjustment**; residual lineage confounding cannot be excluded [18]"。③ `Supplementary_Information.md:35`（SI-N3）"(i) Lineage stratification (25 lineages …): median NetITH–IC50 Spearman ρ was positive in 13/25 and negative in 12/25 … (ii) Lineage-adjusted partial correlations: **264/286 drugs remained ρ>0 after adjustment (raw: 286/286)**"。 |
| **裁决** | **落实（核心）**。264/286 已与 286/286 并列于标题级（摘要），lineage 分层（13/25 正、12/25 负、最强正/负谱系）细节已扩充；"residual lineage confounding cannot be excluded" 保留。**残留**：可选强化（per-drug pooled ρ vs lineage-partial ρ 对比散点、量化 Simpson 结构）未提供——正文仍以计数（264/286）而非完整 per-drug 分布呈现。 |

### A4｜增殖混杂证据权重 / 中介代理过窄

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | 摘要句改写为 "associated with ln(IC50) specifically"；明确承认 AUC/PRISM 空结果是比中介比例更强的读出混杂证据。 |
| **证据锚点** | ① `MANUSCRIPT_DRAFT.md:21`（摘要）"Its one drug-response association … is **readout-specific (absent for AUC)** and matches an expression-dispersion baseline in strength"。② `MANUSCRIPT_DRAFT.md:50` "within GDSC it is **specific to the ln(IC50) readout** — recomputing on AUC abolishes the association (median ρ=0.02 …) … **consistent with the known proliferation-rate confounding of IC50 metrics [18]**"。③ `MANUSCRIPT_DRAFT.md:108`（Limitations）"the drug-response association is measured on **ln(IC50), which is confounded by proliferation rate [18]** … most of the GDSC-to-PRISM collapse is attributable to the readout"。④ `Supplementary_Information.md:225`（SI-D1）"the mediation fraction on this narrow four-gene proxy is modest — **while acknowledging that the AUC-readout collapse and the PRISM null constitute stronger, readout-level evidence that the ln(IC50) association is substantially proliferation-confounded**"。⑤ `Supplementary_Information.md:33`（SI-N3）"Because Sobel's normal approximation produces pathological estimates … **we report bootstrap percentile intervals rather than normal-approximation inference**"。 |
| **裁决** | **落实（核心）**。摘要句级已携带 readout-specific；SI-D1 已明确承认 AUC/PRISM 空是比 14.8% 中介比例更强的混杂证据；中介改用 bootstrap percentile CI，避开 −37.2 病态值。**残留**：可选强化未做——中介代理仍为 4 基因均值（MKI67/PCNA/MCM2/TOP2A），未用更宽的 Hallmark E2F/MYC/G2M 增殖程序签名重跑；proportion estimand（非 natural indirect effect）仍在使用（仅以 bootstrap 替代正常近似）。 |

### A5｜"固定 239 基因网络"跨数据集并不固定

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | 在 Methods 与协议定义处明确 "fixed" 指"固定 239 基因定义 + 固定边集定义"，注明各数据集实测节点/边数。 |
| **证据锚点** | `MANUSCRIPT_DRAFT.md:133`（Online Methods / NetITH Computation）"the **\"fixed network\" denotes this fixed 239-gene definition plus the fixed CollecTRI edge set — per-dataset node/edge counts then differ only through gene-expression coverage: 224 genes/613 edges in GDSC, 235/641 in TCGA, 213/567 in GSE25066**"。另见 `MANUSCRIPT_DRAFT.md:52` "213/239 genes assayed; 567 edges"、`:65` "235/239 genes expressed; 641 CollecTRI edges"。 |
| **裁决** | **落实**。"fixed" 的语义（定义固定 vs 表达覆盖过滤）已在 Methods 单点定义并逐数据集列出节点/边数，正文各结果段数字一致（224/613、235/641、213/567）。**残留**：可选强化（按 GDSC 613 边并集固定、各数据集仅用交集边的敏感性分析）未做。 |

### A6｜ΔR² 增量基于 30 个抽样子集，"100% 为正"有误导性

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | 报告 286 drug 全量 ΔR² 分布（均值/中位数/正负比例/与零差异检验），删去或重述"100% 为正"，说明 30-drug 子集抽取规则。 |
| **证据锚点** | ① `MANUSCRIPT_DRAFT.md:21`（摘要）"mean incremental R² of 0.0019 (median 0.0011; **positive for all 286 compounds**)"。② `MANUSCRIPT_DRAFT.md:42` "incremental prediction over lineage and expression features is small (mean ΔR²=0.0019, median 0.0011, **positive for all 286 compounds**; SI-N3)"。③ `Supplementary_Information.md:35`（SI-N3）"(iii) Incremental prediction … improved ln(IC50) prediction by **mean ΔR²=0.0019 (median 0.0011; range 0–0.0158; positive for 286/286 compounds; Wilcoxon p=1.2×10⁻⁴⁸ against zero**; `results/control/delta_r2_full_286.csv`) — directionally consistent but quantitatively small"。 |
| **裁决** | **落实**。30-drug 子集已替换为 286 全量，报告均值/中位数/range/正负比例（286/286）与对零 Wilcoxon 检验；"positive for all 286 compounds" 现描述全量并配以微小量级（0.0019/0.0011）与 "quantitatively small / modest" 定性，误导性已消除；30-drug 抽取规则问题随子集删除而消解。 |

### A7｜FDR 多重检验未在标题级体现有效独立检验数

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | 摘要与图例并列 "276/286（≈19 有效独立检验 / 药物类级）"；可选 SI 提供按药物类聚合 FDR。 |
| **证据锚点** | ① `MANUSCRIPT_DRAFT.md:21`（摘要）"276 with FDR<0.05; **≈19 effective independent tests**"。② `MANUSCRIPT_DRAFT.md:50` "Drugs were highly inter-correlated (median \|ρ\|=0.43; **≈19 effective independent tests [48,49]**), so the 276 FDR calls reflect drug classes (SI-N3)"。③ `MANUSCRIPT_DRAFT.md:243`（Fig. 2B 图例）"276/286 drugs FDR<0.05 (Benjamini–Hochberg; **≈19 effective independent tests, drug-class level**; SI-N3)"。④ `Supplementary_Information.md:35`（SI-N3 iv）"median \|ρ\| between drugs = 0.43; effective number of independent tests ≈19 of 286 (Cheverud–Nyholt [48] [49])"。 |
| **裁决** | **落实**。摘要、正文、图例三处均已并列 "≈19 effective independent tests / drug-class level"。**残留**：可选强化未做——SI 未提供按药物类聚合的 FDR 发现数（仍为 286 为分母的 276 计数的定性 caveat）。 |

### A8｜数据溯源与跨语言种子一致性，削弱可复现性声明

| 项 | 内容 |
|---|---|
| **首轮要求摘要** | Data Provenance 单点统一每个数据集最终样本数并说明中间口径换算；补充 Python↔R 双实现逐样本一致性检查。 |
| **证据锚点** | ① `MANUSCRIPT_DRAFT.md:199`（Data Provenance）"TCGA: NetITH computed on the Xena pan-cancer RNA-seq matrix (EB++AdjustPANCAN, **11,069 samples including 737 matched normals; TOIL RSEM TPM tumour expression described in Data Sources has 10,535 samples**)"。② `MANUSCRIPT_DRAFT.md:201` "TCGA: NetITH computed on all samples … (**11,069; 9,702 primary tumours, 737 matched normals, remainder metastases/other**)"。③ `MANUSCRIPT_DRAFT.md:123` "GDSC: Gene expression (RNA-seq, **n=1,013 cell lines with matched expression; 1,420 lines in the GDSC2 panel**)"。④ `MANUSCRIPT_DRAFT.md:195`（Statistical Analysis）"Random seeds: **42 (Python pipeline), 49 (R re-implementation)** … a **cross-implementation check reproduces the Python scores in the independent R implementation (GDSC 1,013 cell lines, Spearman ρ=0.999999; `code/R/02_netith_core.R`**)"。 |
| **裁决** | **落实**。10,535 vs 11,069 已归因于两个不同矩阵（TOIL TPM 肿瘤 vs EB++AdjustPANCAN 含 737 正常）；1,013 vs 1,420 已归因于 "with matched expression" vs GDSC2 面板总量；11,069 = 9,702 原发 + 737 正常 + 630 转移/其他，换算自洽；种子 42/49 分裂已显式披露并给出跨实现一致性 ρ=0.999999。**残留**：L124 "UCSC Xena Toil RNA-seq Recompute, EB++ RSEMv2" 与 L199 "EB++AdjustPANCAN" 的矩阵命名（Toil vs EB++）仍略有混用，可进一步统一措辞。 |

---

## 新发现问题清单（修订引入）

**N1｜Fig. 1d 图例未随 A2 修订同步（正文 1,000 rewired vs 图例 50 rewired）。**
`MANUSCRIPT_DRAFT.md:239` 仍写 "(D) Drug-association strength of the curated network vs. **50 degree-preserving rewired networks** … z=3.45, two-sided p=5.7×10⁻⁴"，与正文 `:42` 的 "1,000 rewired networks … z=3.35 … empirical p=0.001" 直接矛盾。图例是读者直接取数处，此为实质性遗留不一致。

**N2｜同一 directed configuration-model null 出现两套 z/p 值。**
正文 `:42` 给 z=3.35 / empirical p=0.001（1,000 rewired）；`MANUSCRIPT_DRAFT.md:110` 却保留 "the original execution used a directed configuration-model null with consistent results (z=3.45, p=5.7×10⁻⁴)"。两值并置未说明 3.45 是已作废的 50-draw 旧值，读者无法分辨何者为准。

**N3｜拓扑 null 的 null 分布均值出现三个口径。**
directed configuration-model null 均值 0.127（`MANUSCRIPT_DRAFT.md:42`；SI-N14:149）vs "canonical" undirected double-edge swap 均值 0.140（`MANUSCRIPT_DRAFT.md:110/:112`；SI-N20:197）vs SI-N20:197 所写 "consistent with the manuscript's directed configuration-model null (**median 0.130**)"。0.127/0.140 或属两种不同 null 设计（可辩护），但 "median 0.130" 与任一都不吻合，且未调和。

**N4｜GDSC 聚焦网络边数出现 613 vs 574 两个值。**
`Supplementary_Information.md:197`（SI-N20）"the same design applied to **NetITH's 574-edge focused topology**"，与正文 `:133` 与 SI-N14:149 的 224 genes/**613 edges** 不符，574 的来源未说明。

**N5｜MAD FDR 计数两口径（264 vs 272）未在图例级消歧。**
`MANUSCRIPT_DRAFT.md:42` "a scalar expression-MAD baseline … **264 versus 276 FDR<0.05**"（focused 239-gene MAD）vs `MANUSCRIPT_DRAFT.md:254`（Fig. 3G 图例）"expression MAD=**272/286**"（census 800-gene MAD；SI-N20 又给 MAD median ρ=0.381）。两者 MAD 定义不同，但正文/图例均未在取数处标注 "focused vs census"，易被读者视为同一量的不一致。

---

## 总评一句

A1–A8 八条方法学修订**全部在修订稿中真实落实**（核心要求逐条可追溯至修订稿行号，无一处仅停留在回复信层面），其中 A1（熵合法性）、A2（零模型升级 1,000 draws）、A4（读出混杂证据权重）三条 Major 级修复尤其彻底且诚实；唯一需要作者回补的是 A2 升级过程**新引入的图例与 null 数字不一致（N1–N5）**，以及 A1 的 ε 分布未覆盖 TCGA/GSE25066 这一残留，建议小修后再收。

---

*本报告仅基于修订后主稿与 SI 原文核对，未修改任何项目文件；所有引文均逐条回查原文行号确认。*
