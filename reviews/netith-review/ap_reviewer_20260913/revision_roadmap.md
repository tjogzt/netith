# 修订路线图（Revision Roadmap）— NetITH 稿件

- **生成**：Editorial Synthesizer（academic-paper-reviewer v1.11.1，full 模式，Phase 2）
- **输入**：五席 Phase 1 评审报告
- **结构原则**：按类别分组（A 实质性方法学修订 / B 主张与措辞重新框定 / C 文档一致性与引用修补 / D 期刊适配与呈现调整）。**类别内条目编号仅为引用便利，不构成重要性排序**——作者修订顺序不受本表约束，可依据依赖关系自行安排。

> 每条 = 问题简述 + 来源席位与条目号 + 证据锚点 + Minimum remedy（最小修订）+ 可选强化（若报告中有）。

---

## A 类 — 实质性方法学修订（Substantive Methodological Revisions）

### A1｜负特征值裁剪 + trace 归一化破坏 von Neumann 熵合法性
- **来源**：R1-W1；R3-2.2。
- **证据锚点**：MANUSCRIPT L133（"eigenvalues were clipped at zero … spectrum trace-normalised"）；R3-2.2(a)(b)(c)（裁剪、对称化、非归一化选择）。
- **Minimum remedy**：给出单一可实现的归一化公式（λ̃ᵢ/Σλ̃ 重归一化 vs λ̃ᵢ/Tr L），报告各数据集 Σ|λ⁻|/Tr L 的分布（中位数/IQR），或改称 "clipped spectral entropy" 并说明偏离。
- **可选强化**：与 Braunstein 2006 / De Domenico 2016 约定对齐；对 normalized-Laplacian 无信号（median ρ=−0.127，SI L183）给出正面解读（R3-2.2c）。

### A2｜零模型抽样次数 50→≥1000，经验 p 下限 1/51 不可靠
- **来源**：R1-W4；R3-4.4。
- **证据锚点**：SI L195（"two seed-consistent 50-draw realizations … p 0.333 and 0.020 … stabilized 500-draw … p=0.114"）；MANUSCRIPT L42（"empirical p=1/51≈0.02"）。
- **Minimum remedy**：符号置换与重连 null 补跑 ≥1000 次（或至少与 500-draw 一致），报告稳定经验 p 与 95% null CI，替换 1/51 表述。
- **可选强化**：以稳定化后的 p 值同步更新 Test 1 通过结论（R1-W4）。

### A3｜"286/286 方向一致"的 lineage 分层脆弱性（Simpson 悖论风险）
- **来源**：R1-W2。
- **证据锚点**：MANUSCRIPT L50（"median ρ was positive in 13 and negative in 12 (range −0.26 to +0.26) … 264/286 drugs remained ρ>0 after lineage adjustment"）。
- **Minimum remedy**：报告 lineage 固定效应下 per-drug ρ 完整分布，将 264/286（而非 286/286）作为标题级数字或至少并列呈现。
- **可选强化**：提供每 drug pooled ρ 与 lineage-partial ρ 对比散点，量化 Simpson 结构。

### A4｜增殖混杂证据权重 / 中介代理过窄
- **来源**：R1-W3；R2-W4；DA-M2。
- **证据锚点**：SI L33（"median mediated proportion … was 14.8%"）；MANUSCRIPT L50（"recomputing on AUC abolishes the association (median ρ=0.02)"）；SI L223（"the dominant signal is proliferation-independent"）。
- **Minimum remedy**：摘要句改写为 "associated with ln(IC50) specifically"；明确承认 AUC/PRISM 空结果是比中介比例更强的读出混杂证据。
- **可选强化**：用更宽增殖程序签名（MSigDB Hallmark E2F/MYC/G2M targets）替代 4 基因均值重跑中介；用 natural indirect effect 替代比例 estimand（比例在总效应近零时病态，R1-W3）；补 doubling-time 与 NetITH 直接相关作增殖混杂正面证据（R2-W4）。

### A5｜"固定 239 基因网络"跨数据集并不固定
- **来源**：R1-W6。
- **证据锚点**：MANUSCRIPT L133（"239 focused CollecTRI genes … 658 edges … 613 after restriction"）；L65/L52/L137（TCGA 235 基因/641 边、GSE25066 213 基因/567 边）。
- **Minimum remedy**：在 Methods 与协议定义处明确 "fixed" 指"固定 239 基因定义 + 固定边集定义"，注明各数据集实测节点/边数。
- **可选强化**：按 GDSC 613 边并集固定、各数据集仅用交集边的敏感性分析，分离"定义固定"与"表达过滤"两类差异。

### A6｜ΔR² 增量基于 30 个抽样子集，"100% 为正"有误导性
- **来源**：R1-W7。
- **证据锚点**：SI L35（"improved ln(IC50) prediction by mean ΔR²=0.003 … positive for 100% of 30 sampled drugs"）。
- **Minimum remedy**：报告 286 drug 全量 ΔR² 分布（均值/中位数/正负比例/与零差异检验），删去或重述"100% 为正"，说明 30-drug 子集抽取规则。
- **可选强化**：—（报告未提供）。

### A7｜FDR 多重检验未在标题级体现有效独立检验数
- **来源**：R1-W5；DA-m5。
- **证据锚点**：SI L35（"median |ρ| between drugs = 0.43; effective number of independent tests ≈19 of 286"）。
- **Minimum remedy**：摘要与图例并列 "276/286（≈19 有效独立检验 / 药物类级）"。
- **可选强化**：SI 提供按药物类聚合的 FDR 数（R1-W5）。

### A8｜数据溯源与跨语言种子一致性，削弱可复现性声明
- **来源**：R1-W8。
- **证据锚点**：MANUSCRIPT L124（"TOIL RSEM TPM, 10,535 samples"）vs L199（"11,069 samples"）；L123（"1,013 cell lines" vs "1,420 lines in the GDSC2 panel"）；种子 42（Python）vs 49（R）。
- **Minimum remedy**：Data Provenance 单点统一每个数据集最终样本数并说明中间口径换算；补充 Python↔R 双实现逐样本一致性检查（如 1,013 细胞系 NetITH 最大绝对差 / Spearman ρ）。
- **可选强化**：—（报告未提供）。

---

## B 类 — 主张与措辞重新框定（Claim & Framing Revisions）

### B1｜标题/摘要重新框定：负结果 + 四测协议前置
- **来源**：DA-C1；EIC-m1；R2-W4；DA-M1。
- **证据锚点**：MANUSCRIPT L1（"partly transferable clinical associations"）；L21（摘要以 286/286 打头，负结果后置）。
- **Minimum remedy**：标题/摘要前置"负结果 + 四测协议"定位；重排摘要，把克制结论前置。
- **可选强化**：删除或弱化标题 "partly transferable"（因零项关联级转移成立，DA-C1）。

### B2｜"有效维度"（effective dimensionality）措辞降格或落地
- **来源**：R3-2.3/2.4/5.2；R2-文献综述；R1-W1（相邻）。
- **证据锚点**：MANUSCRIPT L26/L84/L88（"effective dimensionality"）；L38（GDSC 5.70 bits vs TCGA 2.96 bits）；L74（quantile normalization）。
- **Minimum remedy**：给出 exp₂(H) 数值并解释生物学含义，或降格为 "regulatory-graph spectral dispersion under the curated CollecTRI prior"。
- **可选强化**：明确承认"有效维度"仅在单一 reference cohort 内有含义，跨平台后降格为序数（quantile 归一化已默认此，R3-2.4）。

### B3｜GSE25066 "构造伪影"表述强度收敛
- **来源**：R2-W2；R2-语言。
- **证据锚点**：MANUSCRIPT L21（"proved to be a construction artifact"）；L52（"OR=1.27 … p=0.13 … OR=0.86 … p=0.29"）。
- **Minimum remedy**：将结论弱化为"方向对网络构造敏感且不稳健；在任一构造下均无显著关联"，把 "proved" 改为 "shown to reflect a construction change"。
- **可选强化**：补充 62→567 edges 连续过渡的敏感性梯度，以真正证明是构造而非样本所致（R2-W2）。

### B4｜四测协议定位为交付物（重心倒转）
- **来源**：EIC-M3。
- **证据锚点**：MANUSCRIPT L28（贡献顺序把描述子放前、协议放后）；L114（"we propose as a reporting standard"）。
- **Minimum remedy**：把论文重心倒转为"四测协议为方法学交付物、NetITH 与六描述子普查 + 金标准校准为验证"，NetITH 降格为协议实例用例。
- **可选强化**：扩充金标准正臂（免疫、缺氧等文献确立跨系统方向的 metagene，EIC-M3 建议）。

### B5｜"增殖无关直接效应"措辞收敛
- **来源**：R1-W3；R2-W4；DA-M2。
- **证据锚点**：SI L223（"the dominant signal is proliferation-independent"）；SI L33（14.8% 中介）。
- **Minimum remedy**：把 GDSC 关联正式定性为"与增殖代理一致、非耐药状态的调控证据"，而非"增殖无关直接效应主导"。
- **可选强化**：—（同 A4 可选，避免重复）。

### B6｜临床转化路径内部矛盾收敛
- **来源**：R3-3.3。
- **证据锚点**：SI-D3 L233（"(d) … 500–1,000 genes" vs "(iii) … stable estimation requires ≥5,000 genes"）；L42（ΔR²=0.003）。
- **Minimum remedy**：明确回答"即使临床 NetITH 可算，它预期比 proliferation signature（GSE25066 OR=2.87, p<0.001，SI-N21 L216）多带来什么"，否则将临床 NetITH 降格为远期设想。
- **可选强化**：—（报告未提供）。

### B7｜"so what" 之问正面回答（认知增量 vs 有偏先验）
- **来源**：R3-5.1；EIC-M4；DA-C2/M6。
- **证据锚点**：MANUSCRIPT L42（"the signed direction contributes ≈58% of the association strength"）；SI-D2 L229（"CollecTRI is literature-curated and may overrepresent well-studied TFs"）。
- **Minimum remedy**：Discussion 明确 NetITH 相对"有偏先验上的 dispersion 代理"这一更俭省解释的不可替代性。
- **可选强化**：在 Discussion 首段明确"读者能因此改变什么实践"（EIC-M4）。

### B8｜单细胞 d=0.69 过度泛化收敛
- **来源**：DA-M3；R2-W6（相邻）。
- **证据锚点**：MANUSCRIPT L77（"a single-compendium exploratory observation … Bonferroni … p=0.086"；"carried by the Shannon-entropy formulation NetITH_E alone"）。
- **Minimum remedy**：明确该信号由 Shannon 构造（NetITH_E）承载、非论文核心 vN 构造；不作为 "partly transferable" 的支撑。
- **可选强化**：—（报告未提供）。

### B9｜nomogram/DCA "净获益"降格，防生物标志物主张滑入
- **来源**：R2-W3。
- **证据锚点**：SI L65（"Net benefit over treat-all is positive in BRCA, CRC, and KIRC"）；SI L143（"apparent C-index 0.66–0.83"）；MANUSCRIPT L74（"a research tool, not a clinical assay"）。
- **Minimum remedy**：删除 nomogram/DCA，或将二者明确降格为"协议示例/敏感性说明"，并在摘要与 SI 同步声明这些数字不得解释为临床效用（来自 7 个癌种中的 3 个、未校正多重比较、未独立验证）。
- **可选强化**：—（报告未提供）。

### B10｜"context-dependent" 叙事的信号/噪声不可分
- **来源**：DA-M4。
- **证据锚点**：MANUSCRIPT L96–104（Table 2 四方向/零值并存，被概括为 "system- and context-dependent"）。
- **Minimum remedy**：预指定"何种情境翻转符号"的理论，或明确 "context-dependent" 是描述性框架而非机制结论。
- **可选强化**：—（报告未提供）。

---

## C 类 — 文档一致性与引用修补（Document Consistency & Citation Repairs）

### C1｜SI-D2 与主文对 GSE25066 的解释直接矛盾
- **来源**：R2-W1。
- **证据锚点**：SI L229（"MD Anderson OR=1.44, p=0.050 … may be cell-line-specific rather than a general clinical property"）vs MANUSCRIPT L52（"a construction artifact, not evidence of context-dependent reversal"）。
- **Minimum remedy**：统一 SI-D2 表述——标注历史版本，或改写为与主文 L52 一致并解释为何 MD Anderson 亚组旧结果不可信。
- **可选强化**：全文检索 "OR=1.27 / cell-line-specific / opposite direction" 确保无残留旧结论（R2-W1）。

### C2｜引用缺失补齐（PRISM/CytoTRACE/Aran/Haibe-Kains/CTRP 等）
- **来源**：R2-W5。
- **证据锚点**：缺失清单——Corsello 2020（PRISM）、Gulati 2020（CytoTRACE）、Aran 2015（纯度）、Haibe-Kains 2013（跨库不一致）、Rees 2016（CTRP）、Sade-Feldman/Li/Xue/Alvarez-Breckenridge/Pozniak（复现队列）。
- **Minimum remedy**：补齐上述引用并在正文相应位置加引（尤其 PRISM 与 Haibe-Kains 2013 应进入 L50 的 cross-screen 讨论）。
- **可选强化**：—（报告未提供）。

### C3｜单细胞 compendium 同源性声明核验
- **来源**：R2-W6。
- **证据锚点**：MANUSCRIPT L126（"immune-checkpoint-treated patients [29] … Tirosh [32], Jerby-Arnon [33]"）；SI L115（"24,943 cells from 113 patients"，223→113 流失）。
- **Minimum remedy**：逐一列出每个 constituent study 的治疗状态（naive/on-ICI/post-ICI）与 outcome 赋值依据；无法统一则限定为真实 ICI-treated 子集并重算 d。
- **可选强化**：补充 223→113 逐层流失表（R2-W6）。

### C4｜样本数口径统一
- **来源**：R1-W8a。
- **证据锚点**：MANUSCRIPT L124/L199（10,535 vs 11,069）、L123（1,013 vs 1,420）。
- **Minimum remedy**：Data Provenance 单点统一并说明换算（9,702 原发 + 737 正常等中间口径）。
- **可选强化**：—（报告未提供）。

### C5｜JUN R² 图例更新（0.007 → 0.126）
- **来源**：R1-图与表。
- **证据锚点**：图 3h 图例 L255 仍列 R² 0.007 旧值，正文 L65 已用固定定义 0.126 替换。
- **Minimum remedy**：图例同步更新为 0.126。
- **可选强化**：—（报告未提供）。

### C6｜图例 FDR 附加有效独立检验 caveat
- **来源**：R1-W5；R1-图与表；DA-m5。
- **证据锚点**：图 2B 图例 L243（"276/286 drugs FDR<0.05 (Benjamini–Hochberg)"）。
- **Minimum remedy**：图例附加 ≈19 有效独立检验 / 药物类级 caveat。
- **可选强化**：—（报告未提供）。

### C7｜构造名统一标注（bulk/cell/coexpr/E）
- **来源**：R1-语言/术语。
- **证据锚点**：MANUSCRIPT L50（药物关联默认 NetITH_bulk，未显式标注构造名）。
- **Minimum remedy**：首现处统一标注构造名。
- **可选强化**：—（报告未提供）。

### C8｜IMvigor210 OS/response 报告对称化
- **来源**：DA-m4。
- **证据锚点**：Table 2 强调 "OS HR=1.14 [1.01–1.28], p=0.036"，淡化 "response OR=0.88, p=0.36" 与多变量 "OR=0.91, p=0.62"（SI L380）。
- **Minimum remedy**：并列呈现 OS 与 response/多变量零结果。
- **可选强化**：—（报告未提供）。

### C9｜"31,777 single cells" 异质合并说明
- **来源**：DA-m3。
- **证据锚点**：MANUSCRIPT L21（31,777 = GSE131907 6,834 + compendium 24,943，两来源构造不同）。
- **Minimum remedy**：说明两来源分析层级与构造不同（前者 vN 伪时间、后者 NetITH_E Shannon），避免暗示统一单细胞分析。
- **可选强化**：—（报告未提供）。

---

## D 类 — 期刊适配与呈现调整（Journal Fit & Presentation Adjustments）

### D1｜期刊分流定位（GB → Bioinformatics）
- **来源**：EIC-M1~M5。
- **证据锚点**：全文气质（诚实的负结果 + 描述子表征 + 报告协议）。
- **Minimum remedy**：按 Bioinformatics 层级定位，投稿层级与 cover letter 相应调整（在 cover letter 直接建议转投/改投）。
- **可选强化**：—（报告未提供）。

### D2｜数据规模与平台广度这一真实卖点被负结果叙事掩盖
- **来源**：EIC-m4。
- **证据锚点**：MANUSCRIPT L21（1,013 / 11,069 / 31,777）；L123–128（数据来源）。
- **Minimum remedy**：讨论中明确"这篇论文贡献了关于此类描述子在什么条件下成立/失效的边界知识"，为 Bioinformatics 读者提供可引用的经验性结论。
- **可选强化**：—（报告未提供）。

### D3｜摘要补一句协议价值陈述
- **来源**：EIC-m2。
- **证据锚点**：MANUSCRIPT L21（协议通过/部分通过/不通过堆叠，无正向提炼）。
- **Minimum remedy**：摘要加入一句协议价值陈述（如"四测协议可区分具有跨系统迁移性的描述子，见金标准面板校准"）。
- **可选强化**：—（报告未提供）。

### D4｜signaling entropy benchmark caveat 上正文
- **来源**：EIC-m3；R2-W9；DA-m1。
- **证据锚点**：SI L19（"a STRING v12 high-confidence scaffold was originally intended … the correlation scaffold was used instead"）；MANUSCRIPT L42（"NetITH's median ρ (0.217) exceeds SR's (0.158)"）。
- **Minimum remedy**：正文 L42、Fig 1 图注、SI-N20 census 中显式标注 SR 为 correlation-scaffold 变体。
- **可选强化**：用 STRING 骨架重算 SR 作公平比较，或将结论降级为"与 correlation 骨架 SR 相比"（R2-W9）。

### D5｜生物学解释精度（模块命名 / immune-composition / AP-1 因果 / matched-normal）
- **来源**：R2-W7；R2-W8；DA-M5。
- **证据锚点**：SI L163（"AP-1/Stress (JUN, ATF4, FOS, STAT1, FOXP3)"）；SI L81（"a minor immune-composition component"；62 基因 B 细胞主导）；MANUSCRIPT L61（"GRN ablation moves NetITH by <1%"）；L238（matched-normal "median 2.95 vs 2.96; p=0.41"）。
- **Minimum remedy**：重命名模块（FOXP3 不应入 "AP-1/Stress"）；"immune-composition"→"cell-lineage identity（B 细胞谱系）"；AP-1"主导"限定为观测性/相关性、非因果；matched-normal 加血源 caveat 或删除该陈述；给免疫/细胞组成"minor"定性补定量依据（DA-M5）。
- **可选强化**：—（报告未提供）。

### D6｜协议泛化性限定（单 arena 演示）
- **来源**：R3-4.3。
- **证据锚点**：MANUSCRIPT L112（"applying all four tests uniformly … on the same GDSC drug panel, TCGA purity annotations, and the GSE25066 neoadjuvant cohort"）；SI-N21 L218（"a first, seven-member pass with a two-member positive arm"）。
- **Minimum remedy**：明确限定适用范围为 "expression-graph descriptors on pharmacogenomic arenas"。
- **可选强化**：补充至少一个非药物 arena 的演示（如免疫治疗、空间转录组、代谢网络）。

### D7｜"sample-level" → "cohort-referenced"
- **来源**：R3-3.2。
- **证据锚点**：MANUSCRIPT L26/L36/L133（"sample-specific"）；L133（"NetITH is therefore a reference-cohort-normalized score"）。
- **Minimum remedy**：全文统一改称 "cohort-referenced sample score"，避免转化读者误以为样本自足、可跨实验室直接比较。
- **可选强化**：—（报告未提供）。

### D8｜命名错位标注（NetITH 借用 "ITH" 词汇）
- **来源**：R3-6.2。
- **证据锚点**：标题 NetITH vs 结论（与 genomic ITH 正交 L38/L59、非异质性度量、非 biomarker L21）。
- **Minimum remedy**：标题或摘要首段标注 "a regulatory-graph descriptor, not an intratumoural-heterogeneity measure"。
- **可选强化**：—（报告未提供）。

### D9｜非归一化 Laplacian 选择的 post-hoc 正当化风险披露
- **来源**：DA-m2；R3-2.2c（相邻）。
- **证据锚点**：SI L183（"the normalized form yields median Spearman ρ = −0.127 … versus median ρ = +0.232"）。
- **Minimum remedy**：在正文正面讨论非归一化选择对结果的决定性（非仅脚注），披露研究者自由度风险。
- **可选强化**：与 A1 的 normalized-Laplacian 正面解读合并处理。

---

## 条目统计

- **A 类（实质性方法学修订）**：8 条（A1–A8）
- **B 类（主张与措辞重新框定）**：10 条（B1–B10）
- **C 类（文档一致性与引用修补）**：9 条（C1–C9）
- **D 类（期刊适配与呈现调整）**：9 条（D1–D9）

**合计：36 条修订条目。** 全部条目均可追溯至五席报告的具体条目号；无任何编造评论。
