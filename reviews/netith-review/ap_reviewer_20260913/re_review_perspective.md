# Re-Review 验证报告 — Perspective 席位（R3）

- **模式**：re-review（验证复审），Perspective Reviewer（跨学科/临床转化视角）席位
- **首轮身份**：Peer Reviewer 3 — 系统生物学/网络科学 + 临床转化视角
- **本席负责条目**：B1–B10、D1–D3、D6–D9（其余 A/C/D4/D5 由其他席位核验）
- **核验文件**（只读，未做任何修改）：
  - 修订后主稿 `results/MANUSCRIPT_DRAFT.md`（329 行，全文已读）
  - 修订后 SI `results/submission/Supplementary_Information.md`（387 行，全文已读）
  - 修订路线图 `reviews/netith-review/ap_reviewer_20260913/revision_roadmap.md`
  - 本席首轮报告 `perspective_report.md`
  - 附：`results/submission/Cover_Letter.tex`（D1/B1 的 remedy 显式指向 cover letter，故纳入核验）
- **裁决标尺**：✅ 落实 / 🟡 部分落实 / ❌ 未落实。每条均独立回原文核对并附原文引用证据。

---

## 一、逐条追溯矩阵

### B 类 — 主张与措辞重新框定

| 条目 | 首轮要求摘要 | 修订稿证据锚点（原文引用） | 裁决 |
|---|---|---|---|
| **B1** | 标题/摘要前置"负结果+四测协议"，删除/弱化 "partly transferable" | ✅ 主稿 L1 新标题 "NetITH: a characterized spectral-entropy descriptor … **with a four-test reporting protocol** for network-state scores"；主稿正文 "partly transferable" 已 0 命中。摘要 L21 负结果前置（"only partially satisfies … does not transfer"）、克制结论居中（"should not be interpreted as a biomarker"）。<br>❌ 残留：SI 内页标题 `Supplementary_Information.md:241` 仍为旧标题 "…**with context-dependent, partly transferable clinical associations**"；`Cover_Letter.tex:125` 亦沿用旧标题含 "partly transferable"。 | 🟡 部分落实 |
| **B2** | "有效维度"降格或落地 exp₂(H) | ✅ 主稿 L26 "our target quantity is the **spectral dispersion** of a sample's regulatory graph under the curated CollecTRI prior (a graph-entropy analogue of effective dimensionality; Online Methods)"；L84 改 "it captures **regulatory-graph spectral dispersion** rather than a plasticity pathway"；L88 改 "**spectral organization**"。核心措辞已降格（选降格路线，未给 exp₂(H)，可接受）。<br>❌ 残留：`Supplementary_Information.md:327`（Supplementary Fig. 13 图注）仍 "NetITH **captures effective dimensionality** rather than a plasticity pathway"，与主稿 L84 未同步；L26 括号内 "graph-entropy analogue of effective dimensionality" 对冲保留。 | 🟡 部分落实 |
| **B3** | "construction artifact" 表述收敛（删 "proved"） | ✅ 主稿 L52 "The earlier opposite-direction trend therefore **reflects the construction change — both estimates are null** — and is not evidence of context-dependent reversal"；摘要 L21 "**reflecting a construction change** (both estimates null)"；`Supplementary_Information.md:231`（SI-D2）"the early trend **reflects the construction change** … neither version constitutes evidence"。"proved" 已删。<br>❌ 残留：主稿 Fig 2C 图注 L244 仍 "an earlier top-300-gene/62-edge variant gave OR=1.27 (p=0.13), **a construction artifact** (see Results)"，术语未统一为 "change"。 | 🟡 大部分落实（残留术语不一致） |
| **B4** | 四测协议定位为方法学交付物，NetITH 降格为校准实例 | ✅ 主稿 L28 "Our methodological contribution is the **four-test reporting protocol** … **with NetITH as its first, fully worked calibration case**; the descriptor itself is presented with explicit sensitivity boundaries rather than as a validated biomarker"；L114 "The general lesson is the **four-test protocol** above, which we propose as a reporting standard"；标题 L1 前置协议。重心已倒转。 | ✅ 落实 |
| **B5** | "增殖无关直接效应主导"措辞收敛 | ✅ 主稿 L50 "consistent with the known **proliferation-rate confounding of IC50 metrics**"；L84 "although the ln(IC50) readout itself is **partly confounded by proliferation rate**"；`Supplementary_Information.md:225`（SI-D1）"the AUC-readout collapse and the PRISM null constitute **stronger, readout-level evidence that the ln(IC50) association is substantially proliferation-confounded**"。<br>❌ 残留：`Supplementary_Information.md:33`（SI-N3）仍 "the association is **dominated by a proliferation-independent direct effect**"，与 SI-D1 L225/主稿 L50 直接冲突（见新问题 N7）。 | 🟡 部分落实 |
| **B6** | 临床转化路径内部矛盾（500–1,000 gene panel vs ≥5,000 genes）收敛 + 回答"比 proliferation signature 多带来什么" | ✅ `Supplementary_Information.md:235`（SI-D3）策略 (d) 明确自标 "(iii) below: stable estimation requires ≥5,000 genes) make this a **long-term design goal rather than a near-term plan**"；段末新增 ROI bar："Any clinical-NetITH surrogate must first clear an honest return-on-investment bar: … would need to **justify itself against the proliferation signature (GSE25066 OR=2.87 per SD, p<0.001; SI-N21) before panel investment**. Until that bar is cleared, the clinical-surrogate pathway remains a long-term prospect rather than an immediate direction." 内部矛盾已正面消解，投入产出之问已正面回答。 | ✅ 落实 |
| **B7** | "so what"：明确相对"有偏先验上的 dispersion 代理"的不可替代性 | ✅ 主稿 L108（Limitations 第二条）"**Why retain a network descriptor when cheaper ones correlate more strongly and one of them transfers better? Because the cheap baselines are also the most confounded**: … purity correlations of 0.19–0.62 versus NetITH's |ρ|≤0.093, and, **having no topology, they cannot be null-tested against a curated regulatory structure** the way NetITH can. NetITH is retained as the interpretable, purity-robust member of the panel rather than the strongest correlator"；L86 "The network prior changes what the score means: **interpretability, not accuracy, is its contribution**"；L114 Take-home message。 | ✅ 落实 |
| **B8** | 单细胞 d=0.69 由 Shannon 构造（NetITH_E）承载，不作 "partly transferable" 支撑 | ✅ 主稿 L77 "a **single-compendium exploratory observation that no independent cohort reproduced** … Bonferroni … p=0.086, so the association is reported as an **effect-size observation rather than a multiplicity-controlled finding**. The signal … is **carried by the Shannon-entropy formulation NetITH_E alone**, whereas von-Neumann-entropy variants … are null (mean/median/variance d≤0.08, p≥0.72)"。已明确 Shannon 构造承载、非核心 vN 构造；"partly transferable" 已从标题移除。 | ✅ 落实 |
| **B9** | nomogram/DCA 降格，防 biomarker 主张滑入 | ✅ 主稿 L74 "**a research tool, not a clinical assay**; the decision-curve and nomogram statistics are exploratory calibration examples and **must not be read as evidence of clinical utility**"；`Supplementary_Information.md:143`（SI-N13）补 .632-corrected C-index 与 "All MV NetITH p > 0.19 … incremental C-index of NetITH ≤ 0.002"；摘要已不提 DCA/nomogram。<br>🟡 残留：`Supplementary_Information.md:65`（SI-N5）仍 "**clinical utility is cancer-type-dependent**"，与主稿 "must not be read as evidence of clinical utility" 有轻微张力。 | 🟡 大部分落实 |
| **B10** | "context-dependent" 信号/噪声不可分：预指定规则或声明为描述性 | ✅ 主稿 L96 "The direction of the NetITH association is system- and context-dependent — **a descriptive, not mechanistic, characterization, since no pre-specified rule predicts which contexts reverse the sign** (Table 2)"。已明确为描述性框架（选后者路线）。 | ✅ 落实 |

### D 类 — 期刊适配与呈现调整

| 条目 | 首轮要求摘要 | 修订稿证据锚点（原文引用） | 裁决 |
|---|---|---|---|
| **D1** | 期刊分流定位 GB → Bioinformatics，cover letter 相应调整 | 🟡 稿件正文已按 Bioinformatics 相称的 "characterized descriptor + reporting protocol + 诚实负结果" 重框（标题 L1、摘要 L21、贡献 L28）。<br>❌ 但 `Cover_Letter.tex:119` 仍 "To: The Editor, **Genome Biology** (Springer Nature)"，L172 整节 "**Why Genome Biology**" 未改，未按 remedy "在 cover letter 直接建议转投/改投"。 | ❌ 未落实（cover letter 层） |
| **D2** | 数据规模/平台广度这一真实卖点显式化为"边界知识"贡献 | ✅ 主稿 L86 "The reader-facing takeaway is **boundary knowledge: which descriptor properties hold under which construction, readout, and system — and which do not — documented across four platforms and multiple independent cohorts**"；L108/L114 呼应。 | ✅ 落实 |
| **D3** | 摘要补一句协议价值陈述 | ✅ 摘要 L21 结尾 "The transferable contribution is the four-test reporting protocol … we distill for network-state descriptors before cross-system use; **its fixed-network transfer test empirically separates descriptors with literature-established cross-system associations (calibration sensitivity 1.0, specificity 1.0; SI-N21)**"。与 remedy 例文实质一致。 | ✅ 落实 |
| **D6** | 协议泛化性限定（单 arena 演示） | ✅ 主稿 L112 "a **pharmacogenomic arena; generalization to other arenas (e.g. immunotherapy, spatial, metabolic) is untested and the protocol's scope should be read accordingly**"。 | ✅ 落实 |
| **D7** | "sample-level" → "cohort-referenced" 全文统一 | ✅ 主稿 L26 "a **cohort-referenced, sample-resolved regulatory-state descriptor**"；L36/L133 双处 "NetITH is therefore a **reference-cohort-normalized score, not an absolute biological quantity**"。<br>🟡 残留："sample-specific" 仍在摘要 L21（"a sample-specific Laplacian"）、定义 L36（"sample-specific TF–target weighted graph"）、L28 出现，未按 "全文统一改称" 执行（未逐处配对 cohort-referenced 限定）。 | 🟡 部分落实 |
| **D8** | 命名错位标注（NetITH 借用 "ITH"） | ✅ 摘要 L21 "a characterized network-state descriptor — **a regulatory-graph score, not an intratumoural-heterogeneity measure** — and should not be interpreted as a biomarker"；L26 亦用 "a regulatory-graph score"。与 remedy 例文实质一致。 | ✅ 落实 |
| **D9** | 非归一化 Laplacian post-hoc 选择在正文正面披露（非仅脚注） | ✅ 主稿 L36 "This choice was informed by the observed drug-association contrast, **a researcher degree of freedom we disclose here and subject to the SI-N18 sensitivity analysis rather than hide as a default**"；`Supplementary_Information.md:183–185`（SI-N18）完整比较（normalized ρ=−0.127 vs non-normalized +0.232）+ "**Clipped-spectrum normalization disclosure**"（ε=Σ|λ⁻|/Tr L 分布：80.3% ε=0，中位 1.97%，max 18.26%）。 | ✅ 落实 |

---

## 二、新发现问题清单（修订引入/修订残留）

**N1｜SI 内页标题未同步（违反 B1 精神）。**
`Supplementary_Information.md:241` 仍为旧标题 "NetITH: a spectral-entropy descriptor … **with context-dependent, partly transferable clinical associations**"，与主稿新标题 L1 矛盾；"partly transferable"（B1/DA-C1 明确要求删除或弱化）仍残留在 SI 内页标题。

**N2｜Cover Letter 未随修订更新（三处陈旧）。**
`Cover_Letter.tex` 仍：① 投 Genome Biology（L119/L172 "Why Genome Biology"），与 D1 的 Bioinformatics 分流 remedy 相悖；② 用旧标题含 "partly transferable"（L125）；③ 保留已废弃的旧 null 数字 "a 50-draw rewired null, empirical p=1/51"（L172–207 段，A2 已要求 ≥1,000 draws，主稿已是 1,000-draw/empirical p=0.002），且称 "seven-descriptor census" 而主稿 L112/SI-N20 为 "six-descriptor panel"，数字口径矛盾。

**N3｜"clipped spectral entropy" 全链未闭合（任务专项核查项）。**
定义 L36（"clipped spectral entropy (von Neumann entropy analogue)"）、方法 L133（"H is a clipped spectral entropy on a near-normalized spectrum rather than a von Neumann entropy in the strict density-matrix sense" + ε 分布）、SI-N18 L185 已严格对冲；但下列位置仍无对冲地使用 "von Neumann entropy"：主稿 L28（"We introduce NetITH, the **von Neumann entropy** of …"）、Fig 1A 图注 L236（"Schematic of **von Neumann entropy** computation"）、方法 L190（GRN ablation "recomputing the Laplacian and **von Neumann entropy**"）、SI L15/L25/L115。术语链（标题/摘要已用 "spectral-entropy"、正文多处仍 "von Neumann entropy"）不闭合。

**N4｜"effective dimensionality" 残留于 SI 图注（B2 残留）。**
`Supplementary_Information.md:327`（Supplementary Fig. 13 图注）"NetITH **captures effective dimensionality** rather than a plasticity pathway"，与主稿 L84 "regulatory-graph spectral dispersion" 不一致。

**N5｜JUN R² 旧值（definition-mismatch）残留于 SI（C5 类，全稿一致性）。**
`Supplementary_Information.md:165`（SI-N15）仍 "JUN-only R² collapses from 0.28 in GDSC to a median **0.007 across 32 TCGA cancer types (~40-fold)**"，而主稿 L65 已更正为固定定义下 "0.126 pan-cancer (median 0.173 across 33 cancer types)"，且主稿明确称旧 0.007 "combined a definition mismatch"。SI-N15 未同步更正或标注。

**N6｜Fig 2C 图注 "construction artifact" 术语未统一（B3 残留）。**
主稿 L244（Fig 2C 图注）"a construction artifact"，正文/摘要/SI-D2 均已改 "construction change"。

**N7｜SI-N3 与 SI-D1/主稿对增殖混杂的解释直接矛盾（B5 残留，属内部矛盾）。**
`Supplementary_Information.md:33`（SI-N3）"the association is **dominated by a proliferation-independent direct effect**" vs `Supplementary_Information.md:225`（SI-D1）"the ln(IC50) association is **substantially proliferation-confounded**"（后者与主稿 L50/L84 一致）。同一 SI 文件内对同一关联的定性相反，须统一。

---

## 三、总评

**总评（一句）**：本席负责的 16 条中 8 条✅落实、6 条🟡部分落实、2 条❌未落实（D1 cover letter 未改投 Bioinformatics、且 B1/D1 的旧标题与 "partly transferable" 残留于 SI 内页标题与 Cover Letter），三项 Major（B2 有效维度、B6 转化矛盾、B7 so-what）已在主稿实质降格/消解/正面回答，但"clipped spectral entropy / effective dimensionality / JUN R² / proliferation-independent / construction artifact"五组术语在 SI 图注、SI-N3、SI-N15 与 Fig 图注上残留未同步，构成一批可机械修补的文档一致性问题，建议作者在进入下一轮前做一次全库术语 grep 对齐并更新 Cover Letter 的期刊指向与旧 null 数字。
