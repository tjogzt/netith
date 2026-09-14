# 领域评审报告（Peer Reviewer 2 — Domain Reviewer）

## Manuscript Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Manuscript ID**: N/A（投稿前）
- **Review Date**: 2026-09-13
- **Review Round**: 第 1 轮

---

## Reviewer Information

### Reviewer Role
Peer Reviewer 2 (Domain)

### Reviewer Identity
癌症基因组学 + 药物敏感性领域专家，熟悉 GDSC/PRISM/DepMap、TCGA、GSE25066、IMvigor210 数据生态，以及网络熵 / 调控状态描述子文献（Teschendorff signaling entropy、SCENT、CytoTRACE、MAD/表达散布度量、PRISM 复现性）。

### Review Focus
从领域视角审查：(1) 生物学解释的准确性（AP-1/JUN 主导、增殖混杂、耐药方向性）；(2) 临床主张的克制度（"不应解释为生物标志物"的定位与呈现证据是否一致；GSE25066 反向趋势=构造伪影的论证是否充分）；(3) 文献覆盖完整性；(4) 数据同源性声明（新队列样本来源是否核验）；(5) 领域增量贡献。

---

## Overall Assessment

### Recommendation
- [x] **Major Revision** — 需实质性修订并再审

### Confidence Score
**4** — 大部分在本人专长范围内，信心高（癌症药物敏感性数据生态与网络熵描述子为核心专长；单细胞空间部分为相邻领域）。

### Summary Assessment
本文定义 NetITH（CollecTRI TF–target 图上 von Neumann 熵），并在 GDSC / TCGA / 单细胞 / 空间四个平台上系统刻画其数学性质、临床关联与跨系统可迁移性，结论罕见地诚实：这是一个"已被刻画的网络状态描述子，不应解释为生物标志物"，并提炼出四测报告协议（null-model / scalar-baseline / confounding / fixed-network）。从领域视角看，方法本身的构造控制（signed-permutation null、amplitude-matched null）与负结果披露（PRISM 0/1,482、AUC 失效、DrugComb 无富集）质量高，四测协议是有价值的可迁移贡献。但存在若干需修订的实质问题：SI-D2 与主文对 GSE25066 的解释存在直接矛盾（一个说"构造伪影"，一个仍保留"细胞系特异性"旧结论）；"构造伪影"结论本身建立在两个均不显著的点估计上；信号熵 benchmark 用的是 correlation 骨架而非 canonical PPI 骨架；文献覆盖存在多处确证缺失（PRISM 来源、CytoTRACE、Aran 纯度、Haibe-Kains 跨库不一致性等）；单细胞 compendium 的同源性声明含治疗前队列却声称"免疫检查点治疗患者"。这些多为可修复的表述/一致性/引用问题，故建议 Major Revision 而非 Reject。

---

## Strengths

### S1: 罕见的克制性结论定位，且有真实负结果背书
主文在摘要即明确自限定位："NetITH is therefore a characterized network-state descriptor and should not be interpreted as a biomarker"（MANUSCRIPT L21），take-home 亦重申"rules out single-gene reconstruction, cross-system coefficient transfer, and independent prognostic value"（MANUSCRIPT L114）。这一克制度不是空话，而是由 PRISM null、AUC 失效、DrugComb p=0.75 等真实负结果支撑，在同类"新描述子"论文中极为罕见。
**Evidence Anchor**: `text: MANUSCRIPT L21 "should not be interpreted as a biomarker"；MANUSCRIPT L114 "rules out ... independent prognostic value"`

### S2: 四测报告协议是可迁移的方法学增量
L110 将描述子评估标准化为四测（拓扑 vs null / scalar baseline / confounding / fixed-network transfer），并用 SI-N21 的七成员 gold-standard 面板做了 acceptance-direction 校准（transfer 测试 sensitivity/specificity 均 1.0，SI L216）。这是对"网络状态描述子如何报告"这一方法学缺口的真实贡献，领域价值高于描述子本身。
**Evidence Anchor**: `text: MANUSCRIPT L110 "a four-test procedure for evaluating any network-state descriptor"；SI L216 "sensitivity 1.0, specificity 1.0"`

### S3: 读出特异性诊断正确且归因严谨
作者正确识别 ln(IC50) 的增殖混杂（引用 Hafner 2016 [18]），并用量化三因子归因定位 GDSC→PRISM 崩塌主要来自 readout（配对中位 ρ 0.236→0.058→0.031，SI L189），而非 cell-line 覆盖或 drug spectrum。这是药物敏感性领域最被低估、也最难做对的一类分析。
**Evidence Anchor**: `text: SI L189 "Most of the GDSC-to-PRISM collapse is therefore reproduced by switching the readout within GDSC itself, consistent with the proliferation-rate confounding of IC50 metrics [18]"`

### S4: 构造控制超越常规
signed-permutation null（中位 ρ 0.232 vs null 0.016，SI L171）与 amplitude-matched null（wiring+sign 通道保留 ρ=0.158，SI L159）将"拓扑贡献"与"表达幅度贡献"做了解耦，比绝大多数描述子论文的"与随机网络比一下"严格得多。
**Evidence Anchor**: `text: SI L159 "the curated wiring and edge signs alone carry roughly two-thirds of the association strength"`

---

## Weaknesses

### W1: SI-D2 与主文对 GSE25066 的解释存在直接矛盾
**Problem**: 主文已把 GSE25066 反向趋势定性为"构造伪影"（"The earlier opposite-direction trend is therefore a construction artifact, not evidence of context-dependent reversal"，MANUSCRIPT L52），但 SI-D2 仍保留旧结论："higher NetITH associated with higher pCR (OR=1.27 per SD, p=0.13; MD Anderson OR=1.44, p=0.050) ... indicating that the GDSC-derived resistance association may be cell-line-specific rather than a general clinical property"（SI L229）。同一批数据、同一文件的补充讨论与主文结论相反，且 SI-D2 引用的"MD Anderson OR=1.44, p=0.050"正是主文现已判定为伪影的 reduced-construction 亚组结果。
**Evidence Anchor**: `text: MANUSCRIPT L52 "a construction artifact, not evidence of context-dependent reversal"；SI L229 "MD Anderson OR=1.44, p=0.050 ... may be cell-line-specific rather than a general clinical property"`
**Why it matters**: 直接削弱"构造伪影"论证的内部一致性；审稿人或读者读到 SI-D2 会认为作者团队自身尚未统一结论，也暴露了 SI 未随主文修订同步更新。
**Suggestion**: 统一 SI-D2 的表述——要么明确标注"本段为历史版本，已被 fixed-network 重算取代"，要么把 SI-D2 改写成与主文 L52 一致并解释为何 MD Anderson 亚组旧结果不可信。全文检索"OR=1.27 / cell-line-specific / opposite direction"确保无残留旧结论。
**Severity**: Major
**Confidence**: 5 — 核心专长：药物敏感性队列解读

### W2: "构造伪影"结论建立在两个均不显著的点估计上
**Problem**: 主文称 reduced construction 给 OR=1.27 (p=0.13)，fixed network 给 OR=0.86 (p=0.29)——两个点估计都不显著。把方向从 1.27 翻到 0.86 之后读出"与细胞系耐药方向一致（though weaker and non-significant）"，本质是在两个 null 之间选择了一个方向来做定性陈述。功率分析（~80% power 检测 OR≥1.5，MANUSCRIPT L52）只能排除中等效应，无法区分"伪影导致的假反向"与"真实但微弱的上下文相关反转"。
**Evidence Anchor**: `text: MANUSCRIPT L52 "OR=1.27 per SD [0.93–1.74], p=0.13 ... OR=0.86 per SD [0.64–1.14] (p=0.29)"`
**Why it matters**: "构造伪影"是全文关键的负向澄清声明之一，但证据强度（两个 p>0.1 的估计相减）不足以支撑这么强的定性；更诚实的表述是"方向在构造间不稳定，两者皆 null"。
**Suggestion**: 将结论弱化为"方向对网络构造敏感且不稳健；在任一构造下均无显著关联"，保留对 reduced-construction 不可比性的技术解释，但不要称其为"proved construction artifact"（abstract L21 也用 "proved"）。可补充一个中间构造的敏感性梯度（62→567 edges 的连续过渡）以真正证明是构造而非样本所致。
**Severity**: Major
**Confidence**: 4 — 相邻领域：临床队列效应量解读

### W3: "不应解释为生物标志物"与保留的 nomogram/DCA"净获益"表述存在张力
**Problem**: 摘要与正文反复声明不作生物标志物（L21、L114），但 SI-N5 与 SI-N13 仍报告 decision-curve analysis 的"net benefit over treat-all is positive in BRCA, CRC, and KIRC"（SI L65）与 nomogram apparent C-index 0.66–0.83（SI L143），且这些单癌种结果未经独立验证。主文 L74 加了"a research tool, not a clinical assay"的免责声明，但摘要、标题图注与 SI 的"净获益"语言会让生物标志物主张重新滑入。
**Evidence Anchor**: `text: SI L65 "Net benefit over treat-all is positive in BRCA, CRC, and KIRC"；MANUSCRIPT L74 "a research tool, not a clinical assay"`
**Why it matters**: 克制度是本文的立身之本；任何"净获益""C-index"式的效用呈现都可能被引为临床价值，与核心定位冲突。
**Suggestion**: 要么删去 nomogram/DCA，要么将二者明确降格为"协议示例/敏感性说明"并在摘要与 SI 同步声明这些数字不得解释为临床效用（BRCA/CRC/KIRC 的净获益来自 7 个癌种中的 3 个、未校正多重比较、未独立验证）。
**Severity**: Major
**Confidence**: 4 — 相邻领域：临床效用判读

### W4: 头条结果恰是最被增殖混杂的读出
**Problem**: 摘要与结果均以"286/286 方向一致、276 FDR<0.05"为最突出的正结果（L21、L50），但该关联在 AUC 上消失（median ρ=0.02，L50）、在 PRISM 上为 null（0.002，L50），且 Sobel 中介仅 14.8% 用的是 4 基因增殖 metagene（MKI67/PCNA/MCM2/TOP2A，SI L33）——该 metagene 是真实倍增时间的弱代理，因此 14.8% 很可能低估增殖混杂（Hafner 2016 的核心结论正是 IC50 被 growth rate 主导）。正文 L84/L108 承认"the ln(IC50) readout itself is partly confounded by proliferation rate"，但 take-home 未把"286/286 的正关联本质上与增殖代理一致"讲透。
**Evidence Anchor**: `text: MANUSCRIPT L50 "recomputing on AUC abolishes the association (median ρ=0.02"；SI L33 "median mediated proportion ... was 14.8%"`
**Why it matters**: 领域读者会问：一个在去增殖混杂读出（AUC/PRISM）上失效的描述子，其"耐药"生物学意义还剩多少？本文最强的可辩护结论其实是 null，而不是 286/286。
**Suggestion**: 在 Discussion 显式陈述"NetITH 的 GDSC ln(IC50) 关联与增殖代理一致，且在 AUC/PRISM 上消失，因此不支持 NetITH 作为耐药状态的真实调控决定因素"；把 286/286 从"结果"重新框定为"用于引出读出特异性的观察"。可补一个 doubling-time（如 DepMap/文献 growth rate）与 NetITH 的直接相关作为增殖混杂的正面证据。
**Severity**: Major
**Confidence**: 5 — 核心专长：增殖混杂与药敏读出

### W5: 文献覆盖存在多处确证缺失（引用不全）
**Problem**: 引用列表（MANUSCRIPT L271–320）缺少以下确凿存在的关键文献：
1. **PRISM Repurposing 来源**——主文分析 PRISM Repurposing 19Q4（L50、L94、SI-N19）却从未引用其来源论文（Corsello et al., *Nat Cancer* 2020）；
2. **CytoTRACE**——正文多处用 "CytoTRACE proxy"（L108、L112、SI-N20）却未引用 Gulati et al., *Science* 2020；
3. **肿瘤纯度**——Test 3 使用 Aran 纯度估计（SI L153 "all five published purity estimates (Aran et al.)"），Aran et al., *Nat Commun* 2015 未入引用表；
4. **跨库不一致性**——Haibe-Kains et al., *Nature* 2013（GDSC/CCLE 药敏不一致）对 L50/SI-N19 的 cross-screen concordance 讨论高度相关却缺席；
5. **CTRP**——L94 提及 "the CTRP pharmacogenomic panel" 却未引用（Rees et al., *Nat Chem Biol* 2016）；
6. 多个复现队列论文（SI L283：GSE120575=Sade-Feldman *Cell* 2018、GSE123139=Li *Nat Med* 2019、Xue *Nature* 2022，以及 L126 的 Alvarez-Breckenridge、Pozniak）均无对应 reference 条目。
**Evidence Anchor**: `absence: References (MANUSCRIPT L269–320) — expected PRISM (Corsello 2020), CytoTRACE (Gulati 2020), Aran 2015, Haibe-Kains 2013, CTRP, Sade-Feldman/Li/Xue/Alvarez-Breckenridge/Pozniak; checked 参考文献列表 + SI L126/L283 + SI-N14`
**Why it matters**: 药物敏感性数据生态的同行最看重跨库复现性与纯度混杂，这些是本文结论的直接支柱；缺引用既削弱可追溯性，也让"文献覆盖完整"的领域标准不达标。
**Suggestion**: 补齐上述引用，并在正文相应位置加引（尤其 PRISM 与 Haibe-Kains 2013，后者应进入 L50 的 cross-screen 讨论）。
**Severity**: Major
**Confidence**: 5 — 核心专长：数据生态与文献

### W6: 单细胞 compendium 的同源性声明与治疗状态不一致
**Problem**: 主文把发现队列描述为 "integrated cancer cell-specific scRNA-seq of immune-checkpoint-treated patients [29] ... with outcome annotation (Favourable/Unfavourable)"（MANUSCRIPT L126），却把 Tirosh 2016（治疗前黑色素瘤图谱）与 Jerby-Arnon 2018（治疗前肿瘤、程序预测未来抗 PD-1 耐药）列为 constituent studies。这两个队列并非 ICI 治疗队列，其 "Favourable/Unfavourable" outcome 如何与治疗中的 Bassez/Yost/Bi 统一 harmonize 未作说明；且 QC 使患者数从 223 降至 113（>50% 流失，SI L115）。这直接关系到头条单细胞结果（d=0.69, p=0.017）的同质性。
**Evidence Anchor**: `text: MANUSCRIPT L126 "immune-checkpoint-treated patients [29] ... Constituent studies: Bassez [30], Yost [31], Tirosh [32], Jerby-Arnon [33]"；SI L115 "the pipeline processed 24,943 cells from 113 patients"`
**Why it matters**: 若 outcome 定义在治疗前/治疗后队列间不可比，"Favourable/Unfavourable" 的 d=0.69 可能是队列构型而非生物信号；这是投稿前必须核验的样本来源声明。
**Suggestion**: 逐一列出每个 constituent study 的治疗状态（naive / on-ICI / post-ICI）与 outcome 定义来源；对治疗前队列说明其 outcome 的赋值依据；若无法统一，则将发现队列限定为真实 ICI-treated 子集并重算 d。补充 223→113 的逐层流失表。
**Severity**: Major
**Confidence**: 4 — 相邻领域：单细胞队列注释

### W7: AP-1/Stress 模块命名与"免疫成分"表述的生物学精度不足
**Problem**: 三处：(i) TF 模块把 FOXP3 归入 "AP-1/Stress (JUN, ATF4, FOS, STAT1, FOXP3)"（SI L163），而 FOXP3 是 Treg 谱系 TF，与 AP-1/应激无生物学关联，提示该模块是跨 1,013 条混合谱系细胞系的相关性聚类产物，含谱系/组成伪影；(ii) 收敛分析把 B 细胞谱系基因（PAX5/CD19/CD79B/BCL2）解释为 "a minor immune-composition component"（SI L81），但 GDSC 细胞系无浸润免疫细胞——这反映的是细胞系自身的 B 细胞谱系身份，不是"组成"；(iii) "JUN/AP-1 regulon dominates NetITH"（L65，R²=0.28）是观测相关，而因果 GRN ablation 仅使 NetITH 移动 <1%（"JUN +0.74% ... opposing the observational associations"，L61）——正文已承认此张力，但通篇"AP-1 主导"的措辞仍可能被读作因果。
**Evidence Anchor**: `text: SI L163 "AP-1/Stress (JUN, ATF4, FOS, STAT1, FOXP3)"；SI L81 "immune-composition component"；MANUSCRIPT L61 "GRN ablation moves NetITH by <1% for any TF"`
**Why it matters**: 这些是领域内可被直接挑出的生物学解释错误/不精确，削弱"调控决定因素"叙述的可信度。
**Suggestion**: 重命名模块（避免 FOXP3 入"AP-1/Stress"）；把"immune-composition"改为"cell-lineage identity（B 细胞谱系）"；在 L65 及 Discussion 统一把 AP-1"主导"限定为"观测性/相关性主导，非因果"。
**Severity**: Minor
**Confidence**: 4 — 核心专长：AP-1/TF 生物学

### W8: "tumour vs matched-normal 无区分"不是有意义的肿瘤生物学陈述
**Problem**: Fig 1C（L238）以 "Primary tumours and matched normals show overlapping distributions (median 2.95 vs 2.96; p=0.41); NetITH does not separate the two sample types" 作为性质陈述，但 TCGA matched normals 绝大多数是外周血来源。血样与肿瘤在一个 TF 多样性度量上得分相近，可能意味着该度量对肿瘤生物学不敏感，而非"肿瘤与正常等价"。
**Evidence Anchor**: `text: MANUSCRIPT L238 "median 2.95 vs 2.96; p=0.41 ... does not separate the two sample types"`
**Why it matters**: 该陈述可能被反向解读为方法缺陷信号，作者却将其作为中性"性质"呈现。
**Suggestion**: 注明 matched normal 主要为血源性，并解释该非区分的两种可能含义（构造不敏感 vs 血液高 TF 多样性），或直接删除此陈述以避免误导。
**Severity**: Minor
**Confidence**: 4 — 核心专长：TCGA 样本构成

### W9: signaling entropy benchmark 用了 correlation 骨架而非 canonical PPI 骨架
**Problem**: 主文 L42 称 "head-to-head with Teschendorff signaling entropy ... NetITH's median ρ (0.217) exceeds SR's (0.158)"，但 SI-M3（SI L19）披露 "a STRING v12 high-confidence scaffold was originally intended, but ... the correlation scaffold was used instead"。即所谓 "signaling entropy" 是 correlation-derived adjacency 的降级变体，并非 Teschendorff 原始定义（基于 PPI/STRING 网络）。主文未携带这一 caveat。
**Evidence Anchor**: `text: SI L19 "a STRING v12 high-confidence scaffold was originally intended ... the correlation scaffold was used instead"；MANUSCRIPT L42 "NetITH's median ρ (0.217) exceeds SR's (0.158)"`
**Why it matters**: "NetITH 优于 signaling entropy" 的比较对象并非 canonical 方法，比较结论的领域说服力受损。
**Suggestion**: 在主文 L42 与 Fig 1 图注、SI-N20 census 中显式标注 SR 为 correlation-scaffold 变体；若可能，用 STRING 骨架重算 SR 以作公平比较，或将结论降级为"与 correlation 骨架 SR 相比"。
**Severity**: Major
**Confidence**: 4 — 核心专长：signaling entropy 方法学

---

## Detailed Comments

### Title & Abstract
- 标题准确、信息密度高；"partly transferable" 与正文结论一致。
- 摘要以最被增殖混杂的 286/286 ln(IC50) 结果打头（L21），AUC/PRISM 无效放在其后，建议重排以把克制的结论前置（见 W4）。

### Introduction
- 对既有描述子的三元对比（object/scaffold/level，L26）清晰，是领域内少见的精确分类。
- 对 MAD 的定位（"structurally blind"）公允，但未引用任何表达散布/转录组熵的定量文献（见 W5），research-gap 论证略欠文献支撑。

### Literature Review / Theoretical Framework
- 网络熵主线（West 2012、Banerji 2013/2015、Teschendorff 2010、SCENT 2017）覆盖良好；缺口在药物敏感性侧（PRISM 来源、Haibe-Kains 2013、CytoTRACE、Aran 2015）——见 W5。
- 理论框架（von Neumann 熵 + 图谱 Laplacian）合理，但 "effective dimensionality" 的生物学含义在正文中未给出操作化定义，与已有 differentiation-potential entropy 的边界需更明确。

### Results / Findings
- 构造控制部分（L42）是全篇最强段落。
- GSE25066 段（L52）与 SI-D2 矛盾（W1）、"伪影"定性过强（W2）。
- 单细胞 compendium 结果（L77）的同源性存疑（W6）。

### Discussion
- L84 的 mechanistically 段落诚实地区分了"维持分化 + 适应"与"增殖-分化轴"两种解释（SI-D1 亦如此），值得肯定。
- L92 的 AP-1 衰减（0.28→0.126）论述准确，但需避免把相关当因果（W7）。

### Conclusion
- Take-home（L114）克制，与定位一致；但摘要的正结果前置（W4）削弱了克制度的一致性。

### References
- 格式基本规范；缺引用清单见 W5。

---

## Questions for Authors

1. **GSE25066 结论以哪一版为准？** SI-D2（"MD Anderson OR=1.44, p=0.050 ... cell-line-specific"）与主文 L52（"construction artifact"）直接矛盾。请统一，并说明 MD Anderson 亚组的旧 OR=1.44/p=0.050 在 fixed-network 重算后为何不再可信，或明确 SI-D2 为已废弃的历史表述。

2. **单细胞 compendium 的 outcome 如何跨治疗状态 harmonize？** 请逐研究列出治疗状态（naive/on-ICI/post-ICI）与 Favourable/Unfavourable 的赋值依据，尤其 Tirosh 2016 与 Jerby-Arnon 2018（均非 ICI 治疗队列）的 outcome 从何而来；若无法统一，是否已将发现队列限定为真实 ICI-treated 子集？

3. **signaling entropy benchmark 是否为 canonical 方法？** SI-M3 表明用的是 correlation 骨架而非 STRING PPI 骨架。能否用 STRING 骨架重算 SR，以验证主文 "NetITH 优于 SR" 的结论在 canonical 方法下是否成立？

4. **"286/286 ln(IC50) 正关联"的生物学定位是什么？** 在 AUC/PRISM 上消失、增殖 metagene 中介 14.8%（且该 metagene 可能低估增殖）的前提下，作者是否同意把 GDSC 关联正式定性为"与增殖代理一致、非耐药状态的调控证据"，而非"耐药关联"？

---

## Minor Issues

### Language / Grammar
- 摘要 "proved to be a construction artifact"（L21）的 "proved" 过强，建议改 "was shown to reflect a construction change"（见 W2）。

### Citation Format
- L126 的 Alvarez-Breckenridge、Pozniak 与 SI L283 的 Sade-Feldman、Li、Xue 均无 reference 编号（见 W5）。

### Figures and Tables
- Fig 1C 的 "tumour vs matched-normal" 非区分陈述需加血源 caveat（W8）。

---

## Criterion-Bound Judgements

Calibration status: `NOT_CALIBRATED`

| Dimension | Criterion source | Judgement | Evidence anchor(s) | Rationale | Uncertainty / scope limit | Decision bearing? |
|---|---|---|---|---|---|---|
| Originality | 领域描述子谱系 | MEETS | MANUSCRIPT L26/L110 | 描述子本身为既有图谱熵在 curated TF 骨架上的新实例，但四测协议与构造控制有方法学新意 | 与 SCENT/不同网络熵的边界仍偏定性 | 否 |
| Methodological Rigor | 药敏数据生态标准 | MEETS | MANUSCRIPT L42；SI L159/L171 | 构造 null、读出归因、纯度控制达到并超过领域惯例 | 增殖 metagene 弱代理（W4） | 否 |
| Evidence Sufficiency | 临床/单细胞结论 | PARTLY_MEETS | MANUSCRIPT L52；SI L115/L126 | "伪影"与单细胞 outcome 的同质性证据不足（W2/W6） | 单细胞队列注释细节缺失 | 是 |
| Argument Coherence | 主文 vs SI 一致性 | PARTLY_MEETS | SI L229 vs MANUSCRIPT L52 | SI-D2 与主文结论直接矛盾（W1） | — | 是 |
| Writing Quality | 整体 | MEETS | 全文 | 清晰、克制、结构好；个别 "proved" 过强 | — | 否 |
| Literature Integration | 引用完整性 | PARTLY_MEETS | MANUSCRIPT L269–320 | 缺 PRISM/CytoTRACE/Aran/Haibe-Kains/CTRP 等确证文献（W5） | 未逐条核对全部 50 条引用 | 是 |
| Significance & Impact | 对药物敏感性/异质性研究 | PARTLY_MEETS | MANUSCRIPT L110/L114 | 四测协议有价值；描述子本身的增量贡献（ΔR²=0.003、AUC/PRISM null）有限，负结果价值高于正结果 | — | 是 |

**推荐理由**：核心方法诚实、构造控制优秀，但 SI/主文矛盾（W1）、同源性存疑（W6）、文献缺口（W5）、以及正结果前置与克制定位的张力（W3/W4）均为可修复但不修复则不宜发表的决策相关项，故判 Major Revision。四项决策相关缺陷均可通过统一表述、补引用、补队列注释在修订轮内闭合，无致命性不可修复缺陷。
