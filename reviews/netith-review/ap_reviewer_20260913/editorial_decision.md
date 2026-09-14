# 编辑决定信（Editorial Decision Letter）— NetITH 稿件

- **稿件**：NetITH — a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **合成席**：Editorial Synthesizer（academic-paper-reviewer v1.11.1，full 模式，Phase 2）
- **输入**：五席 Phase 1 评审报告（EIC/Journal-Fit、R1 Methodology、R2 Domain、R3 Perspective、DA Devil's Advocate）
- **日期**：2026-09-13

---

## 1) 决定（Decision）

**总体决定：Major Revision（大修，修订后需复审），并附期刊分流裁决。**

- **Genome Biology（Method）：Reject / 建议转投。** 方法学增量未达 GB 门槛（EIC-M2：既有构件组装；EIC-M1：核心结论为负结果表征），负结果核心叙事在 GB 接受度低（EIC §2.1）。DA-C2 在 GB 语境下部分成立（GB Method 要求"已验证的效用"，而本文"解释性"是未兑现的承诺）。
- **Bioinformatics（OUP）：Major Revision。** 作为描述子边界表征 + 四测报告协议校准的方法学论文，立意与体量匹配（EIC §2.2）；稿件质量缺陷（R1-W1~W8、R2-W1~W9、R3 三项 Major）均属可修复，修订后需复审（R1/R2/R3 一致）。

**一句话理由**：本文的方法学诚实性与四测报告协议值得发表，但需在 Bioinformatics 层级完成实质修订——修复谱熵数学合法性、增殖混杂证据链、协议经验验证的循环性风险，并重新框定标题/摘要/主张措辞。

---

## 2) 共识清单（≥3 席同意的发现）

### 共识 1｜负结果诚实报道 + 四测报告协议是本文最有价值、最可迁移的贡献（5 席全同意）
- **来源**：EIC-亮点1/2；R1-S1/S4；R2-S1/S2；R3-4.1/4.2；DA-观察1/3。
- **内容**：主动披露 PRISM 全零、AUC 崩溃、ΔR²=0.003、GSE25066 方向反转、自我降格"should not be interpreted as a biomarker"；四测协议（null-model / scalar-baseline / confounding / fixed-network）以 SI-N21 金标准校准，结论"判别力在 cross-system transfer test 而非 in-system 强度阈值"（sensitivity/specificity 1.0）对领域有明确引用价值。

### 共识 2｜核心 ln(IC50) 关联受增殖混杂、在 AUC/PRISM 上归零；描述子不比标量基线强（5 席全同意）
- **来源**：EIC-M1；R1-W3/W7；R2-W4；R3-5.1；DA-C2/M2。
- **内容**：唯一稳健关联绑定 ln(IC50)（286/286、276 FDR），AUC 上消失（median ρ=0.02）、PRISM 归零（0/1,482）；增量预测 ΔR²=0.003，与 MAD 标量基线持平甚至被反超（0.232 vs 0.274）。

### 共识 3｜方法学增量薄，核心贡献收敛于"描述子 + 四测协议"，非突破性新方法（4 席）
- **来源**：EIC-M2/M3；R2-Summary/Significance（"描述子本身的增量贡献有限，负结果价值高于正结果"）；R3-总评/5.1；DA-C2。
- **内容**：NetITH 为 von Neumann 熵 + CollecTRI + 非归一化 Laplacian 的既有构件组装；真正增量是四测报告协议（元贡献），且被定位为副产物（EIC-M3）。

### 共识 4｜谱熵构造的数学合法性（负特征值裁剪/归一化）与"有效维度"解释未落地（3 席）
- **来源**：R1-W1；R2-文献综述（"effective dimensionality 的生物学含义在正文中未给出操作化定义"）；R3-2.2/2.3/2.4/5.2。
- **内容**：负特征值裁剪为零 + trace 归一化组合使 H 在严格意义下不是任何密度矩阵的 von Neumann 熵；"有效维度"被三次宣称（L26/L84/L88）却从未给出 exp₂(H) 数值或与独立有效秩度量对照；quantile 归一化默许了跨平台"有效维度"解释的失效（GDSC ~52 vs TCGA ~8 有效维度，R3-2.4）。

### 共识 5｜signaling entropy benchmark 用 correlation 骨架而非 canonical PPI/STRING 骨架，head-to-head 公平性存疑（3 席）
- **来源**：EIC-m3；R2-W9；DA-m1。
- **内容**：SR 实现用 correlation-derived adjacency（SI L19），非 Teschendorff 原始 PPI/STRING 定义；主文 L42 "NetITH ρ=0.217 > SR 0.158" 的比较未在正文标注此 caveat。

---

## 3) 分歧清单（Divergent Positions + 仲裁）

### 分歧 1｜推荐决定：EIC（Reject/转投）vs R1/R2/R3（Major Revision）
- **EIC**：Reject（GB 初审转投/拒稿，建议 Bioinformatics）。
- **R1/R2/R3**：Major Revision（置信度 4/5、4、4）。
- **仲裁**：两者不矛盾，是"期刊层级适配"与"稿件质量修订"两个正交问题。EIC 的 Reject 是对 GB 的适配裁决；R1/R2/R3 的 Major Revision 是对稿件质量的裁决。综合即 §1 的分流决定：GB 转投、Bioinformatics 大修。EIC 报告 §2.2 已明确 Bioinformatics 语境下本文"合格且有价值"，与 R1/R2/R3 一致。

### 分歧 2｜GSE25066 "构造伪影"：肯定自我纠错（R1-S3、R3-4.1）vs 批评证据不足 + 内部矛盾（R2-W1/W2）
- **R1-S3**：固定网络重算推翻先前结论是"方法学上最有力的自我纠错证据"。
- **R3-4.1**：自我证伪是"假设挑战精神的体现"。
- **R2-W1**：SI-D2 仍保留"MD Anderson OR=1.44, p=0.050 ... cell-line-specific"旧结论，与主文 L52 直接矛盾。
- **R2-W2**："构造伪影"结论建立在两个均不显著的点估计上（OR=1.27 p=0.13 vs 0.86 p=0.29），摘要 "proved"（L21）过强。
- **仲裁**：R2 的批评成立且具体，但批评的是"结论表述强度与文档一致性"，R1/R3 肯定的是"自我纠错姿态"。可调和：保留自我纠错（真实亮点），但把"proved construction artifact"降级为"shown to reflect a construction change"，并统一 SI-D2 与主文（采纳 R2-W1/W2，纳入路线图 B3/C1）。无真正的学术立场对立，是"表扬姿态"与"修文字"的表述分工。

### 分歧 3｜DA-C2 "核心贡献空心化"的程度：不发表倾向（DA）vs 可发表（R1/R2/R3）
- **DA-C2**：描述子不比基线强、无已验证用途 → 核心主张降级为"已被刻画的描述子"，不是方法学贡献。
- **R1/R2/R3**：协议 + 负结果诚实报道是有价值的贡献（均判 Major Revision）。
- **仲裁**：见 §4 C2 裁决。结论：DA 的事实前提全席公认，但其"不发表"引申结论被驳回——贡献没有空心化，而是从"描述子本身"转移到"协议 + 负结果边界知识"，作者自身已如此定位（L28/L114）。

### 分歧 4｜标题 "partly transferable"：诚实（R1）vs 误导（DA-C1、EIC-m1、R2-W4）
- **R1-分节详评**：标题"partly transferable"措辞诚实。
- **DA-C1**：零项关联级转移成立，标题构成第一层 cherry-picking。
- **EIC-m1**：标题/摘要前半段与负结果结论之间存在张力。
- **R2-W4**：摘要以最被增殖混杂的 286/286 打头，AUC/PRISM 无效后置。
- **仲裁**：R1 的"诚实"指"partly"限定词本身；但 EIC-m1、R2-W4、DA-C1 三席一致指出标题/摘要的**前置倾向**（先给"强关联"预期，后揭示负结果）构成误导。多数席意见占优，采纳重新框定（§4 C1，路线图 B1）。

---

## 4) Devil's Advocate CRITICAL 逐条裁决

### C1 — 定位/标题误导："partly transferable" 与实际证据不符
**裁决：validated（成立）。**
- **理由**：DA 的事实前提成立且被多席佐证——文中没有任何一项**关联层级**的转移成立（PRISM 0/1,482、GSE25066 OR=0.86 p=0.29、DrugComb p=0.75、单细胞 1/6 复现、TCGA 生存 p=0.12）。"partly transferable" 唯一能指涉的是 JUN 方向保留（R² 0.28→0.126）与单细胞"方向一致"，两者均为"方向一致"而非"关联可转移"，且底层关联不显著。
- **交叉验证**：EIC-m1（标题/摘要前半段与负结果结论张力）、R2-W4（摘要正结果前置）、DA-M1（cherry-picking 表述不对称）三席独立指向同一问题。R1 认为"partly"限定词诚实，属少数派，且其自身也承认摘要 FDR/方向数字略超前（R1-W2/W5）。
- **影响**：构成修订路线图 B1（标题/摘要重新框定），不构成拒稿理由。

### C2 — 核心贡献空心化：描述子不比标量基线强、无任何已验证用途，"解释性"不可证伪
**裁决：adjudicated-and-rejected（经论证驳回；但事实层面采纳为期刊分流依据）。**
- **事实层面（采纳）**：DA 的事实前提——描述子不比标量基线强（Test 2 打平）、无任何已验证用途（Test 4 失败）、增量 ΔR²=0.003——全席公认（共识 2/3），且是 GB 转投 Bioinformatics 的直接依据（EIC-M1/M2/M4）。
- **结论层面（驳回）**：DA 由此得出"核心贡献空心化、不是方法学贡献、不应发表"的结论，被驳回。理由：
  1. 贡献没有空心化，而是发生定位转移——从"描述子本身"转移到"四测报告协议 + 负结果的边界知识"，作者自身已如此定位（L28 "the descriptor itself and a four-test reporting protocol"、L114）。
  2. 协议的发表价值获 R2-S2、R3-4.2 独立肯定：其判别力结论（"判别力在 cross-system transfer test，不在 in-system 强度阈值"）是可被其他方法学论文直接引用的判断标准。
  3. 负结果诚实报道的示范价值获 R1-S1、R2-S1、R3-4.1 独立肯定，R3 明确建议编辑在 decision letter 中"肯定这一点，它比 NetITH 本身的增量更值得发表"。
- **附带条件（驳回非无条件）**：此驳回仅限 Bioinformatics 语境。在 GB Method 语境下，DA-C2 成立（GB 要求"已验证的效用"，"解释性"是未兑现的承诺），这正是 §1 期刊分流裁决的依据。C2 不是"静默带过"，而是"驳回其不发表结论、采纳其事实为分流与修订依据"。

### C3 — 四测协议"经验验证"的循环性：阳性对照由被测判据本身定义
**裁决：validated（成立，作为结构性弱点）。**
- **理由**：DA 指出的循环风险真实——阳性臂（proliferation 预测化疗反应、ER 预测低 pCR）的转移方向标签与被测 Test 4 的测试场（GSE25066 pCR）是同一结局，"能通过 Test 4 的东西被用来证明 Test 4 能区分"。
- **精确化**：这不是严格的逻辑循环（标签来源为独立文献 Ki-67/ER，非本文数据推导，DA 亦承认反驳"对标签来源部分成立"），而是"标签方向与被测 arena 同一"的**隐性循环/结构性弱点**——敏感度/特异度 1.0 的实证力度因此被削弱。
- **交叉验证**：EIC-M3（金标准正臂仅 2 成员、校准未闭环）与 R3-4.3（n=7、正臂仅 2、泛化性未证明）从不同角度独立支持这一结构性弱点。
- **影响**：构成修订路线图 A 类（扩充独立于 GSE25066 的正臂，如免疫、缺氧等文献确立跨系统方向的 metagene，见 EIC-M3 建议），或降级协议经验验证的表述强度。此为可修复的验证缺口，不构成拒稿理由。

**DA CRITICAL 裁决表小结**：

| DA CRITICAL | 裁决 | 一句话理由 |
|---|---|---|
| C1 标题/定位误导 | validated | 零项关联级转移成立，标题/摘要前置倾向构成误导（EIC-m1/R2-W4 佐证） |
| C2 核心贡献空心化 | adjudicated-and-rejected | 事实采纳（分流依据），"不发表"结论驳回（协议+负结果有发表价值，R1/R2/R3 肯定） |
| C3 协议验证循环性 | validated | 标签方向与被测 arena 同一，结构性弱点（EIC-M3/R3-4.3 佐证），可修复 |

---

## 5) 给作者的编辑信正文（Letter to Authors）

Dear Authors,

感谢您提交 NetITH。五位评审（含一位期刊适配视角与一位反方评审）完成了对主稿与补充材料的独立评审。编辑综合意见如下。

**我们想首先肯定两点，这在本刊收到的方法学稿件中罕见：**

第一，本文的学术诚实性是标杆级的。主动披露 PRISM 全零、AUC 崩溃、ΔR²=0.003、GSE25066 方向反转并自我正名为构造伪影、以及摘要即自我降格"should not be interpreted as a biomarker"——这种"先证伪自己最有利结果"的纪律（R3 称之为"假设挑战精神的体现"），是减少发表偏倚、防止他人重复踩坑的正面案例。编辑在此明确肯定：这一示范价值比 NetITH 本身的增量更值得发表。

第二，四测报告协议是对领域真实有用的元贡献。SI-N21 金标准校准得出的结论——"描述子评估的判别力在 cross-system transfer test，而非 in-system 强度阈值"——直接回应了"靠强关联刷榜"的常见方法学缺陷，是一份可被其他方法学论文直接引用的判断标准。

**与此同时，评审在四个层面提出了必须修订的问题（详见随附修订路线图）：**

1. **谱熵构造的数学合法性（方法学）**：负特征值裁剪为零与 trace 归一化的组合，使 H 在严格意义下不是任何密度矩阵的 von Neumann 熵；且"有效维度"被反复宣称却从未落地为可核验的数值。请澄清归一化约定、量化被裁剪谱份额，或将 "effective dimensionality" 措辞降格。

2. **增殖混杂证据链（方法学）**：唯一稳健关联绑定于被增殖速率混杂的 ln(IC50) 读出，在 AUC 与独立 PRISM 屏上归零。请正面回答"ln(IC50) 关联在多大程度上是增殖混杂的产物"，并据此重新框定摘要与 take-home 的表述。

3. **协议经验验证的循环性风险（方法学）**：反方评审指出，金标准阳性臂（proliferation/ER）的转移方向标签与被测 Test 4 的测试场（GSE25066 pCR）是同一结局。请扩充独立于该结局的阳性对照，或相应降级协议"经验验证"的表述强度。

4. **文档一致性与引用修补**：SI-D2 与主文对 GSE25066 的解释直接矛盾；PRISM/CytoTRACE/Aran/Haibe-Kains/CTRP 等确证文献缺失；单细胞 compendium 的同源性声明需核验。

**关于投稿层级**：评审一致认为本文的气质——诚实的负结果 + 描述子边界表征 + 报告协议——是 Bioinformatics（OUP）的适配形态，而非 Genome Biology Method 的"显著方法学进展"形态。我们建议将论文重心倒转为"以四测协议为方法学交付物、以 NetITH 与六描述子普查 + 金标准校准为验证"，并据此投向 Bioinformatics；此形态下本文是合格且有价值的。

我们理解这需要一轮实质修订。评审确认：各项缺陷均可通过澄清公式、补强中介代理、提高抽样次数、统一文档、补引用闭合，修订不以补充新实验为主。请随修订提交逐点回复。

再次感谢您的工作与坦诚。

（编辑合成席）

---

## 6) 附录：各席推荐决定一览（会议纪要式）

| 席位 | 推荐决定 | 置信度 | 关键依据（条目号） |
|---|---|---|---|
| EIC / Journal-Fit | Reject（GB 转投/拒稿，建议 Bioinformatics） | — | M1–M5（负结果核心、增量薄、协议未闭环） |
| R1 / Methodology | Major Revision | 4/5 | W1（熵合法性）、W3（读出混杂）、W4（抽样不足） |
| R2 / Domain | Major Revision | 4 | W1/W2（SI-D2 矛盾 + 伪影过强）、W5（引用缺失）、W6（同源性） |
| R3 / Perspective | Major Revision（偏 Minor） | — | 有效维度过度承诺、临床转化矛盾、so what 未答 |
| DA / Devil's Advocate | （未给推荐；3 CRITICAL） | — | C1 validated、C2 部分、C3 validated |

**合成结论**：Major Revision（修订后复审），Genome Biology 转投/拒稿 + Bioinformatics 大修。
