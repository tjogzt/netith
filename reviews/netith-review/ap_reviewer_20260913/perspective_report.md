# Perspective Reviewer 视角评审报告

**评审席位**：Peer Reviewer 3 — Perspective Reviewer（跨学科视角评审人）
**视角卡片**：系统生物学 / 网络科学 + 临床转化视角
**审阅对象**：`MANUSCRIPT_DRAFT.md`（主稿 320 行）+ `Supplementary_Information.md`（SI，385 行）
**评审人立场说明**：本报告从网络科学的谱熵借用、信息论解释、临床转化可行性、负结果报道文化、以及"熵描述子是否适合表征肿瘤状态"这一根本假设五个维度展开。每条意见附证据锚点（文件:行号 + 原文片段）。本席不负责统计细节与文献覆盖（属 Reviewer 1/2），但涉及"有效维度"解释的严谨性时有权越界质疑。

---

## 一、总体评价

这是一篇在科学诚实度上罕见、在认知增量上偏薄的稿件。它的核心贡献不是 NetITH 本身——作者自己证明 NetITH 跨系统不可迁移、与廉价 dispersion 基线持平、增量预测 ΔR²=0.003、且"不应被解释为 biomarker"——而是**一套可移植的四测描述子报告协议**，以及**把完整刻画的负结果公开报道的示范**。作为跨学科视角评审人，我认可这份诚实的价值，但必须指出：把 NetITH 称为"tumour state 的有效维度"（effective dimensionality）在数学与信息论层面被过度承诺，而"临床 NetITH"的未来方向在可行性上与作者自己确立的下限自相矛盾。**建议：Major revision（偏 Minor，核心在重新框定 claims 与解决内部矛盾，而非补充实验）。**

---

## 二、维度一：跨学科联结——von Neumann 熵借用的恰当性与信息论严谨性

### 2.1（Strength）借用谱系正确，引用权威到位

谱熵借用的谱系是站得住的。稿件明确锚定 Braunstein–Ghosh–Severini 的"graph Laplacian as density matrix"与 De Domenico–Biamonte 的谱熵比较框架：

> MANUSCRIPT L36: "NetITH is the von Neumann entropy [13] of the non-normalized Laplacian [14] [15] of a CollecTRI-informed [12], sample-specific TF–target weighted graph."

> MANUSCRIPT L283–285（参考文献 13–15）：Minello et al. *On the von Neumann entropy of graphs*；Braunstein et al. *The Laplacian of a graph as a density matrix*；De Domenico & Biamonte *Spectral entropies as information-theoretic tools for complex network comparison*。

von Neumann 熵用于图 Laplacian、以谱熵作为网络比较工具，是网络科学中成熟的技术路线。这一借用是恰当的，不是伪跨学科嫁接。**此为本文跨学科合理性的基石，应予肯定。**

### 2.2（Major）构造三处偏离 canonical density-matrix 定义，"有效维度"的解释根基被削弱

然而，实际构造与标准图密度矩阵定义存在三处偏差，且这三处偏差恰好破坏了"有效维度"这一信息论解释的严格性：

**(a) 负特征值裁剪为零。** signed weight（w ∈ {−1,+1}）使 Laplacian **L = D − A** 非半正定，负特征值被裁剪：

> MANUSCRIPT L36: "Negative eigenvalues of **L** = **D** − **A** that arise from the signed weights are clipped to zero and the spectrum is trace-normalised before computing H."

von Neumann 熵的定义域是密度矩阵（trace-1、半正定）。裁剪后再 trace-normalize 得到的确实是一个合法的密度矩阵，但它是**原始有向 signed 图 Laplacian 在 PSD 锥上的投影**，而不是原图本身。因此 H 度量的是"投影后矩阵"的熵，而非原始 regulatory graph 的谱熵。signed 信息中产生负特征值的部分被丢弃后，剩下的正谱才是被熵化的对象——作者在 L36 声称"the signed direction of the curated prior is encoded in the construction"（通过符号编码了先验），但同时又在同一句话里承认负特征值被裁剪，这两个陈述之间的张力未获正面处理。

**(b) 有向邻接被对称化。** CollecTRI 是 TF→target **有向**先验，但计算前做了对称化：

> MANUSCRIPT L133: "The directed TF→target adjacency was symmetrized before spectral decomposition (**A** ← **A** + **A**ᵀ), yielding a symmetric Laplacian **L** = **D** − **A**."

对称化丢失了"谁是 TF、谁是 target"的方向信息，只保留符号 w 所携带的激活/抑制方向。换言之，NetITH 实际作用在**一张无向、边带符号**的图上，而非真正的有向调控网络熵。这与 L26 把 NetITH 定位为"regulatory-state descriptor"（调控状态描述子）的措辞存在概念落差。

**(c) 非归一化 Laplacian 的选择是结果驱动的。** 选非归一化（combinatorial）Laplacian 而非 Braunstein–Ghosh–Severini 的 ρ = L/2m 归一化，理由不是理论，而是动态范围与药物关联：

> MANUSCRIPT L36: "The non-normalized Laplacian was chosen over its normalized counterpart for its superior dynamic range (4–7 bits vs near-constant values) and ... no drug association (median ρ=−0.13 vs +0.23 ...)."

> SI L183: "the normalized form yields median Spearman ρ = −0.127 with only 4/286 positive, versus median ρ = +0.232 [non-normalized]."

从信息论角度看这是值得警惕的：**"更正确"的密度矩阵定义（normalized Laplacian）恰恰没有药物信号（ρ=−0.127）。** 作者把它当作选非归一化的理由一笔带过，但跨学科评审人认为这应当被正面讨论——它暗示 NetITH 的药物关联并非一个稳健的"图熵"性质，而可能高度依赖非归一化形式对 degree 异质性的敏感。这个事实与"信息论严格性"的叙事存在张力，不应只作为脚注。

**建议**：在 Methods/Supplementary 增加一段，明确 NetITH 是"clipped、symmetrized、non-normalized"构造下的谱熵（pseudo-density-matrix entropy），并说明 (a)–(c) 三处偏差对"有效维度"解释的影响；对 normalized-Laplacian 无信号这一事实给出正面解读。

### 2.3（Major）"有效维度"（effective dimensionality）被反复宣称却从未 operationalize

稿件三次将 NetITH 定性为"有效维度"的度量，但全文没有任何一处把这个解释落地为可核验的数值：

> MANUSCRIPT L26: "our target quantity is the effective dimensionality of a sample's regulatory graph."

> MANUSCRIPT L84: "it captures effective dimensionality rather than a plasticity pathway (SI-D1; Supplementary Table 15)."

> MANUSCRIPT L88: "quantifying the effective dimensionality of any molecular interaction system (protein, chromatin, or metabolic)."

唯一贴近信息论定义的是 Online Methods 里对归一化熵的说明：

> MANUSCRIPT L36: "normalized entropy H/log₂n (log₂r maximum with r the effective rank)."

量子信息中，有效维度/有效秩的严格读法是 **exp₂(H) ≈ 有效独立态数目**，且仅对真实密度矩阵成立（见 2.2，此处已是裁剪投影）。但全文未呈现 exp₂(H) 或 effective dimension 的任何数值，未与真实 rank、或独立的有效秩度量（如谱 participation ratio / 奇异值定义的有效秩）做对照验证。**"有效维度"目前是一个修辞性标签，而非一个被检验的量。** 跨学科评审人要求：要么给出一处 exp₂(H) 的数值并解释其生物学含义，要么把措辞降格为更中性的 "spectral dispersion of the curated regulatory graph"。

### 2.4（Major）"有效维度"跨平台自相矛盾：quantile 归一化默许了该解释的失效

用稿件自己的数字做一次简单换算，问题立刻显现：

- GDSC 中位数 H = 5.70 bits（MANUSCRIPT L38）→ exp₂(5.70) ≈ **52 个有效维度**；
- TCGA 中位数 H = 2.96 bits（L38）→ exp₂(2.96) ≈ **8 个有效维度**；
- 上限 log₂(239) ≈ 7.9 bits（L36 报告 4–7 bits 动态范围）。

若 H 真的是"有效维度"，那么 GDSC 细胞系的调控网络有效维度（~52）是 TCGA 肿瘤（~8）的 6 倍以上，原始尺度差 ~1.9 倍（L38）。随后稿件用 quantile normalization 把两者强行对齐到同一分布：

> MANUSCRIPT L74: "Quantile normalization harmonizes the GDSC–TCGA scale difference (Wasserstein 2.79→0.002; KS p=1.0 ...)."

**这正是概念断裂处**：quantile 归一化到同一分布，等于声称两系统的有效调控维度相同，与原始数值直接冲突。校准操作实质上把 NetITH 当作**纯序数尺度**处理，这等于默认"有效维度"跨语境无意义。稿件在 L36 已自知："NetITH is therefore a reference-cohort-normalized score, not an absolute biological quantity"，但未把这一自知贯彻到"有效维度"这个措辞上。**建议**：要么在 Discussion 明确承认"有效维度"仅在单一 reference cohort 内有含义，跨平台后降格为序数；要么不再使用 "effective dimensionality" 一词。

---

## 三、维度二：实用影响与临床转化路径

### 3.1（Strength）临床面板兼容性限制，陈述诚实且量化

稿件对自己最致命的临床限制毫不回避，且给出了具体数字：

> SI-N8 L89: "standard clinical panels (468–324 genes) cannot support either requirement [≥5,000 genes for stable estimation; max ρ=0.78 at 200/239 nodes]."

> SI-D2 L229 (6): "NetITH requires genome-wide transcriptomic coverage (~5,000+ genes with CollecTRI overlap) for stable estimation; standard clinical sequencing panels (MSK-IMPACT, 468 genes; FoundationOne CDx, 324 genes) cannot support NetITH computation."

这种把"临床不可部署"作为一级限制写进 SI 的做法，在方法学稿件中不常见，值得肯定。它同时揭示了"样本级可计算性"名实之间的一处张力（见 3.2）。

### 3.2（Minor）"样本级可计算性"名实之间：是 cohort-referenced，不是 sample-level

稿件反复称 NetITH 为"sample-level / sample-specific"描述子（L26、L36、L133），并提供了单样本打分方案：

> MANUSCRIPT L74: "for external samples, single-sample scoring uses frozen reference quantiles from the deposited GDSC/TCGA panels (SI-N4)."

> SI-D3 L233: "(ii) a frozen-reference scoring rule using the deposited GDSC/TCGA quantiles (SI-N4), making NetITH computable one sample at a time."

但构造本身是队列参照的：

> MANUSCRIPT L133: "z-scores computed across the reference cohort ... NetITH is therefore a reference-cohort-normalized score: adding or removing samples changes the cohort moments and hence the score scale."

> MANUSCRIPT L36: "NetITH is ... not an absolute biological quantity."

因此，"单样本可计算"依赖沉积的参考分位数，新样本得分是**相对沉积队列的参照得分**，而非样本本身的绝对量。这与"sample-level descriptor"的措辞存在名实差距。**建议**：在全文统一改称 "cohort-referenced sample score"，避免让转化读者误以为该量是样本自足、可跨实验室直接比较的。

### 3.3（Major）"临床 NetITH"未来方向与作者自己的下限自相矛盾

SI-D3 给出了"reduced clinical NetITH"的四条策略：

> SI-D3 L233: "(4) Development of a reduced 'clinical NetITH' ... Potential strategies include: (a) curated selection of regulatory edges ... (b) transfer learning ... (c) integration ... (d) prospective design of a custom capture panel (e.g., 500–1,000 genes) specifically optimized for CollecTRI edge coverage ..."

其中 (d) 的 500–1,000 基因定制捕获面板，与作者自己在同段末尾确立的不可行性下限直接冲突：

> SI-D3 L233: "(iii) a targeted capture design covering the hub TFs of the 239-gene set to test panel-compatible surrogacy (current infeasibility: stable estimation requires ≥5,000 genes)."

作者诚实标注了 "current infeasibility"，这一点应肯定；但一个"future direction"若在其列出时就被自己的证据判为不可行，其作为转化路径的实质分量存疑。(b) transfer-learning surrogate 则带来一个更根本的投入产出之问：surrogate 训练目标是逼近 NetITH，而 NetITH 在药物响应上的增量预测仅 ΔR²=0.003（L42），且跨平台不迁移（Test 4 失败，L110）。**为增量为 0.003、且不迁移的描述子构建代理模型，其临床收益前景需要更冷静的论证。** 建议作者在 SI-D3 中明确回答"即使临床 NetITH 可算，它预期比 proliferation signature（GSE25066 OR=2.87, p<0.001，SI-N21 L216）多带来什么"，否则这部分应降格为远期设想而非"future directions"。

### 3.4（Strength）临床应用的自我定位克制，未过度承诺

> MANUSCRIPT L74: "a research tool, not a clinical assay."

> MANUSCRIPT L74 + SI L65: DCA 净获益仅在 BRCA/CRC/KIRC 为正，"BLCA, HNSC, and LUAD" 为负，"clinical utility is cancer-type-dependent."

在明知无法过面板、跨平台不迁移的前提下，稿件对 DCA/nomogram 结果的呈现是节制的，没有把 "apparent C-index 0.66–0.83" 包装成临床价值。这种克制值得作为该领域方法学论文的规范。

---

## 四、维度三：更广泛意义——负结果报道文化与描述子报告协议

### 4.1（Strength，重点）负结果诚实报道是本文对领域最可迁移的示范

稿件把一系列负结果作为核心内容而非附录遮掩，逐一给出量化的、反直觉的结论：

- 独立屏幕完全阴性：MANUSCRIPT L50 "did not replicate in the independent PRISM Repurposing screen (median ρ=0.002; 0 of 1,482 compounds FDR<0.05)"；
- 组合预测无富集：L69 "no enrichment (p=0.75; p=0.97)"；
- 自己早期结果被正名为 artifact：L52 "The earlier opposite-direction trend is therefore a construction artifact, not evidence of context-dependent reversal"；SI-N11 L111 更正早期 pseudotime 结果（"An earlier draft reported ... ρ=+0.237 ... has been superseded"）；
- 决定性的一句话定位：L21 "NetITH is therefore a characterized network-state descriptor and should not be interpreted as a biomarker."

在生物标志物文献普遍存在选择性报道的大环境下，这种"自己推翻自己早期结论 + 完整报道阴性屏幕 + 明确拒绝 biomarker 标签"的写作，是减少发表偏倚、防止他人重复踩坑的正面案例。**建议编辑在 decision letter 中明确肯定这一点，它比 NetITH 本身的增量更值得发表。**

### 4.2（Strength）四测报告协议是本文最可移植的方法学贡献

> MANUSCRIPT L110: "A four-test reporting protocol ... Test 1, topology versus null ... Test 2, scalar baseline ... Test 3, confounding ... Test 4, fixed-network transfer."

> MANUSCRIPT L114: "we propose as a reporting standard for network-state descriptors before cross-system use."

这套协议（null model / scalar baseline / confounding / fixed-network transfer）对任何网络态描述子都有通用借鉴价值，且稿件自己通过 census（L112）和 gold-standard 校准（SI-N21）论证了其判别力：

> SI-N21 L216: "Test 4 ... separated the panel perfectly ... sensitivity 1.0, specificity 1.0 ... the protocol's acceptance-direction discrimination resides in its cross-system transfer test."

尤其有价值的是 SI-N21 的结论——**判别力不在 in-system 强度阈值（specificity 0.2–0.4），而在 cross-system transfer test**——这直接回应了"靠强关联刷榜"的常见方法学缺陷，是一个可被其他方法学论文直接引用的判断标准。这是本文的实质贡献。

### 4.3（Minor）协议的泛化性目前是断言而非证明

协议全部演示都发生在同一个 arena（GDSC 药物面板 + TCGA purity + GSE25066 neoadjuvant）：

> MANUSCRIPT L112: "applying all four tests uniformly to a six-descriptor panel ... on the same GDSC drug panel, TCGA purity annotations, and the GSE25066 neoadjuvant cohort."

gold-standard 校准面板 n=7，正臂仅 2（proliferation + ER signature），作者亦自知：

> SI-N21 L218: "a first, seven-member pass with a two-member positive arm; expanding the positive arm ... is the immediate next step."

协议是否在其它 arena（如免疫治疗、空间转录组、代谢网络）同样判别，是未经验证的推广。**建议**：明确把协议的适用范围限定为"expression-graph descriptors on pharmacogenomic arenas"，或补充至少一个非药物 arena 的演示。

### 4.4（Minor）null 下限过粗：empirical p=1/51

Test 1 的拓扑 null 仅 50 次重连，最小可达 p 值被锁死在 ~0.02：

> MANUSCRIPT L42: "empirical p=1/51≈0.02, the smallest attainable with 50 rewires."

> MANUSCRIPT L110: "50 draws, empirical p<0.05."

以 50 次抽样把显著性下限卡在 p≈0.02，作为"显著超过零模型"的通过判据偏弱（真正的 z=3.45, p=5.7×10⁻⁴ 来自参数化检验，但 empirical p=1/51 是另一回事）。**建议**：将 null draw 数提到 ≥1,000，使经验 p 的分辨率与所声称的显著性水平匹配。

---

## 五、维度四：挑战根本假设——熵描述子是否适合作为肿瘤状态的有效表征

### 5.1（Major）"so what"之问：拓扑贡献的是可解释性，而可解释性依赖有偏的先验

这是跨学科视角最需要向作者提出的深层质疑。稿件自己的 signed-permutation null 揭示了一个关键事实：

> MANUSCRIPT L42: "the signed direction contributes ≈58% of the association strength and the topology/expression structure ≈42%."

而符号来自 CollecTRI 的文献策展，其偏向性是作者自己承认的：

> SI-D2 L229 (2): "CollecTRI is literature-curated and may overrepresent well-studied TFs (e.g., AP-1, STAT) while underrepresenting cancer-specific regulatory relationships."

把这两条放在一起，一个替代解释浮出水面：NetITH 的药物关联有近六成是由**先验知识中"哪些 TF 激活/抑制哪些 target"的符号**承载的。也就是说，该关联可能在很大程度上编码的是"细胞系中那些被充分研究的调控程序被激活到何种程度"——一个精致的增殖/谱系代理——而非一个独立的"肿瘤状态"维度。这一解释与三件事实高度吻合：(i) MAD 基线强度持平甚至更强（L42：median ρ 0.274 vs 0.232）；(ii) AUC 读出一致性崩溃（L50：median ρ 0.02）；(iii) 增量预测 ΔR²=0.003（L42）。作者对此已有高度自省（L42/L86 "interpretability, not accuracy"），但视角评审人仍须点破：**若拓扑只贡献可解释性而非预测力，而可解释性又建立在一个有偏的先验之上，那么"描述子"的认知增量是薄的。** 这是全文绕不开的 "so what" 问题，作者应在 Discussion 正面回答，而不是把它留给读者。

### 5.2（Major）"有效维度"作为肿瘤状态表征被过度承诺

综合维度一的分析（裁剪 + 对称化 + 队列归一化 + quantile 校准），NetITH 距离一个可辩护的"图的有效秩"已相当遥远。把它称作 "effective dimensionality of a sample's regulatory graph"（L26）、"captures effective dimensionality rather than a plasticity pathway"（L84），是把一个构造敏感的谱离散量抬升到信息论术语的高度。**建议**：将核心措辞降格为 "regulatory-graph spectral dispersion under the curated CollecTRI prior"，或在使用 "effective dimensionality" 时严格限定其成立条件（单 cohort、裁剪谱、无向近似）。

### 5.3（Strength）作者主动做了最难的控制并自纠，体现了对自身假设的挑战精神

反方向也值得充分肯定：作者做了 amplitude-matched 构造、signed-permutation、fixed-network 跨平台重算这些**最能杀死自己结论**的控制，并主动推翻早期结果：

> MANUSCRIPT L65: "the previously reported 0.007 combined a definition mismatch ... with a different network construction."

> SI-N11 L111: "An earlier draft reported a positive monotonic association (ρ=+0.237 ...) from a non-canonical computation ... has been superseded."

这种"先把自己最有利的结果证伪"的纪律，是假设挑战精神的体现，也正是四测协议（维度三）得以可信的原因。**应予明确表扬。**

---

## 六、维度五：社会/伦理层面

### 6.1（Strength）伦理陈述恰当，数据治理合规

> MANUSCRIPT L209: "All analyses used publicly available, de-identified data from their source consortia under their respective data-use agreements; no new human or animal data were generated."

公开、去标识数据，无新人体/动物数据，伦理边界清晰。可复现性治理到位：代码 Zenodo/DOI、processed matrix 发布、checksum 清单（L213–217）。**这是对领域资源的负责任处置。**

### 6.2（Minor）命名可能诱导转化读者误读

"NetITH" 借用了 "ITH（intratumoural heterogeneity，肿瘤内异质性）" 这一临床词汇，但本文的核心结论恰恰是：NetITH 与 genomic ITH 正交（L38、L59）、不是异质性度量、不是 biomarker（L21）。命名与结论之间存在错位，可能诱导非计算背景的转化读者把它当作异质性临床指标。**建议**：在标题或摘要首段明确标注 "a regulatory-graph descriptor, not an intratumoural-heterogeneity measure"。

### 6.3（Strength）正向伦理意义：负结果的完整公开是资源效率

把"已被刻画的、不应解释为生物标志物"的完整负结果连同代码、数据、协议一起公开（L110、L213–217），直接服务于减少发表偏倚与避免重复劳动这一公共目标。这在"生物标志物通胀"的背景下有超出本文单点的伦理价值。

---

## 七、结论与建议

**主要优点**（均有证据锚点）：四测报告协议的判别力论证（L110、SI-N21 L216）；负结果诚实报道的示范性（L21、L50、L52、L69）；临床限制的量化陈述（SI-N8 L89、SI-D2 L229）；对自身假设的主动证伪（L65、SI-N11 L111）。

**必须修订的三处 Major**：
1. **"有效维度"表述过度承诺**（L26、L84、L88）：裁剪/对称化/队列归一化/quantile 校准之后，该量已非可辩护的有效秩；要么落地 exp₂(H) 数值并解释，要么降格措辞（§2.2–2.4、§5.2）。
2. **临床转化路径的内部矛盾**（SI-D3 L233）："临床 NetITH" 的面板策略 (d) 与作者自己的 ≥5,000 基因下限冲突；(b) surrogate 的投入产出（为 ΔR²=0.003 且不迁移的描述子建代理）需冷静论证（§3.3）。
3. **"so what"之问未正面回答**（L42 + SI-D2 L229）：拓扑贡献的可解释性建立在有偏先验上，且不带来预测增量；作者需在 Discussion 明确 NetITH 相对"有偏先验上的 dispersion 代理"这一更俭省解释的不可替代性（§5.1）。

**次要修订（Minor）**：null draw 数不足（§4.4）；协议泛化性仅单 arena 演示（§4.3）；"sample-level" 应改为 "cohort-referenced"（§3.2）；命名错位风险（§6.2）。

**最终倾向**：**Major revision**。本文的方法学协议与负结果报道文化值得发表，但需要作者把"有效维度"的信息论措辞收回或落地、正面回答拓扑增量的认知价值、并收敛临床转化的可行性承诺。修订不以补充实验为主，以重新框定 claims 与澄清概念边界为主。
