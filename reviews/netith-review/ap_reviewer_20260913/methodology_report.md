# 方法学评审报告 — Methodology Review Report

## 稿件信息 (Manuscript Information)
- **标题**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **稿件 ID**: N/A（投稿前）
- **评审日期**: 2026-09-13
- **评审轮次**: 第一轮
- **评审席位**: Peer Reviewer 1（Methodology Reviewer / 方法学评审人）

---

## 评审人信息 (Reviewer Information)

### 评审人身份
计算网络方法学家 + 统计学家。专长：图拉普拉斯谱方法、网络熵描述子的数学构造与零模型检验、多重检验校正、中介分析、跨平台可复现性。

### 评审焦点
(1) 谱熵构造的数学有效性（von Neumann 熵、负特征值裁剪、w·|z|·|z′| 加权、239 聚焦集 vs 全集的论证）；(2) 零模型与检验的严格性（符号置换、重连、幅度匹配、focused-MAD 基线、增量 R²）；(3) 多重检验与混杂（BH-FDR、增殖中介、秩偏调整）；(4) 读出特异性主张（ln(IC50) vs AUC）的证据充分性；(5) 可复现性（种子、数据可得性、PRISM 原始矩阵缺失的交代）。

---

## 总体评估 (Overall Assessment)

### 推荐意见 (Recommendation)
**Major Revision（大修）** — 需实质性修订，修订后需复审。

### 置信度 (Confidence Score)
**4 / 5** — 谱方法构造与统计检验属本人核心专长；CollecTRI 具体 curation 内容属相邻领域。

### 总结性评估 (Summary Assessment)

本文定义 NetITH 为"样本特异 Laplacian 的 von Neumann 熵"（239 个 CollecTRI 基因，边权 w·|z|·|z′|），在 1,013 细胞系、11,069 肿瘤样本、31,777 单细胞上系统刻画其药物响应与临床关联，并提出"四测报告协议"（null-model / scalar-baseline / confounding / fixed-network）。作为方法学评审人，我对这篇稿件的总体判断是：**它在统计诚实性上是罕见的标杆**——PRISM 0 FDR、AUC 空结果、ΔR²=0.003、GSE25066 固定网络重算推翻先前阳性趋势（OR 1.27→0.86）等负面结果全部如实呈现，并把自身定位收敛为"已被刻画的网络状态描述子"而非 biomarker。这是本稿最值得称道的品质。

但方法学上存在四处实质性缺陷，集中在核心主张的"数学合法性"与"证据充分性"之间：(i) 负特征值裁剪与 trace 归一化的组合使得 H 在严格意义下不是任何密度矩阵的 von Neumann 熵，而正文未澄清归一化约定、未量化被裁剪的谱份额；(ii) "286/286 方向一致"这一标题级卖点在 lineage 分层下仅 13/25 谱系为正，存在 Simpson 悖论/生态学相关风险；(iii) 核心药物关联完全绑定于被增殖速率混杂的 ln(IC50) 读出，在 AUC 与独立 PRISM 屏上全部消失，但"增殖无关直接效应"仅由 4 基因窄代理支持；(iv) 固定 239 基因网络在不同数据集实际是 224/235/213 节点、613/641/567 边，"fixed-network" 表述需精确化。这些均可修复（澄清归一化、加 lineage 固定效应、补充药物类级 FDR、量化裁剪份额、把零模型抽样提高到 ≥1000 次），故建议大修而非拒稿。

---

## 优点 (Strengths)

### S1: 统计诚实性——负面结果的主导性呈现
稿件将 PRISM 空结果、AUC 空结果、ΔR²=0.003、GSE25066 固定网络重算的阴性方向全部置于摘要与结果主体，并明确自我降格为描述子而非 biomarker。这在计算生物医学稿件中罕见，构成方法学可信度的基础。
**证据锚点**: `text: MANUSCRIPT L21` "NetITH is therefore a characterized network-state descriptor and should not be interpreted as a biomarker"

### S2: 零模型组合的完整性与通道分解
同时部署 degree-preserving 配置模型、符号置换、幅度匹配（rank-equalized）与表达置换四类零模型，且幅度匹配构造（wiring+sign 单独贡献 0.158）把"拓扑通道"与"幅度通道"在数学上清晰分离，远超该领域常规的单一重连零模型。
**证据锚点**: `text: SI L159` "the curated wiring and edge signs alone carry roughly two-thirds of the association strength"

### S3: 固定网络重算推翻先前结论（自我纠错）
GSE25066 在固定构造下 OR 由 1.27 反转为 0.86，并明确把先前相反方向趋势定性为 "construction artifact"。这是方法学上最有力的自我纠错证据。
**证据锚点**: `text: MANUSCRIPT L52` "The earlier opposite-direction trend is therefore a construction artifact, not evidence of context-dependent reversal"

### S4: 四测协议的经验校准（gold-standard panel）
SI-N21 用 7 成员金标准面板（增殖/ER 签名作转移阳性对照）对协议做经验校准，报告 Test 4 的 sensitivity/specificity 1.0，且诚实报告 in-system 固定阈值的 specificity 仅 0.2–0.4——把协议自身的判别边界也纳入了检验。
**证据锚点**: `text: SI L216` "both transfer-positive members were significant... and all five transfer-negative members were null"

### S5: PRISM 缺失矩阵的诚实边界
三因子归因在原始矩阵不可得（figshare 403）的情况下，以归档 per-drug 结果 + GDSC 侧数据完成，并显式标注 "reported as an honesty bound"。
**证据锚点**: `text: SI L189` "without the raw matrix this residual cannot be further decomposed and is reported as an honesty bound"

---

## 缺陷 (Weaknesses)

### W1: 负特征值裁剪 + trace 归一化组合破坏 H 的 von Neumann 熵合法性
**问题**: 正文 (L36) 声称 H = −Σ λ̃ᵢ log₂ λ̃ᵢ 是"von Neumann 熵"，但同时 (L133) 写明"eigenvalues were clipped at zero … and the spectrum trace-normalised, with H = −Σ (λᵢ/Tr L) log₂(λᵢ/Tr L)"。由于边权含符号（w ∈ {−1,+1}），对称化后 L = D − A 未必半正定，负特征值被裁剪为零；若随后仍以 Tr L（= Σ 原始特征值，含负值）作分母，则 Σ(λ̃ᵢ/Tr L) = Σλ⁺ᵢ / (Σλ⁺ᵢ − |Σλ⁻ᵢ|) > 1，被裁剪后的"谱"不再构成合法概率分布，H 不是任何密度矩阵的 von Neumann 熵。正确的做法是"裁剪后按裁剪谱之和重归一化"，或使用保证半正定的密度矩阵约定；二者在正文中的表述相互矛盾。正文亦未量化被裁剪谱份额（Σ|λ⁻|/Tr L），而该份额直接决定 H 偏离合法熵的程度——负特征值据称"来自符号权重与数值噪声"，但符号权重对应 99 条 repressive edges（SI-N16），其贡献不可先验视为可忽略。
**证据锚点**: `text: MANUSCRIPT L133` "eigenvalues were clipped at zero — negative values arising from the signed weights as well as numerical noise — and the spectrum trace-normalised, with H = −Σ (λᵢ/Tr L) log₂(λᵢ/Tr L)"
**为何重要**: 标题与摘要以"von Neumann entropy"命名该量，其数学合法性是全文核心主张之一（question (i) "mathematical and construct validity"）。若归一化约定不自洽，则该量最多是"一个启发式谱得分"，而非所声称的 von Neumann 熵，直接动摇稿件的第一条研究问题。
**建议**: (a) 明确归一化公式——是 λ̃ᵢ/Tr L（需 Tr L 与裁剪后谱和一致）还是 λ̃ᵢ/Σλ̃（裁剪后重归一化）；(b) 报告每个数据集 Σ|λ⁻|/Tr L 的分布（中位数/范围），证明负特征值份额可忽略或说明其影响；(c) 与标准图 von Neumann 熵约定（Braunstein 2006、De Domenico 2016，稿件已引 [14][15]）对齐，或在不能对齐时改称 "clipped spectral entropy" 并说明偏离。
**严重性**: Major
**置信度**: 5（核心专长：谱方法）

### W2: "286/286 方向一致"在 lineage 分层下脆弱，存在 Simpson 悖论风险
**问题**: 摘要与结果把"286/286 drugs 方向一致为正"作为核心卖点，但同一段落报告"across the 25 lineages with ≥15 cell lines, median ρ was positive in 13 and negative in 12 (range −0.26 to +0.26)"，且 lineage 调整后仅 "264/286 drugs remained ρ>0"。这意味着汇总层面的全正相关，可能主要由谱系间（细胞类型组成）变异驱动，而非谱系内一致效应——典型生态学相关/Simpson 悖论结构。正文虽承认 "residual lineage confounding cannot be excluded"，但摘要 (L21) 与四测协议 (L110 "286/286 versus 270/286") 仍把"方向一致性"作为 NetITH 区别于标量基线的首要 differentiator。
**证据锚点**: `text: MANUSCRIPT L50` "median ρ was positive in 13 and negative in 12 (range −0.26 to +0.26) … while 264/286 drugs remained ρ>0 after lineage adjustment"
**为何重要**: 方向一致性是稿件论证 NetITH 相对 focused-MAD（270/286）"更强"的唯一量化优势；一旦分层，该优势与混合同向变弱的信号缠结，核心区分度主张的稳健性存疑。
**建议**: (a) 报告按 lineage 固定效应（或谱系分层）重算的 per-drug 方向一致性统计（如 264/286 的完整区间与按谱系加权版本）；(b) 将 lineage 调整后的 264/286（而非 286/286）作为标题级数字，或至少并列呈现；(c) 提供每个 drug 的 pooled ρ 与 lineage-partial ρ 的对比散点，量化 Simpson 结构。
**严重性**: Major
**置信度**: 4（核心专长：混杂与分层）

### W3: 核心药物关联绑定于增殖混杂的 ln(IC50) 读出，"增殖无关直接效应"证据不足
**问题**: 稿件唯一稳健的药物关联（286/286，276 FDR）完全建立在 ln(IC50) 上；换 AUC 后 "abolishes the association (median ρ=0.02; 160/286 positive)"，独立 PRISM 屏 "0 of 1,482 compounds FDR<0.05"，且 GR 读出 "recomputation was not possible"。但"增殖无关直接效应主导"的结论仅由 4 基因增殖 metagene（MKI67/PCNA/MCM2/TOP2A 均值）的 Sobel 中介比例中位数 14.8% 支持；而同一份 SI-N3 数据显示增殖 metagene 秩偏调整后 FDR 数不变（276/286），反倒是宽谱的 MAD 调整把 FDR 降到 261/286。换言之，"增殖无关"的代理太窄（4 基因均值），无法与读出层面的决定性反证（AUC 全空）对等；而 ln(IC50) 的增殖混杂是该领域已知问题（稿件自引 [18] Hafner 2016）。摘要 (L21) 仍写 "It tracks higher ln(IC50) for all 286 GDSC compounds (276 with FDR<0.05)"，未在句级携带该读出依赖。
**证据锚点**: `text: SI L33` "276/286 drugs FDR<0.05 without control; 261/286 after rank-partial adjustment for expression MAD; 276/286 after rank-partial adjustment for a proliferation metagene"
**为何重要**: 读出特异性是把"关联"与"混杂"区分开的关键证据链；目前证据链的强端点（AUC/PRISM 空）与弱端点（4 基因中介 14.8%）方向相反，读者无法据以判断 ln(IC50) 关联中是否存在增殖无关信号。
**建议**: (a) 明确承认 AUC/PRISM 空结果是比中介比例更强的读出混杂证据，并把摘要句改写为 "associated with ln(IC50) specifically"；(b) 若坚持"增殖无关直接效应"，用更宽的增殖程序签名（如 MSigDB Hallmark E2F/MYC/G2M targets）替代 4 基因均值重跑中介；(c) 对中介比例使用 natural indirect effect（而非比例 estimand，比例在总效应接近零时病态，稿件已报告正常近似给出 −37.2 的病态值），或在补充中报告绝对间接效应。
**严重性**: Major
**置信度**: 4（核心专长：中介分析与混杂）

### W4: 零模型抽样次数过少，经验 p 值下限仅 1/51，z 值不可靠
**问题**: 关键的符号置换 null、配置模型 null、census 重连 null 均只用 50 次抽样，报告 "empirical p = 1/51, the smallest attainable with 50 rewires"，并据此给 z=3.45/3.96、two-sided p=5.7×10⁻⁴。在 50 次抽样下：经验 p 只能解析到 0.02（恰好落在 0.05 阈值边缘），且用 50 个样本估计的 null SD 本身不确定，z 值（假设正态、SD 由 50 次抽样估计）与经验 p 的对应关系并不可靠。对比之下，稿件在别处（TF-activity 500-draw、幅度匹配 100-draw）已经示范了更高抽样次数的可行性。SI-N20 甚至自曝 50-draw 的 TF-activity null "was a realization artifact"（两次同设计分别给 p=0.333 与 p=0.020），这直接证明 50-draw 经验 p 对结论稳定性的威胁是现实的，而非理论担忧。
**证据锚点**: `text: SI L195` "two seed-consistent 50-draw realizations of the identical design give empirical p 0.333 and 0.020, and a stabilized 500-draw estimate gives p=0.114"
**为何重要**: NetITH 相对零模型的全部"通过 Test 1"结论都建立在 1/51 的经验 p 上；作者自己的 500-draw 反例表明 50-draw 结论可被实现随机性翻转，则 NetITH 的 Test 1 通过同样需要 ≥500 draw 的稳定化验证。
**建议**: 对符号置换与重连 null 补跑 ≥1000 次（或至少与 500-draw 一致），报告稳定经验 p 与 95% null CI；以稳定化后的 p 替换 1/51 表述。
**严重性**: Major
**置信度**: 5（核心专长：置换检验）

### W5: FDR 多重检验未在标题级体现有效独立检验数
**问题**: 276/286 FDR<0.05 以 286 个 drug 为独立检验单位，但稿件自报 drug 间 "median |ρ|=0.43; effective number of independent tests ≈19 of 286 (Cheverud–Nyholt)"。正文 (L50) 承认 "the 276 FDR calls reflect drug classes"，但摘要 (L21) 与图例 (L243 "276/286 drugs FDR<0.05") 均未携带该限定。以 ~19 个有效独立检验重估，FDR 发现数会显著缩水（药物类级），标题级数字存在夸大风险。
**证据锚点**: `text: SI L35` "median |ρ| between drugs = 0.43; effective number of independent tests ≈19 of 286 (Cheverud–Nyholt)"
**为何重要**: 多重检验校正是统计方法学评审的核心；稿件已知检验强相关却仍以 286 为分母报告 FDR 数量，属发现数高估，且摘要未作任何降级提示。
**建议**: 在摘要与图例中并列 "276/286（≈19 个有效独立检验 / 药物类级）"，或在 SI 中提供按药物类聚合的 FDR 数；至少让摘要句携带 drug-class caveat。
**严重性**: Minor
**置信度**: 5（核心专长：多重检验）

### W6: "固定 239 基因网络"在跨数据集间并不固定
**问题**: 稿件反复以 "fixed 239-gene network"（Test 4 的固定网络前提）表述跨平台重算，但节点/边数随数据集变化：GDSC 224 基因/613 边（SI L149）、TCGA 235 基因/641 边（L65）、GSE25066 213 基因/567 边（L52、L137）。即"固定"的只是定义（239 基因 + CollecTRI 边集），实际参与计算的网络规模在各数据集相差达 ~12% 边数。四测协议 Test 4 的 "fixed-network" 表述若被读者按字面理解为同一网络，则构成误导。
**证据锚点**: `text: MANUSCRIPT L133` "239 focused CollecTRI genes … 658 edges within the focused set, 613 after restriction to genes expressed in GDSC"
**为何重要**: Test 4（固定网络迁移）是协议中经经验校准判别力最强的测试（SI-N21），其前提的精确性决定结论的可靠性；节点/边数漂移可能本身贡献跨平台差异。
**建议**: 在 Methods 与协议定义处明确 "fixed" 指"固定 239 基因定义 + 固定边集定义"，并注明各数据集的实测节点/边数；可补充一个"按 GDSC 613 边并集固定、各数据集仅用交集边"的敏感性分析，分离"定义固定"与"表达过滤"两类差异。
**严重性**: Minor
**置信度**: 4（核心专长：跨平台一致性）

### W7: ΔR² 增量基于 30 个抽样子集，"100% 为正"的表述有误导性
**问题**: SI-N3 报告增量 R² "mean ΔR²=0.003 (median 0.002; positive for 100% of 30 sampled drugs)"。0.003 的量级本已接近噪声下限，在此基础上强调"30/30 全为正"近乎必然（极小增量几乎不可能出现负号），却暗示一致稳健的信号；且为何只抽 30 个 drug（而非 286 个全量）未作说明。
**证据锚点**: `text: SI L35` "improved ln(IC50) prediction by mean ΔR²=0.003 (median 0.002; positive for 100% of 30 sampled drugs)"
**为何重要**: 这是 NetITH 相对标量基线的唯一"增量"证据；其量级与抽样方式直接影响 Test 2 的解读，也关系到"网络先验贡献 interpretability 而非 accuracy"这一自我定位是否成立。
**建议**: 报告 286 个 drug 全量的 ΔR² 分布（均值、中位数、正负比例、是否与零有差异的检验），删去或重述"100% 为正"；说明 30-drug 子集的抽取规则。
**严重性**: Minor
**置信度**: 4（核心专长：预测评估）

### W8: 数据溯源与跨语言种子不一致，削弱可复现性声明
**问题**: (a) TCGA 样本数在正文出现 10,535（L124 "TOIL RSEM TPM, 10,535 samples"）与 11,069（L199 "Xena pan-cancer RNA-seq matrix (EB++AdjustPANCAN, 11,069 samples)"）两个口径，且未在句内交叉引用说明差异来源（9,702 原发 + 737 正常 ≠ 10,535 也不 = 11,069）；GDSC 同有 "1,013 cell lines"（摘要）与 "1,420 lines in the GDSC2 panel"（L123）。(b) 随机种子跨语言分裂为 42（Python）与 49（R），但正文未证明 Python 与 R 两套实现产出逐样本一致的 NetITH（表达置换控制只验证了 Python 自洽 ρ=1.000）。
**证据锚点**: `text: MANUSCRIPT L199` "TOIL RSEM TPM tumour expression described in Data Sources has 10,535 samples"
**为何重要**: 样本数口径与跨语言一致性是"从原始数据到每个图均可复现"这一承诺（L217）的可核查前提；数值口径不一致会让复审者无法确认主分析的样本集合。
**建议**: 在 Data Provenance 单点统一每个数据集的最终样本数并说明各中间口径的换算；补充一个 Python↔R 双实现逐样本一致性检查（如 1,013 细胞系 NetITH 的最大绝对差 / Spearman ρ）。
**严重性**: Minor
**置信度**: 3（核心专长但需核对数据管道实现）

---

## 分节详评 (Detailed Comments)

### 标题与摘要
标题 "partly transferable" 措辞诚实。摘要 (L21) 的 "tracks higher ln(IC50) for all 286 GDSC compounds (276 with FDR<0.05)" 未在句级携带读出混杂与 ~19 有效独立检验两项 caveat（见 W3、W5）。"partly satisfies the scalar-baseline test" 表述准确（增量实为负，见 W3/W7）。

### 方法 / 研究设计
谱构造核心（L36、L133）存在 W1 的归一化自洽问题。零模型组合（S2）设计优秀，但抽样次数不足（W4）。"固定网络"跨数据集不固定（W6）。239 聚焦集与 800-TF 全集的弱相关（ρ=0.205）被正当地定性为 "definition-dependent"，但这也意味着 239 基因的选择对描述子具决定性，正文未给"聚焦集如何从 CollecTRI 选定"的客观判据（"present and variably expressed"属事后规则），建议在 Methods 补一段聚焦集入选标准的操作化定义与敏感性（是否任何 239 基因子集都给出相近关联）。

### 结果
核心关联（L50）的 lineage 脆弱性（W2）与读出特异性（W3）是结果章最需强化的两处。GSE25066 固定网络反转（S3）处理得当。TCGA 生存 meta（HR=0.83, p=0.12, I²=60%）与连续编码的 I²=0% 差异已被正确归因于 effect-coding 差异（L141），这一点值得肯定。

### 讨论
Limitations (L108) 与 SI-D2 (SI L229) 对四个主要限制的交代充分、数字齐备。需补强的是把 W1（数学合法性）与 W2（lineage Simpson）纳入 Limitations，而非仅在 Methods 隐式呈现。

### 结论
"Take-home message"（L114）将贡献收敛于描述子 + 四测协议，无过度推断。唯一残留的过度表述在摘要与图例的 FDR/方向一致性数字（W2、W5）。

---

## 给作者的问题 (Questions for Authors)

1. **归一化约定**：负特征值裁剪为零后，H 的分母是 Tr L（含负值贡献的原始 trace）还是裁剪后谱的和 Σλ̃？请给出单一、可实现的公式，并报告各数据集 Σ|λ⁻|/Tr L 的分布（中位数与 IQR）。若该份额不可忽略，您如何论证 H 仍可被称为 von Neumann 熵而非启发式谱得分？

2. **lineage 分层的方向一致性**：当 25 个谱系中 12 个的 per-lineage 中位 ρ 为负时，"286/286 方向一致"在多大程度上是谱系组成的产物？请提供 lineage 固定效应下 per-drug ρ 的完整分布，并说明 pooled 正相关在扣除谱系间变异后还剩多少。

3. **读出混杂的证据权重**：您认为 AUC 全空（median ρ=0.02）与 4 基因增殖 metagene 中介 14.8% 这两条证据，哪一条对"ln(IC50) 关联是否为增殖混杂"更具裁决力？若用更宽的增殖程序签名（如 Hallmark G2M/MYC/E2F）替代 4 基因均值重跑中介，14.8% 会否改变？

4. **聚焦集的客观性**：239 基因聚焦集的入选判据（"present and variably expressed"）能否操作化为可复现的规则？若在 CollecTRI 内随机抽取任意 239 基因子集，关联方向与强度是否保持（现有 50% TF 子集分析只改变了 TF 侧，未改变 target 侧）？

---

## 次要问题 (Minor Issues)

### 语言/术语
- 全稿 "NetITH" 在不同构造（bulk / cell / coexpr / E）间切换时，正文多处未显式标注构造名（如 L50 药物关联默认为 NetITH_bulk），建议首现处统一标注。
- "von Neumann entropy of a Laplacian" 与 "clipped spectral entropy" 混用，见 W1。

### 图与表
- 图例 L243 "276/286 drugs FDR<0.05 (Benjamini–Hochberg)" 应附加有效独立检验数 caveat（W5）。
- 图例 L255 的 *JUN* R² 0.007 为"表达式水平"旧对比，正文已用固定定义 0.126 替换；图例应同步更新以免读者取旧值（正文 L65 已纠正，图 3h 图例 L255 仍列 0.007）。

### 引用
- [48][49]（Nyholt、Cheverud）用于 ~19 有效独立检验，引用恰当；建议在 Methods 首次使用 BH-FDR 处显式引用 [42]（已在 L185）。

---

## 维度评判 (Criterion-Bound Judgements)

校准状态: `NOT_CALIBRATED`

| 维度 | 判据来源 | 评判 | 证据锚点 | 理由 | 不确定性/范围限制 | 决策相关性 |
|---|---|---|---|---|---|---|
| Originality | quality_rubrics | MEETS | MANUSCRIPT L28 "we introduce NetITH, the von Neumann entropy of a sample-specific… regulatory-graph Laplacian" | 四测协议与幅度-拓扑通道分解有新意 | 描述子类工作密集，增量贡献度取决于数学合法性（W1） | 否 |
| Methodological Rigor | quality_rubrics | PARTLY_MEETS | SI L195（50-draw 实现伪影）; MANUSCRIPT L133（归一化不自洽） | 零模型设计强但抽样不足；核心构造的熵合法性待澄清 | W1/W4 均为可修复的精确性问题 | 是（W1、W4） |
| Evidence Sufficiency | quality_rubrics | PARTLY_MEETS | MANUSCRIPT L50（AUC/PRISM 空）; SI L33（增殖 metagene 调整不变） | 负面证据充分呈现，但"增殖无关直接效应"证据链弱 | 4 基因代理过窄 | 是（W3） |
| Argument Coherence | quality_rubrics | MEETS | MANUSCRIPT L110（四测判定"pass/partial/not-transfer"） | 结论与证据匹配度高，自我定位一致 | 摘要 FDR/方向数字略超前（W2、W5） | 否 |
| Writing Quality | quality_rubrics | PARTLY_MEETS | MANUSCRIPT L124 vs L199（样本数口径不一） | 技术密度高但数值口径需统一 | — | 否 |
| Literature Integration | quality_rubrics | MEETS | MANUSCRIPT L26（与 SCENT/DNE/decoupleR 的逐点对照） | 谱熵文献定位清晰 | 属 Reviewer 2 主责 | 否 |
| Significance & Impact | quality_rubrics | PARTLY_MEETS | MANUSCRIPT L114（四测协议作贡献主体） | 协议作为 reporting standard 有潜在影响，但需 W4 稳定化后成立 | 协议经验校准样本小（7 成员、2 阳性臂） | 是（W4） |

**推荐理由说明**: 决策相关且未解决的三项为 W1（熵合法性）、W3（读出混杂证据权重）、W4（零模型抽样稳定性）。三者均可通过澄清公式、补强中介代理、提高抽样次数修复，不需新数据采集；故大修而非拒稿。W2（lineage Simpson）为次决策相关项，与 W3 共同决定核心关联主张的最终表述。

---

*本报告仅基于稿件与 SI 原文，未修改任何项目文件；所有数字均已回查原文表述核对。*
