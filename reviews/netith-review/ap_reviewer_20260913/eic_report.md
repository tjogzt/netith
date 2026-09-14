# 期刊适配评审报告（Journal-Fit Reviewer / EIC 视角）

- **审稿人席位**：第 1 席 · Journal-Fit Reviewer（Genome Biology，Springer Nature，方法学栏目编辑视角）
- **稿件**：NetITH — a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **主稿**：`results/MANUSCRIPT_DRAFT.md`（320 行）· **补充材料**：`results/submission/Supplementary_Information.md`（385 行）
- **评审范围声明**：本报告仅评估期刊适配性、原创性、读者相关性、"so what"与方法学增量；方法学细节与统计有效性属 R1（methodology）职责，本报告不越位深评。所有证据锚点为"文件:行号 + 引用片段"，均直接取自稿件原文。

---

## 1) 一句话总评

这是一篇执行极其诚实、负结果交代清晰的"网络状态描述子"表征性论文——其真正有价值的贡献是附带提炼出的"四测报告协议"，但作为 Genome Biology 方法学稿件，它既未提供达到 GB 门槛的方法学增量，其核心结论又是"该描述子不应被解释为生物标志物、无法跨系统迁移、未超越简单基线"，因此立意上属于 Bioinformatics（OUP）一类的方法学/描述子论文，而非 GB Method。

---

## 2) 期刊适配评估

### 2.1 Genome Biology 适合度

**新颖性门槛：不达标。** GB Method 要求方法学上显著的新增（a significant methodological advance），而非对既有构件的组合式描述子定义。NetITH 的核心构造是"von Neumann 熵 + CollecTRI 监管先验 + 非归一化 Laplacian"的组装：

> MANUSCRIPT L36："NetITH is the von Neumann entropy [13] of the non-normalized Laplacian[14][15] of a CollecTRI-informed [12], sample-specific TF–target weighted graph."

von Neumann 图熵（refs 13–15）、CollecTRI 监管子（ref 12）均为已发表构件。作者自己也承认构造"刻意简单"、其价值是"潜在可迁移的模板——本文并未演示"：

> MANUSCRIPT L88："The CollecTRI-based implementation is deliberately simple and transparent"；"offers a potentially transferable template — not demonstrated here"。

这是描述子定义论文（descriptor paper）的典型形态，而非 GB 意义上的方法学突破。

**读者相关性：部分。** 数据规模与平台广度真实且可观（GDSC 1,013 细胞系 / TCGA 11,069 / 单细胞 31,777），GB 读者群（计算基因组学、系统生物学、肿瘤异质性研究）对"网络状态描述子及其临床关联边界"确有关注。但 GB 读者期待的是一个"能拿来用"的方法——而本文的结论恰好是"这个描述子不能拿来当标志物用"（见 2.2），这削弱了其对该读者群的工具性价值。

**方法学增量：薄。** 全文最有增量的部分是四测报告协议（Test 1–4，L110）及其在两个面板上的校准（描述子普查 SI-N20；金标准面板 SI-N21）。但这一增量是"报告标准/检查清单"性质的元贡献，而非一个新的可计算方法。作者明确把协议作为副产物而非主体交付物：

> MANUSCRIPT L28："Our contribution is the descriptor itself and a four-test reporting protocol"（描述子本身在前，协议在后）。

**负结果叙事在 GB 的接受度：低。** GB 几乎不发表以负结果为核心的 standalone 方法学稿件。本文的中心结论通篇为负/无结论：方向一致但读出特异（AUC 无）、与表达散布基线持平（ΔR²=0.003）、TCGA 生存不显著（HR 0.83, p=0.12）、固定网络重算 OR=0.86 p=0.29、DrugComb 无富集 p=0.75、单细胞 Bonferroni 后 p=0.086 无复现。即便执行层面近乎模范，这种"我们刻画了一个不能用、不该用的描述子"的叙事，在 GB 会被桌面拒稿（desk-reject）。

### 2.2 与 Bioinformatics（OUP）的对比裁决

**裁决：更适合 Bioinformatics。** 理由：

1. Bioinformatics 长期发表描述子/度量类方法学论文，且对"负结果 + 表征边界 + 报告协议"的接受度远高于 GB；
2. 本文的诚实定位（"a characterized network-state descriptor and should not be interpreted as a biomarker"，L21）与 Bioinformatics 应用笔记/方法论文的体量、预期高度匹配；
3. 四测协议若独立成文，作为一份"网络状态描述子上报前评估清单 + 两个校准面板的实证"在 Bioinformatics 有明确读者与引用价值；
4. 若作者希望保留 GB 级立意，唯一可行路径是把论文重心倒转为"以四测协议为方法学交付物、以 NetITH 与六描述子普查 + 金标准校准为验证"——但即便如此，GB 对"报告标准"类稿件通常导向其姊妹刊或 forum/comment 栏目，而非 Method 正文。

结论：本文不是一篇 GB 论文，是一篇合格的 Bioinformatics 论文；以当前形态投 GB，编辑应在初审阶段转投或拒稿并建议改投。

---

## 3) 主要问题（Major）

### M1. 核心结果是一个负结果表征，无正向方法学增量或新生物学洞察（致命，期刊适配维度）

- **锚点**：
  - MANUSCRIPT L21（摘要）"NetITH is therefore a characterized network-state descriptor and should not be interpreted as a biomarker."
  - MANUSCRIPT L114（take-home）"it rules out single-gene reconstruction, cross-system coefficient transfer, and independent prognostic value for NetITH."
  - MANUSCRIPT L96–104（Table 2）五条系统/情境关联全部为 resistance（读出特异）、none、directionally protective (n.s.)、none、resistance-consistent trend。
- **证据**：正文每一条临床/药敏关联要么为 null、要么读出特异、要么无法复现；唯一"通过"的读数是 ln(IC50) 特异且与 MAD 基线持平。
- **建议**：若要投 GB，需提供一个正向的、可行动的生物学或方法学结论（例如协议本身能否被其他实验室复用并改变他们的评估决策），否则应接受本文是负结果表征论文并转向 Bioinformatics。

### M2. 方法学构造是既有构件的组装，增量本身未达 GB 门槛

- **锚点**：MANUSCRIPT L36（定义，von Neumann 熵 + CollecTRI + 非归一化 Laplacian 的组装）；MANUSCRIPT L88（"deliberately simple and transparent"）。
- **证据**：无新的算法、无新的统计框架；Laplacian 选择（非归一化 vs 归一化，L36/SI-N18）是工程调优而非理论贡献。
- **建议**：明确作者自认的方法学贡献点是"描述子 + 协议"，并据此选择投稿层级（Bioinformatics 方法学/应用笔记），不要在 GB 语境下夸大描述子的原创性。

### M3. 真正原创的"四测报告协议"被定位为副产物，且其校准尚未闭环

- **锚点**：
  - MANUSCRIPT L28（贡献顺序把描述子放前、协议放后）；
  - MANUSCRIPT L114（"The general lesson is the four-test protocol above, which we propose as a reporting standard"）；
  - SI L216（"expanding the positive arm of the calibration panel remains immediate future work"）；SI L218（"a first, seven-member pass with a two-member positive arm"）。
- **证据**：协议的价值靠描述子普查（SI-N20）与金标准校准（SI-N21）支撑，但金标准正臂仅 2 个成员，作者自认"扩展正臂是即刻下一步"——一个尚未闭环的验证框架难以为 GB 级方法学结论背书。
- **建议**：把论文重心倒转为"四测协议"作为交付物，扩充金标准正臂（免疫、缺氧等文献确立跨系统方向的 metagene），并将 NetITH 降格为协议的实例用例；此形态下 Bioinformatics 是更合适的靶刊。

### M4. "so what" 未解决：读者读完后没有可行动的输出

- **锚点**：
  - MANUSCRIPT L114（"rules out … independent prognostic value"）；
  - MANUSCRIPT L74（"a research tool, not a clinical assay"）；
  - MANUSCRIPT L94（"All predictions require prospective experimental validation."）。
- **证据**：NetITH 不能做标志物（L21）、不能做预后工具（L74）、药物组合预测无富集（p=0.75，L69）、NER 预测仅"假设生成"（L68/L94）。对 GB 读者而言，"读完能拿它做什么"没有答案。
- **建议**：若非把协议作为"可复用评估方法"这一正向产出写足，本文对方法学读者的净收益有限；请在 Discussion 首段明确"读者能因此改变什么实践"。

### M5. 期刊错配裁决（GB vs Bioinformatics）

- **锚点**：MANUSCRIPT L21/L28/L114 的自定位证据（见 M1–M4）。
- **证据**：整篇论文的气质——诚实的负结果 + 描述子表征 + 报告协议——是 Bioinformatics/应用笔记的适配形态，而非 GB Method 的"显著方法学进展"形态。
- **建议**：对编辑的最终建议为转投/拒稿并推荐 Bioinformatics（详见 §6）。

---

## 4) 次要问题（Minor）

### m1. 标题/摘要前半段与负结果结论之间存在张力，易误导 GB 读者

- **锚点**：MANUSCRIPT L1（标题含 "with context-dependent, partly transferable clinical associations"）；MANUSCRIPT L21（摘要前半段 "passes the topology-null and confounding tests" 后接 "does not transfer … should not be interpreted as a biomarker"）。
- **证据**：标题与摘要首段的"关联"措辞先给读者一个"新描述子 + 强关联"预期，后半段才揭示负结果，读者需读到末尾才得到准确预期。
- **建议**：标题/摘要即前置"负结果 + 四测协议"的定位，避免 GB 编辑与读者误判稿件类型。

### m2. 摘要把四测协议的通过/部分通过/不通过堆叠陈述，缺少对"为什么这是方法学贡献"的正向提炼

- **锚点**：MANUSCRIPT L21（"passes the topology-null and confounding tests, only partially satisfies the scalar-baseline test, and does not transfer under the fixed-network test"）。
- **证据**：负结果清晰，但摘要没有一句说清"这个协议为何对领域有价值"，削弱了可读性与投稿吸引力。
- **建议**：在摘要中加入一句协议价值陈述（例如"四测协议可区分具有跨系统迁移性的描述子，见金标准面板校准"）。

### m3. 对标基准（signaling entropy）使用 correlation scaffold 而非其原始 PPI/STRING 版本，benchmark 公平性可被质疑

- **锚点**：SI L19（"a STRING v12 high-confidence scaffold was originally intended, but its protein-to-gene-symbol mapping did not yield a usable gene universe and the correlation scaffold was used instead"）。
- **证据**：head-to-head 比较（MANUSCRIPT L42，NetITH ρ=0.217 vs SR 0.158）建立在 correlation 衍生的 SR 实现上，与其已发表版本的 scaffold 不同，可能高估/低估 NetITH 的相对优势。
- **建议**：明确在正文标注该基准实现的 scaffold 替代及理由（已在 SI 标注，正文应回指），避免审稿人质疑"打稻草人"。

### m4. 数据规模与平台广度这一真实卖点被负结果叙事掩盖

- **锚点**：MANUSCRIPT L21（1,013 / 11,069 / 31,777）；MANUSCRIPT L123–128（数据来源）。
- **证据**：跨 bulk/单细胞/空间三平台、跨多个独立队列的表征本身是扎实的工程量，但正文未把它作为"描述子边界知识"的正向资产来提炼。
- **建议**：在讨论中明确"这篇论文贡献了关于此类描述子在什么条件下成立/失效的边界知识"，为 Bioinformatics 读者提供可引用的经验性结论。

---

## 5) 亮点（真实，非编造）

1. **罕见的高水准学术诚实与透明性**：四测协议预指定（L110）、主动披露构造伪影（GSE25066 方向反转，L52："The earlier opposite-direction trend is therefore a construction artifact"）、主动披露定义错配导致的 JUN R² 虚高（L65："the previously reported 0.007 combined a definition mismatch"）、DepMap 版本审计（SI L177–179），这些自我纠错在同类稿件中极少见。
2. **"描述子普查 + 金标准校准"是对领域真实有用的元贡献**：SI-N20（六描述子统一四测）与 SI-N21（七成员金标准面板、Test-4 灵敏度/特异度 1.0）经验性地证明"关联强度不能区分描述子、跨系统迁移测试才是判别性判据"，这一结论对领域有明确引用价值。
3. **可复现性基础设施完备**：代码 + 锁定环境 + 校验和 + Zenodo + 审稿人私密归档（L211–217）、23 项自动一致性检查（SI L384），超出多数稿件标准。
4. **构念控制（construct controls）扎实**：度保持零模型、符号置换零模型、幅值匹配零模型、表达置换零模型（L42；SI-N14）构成一套可信的拓扑贡献分解。
5. **负结果叙事本身有科学价值**：明确回答"为什么不选更便宜且迁移性更好的基线"（L108 的自我质问与回答），为领域提供了"网络描述子 vs 标量基线"的取舍理由。

---

## 6) 对编辑的机密建议

**推荐决定：Reject（Genome Biology 初审转投/拒稿，明确建议改投 Bioinformatics OUP）。**

**一句话理由**：方法学增量为"描述子定义 + 报告协议"、核心结论是负结果表征且无正向可行动产出，未达 GB Method 的立意标准，但作为 Bioinformatics 方法学论文（描述子边界 + 四测协议校准）是合格且有价值的——建议编辑在 cover letter 中直接建议转投。
