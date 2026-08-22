# 领域与学术价值评审人报告(Domain Reviewer)

- **稿件**: Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state
- **作者**: Tao Zhu(Tongji Hospital)
- **目标期刊/格式**: Nature Computational Science,Article(投稿前 enquiry 阶段)
- **评审角色**: 领域与学术价值评审人(主题定位 / 学术价值 / 叙事主线 / 过度声称检查)
- **评审依据**: `review_packet.md`、`MANUSCRIPT_DRAFT.md`(全文 3,349 词)、`COVER_LETTER.md`、`PRESUBMISSION_ENQUIRY.md`
- **评审日期**: 2026-08-23

---

## 1. 一句话总结

本稿以罕见的诚实度,用 1,013 株细胞系、11,069 例肿瘤、31,777 个单细胞等大规模公开数据,系统证明了自己提出的网络熵描述子 NetITH 是"已被表征的描述子、而非生物标志物",但这一负结果叙事在全文执行上留有缝隙(若干残留的正向旋转话术与一个未被限定范围的单细胞正向信号),且全稿最具迁移价值的贡献——四步报告协议——被埋在 Discussion 的 take-home 段而未展开为可推广的方法学,以现有形态投 NCS Article 面临较高的 desk rejection 风险,需要一次以"协议 + 描述子类别级负结果"为核心的重构。

---

## 2. 主要优点(锚定到小节/图)

1. **负结果叙事总体执行一致、不利数字如实报告**: 摘要即断言 "characterized network-state descriptor, not a biomarker"(Abstract),正文对三个最不利的结果——增量 R²=0.003(Results B)、无 DrugComb 富集 p=0.75(Results E; Fig. 4D)、JUN 系数跨平台崩塌 R² 0.28→0.007(Results D; Fig. 3H)——均未隐藏或弱化,这在以正向发现为默认产出的计算生物学文献中罕见地诚实。
2. **构造有效性控制体系是全文最强的技术资产**: degree-preserving 随机网络零模型(median ρ 0.232 vs null 0.130; Fig. 1D)、MAD 标量基线、纯度/测序深度混杂检查(|ρ|≤0.093)、与基因组 ITH 的正交性(0/170 CGC 基因),构成了对"网络熵描述子"这一类量目前最系统的负面表征之一(Results B; Fig. 3A–D)。
3. **上下文依赖性被表格式地呈现**: Discussion 的 Table 2(细胞系耐药 / PRISM 无关联 / TCGA 保护趋势不显著 / 新辅助相反 / 免疫中性)把"方向随系统与治疗情境而变"这一核心观察组织成了可核验的对照表,比单一方向的声称更有说服力,也是 "not a biomarker" 最直接的支撑。
4. **转移失败分析逻辑递进、是全稿最有正向价值的方法学贡献**: 从不可重构性(CRISPR 差异依赖 109/18,435、表达分层 max|Δ|=0.23、GRN 消融 <±1%、TF 中介 <58%)到预测不足(4-TF nested-CV R²=0.04)再到跨平台系数崩塌(Results D; Fig. 3E–H),对"细胞系→肿瘤"外推给出了可操作的量化警告,该结论独立于 NetITH 本身的成败而成立。
5. **可复现性准备远超同类稿件**: R/Python 双实现核心数字一致到 6 位小数、数据版本锁定(2026-07-27)、代码/数据/环境全链路声明(Online Methods; Data/Code Availability; cover letter),这对一篇"方法表征"类论文是罕见的严谨度。

---

## 3. 重大关切(Major Concerns)

### MC1: "not a biomarker" 叙事与残留正向声称的内部冲突未消除
- **问题**: 摘要的负结果断言在正文两处被正向信号与正向话术架空的危险:(a) Results F 报告单细胞患者水平结局关联 d=0.69, p=0.017、"directionally consistent with TCGA"——这本身就是一个(至少表面上的)生物标志物样信号,却未被限定为探索性;(b) 若干措辞把 null 或派生结果写成正向结论。
- **证据/锚点**: Abstract "NetITH is therefore a characterized network-state descriptor, not a biomarker" 对比 Results F "patient-level NetITH_E distinguished favourable from unfavourable outcome (d=0.69, p=0.017)";Results C "NetITH effects are stable across cancers while TMB effects are tissue-dependent"(NetITH 合并效应为 null: HR=0.964, p=0.109);Discussion "Nine independent lines of evidence"(多条来自同一 GDSC 数据的再分析,"independent" 高估)。
- **建议**: 在摘要或 Results F 开头给出声称的精确适用范围(建议措辞:"bulk、跨系统、样本级使用场景下 NetITH 不是生物标志物;单细胞与空间信号为未复制的探索性观察"),并对正文所有正向旋转话术统一修订(见 Must-fix 1–2)。

### MC2: 与既有网络熵方法的区分度停留在"声称"层面,新颖性论证不足以支撑 NCS 级门槛
- **问题**: Introduction 对既有方法的区分仅靠三条断言(i) 对象、(ii) 脚手架、(iii) 层级;实证对照只有 Teschendorff STRING signaling entropy(ρ=0.193, ED Fig. 6)与 TF-activity 基线(median ρ −0.10 vs +0.23)。Differential network entropy(参考文献 4)、intra-tumour signalling entropy(参考文献 5)、SCENT(参考文献 8)均未在同一批数据上、按同一套测试被系统检验;同属 per-sample network-state 范式的"样本特异网络 / 单样本网络熵"方法家族在正文中完全未出现。vN 图熵本身是成熟工具(参考文献 13–15),本构造是对已知成分的组合,其新颖性必须由"对描述子类别的系统性负结果"来支撑,而不是由构造本身。
- **证据/锚点**: Introduction "(i) object … (ii) scaffold … (iii) level …" 为断言式;Results B 与 ED Fig. 6 仅覆盖一个既有熵方法;正文无一处与参考文献 4/5/8 的同类实证对比。
- **建议**: (a) 将负结果从"我的新描述子失败"升级为"该类描述子需要报告标准": 对参考文献 4/5/8 及 TF-activity 基线执行同一套四测试并报告结果,这同时回答 MC3;(b) 补一段与 sample-specific network 家族的定位(作者需自行检索核实具体文献,本评审不代列);(c) 在正文放一张"区分度矩阵"表(对象/脚手架/层级/实证对照)。

### MC3: 四步报告协议——全稿最有迁移价值的产出——被埋在 take-home 段,未形式化、未演示泛化
- **问题**: 若协议是本文的核心贡献,它目前只是一句话;若它只是副产品,则"reporting standard"的主张和 NCS 主张都会变弱。两种情况都必须处理。
- **证据/锚点**: 协议仅在 Discussion 的 take-home 段以一段出现(null-model → scalar-baseline → confounding → fixed-network),摘要仅半句 "We distill a four-test reporting protocol";正文没有任何既有描述子(如 SCENT)被拿来演示该协议能揭示什么;协议的应用判据(阈值、判定规则、通过/失败定义)未给出。
- **建议**: 二选一——(A) 协议作为一等贡献: Intro 预告、Results 设专节、给出判定流程并对 2–3 个既有描述子打分;(B) 若不做,删除 "reporting standard" 措辞,并相应改写 cover letter 与 enquiry 的核心卖点(现 cover letter 第二段把协议列为三大卖点之一,与正文的实际展开度不匹配)。

### MC4: 正向价值的 "so what" 不清晰——"interpretability, not accuracy" 是断言,没有演示
- **问题**: 全文为 NetITH 辩护的核心是"网络先验提供可解释性而非精度",但没有任何一处展示"网络先验给出了简单基线(如 MAD)给不出的具体机制学洞察"(例如针对某一药物/癌种的边级解读案例)。同理,"transferable template for any molecular interaction system"(蛋白/染色质/代谢)是全稿最大胆的外推声称,却没有任何该类系统的演示。
- **证据/锚点**: Results B "the network prior contributes interpretability, not accuracy";Discussion "interpretability, not accuracy, is its contribution";Discussion "offers a transferable template for quantifying the effective dimensionality of any molecular interaction system—protein, chromatin, or metabolic"。
- **建议**: 增加一个具体的 interpretability 演示案例(网络结构针对某药物/癌种给出 MAD 给不出的解读),或将解释性声称明确降级为待验证假设;删除或弱化 "any molecular interaction system" 的外推(改为 "potentially transferable to other interaction systems, not demonstrated here")。

### MC5: E 节(NER)与 F 节(single-cell/spatial)与负结果主线脱节,E 节含误导性正向话术
- **问题**: NER 五个模块全部派生自同一条 GDSC NetITH–IC50 观测关联,但正文称三个模块 "converge … from independent search strategies, strengthening confidence in these classes"——不同代数汇总不构成独立证据,收敛是构造使然而非有效性佐证;且 DrugComb 外部佐证本身是负结果(p=0.75)。F 节的单细胞结局关联与空间梯度反转均为单案例、未复制。这两节与"不是生物标志物"的主线张力最大。
- **证据/锚点**: Results E "NER-1, NER-3, and NER-4 converge on DNA-replication and chromatin-modifying agents from independent search strategies, strengthening confidence in these classes";Results E "permutation p=0.75";Results F "single-section case studies without biological replication"。
- **建议**: E 节整体降入 Extended Data/补充,或重构为"在转移失败的约束下,假说生成本身同样受限——对各模块派生自同一关联的性质做透明说明";F 节压缩,结局关联与空间梯度显式标注 exploratory(并入 MC1 的 scope 声明)。

---

## 4. 次要关切(Minor Concerns)

1. **"distinct constructs" 论断偏强**: "different network definitions capture distinct constructs rather than serving as interchangeable robustness checks"(Results A)由 800-TF 与 focused 集的弱相关(ρ=0.205)推出,弱相关不等于"测量了不同的真实构造";建议改为 "weakly correlated and definition-dependent"。
2. **标题精度问题(双重)**: (a) "poorly transferable descriptor" 易被误读为"描述子本身不可迁移",实际不迁移的是"调节决定因子与临床关联"(Results D 的 JUN R² 0.28→0.007 是系数不迁移,描述子本身在任何系统都能计算);(b) "descriptor of tumour regulatory state" 声称了生物身份,但全稿生物锚定很弱(EMT ρ=0.03、mRNAsi ρ=−0.14、DTP Fisher p=0.96,Discussion),"effective dimensionality" 解释未获外部验证。建议改为更贴近证据的表述,如 "…is a context-dependent graph-spectral descriptor whose determinants and clinical associations do not transfer across systems"。
3. **"Nine independent lines of evidence"(Discussion)高估**: 药物中介、GRN 消融、表达分层、CRISPR 汇聚、4-TF 模型等均基于同一 GDSC 数据的不同再分析;建议如实计数(如 "several complementary analyses on the same GDSC panel")。
4. **摘要的可比性暗示**: 摘要 "evaluate it in 1,013 cell lines, 11,069 tumours and 31,777 single cells" 未提示 NetITH 是 reference-cohort z-score 归一化分数、跨队列不可直接比较(作者在 Methods 已承认,但摘要会误导读者);建议加半句限定。
5. **Fig. 1C 的肿瘤-正常区分声称**: "Tumours show higher regulatory entropy than normals"(Fig. 1 图注)是经典生物标志物式区分,与 "not a biomarker" 主线存在张力;要么在正文解释其含义,要么删去或降入补充。
6. **Introduction 缺一类对照**: 未与 per-sample network-state 范式的"样本特异网络 / 单样本网络熵"文献定位(该家族与 NetITH 同属"每样本一个网络状态"范式);建议作者检索核实后补充,不要留白。

---

## 5. 必须修改项(Must-fix)

1. **修订 "NER-1, NER-3, and NER-4 converge … from independent search strategies, strengthening confidence in these classes"(Results E)**: 改为"三个模块是对同一 GDSC NetITH–IC50 关联的不同代数汇总,收敛不构成独立佐证"。
2. **修订 "NetITH effects are stable across cancers while TMB effects are tissue-dependent"(Results C)**: 如实陈述 NetITH 合并效应为 null 且无异质性(I²=0%),TMB 效应组织依赖且高异质性(I²=70.2%)——"稳定"与"无效"必须同时说清。
3. **给出 "not a biomarker" 的精确适用域,并将单细胞结局关联(d=0.69, p=0.017)与空间梯度显式降级为 exploratory**(未复制、组间结局定义经 curators 调和、多重检验未系统控制),否则摘要结论与 Results F 自相矛盾。
4. **决定四步协议的去留**: 保留 "reporting standard" 主张就必须形式化并至少应用于 1–2 个既有描述子;否则删除该主张,并同步改写 cover letter 与 presubmission enquiry 的卖点(现 enquiry 第一段以 "rigorous characterization + four-test protocol" 为唯一卖点,若协议不展开,enquiry 会空转)。
5. **删除/弱化超出证据的措辞**: "Nine independent lines"(Discussion)、"transferable template for … any molecular interaction system"(Discussion)、"capture distinct constructs"(Results A)。
6. **标题与声称范围对齐**: 按次要关切 2 调整 "poorly transferable descriptor" 与 "descriptor of tumour regulatory state" 的表述。

---

## 6. 置信度

**中**。理由: 对文本内部一致性与声称纪律的评估为高置信(所有批判均可逐句锚定到正文);但"能否达到 NCS 新颖性门槛/编辑接受度"的判定依赖对领域文献与期刊偏好的更全面把握,本评审未做独立文献检索,且新颖性论证的短板(MC2)在相当程度上属于"明确缺失的信息"而非可证伪的文本错误,故整体置信度为中。

---

## 7. 初步建议

**major_revision**(针对 NCS Article 投稿路径而言)。

理由: 科学诚实性、控制体系与可复现性是顶级水准,负结果本身有真实价值;但负结果叙事的内部冲突(MC1/MC5)、与既有方法的区分度论证不足(MC2)、协议未展开(MC3)、解释性声称无演示(MC4)使现有形态在 NCS 面临较高 desk rejection 风险。若按第 9 节完成 "protocol-centric" 重构,该稿具备 NCS 竞争力;否则其价值更适合 Nature Communications / Genome Biology 一类期刊(该落点判断留待方法学评审人与编辑评审确认,本评审不做期刊排名性比较)。

---

## 8. 给编辑的问题清单(供 enquiry 阶段参考)

1. NCS 是否接受"一个新描述子的系统性负面表征 + 报告协议"作为 Article 的核心贡献,当该描述子本身不提供预测效用?
2. 若将负结果从"单一新描述子"扩展为"对既有网络熵方法(如 signaling entropy、SCENT、differential network entropy)执行同一四测试的类别级负结果",是否更贴合 NCS 的 computational discovery 定位?
3. 在负结果 Article 中,"假说生成"模块(NER)与单案例空间分析应保留在主文还是移入 Extended Data——编辑的默认偏好如何?
4. 单作者、纯公开数据、无实验验证的计算表征类稿件,NCS 对"计算深度与影响"的门槛如何理解(enquiry 阶段最希望编辑澄清的一点)?

---

## 9. 叙事重构建议

**推荐 Option A("protocol-centric" 重构)**:

- **标题/摘要锚点改变**: 把贡献从"NetITH 的表征"改为"面向网络状态描述子的四测试评估协议及其在一类 TF–target 谱熵描述子上的应用",标题相应调整为如 "A four-test evaluation protocol for network-state descriptors: application to a transcription-factor-network spectral entropy"。
- **Results 重组为 5 节**:
  1. **定义与评估框架**(合并现 A+B): 定义、数值性质、四测试的形式化(零模型/标量基线/混杂/固定网络跨平台重算)及判据;
  2. **上下文依赖的关联**(现 C): 保留,并把 Discussion 的 Table 2 提前至此节开头作为中枢;
  3. **不可重构性与转移失败**(现 D): 全稿最强,保持不动;
  4. **协议在既有描述子上的应用**(新增): 对 signaling entropy、SCENT、TF-activity 基线执行同一四测试——这一节把负结果从单描述子升级为类别级,直接解决 MC2/MC3;
  5. **分辨率扩展与探索性信号**(压缩现 F): 单细胞/空间显式标注 exploratory,并在开头重申声称范围。
- **现 E(NER)整体移入 Extended Data/补充**,主文仅留一段说明"假说生成在转移失败约束下的定位"。

**备选 Option B(保留六节但收紧)**: E 缩至 1 段 + ED;F 压缩并显式 scope;B 中 800-TF 内容并入 A 消除重复;Table 2 提前;按 Must-fix 1–3 修订全部话术。Option B 不改变"新颖性论证不足"这一根本风险,故仅作为保底方案。

---

*本报告仅覆盖领域与学术价值评审人职责(主题定位、学术价值、叙事主线、过度声称检查);统计学与设计问题、可复现性核验、编辑综合意见分别由其他评审人负责。所有批评均锚定到稿件文本或明确缺失的信息,未引用任何稿件参考文献之外的文献。*
