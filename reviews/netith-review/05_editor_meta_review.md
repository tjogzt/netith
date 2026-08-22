# Editor Meta-Review(编辑综合评审)— NetITH 投稿前评审委员会

**稿件**: Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state(朱涛;目标 Nature Computational Science,Article)
**评审委员会**: 领域/学术价值(01)、方法与统计(02)、怀疑论(03)、可重复性与就绪度(04)
**编辑综合日期**: 2026-08-23

---

## 1. 头条建议(Headline Recommendation)

**major_revision,且附 3 项"决定命运"的重算任务——其中任何一项若结果不利,可能改变核心叙事甚至升级为 reject 建议。**

四位评审人建议分布:major_revision × 3(领域/方法统计/怀疑论)、minor_revision × 1(可重复性,就绪度 70/100)。编辑裁决:科学层面采纳 major_revision;可重复性评审的 minor 仅针对"投稿就绪度"维度,其 6 项 P0 事项并入本轮大修一并执行。

## 2. 分歧裁决(Adjudication)

| 议题 | 01 领域 | 02 方法统计 | 03 怀疑论 | 04 可重复性 | 编辑裁决 |
|---|---|---|---|---|---|
| 总体建议 | major | major | major(条件性) | minor(就绪度) | **major** |
| \|w\| vs 带符号 w | 未发现 | **M1 根本矛盾**(实现=w,公式=\|w\|,ρ=0.813 vs 0.999999) | 间接(构造差异) | 未发现 | **采纳 M1,最高优先级** |
| 构造不一致(239 vs top-300 vs 62 边) | MC2(区分度) | M9(GSE25066) | 环节 2(核心负结论不可比) | M-9 | **采纳,决定叙事** |
| PRISM 零关联 | 未提 | 优点项提及 SI-N19 | 环节 1(最致命) | 未提 | **采纳:PRISM 必须入主文** |
| IMvigor CI/OS 不可复现 | 未提 | M2(重算 OR 0.875[0.66-1.16]/HR 1.14[1.01-1.28]p=0.036) | 次要 7 | 未提 | **采纳 M2** |
| lineage 声明(12/25 负向) | 未提 | M3(逐行重算) | 未提 | 未提 | **采纳 M3,实锤矛盾** |
| 247 vs 276 残留 | 未提 | Must-fix 6(脚本/CSV) | 次要 5(缓存矛盾) | M-2(规范 CSV/yaml/report) | **采纳,系统级修复** |
| empirical p=0.000 | 未提 | M5(50 次置换下最小 1/51) | 未提 | M-8(yaml 为 0.06) | **采纳,改报 1/51≈0.02** |
| JUN R²=0.28 近同义反复 | 未提 | 未提 | 环节 2(构造组分 ρ²) | 未提 | **采纳,需定义预测变量** |
| 四步协议未形式化 | MC3(核心卖点落空) | 优点(自洽) | 次要 8(叙事装置) | 未提 | **采纳:协议必须形式化或降格** |
| Fig1C 样本量 9,710/744 | 未提 | 次要 4 | 次要 1(摘要 11,069) | M-4(实测 9,702/737) | **采纳 9,702/737** |
| 种子披露(42 vs 49) | 未提 | 未提 | 未提 | M-6 | **采纳** |
| EDFig7 Panel B 占位 | 未提 | 未提 | 未提 | M-3 | **采纳:删面板或补算** |

**关键交叉确认**: 至少两位评审独立发现同一问题的高置信项:构造不一致、247/276、empirical p、Fig1C 样本量、四步协议——这些不再是单一评审观点,而是委员会共识。

## 3. 决定命运的重算任务(Ranked,按对结论的影响)

### R1 [最高] 统一 NetITH 权重定义: |w| vs 带符号 w(02-M1,03 支持)
- 事实:稿件公式写 |w|(并论证"vN entropy requires non-negative weights"),但 Python 与 R 两套实现均用带符号 w(CollecTRI weight ∈ {−1,+1},focused 613 边中 99 条为负);带符号构造与全部缓存数字完全一致(ρ=0.999999),|w| 构造仅 ρ=0.813。
- 影响:定义与实现矛盾触及方法数学定义;负特征值 clip 与 trace 归一化在带符号权重下的数学含义必须重写;SI-N16 signed-edge 叙述方向需反转。
- 出路 A(推荐,成本低):改正文公式为 w·|z|·|z'|,如实说明带符号权重的数学含义与 clip;提供两种构造在 286 药 median ρ、meta HR、GSE25066 OR 的对比表。
- 出路 B(成本高):改代码为 |w| 全量重算——所有下游数字系统性变化,工作量大且风险高。
- 建议:**出路 A + 对比表**;若作者坚持 |w| 为真实意图,则必须出路 B。

### R2 [决定叙事] 固定 239 基因/613 边构造上重算 GSE25066 与 JUN 转移(02-M9,03-环节 2,04-M-9)
- 事实:GDSC=239 基因/613 边;TCGA=top-300 高变基因;GSE25066=top-300/62 边。"neoadjuvant 方向反转"(OR=1.27)与"JUN R² 0.28→0.007"两项标题级负结论均在不同构造之间比较,违反作者自己的 four-test 协议第 4 条(fixed-network)。
- 影响:若固定构造重算后反转/塌缩消失,标题 "poorly transferable" 与核心叙事必须重写;若仍成立,结论显著加强。
- 同时:定义 "JUN-only R²=0.28" 的预测变量(现为 JUN 边权贡献和与 NetITH 的 ρ²,近同义反复);TCGA 端全 TF 模型 CV R² 中位 −0.224(28/32 癌种为负)必须报告。

### R3 [决定"情境依赖"前提] GR 度量重算 + PRISM 入主文(03-环节 1)
- 事实:GDSC 用 ln(IC50)(Hafner 2016 已证受生长速率混杂,稿件引用却未用 GR);独立筛选 PRISM 1,482 化合物 median ρ=0.002、0 FDR<0.05;MAD 基线 mean |r|=0.247 ≥ NetITH 0.219。
- 影响:"GDSC 耐药关联为真"是 Table 2 情境依赖叙事的支点;若 GR 重算后关联消失或 PRISM 证据被解释为"GDSC 测定特异伪影",则摘要第一句与整个叙事前提动摇。
- 必做:(i) GDSC 用 GR50/GRmax(或公开生长数据)重算并报告 IC50 vs GR 一致性;(ii) PRISM 零关联写入主文与 Table 2,明确标注"cell-line 耐药关联为 GDSC 测定特异";(iii) 增加 focused-set MAD(239/613 基因)匹配基线。

## 4. 科学层面主要修订(major revisions,非重算类)

1. **四步协议**: 形式化(判定阈值/流程)并应用于 1-2 个既有描述子(Teschendorff SR、SCENT 或 TF-activity),或删除 "reporting standard" 主张并同步改写 cover letter/enquiry 卖点(01-MC3)。
2. **负结果叙事统一**: 单细胞结局 d=0.69(p=0.017)与空间梯度显式降级为 exploratory;修订 "NER-1/3/4 converge from independent search strategies"(同一 GDSC 关联的代数汇总)、"NetITH effects are stable across cancers while TMB effects are tissue-dependent"(稳定的是无效,HR=0.964 p=0.109)、"Nine independent lines"(01-MC1/MC5,03-替代解释表)。
3. **lineage 声明重写**: 25 个 lineage 中 12 个 median ρ<0、全距 −0.26~+0.26;讨论 B 系/淋巴系负向与免疫组分混杂的呼应(02-M3)。
4. **IMvigor210 重报**: response OR CI 与 OS HR 按可复现模型规格重报(02 重算:OR=0.875 [0.66–1.16] p=0.36;OS HR=1.14 [1.01–1.28] p=0.036),同步 Discussion Table 2 与摘要定性(02-M2)。
5. **构造声明统一**: Methods 逐数据集写明构造与边数;解释 5.70 vs 2.96 尺度差的构造成分;统一 CollecTRI 计数(21,291 vs 42,990 vs 1,185 TFs)(02-M9/次要 3、11;03-环节 2)。
6. **"拓扑贡献"措辞修正**: 按 null 分解(98.5% 方向性由度序列+表达幅度携带)与 MAD 效应量改写 "edge set carries the association"(03-环节 3)。

## 5. 次要修订(minor revisions)

1. Fig1C 图注 9,710/744 → 9,702/737;摘要 "11,069 tumours" → "tumour and matched-normal samples"(02-次要 4,04-M-4)。
2. empirical p: 0.000 → 1/51≈0.02(median-ρ 口径),z 检验 p=5.7×10⁻⁴ 为主统计量;补符号检验 p(286/286 全正向,p=2×2⁻²⁸⁶)(02-M5/M4,04-M-8)。
3. GRN ablation 检验描述统一(Wilcoxon vs permutation),null 改为随机同度节点移除(02-M6)。
4. Egger's p=0.898 写入正文;26 vs 23 可检验癌种说明;per-cancer 26 癌种表;d 公式与 95% CI;Fig2C/D tertile 事件数与 Wilson CI(02-次要 5/6/7/8,03-次要 6)。
5. 中介数字统一(200 vs 286),加"单中介、横断面、观测性"限定与 bootstrap CI(02-M10)。
6. z-clip ±3 敏感性分析;239 基因选择规则规格化;逐数据集参数表(02-次要 1/2)。
7. 空间分析:保持空间结构的置换检验或 Moran's I 校正有效 n;名义 p 标注 descriptive(02-M8)。
8. 单细胞 compendium:癌种分层效应量、混合效应模型(02-M7)。
9. 校准部分弱化循环验证表述(SI-N4 点明 quantile mapping 构造性)(02-次要 9)。
10. 摘要可比性半句限定(z-score 为参考队列内分数)(01-次要 4)。
11. 标题精度: "poorly transferable descriptor" 与 "descriptor of tumour regulatory state" 建议微调为更贴近证据的表述(01-次要 2)。

## 6. 可重复性与投稿就绪度 P0(04,全部一周内可完成)

1. GitHub 仓库推送 + Zenodo DOI + Code Ocean capsule(或改写 Availability 为 reviewer-accessible private archive 并删 placeholder 字样)。
2. 数字溯源系统修复:规范 CSV fdr 列/ master_results.yaml / REPRODUCIBILITY_REPORT 的 247→276;verify_consistency.py 增加第 23 项(drugs_fdr BH 重算比对)防止再漂移。
3. EDFig7 Panel B:删面板重排(A-E→A-D)或补算 TCGA EMT;图/图例/主文/SI 一致。
4. DATA_VERSION_NOTES 按 v5.7 全量重生成;DATA_PACKAGE_MANIFEST 引用 D-7 改为新版本说明。
5. 种子声明入 Methods(42 Python / 49 R / 7 DrugComb / Xenium 子采样),README 说明 42/49 差异不影响核心数字。
6. 补 Author Contributions(CRediT)/Competing Interests/Funding-Acknowledgements。
7. 数据获取路径精确化:Visium/Xenium 数据集 ID、IMvigor210 包名、TCGA 规范矩阵统一(EB++AdjustPANCAN 11,069 vs TOIL 10,535)。
8. 种子与 Fig1C 检查加入 verify_consistency;22 项→24 项。

## 7. 优势(委员会共识,供作者保持)

- 负结果诚实度罕见:增量 R²=0.003、DrugComb p=0.75、PRISM 无关联、JUN 崩塌均如实报告。
- 控制体系完整:degree-preserving null、MAD 基线、purity 检查、ITH 正交、TF-activity 三估计量。
- 可复现性顶级:R/Python 双实现 ρ=0.999999、24 项真实全量重跑、eigvalsh 严重 bug 闭环修复并留回归测试。
- meta 分析规范:RE/FE/HK/LOO/Egger 齐全,独立重算逐位一致。
- 图表工业化达标:17 图 R/ggplot2,180mm/≥7pt/300dpi/64 单 panel。

## 8. 投稿策略建议

1. **先修 R1-R3(重算)再发 presubmission enquiry**:当前 enquiry 的第一卖点("rigorous characterization + four-test protocol")在 R1(|w| vs w)未解决前不成立;R2 若反转消失则标题与卖点都要改。enquiry 时间点应后移至重算完成后。
2. **若 R2 固定构造重算后"反转/迁移失败"仍成立**,稿件具备"类别级负结果 + 协议"的 NCS 竞争力(采纳领域评审 Option A 重构:协议为中心、NER 降入 ED、新增既有描述子四测试应用节)。
3. **若 R2 结果不利或 R3 GR 重算后药物关联消失**,应降档至 Nature Communications / Genome Biology / Briefings in Bioinformatics,并把卖点改为"对网络描述子的系统负面表征"。

## 9. 给作者的问题清单(投稿前必须自答)

1. NetITH 的真实构造是 |w| 还是带符号 w?为何正文公式与实现不一致?"vN entropy requires non-negative weights"在带符号实现下如何辩护?(02-M1)
2. 固定 239 基因/613 边构造下,GSE25066 pCR 方向与 JUN 跨平台 R² 是否仍成立?(03-环节 2)
3. 用 GR 度量重算后,GDSC 药物关联是否保留?如何解释 PRISM 的 0/1,482?(03-环节 1)
4. "JUN-only R²=0.28"的预测变量是什么?它与 NetITH 构造的重叠如何声明?(03-环节 2)
5. lineage 分析:25 个 lineage 中 12 个 median ρ 为负,如何改写 SI-N3 与主文?B 系负向与免疫组分混杂的关系?(02-M3)
6. IMvigor210 的 OR CI 与 OS HR 由哪个模型规格产生?能否提供可运行脚本?(02-M2)
7. "empirical p=0.000"的口径是什么?master_results.yaml 的 0.06 如何解释?(04-M-8)
8. 四步协议:形式化并应用于既有描述子,还是删除 "reporting standard" 主张?(01-MC3)

---

*编辑声明:本合成基于四位评审人的独立报告(01-04),分歧按证据强度裁决;所有"采纳"项均有两位以上评审交叉确认或经独立重算支撑。期刊门槛判断以 NCS 编辑偏好为假设,未经外部验证。*
