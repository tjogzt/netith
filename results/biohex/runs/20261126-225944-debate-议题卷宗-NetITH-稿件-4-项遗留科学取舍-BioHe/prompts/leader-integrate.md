你是 BioHex 六合的 leader。下面是团队本轮/多轮的完整意见。请做**整合稿**，不是最终裁决；
主 agent 会在此基础上署名裁决。

# 任务

# 议题卷宗:NetITH 稿件 4 项遗留科学取舍 —— BioHex 六合裁决建议

## 背景
NetITH = 239-gene CollecTRI TF–靶点带符号网络 Laplacian 的 von Neumann 熵(per-sample)。稿件已过四方图审与代码审查,图注/正文数字已互查;目标刊 Briefings in Bioinformatics(方法学导向)。下列 4 项是"图与文/图注与面板口径"层面的遗留不一致,不是新分析争议,但任何一项都可能被审稿人抓到内部矛盾。请给出"最合适解决意见":优先最小改动 + 如实披露;若必须新增分析,明确说明成本与必要性。所有判断只能基于本卷宗的事实包与公开方法学常识;若信息不足,说明需要哪个廉价核验步骤。

## 事实包(全部来自当前仓库实测,不要假设其他数据)

### 数据 A — Fig3H 面板口径
- 现图 3H 为 2 柱:GDSC "JUN-only" R²=0.28(n=1,013 GDSC 细胞系,in-sample;tf_combinatorial_model_comparison.csv 中 "JUN only" R²(Full)=0.2797);TCGA 柱 = module_conservation_summary.csv 中 r2_jun 的**每癌中位数**=0.007(32 个癌种;每癌为 NetITH 对 JUN 表达的 OLS 回归,即"表达层"量)。
- 主文 L64 现表述:在固定 239-gene 网络 + 匹配的"JUN edge-contribution"定义下重算(235/239 基因表达;641 CollecTRI 边;11,069 肿瘤),TCGA pan-cancer JUN-only R²=0.126(33 个癌种中位 0.173);并说明早先报告的 ~40 倍坍缩(0.28→0.007)是"定义不匹配(表达水平 vs edge contribution)+不同网络构造"所致,匹配定义后为 ~2 倍衰减。
- 现图注(H)(2026-09 修订)已写:bars = GDSC 0.28 vs TCGA 每癌中位 0.007/32 型(表达层,SI-N15);并注明匹配定义重估 0.126 泛癌(中位 0.173/33 型)"为正文所用估计"。
- 仓库中未找到"0.126 / 0.173 / 33 型"的逐癌缓存文件(搜索 results/ 未命中),即:若要按匹配定义重画 H,需要回到原始分析脚本重算或确认缓存是否存在——请把"数据可得性/复算成本"作为决策约束。

### 数据 B — EDFig4 面板 B(文本面板)
- 面板 B 现显示:"PAX5 / 82.2% mediated / CI95 [10.2%, 22.5%]"。
- 来源 CSV ext_d5_tf_perturb_mediation.csv(n=572):prop_mediated=0.8224,ci95_low=0.1017,ci95_high=0.2252,indirect_ab=0.158,total_c=0.192,direct_c_prime=0.034。即区间 [0.10,0.23] 与 indirect effect(0.158)同尺度;比例点估计 0.82 落在该区间外 → 该 CI 不可能是比例(prop_mediated)尺度的置信区间。
- 主文 L61 另有"57 TF × 50 drugs 药级中介:无一 TF >58%,median 0.18"——与本面板的单 TF 中介是不同分析。
- 现图注(2026-09)写:"strongest single-TF mediator among 45 TFs ... PAX5 (82.2% of the total effect mediated; bootstrap CI95 on the indirect effect as annotated)"。

### 数据 C — SI-N16(模块保持节)表述
- SI 原文:"JUN-only R² collapses from 0.28 in GDSC to a median 0.007 across 32 TCGA cancer types (~40-fold)"。
- 与主文 L64 的"匹配定义 0.126(~2 倍);~40 倍为定义不匹配 artifact"叙述并存;SI 未提匹配定义重估。

### 数据 D — EDFig1 / SI-N2 的节点范围
- ext_d1_causal_discovery.csv:15 条有向边、9 个节点 = 6 基因(JUN, FOS, JUNB, FOSL1, ATF3, STAT3)+ 3 个表型/评分节点(NetITH, Proliferation, DrugSensitivity)。边包括 Proliferation→JUN、STAT3→NetITH、JUN→DrugSensitivity、ATF3→NetITH、NetITH→DrugSensitivity 等。
- 图注(2026-09)已改为:"Directed causal graph inferred by DirectLiNGAM on the 239-gene CollecTRI focused-set expression matrix together with NetITH, proliferation, and drug-sensitivity scores (n=1,013 GDSC cell lines): 15 directed edges ..."。
- SI-N2 现句:"... applied to the 239-gene CollecTRI focused-set expression matrix across 1,013 GDSC cell lines. The algorithm identified 15 directed causal edges, dominated by the AP-1 family: JUN→FOS (ρ=0.284 ...), JUN→FOSL1 (ρ=0.354), JUN→ATF3 (ρ=0.325), with one reverse edge (STAT3→JUN). All 15 directed edges carry non-zero directional confidence under the DirectLiNGAM assumptions (no hidden confounding, linear non-Gaussian SEM); because the 239-gene focused set across 1,013 cell lines of mixed tissue origin violates these assumptions in principle, we treat this as an exploratory directional analysis, not causal validation (Extended Data Fig. 1)."
- SI-N2 未说明 3 个表型/评分节点如何进入 SEM,也无"去掉表型节点后边集是否稳定"的敏感性分析。

## 4 项议题与候选方案(可提出更好的方案,但需自证优于候选)

**(1) Fig3H 面板口径**
A. 保持现面板(表达层 0.28 vs 0.007/32)+ 现图注(已注明匹配定义 0.126/0.173/33 属正文估计)。
B. 重画 H 为匹配定义(GDSC 0.28 vs TCGA 0.126 泛癌,并展示 33 癌种分布/中位 0.173)——需数据可复算。
C. 折中:面板仅保留 GDSC 0.28 柱;TCGA 对比数字只留正文/SI,图注说明"matched-definition estimate reported in text"。
请评估:审稿安全(审稿人最可能如何质疑)、数据可得性约束、图-文一致成本、信息量损失。

**(2) EDFig4B 的 CI 标注**
A. 面板文字改注"indirect effect 95% CI [0.10, 0.23]"并保留 82.2% mediated(仅标注修正,1 行代码)。
B. 删除面板 B 的 CI 标注,只留"82.2% mediated"(最保守)。
C. 按比例尺度重做 bootstrap,得到 prop_mediated 的 95% CI(需新分析/原始数据)。
D. 删整个面板 B,正文只保留药级中介(57×50)。
请评估:CI 不含点估计是明显红旗;最小充分修正是什么;是否必须 C。

**(3) SI-N16 的 ~40 倍措辞**
A. 保留原句,句后补一句限定:"When definitions are matched (edge-contribution, fixed 239-gene network), the TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types), i.e. the ~40-fold expression-level contrast attenuates to ~2-fold (main text)"。
B. 改写原句,以匹配定义为主数字(0.126/0.173),0.007 作历史对照。
C. 不改(视为不同量,不需限定)。
请评估:是否会被审稿人视为 SI 与正文矛盾;推荐改写措辞(给英文句)。

**(4) EDFig1 / SI-N2 的表型节点**
A. SI-N2 增补一句方法学说明(3 个表型/评分节点作为辅助变量纳入 DirectLiNGAM;注明评分变量混入因果发现 SEM 的解释风险),无新分析。
B. A + 敏感性分析(去掉 3 个表型节点重跑 DirectLiNGAM,报告 AP-1 边集是否保留)——若可低成本重跑则最稳,否则仅做 A。
C. 从图中移除 3 个表型节点,只保留基因-基因子图(需重算子图;会改变图与 SI 数字)。
请评估:评分变量进入因果发现 SEM 的方法学合法性(非随机变量、潜在循环/混杂),对"AP-1 主导"结论的影响,以及最合适的披露方式。

## 每席位输出要求
对每一项:
- 【推荐】A/B/C/… 或自拟方案 + 一句理由
- 【英文改写】(若涉及文字)可直接落稿的句子/短语(每项 ≤2 句)
- 【风险】审稿人可能提出的具体质疑 + 缓解方式
- 【成本】是否需新分析/数据;若需要,估计最小工作量
- 【优先级】P0(投稿阻断)/P1(应做)/P2(可选)
最后给出:
- 【总体编辑判断】4 项中哪些必须改、哪些可留;是否还有我遗漏的第 5 个风险点。
- 辩论纪律:第 0 轮独立作答;后续轮次只针对反方最强论点回应;立场变化须标 [改立]。不要输出与事实包矛盾的数字或凭空发明缓存文件。


# 团队意见

### cn-deepseek DeepSeek (deepseek/deepseek-v4-pro)

<<<ANSWER>>>
[立场] 修正：四项议题均须改动，但必须以“可复现性核验”为前置条件，且议题4必须优先澄清DirectLiNGAM的实际输入变量集（239+3还是6+3），否则“AP-1主导”的结论基础未定；议题2的统计标注错误必须立即修正，不得添加未经证实的统计借口。
[理由]
1. Fig3H：正文L64的0.126/0.173/33在仓库无缓存，直接重画或保留现面板均可能引入不可靠数字。必须优先定位生成脚本/中间文件并复现标量0.126。复现成功→方案B（重画为匹配定义）；复现失败→正文数字本身存在可复现性危机（P0），任何图面修补（A/C）均无法掩盖。成本估计（分钟级/2小时）在事实包中无依据，不可作为决策前提。
2. EDFig4B：CSV中CI与indirect effect同尺度，面板却标注为百分比且与比例点估计并列，构成统计谬误。方案A（改注为indirect effect CI）是最小充分修正，P0。不得添加“比例CI因direct effect接近零而不稳定”等未经bootstrap证实的理由——total effect=0.192，c′=0.034，无证据表明比值不可估计；仅需陈述事实。
3. SI-N16：原句与正文L64直接矛盾。方案A（句后补限定）成本最低且能消除矛盾；若议题1核验通过，方案B亦可，但非必须。保留原句不加限定（C）不可接受。
4. EDFig1/SI-N2：SI-N2现句“applied to the 239-gene expression matrix”与CSV（9节点含3评分）事实不符，必须修正。更关键的是，事实包无法区分DirectLiNGAM的输入是“239基因+3评分”还是“仅6基因+3评分”——前者意味着AP-1边是从239基因中发现的，后者则是预选变量的结果。在输入集未核验前，任何关于“AP-1主导”的结论均缺乏透明性。因此，必须：(a)核验输入矩阵/脚本，明确变量集；(b)修正SI描述；(c)披露NetITH作为确定性函数进入SEM的风险。敏感性分析（去评分节点）在输入集确认后为P1，非投稿前阻断项。
5. 额外风险：32 vs 33癌种、235 vs 239基因、45 vs 57 TF、n=572 vs 57×50等口径差异，需全局核对并在图注/SI中一句话对齐（P1）。
[异议]
- GLM：议题1的“30–60分钟核验”成本无依据；fallback方案未要求复核正文数字，可能掩盖P0；议题2用“端点相除>1”论证比例CI无意义，统计不严谨。
- Kimi：议题1 fallback未处理正文数字可靠性；议题2称“比例CI因direct effect接近零而不稳定”，统计理由错误（c′=0.034并非接近零，且不稳定的主因是total effect的bootstrap分布，而非c′大小）；议题4未要求核验输入变量集。
- Mistral：议题1 fallback降级面板仍保留0.007柱，视觉误导未根除；议题2建议说明“比例CI未报因total=0.192、c′=0.034使比值不稳定”，缺乏bootstrap证据，属过度推断；议题4未强调输入集核验。
- Grok：整体严谨，无实质错误；但将议题3、4全标P0可能稀释优先级（其实际建议为P1，措辞可接受）。无其他异议。
- Nemotron：议题1称“TCGA为跨队列”错误（TCGA R²为队列内OLS，非跨队列迁移）；议题4未指出SI-N2事实错误，也未要求输入集核验。
[修正] 无修改（首次发言）。
[收敛] NO
<<<END>>>

### cn-glm GLM (z-ai/glm-5.3-prime)

<<<ANSWER>>>
[立场] 修正——接受 Grok 对我上一轮四处不严谨之处的全部批评并撤回相关断言；四项裁决采纳“廉价核验前置的条件化”框架，该框架五席已实质一致。

[理由]
**(1) Fig3H**：决策树而非单选。第一步为 30–60 分钟廉价核验：定位生成 L64 的 0.126/0.173/33 的脚本或中间表，重跑标量。可复现 → 执行 B：重画为 GDSC 0.28（in-sample）vs TCGA 0.126（pan-cancer, n=11,069），中位 0.173/33 型以文字给出；图注必须写明两柱均为各自队列内 OLS 的 R²，**不得**表述为 transfer/out-of-sample（我上一轮此处错误，已撤回）。不可复现 → 正文 L64 数字本身构成 P0 复现性缺口，须先解决，不得用改图掩盖；面板降级标注为 "definition-mismatched, expression-level contrast; the matched-definition estimate reported in the text is 0.126"。fallback 分支我反对 Kimi 的 C（删柱）：删掉 TCGA 柱会引发选择性展示质疑，而降级重标注所需要素现图注已全部具备，成本更低且更如实。
**(2) EDFig4B**：A，P0，五席无分歧。面板改为 "PAX5 / 82.2% mediated (point estimate); indirect effect 0.158, bootstrap 95% CI [0.10, 0.23]"。关于不报比例 CI，可落稿的理由只有事实陈述一句："The annotated interval is the bootstrap CI of the indirect effect, not of the proportion mediated; a proportion-scale CI was not estimated." 不得以 c′≈0 或 total effect 近零作为统计学理由（c=0.192 并不小；我上一轮此处统计对象错位，已撤回）。另须标注 82.2% 为 45 TF 中最大值的未校正选择点估计，并与 57×50 药级中介口径一句话区分。C 非必须。
**(3) SI-N16**：A 为最小充分修正（P1），B 为可接受的更彻底变体；两者均消除与正文 L64 的矛盾，选择属措辞偏好而非科学分歧，交 Leader 裁定即可。A 版英文句："JUN-only R² collapses from 0.28 in GDSC to a median 0.007 across 32 TCGA cancer types at the expression level (~40-fold); when definitions are matched (edge-contribution, fixed 239-gene network), the corresponding TCGA estimate is 0.126 pan-cancer (median 0.173 across 33 cancer types), i.e. ~2-fold (main text)."
**(4) EDFig1/SI-N2**：两步。第一步（必须，P1）：修正事实口径——SI 现句 "applied to the 239-gene expression matrix … identified 15 directed edges" 与 9 节点/15 边 CSV 冲突；且事实包无法区分“输入即 6 基因+3 评分”与“239+3 输入后经未报告剪枝得 15 边”两种解释，二者对“AP-1 主导”的含义相反，故须先核验实际输入变量集再定措辞。第二步：方法学披露——NetITH 是同一表达矩阵经固定 Laplacian 的确定性函数（我的推断，基于定义），纳入 SEM 使指向 NetITH 的边部分内建，此句必须写入 SI；评分变量本身进入 LiNGAM 合法，不得写成“已证实违反无隐混杂/无环”。敏感性分析（去 3 评分节点重跑）为 P1，前置条件同上，且**不得预写结果**（我上一轮此处不可落稿，已撤回）。
**(5) 第 5 风险**：全局口径审计（45 vs 57 TF、n=572 vs 57×50=2850、32 vs 33 癌种、235 vs 239 基因、ρ 的统计定义），P1，一次核对并在图注/SI 各一句话对齐。

[异议]
- **Nemotron / Kimi**：以“比例 CI 在 total effect 较小时不稳定”论证 (2) 中 C 非必须——统计对象错位。c=0.192 不支持“total 近零”；正确理由是最小改动原则加“比例尺度 CI 未估计”这一事实，不是未经验证的稳定性断言。
- **Kimi**：(1) 的 fallback 选 C（删 TCGA 柱）劣于降级重标注：删柱引发“为何隐藏 TCGA 结果”的质疑，且信息损失大于一行标注的成本。
- **Mistral**：第 5 风险清单中“边上 ρ 未定义”表述不准——SI-N2 给出了 ρ 数值（0.284 等），真正的缺口是 ρ 的统计定义（相关系数还是路径系数）未说明。
- **DeepSeek**：(3) 中将 B 论证为“叙事必要性”过强——A 与 B 均消除矛盾，B 是偏好升级而非必要；其余框架（核验作为决策节点、SI-N2 事实错误必须修正）我完全同意。
- **Grok**：对我上一轮的四处批评全部成立，我已撤回。一处保留意见：其将 (1) 的 P0 完全条件化于复现结果，但图-文矛盾本身（图形视觉主张正文已否定的 ~40 倍对比）在方法学期刊属投稿前必须解决项——无论核验结果如何都需动作（重画或降级标注），故“解决该矛盾”为 P0，“重画为 B”为 P1。

[修正] 撤回四项不可核验/错误断言：(a) “脚本存在、OLS 分钟级”成本估计；(b) “TCGA 为跨队列迁移/out-of-sample”表述；(c) 以 c′≈0 解释不报比例 CI；(d) 预写敏感性分析结果 "retained the AP-1 edge set"。新增两项：(4) 前置核验 DirectLiNGAM 实际输入变量集；(1) 不可复现分支的 fallback 从删柱改为降级重标注。

[收敛] YES——五席在核心决策程序上已一致：(1) 廉价核验前置的条件化重画；(2) 选 A 且为 P0；(4) SI-N2 事实口径必须修正 + NetITH 确定性函数披露 + 条件化敏感性分析；第 5 风险全局口径审计。残余分歧仅两处且均非科学分歧：(3) 的 A/B 措辞偏好（3:2），(1) 不可复现分支的 fallback 形式（重标注 vs 删柱），二者均可由 Leader 直接裁定，不影响投稿方案的科学内容。
<<<END>>>

### cn-kimi Kimi (moonshotai/kimi-k2.7-code)

<<<ANSWER>>>
[立场] 修正：以“先核验、再落图/落数”为工程原则，支持 (1) 条件性 B（能复现 0.126/0.173/33 则重画，否则 C）；(2) A；(3) A，但采用把 artifact 定性写进主句的合并措辞；(4) 先修正 SI-N2 事实描述，再追加方法学披露，条件允许时做 B；(5) 全局口径审计 P1。

[理由]
- (1) Fig3H：事实包已确认 results/ 无 0.126/0.173/33 的逐癌缓存，因此重画匹配定义前必须做廉价核验——定位生成 L64 数字的脚本/中间表，复现标量 0.126 与 33 癌种中位数。复现成功 → 方案 B 最干净（GDSC 0.28 vs TCGA 0.126，可叠加 33 癌分布/中位 0.173）；复现失败 → 0.126 不得入图，且正文 L64 该数字本身成为 P0 复现性缺口，fallback 应为 C（撤 TCGA 柱）而非仅靠图注，因为 0.28 vs 0.007 的视觉对比正是正文已否定的 artifact。GDSC 0.28 为 in-sample，TCGA 为外部队列验证，图注需保留该限定。
- (2) EDFig4B：CSV 显示 ci95_low=0.1017、ci95_high=0.2252 与 indirect_ab=0.158 同尺度，而 prop_mediated=0.8224 落在区间外，属于面板标注/单位错误。方案 A（改注为 indirect effect 95% CI [0.10, 0.23]，保留 82.2% 点估计）是最小充分修正，P0。应同时注明 82.2% 是 45 个 TF 中的最大值、未做选择校正，并与正文 57×50 药级中介分析区分。不必做 C。
- (3) SI-N16：原句 "~40-fold" 与正文 "~2-fold（匹配定义）" 并存会被交叉阅读抓到。方案 A 足够，但建议用合并措辞把 0.007 明确定性为 definition-mismatched artifact，0.126/0.173 作为 matched 主估计前置，既保留历史对照又消除矛盾。
- (4) EDFig1/SI-N2：SI-N2 现句 "applied to the 239-gene CollecTRI focused-set expression matrix" 与 CSV 的 9 节点（6 基因 + 3 评分）事实不符，必须改写原句本身，说明 3 个 score nodes（NetITH、proliferation、drug sensitivity）作为辅助/派生变量纳入 DirectLiNGAM。NetITH 是由同一表达矩阵与固定网络计算的确定性函数，进入 SEM 会带来函数依赖/循环风险，需在 SI 中披露为探索性方向。应先核验脚本输入维度（是 239+3 还是 6+3），再决定是否低成本重跑去 score 敏感性分析 B。不做 C（不重拟合删节点会伪造子图）。
- (5) 全局口径审计：EDFig4B "45 TFs" 与正文 "57 TF × 50 drugs"、CSV n=572 与 57×50=2850、32 vs 33 癌种、235 vs 239 基因、GDSC in-sample vs TCGA 外部队列，均需廉价核验并在图注/SI 中一句话对齐。

[异议]
- DeepSeek：同意其条件性 B 方向与 SI-N2 事实错误修正，但“正文 0.126 标为待复核”不可操作；若不可复现，应 fallback C 并在投稿前解决正文数字，不能带 pending 数字投稿。
- GLM：合并决策树与 SI-N16 合并措辞可采纳；但“relabel 保柱”在 0.126 不可复现时仍保留 0.28 vs 0.007 的视觉 artifact，不足以消除矛盾，我倾向 C。其“分钟级”成本估计超出事实包，应改为“30–60 分钟脚本定位核验”。
- Mistral：同意核验优先，但首选 C 会不必要地丢失 TCGA 外部验证信息；条件性 B/C 更优。其提出的 32/33、235/239 审计应纳入 P1。
- Grok：同意先核验缓存与 DirectLiNGAM 实际输入集，但 SI-N16 不必强制改写主句（B），A 加合并限定句已足够；issue 4 的敏感性分析在未核验输入前不应预设结果。
- Nemotron：同意 EDFig4B 为 P0，但 issue 1 若不可复现时仅“加强图注 A”不够，应撤柱或明确标注为 definition-mismatched contrast。

[修正]
- issue 1：由“优先 A/加强图注”改为“条件性 B，不可复现则 C”，并将 0.126/0.173/33 的可复现性列为投稿前强制核验。
- issue 4：由“仅追加 auxiliary variables 说明”改为“先修正 SI-N2 事实描述（239-gene matrix → 239-gene matrix + 3 score nodes），再追加方法学披露，并视脚本可及性做敏感性分析”。
- issue 3：接受 GLM 式合并措辞，保留 0.007 作为历史对照但明确其为 definition-mismatched artifact。

[收敛] NO
剩余实质分歧：① Fig3H 不可复现时是撤柱（C）还是重标保柱（relabel）；② SI-N16 是补限定句（A）还是改写主句（B）。我提出的合并措辞可弥合②；①需 Leader 裁决。
<<<END>>>

### intl-mistral Mistral Large 4 (mistralai/mistral-large-4-0)

<<<ANSWER>>
[立场] 修正 — (1) 不再无条件首选 C：先做廉价核验，若能复现 0.126/0.173/33 型则重画为匹配定义 B；若不能复现，则 0.126 本身是投稿前 P0 可复现性问题，图上不得再以 0.007 柱冒充可比对照，退路为撤 TCGA 柱或整体重标为“定义不匹配、非正文估计”。(2) A，P0。(3) A，但采用“artifact 定性入主句 + 匹配定义紧随其后”的合并措辞，P1。(4) 先改 SI-N2 的事实性输入描述，再披露 NetITH 同源确定性函数风险；敏感性分析须先核验真实输入变量集，脚本便宜才做，且不得预写结果。

[理由]
- (1) Fig3H：领域共识是 0.28 vs 0.007 属不同定义，不能作为同一图面主张；我的推断是“results/ 未命中缓存”只说明未找到，不等于脚本不存在，也不等于可一键复现。因此正确顺序是：定位生成正文 L64 的脚本/中间表 → 只复现标量 0.126 与中位 0.173/33 型 → 成功则 B 重画，并标注 GDSC 为 in-sample、TCGA 为队列内 OLS 非跨队列迁移；失败则正文数字先冻结核查，图上撤柱或重标，不能靠图注救一个已被正文撤回的 ~40 倍视觉主张。C 的信息损失确实存在，但若 0.126 不可复现，保留 0.007 柱风险更大。
- (2) EDFig4B：CSV 事实明确显示 [0.1017, 0.2252] 与 indirect_ab=0.158 同尺度、不含 prop_mediated=0.8224，所以这是标注/尺度错误而非需要新分析。最小充分修正是 A：面板改为“indirect effect 95% CI [0.10, 0.23]”，保留 82.2% 为点估计，并补“strongest of 45 TFs, selection-unadjusted”，同时与正文 57×50 药级中介区分。不必做 C；事实包没有 total/c′ 的 SE，不能断言比例 CI 一定无定义或极宽。
- (3) SI-N16：纯保留原句会与正文 L64 直接矛盾；纯 B 把未缓存的 0.126/0.173 抬成 SI 主数字会放大可复现性缺口。合并措辞最稳：主句先说表达层/定义不匹配下 0.28→中位 0.007 是 definitional artifact，紧接着给出匹配定义下 TCGA 0.126 pan-cancer、中位 0.173/33 型为正文所用估计，~40 倍退化为 ~2 倍。示例英文：“Under the expression-level, definition-mismatched JUN definition, JUN-only R² falls from 0.28 in GDSC to a median of 0.007 across 32 TCGA cancer types; this ~40-fold contrast is a definitional artifact. Under matched definitions (fixed 239-gene network, JUN edge contribution), TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types), i.e. ~2-fold attenuation (main text).”
- (4) EDFig1/SI-N2：SI-N2 现句“applied to the 239-gene … matrix … identified 15 edges”与 CSV 的 9 节点/15 边事实不符，必须改写输入描述，不能只补 caveat。关键不确定点无法确认：事实包不能区分“输入就是 6 基因+3 评分”还是“239+3 输入后未报告剪枝剩 15 边”；这两种情形下“AP-1 主导”含义不同。因此先核验输入矩阵/脚本；NetITH 是同一表达矩阵加固定网络的确定性函数，进入 SEM 会造成构造性关联/循环风险，必须披露为探索性而非因果验证。去 3 评分节点的敏感性只有在输入集确认且重跑便宜时做，报告 AP-1 边是否保留，不得预写“retained”。不做 C，因为不重拟合删节点会伪造子图。
- 第 5 风险仍成立：45 vs 57 TF、572 vs 2850、32 vs 33 癌种、235 vs 239 基因这些口径差是待核验缺口，需在图注/SI 一句话并列对齐，不能擅自解释成因。

[异议]
- 对 DeepSeek：你说 GLM 未指出 SI-N2 输入描述错误，但本轮 GLM 明确称该句“事实不符”“必须改写该句本身”，所以该异议不成立。你在 (3) 主 B 有道理，但若采用上述合并句，A 与 B 的内容差异已基本消除；你的“2 小时”阈值应改为“能否定位并复现脚本/标量”，时间不是判断标准。
- 对 GLM：基本同意决策树与合并措辞；但“C 与 relabel 成本相同、C 无成本优势”不完全成立——C 会删掉 TCGA 对比这一核心卖点，relabel 保留信息但仍有视觉误导风险，二者应由 0.126 能否复现来裁决。另，“OLS 分钟级”属于推断，不是事实包给出的成本。
- 对 Kimi：同意先核验再决定 B/C；不同意“SI-N16 选 B 必须底层逐癌表可及”过强——合并措辞只需引用正文已有 0.126/0.173 并标主次，不等于把未缓存数字抬为 SI 主表。
- 对 Grok/xAI：同意不预写敏感性结果、不把 TCGA R² 说成 out-of-sample/transfer、不凭 c′≈0.034 断言比例 CI 无定义，也同意必须先核验 9 节点 vs 239 基因输入口径。略不同：SI-N16 的 A 必须把“artifact”写进主句，纯补一句限定不够。
- 对 Nemotron：同意 EDFig4B 为 P0、SI-N16 最小改动、issue4 中 A 为 P1 且 B 不宜标 P0；接受你对我此前把 B 复现风险估计过高的批评——正确回应是廉价核验，而不是回避重画。你指出的 45/57/572 与 32/33、235/239 口径缺口必须纳入。

[修正] 相对上一轮：我从 (1) 的“首选 C、担心重算风险”改为“先核验、可复现则 B、不可复现则撤柱/重标且正文数字冻结核查”；(2) 不变，仍为 A 且升为 P0；(3) 仍选 A，但采纳 GLM 式合并措辞，不纯补限定；(4) 从“只补 auxiliary variables 披露”升级为“先修正 SI-N2 输入描述这一事实错误，再披露 NetITH 同源确定性函数风险，敏感性分析以输入集核验为前置”。

[收敛] NO — 仍有实质分歧：① Fig3H 若 0.126 不可复现，退路是撤 TCGA 柱还是整体重标为定义不匹配，各方未合流；② SI-N16 是纯 A、纯 B 还是合并措辞，虽内容可并轨但未被一致接受；③ issue4 的去评分节点敏感性是“输入核验后低成本即做”还是“仅披露”，以及 9 节点 vs 239+3 输入口径本身尚未确认。
<<<END>>

### intl-xai Grok 4.7 (x-ai/grok-4.7)

<<<ANSWER>>>
[立场] 修正：核验 0.126 是投稿硬门槛，但不可复现时只能撤 TCGA 柱并重算或撤回正文该数字，不能 relabel 保柱；SI-N16 仅在复现后采用合并主句；SI-N2 必须改写假句，且不得把三个评分节点写成同一类构造依赖。
[理由] 图面主张优先于脚注。现 3H 的视觉命题就是正文已称为 artifact 的 0.28 vs 0.007；results/ 未命中缓存只证明逐癌文件不在已搜路径，不证明脚本不存在，也不证明 0.126 为真。决策只能是：定位生成 L64 的脚本并复现标量 0.126（耗时不可从事实包估计，不采用任何“分钟/小时”断言）。复现成功才允许方案 B：只画匹配定义的 GDSC in-sample 0.28 vs TCGA 0.126；0.173/33 型分布仅当逐癌值同样复现才可叠加，并注明 in-sample 与跨队列不是同一估计。复现失败则 0.126/0.173/33 不得入图、不得留在正文或 SI；退路是 C（撤 TCGA 柱），不是加粗图注，也不是把柱标题改成 artifact 后继续展示。relabel 保柱失败，因为审稿人引用的是柱，不是标题。
EDFig4B 维持 A，且必须去掉百分号：面板把 indirect CI 0.1017–0.2252 渲染成 [10.2%, 22.5%]，与 82.2% 并列；图注虽写 “CI on the indirect effect”，面板单位仍错。点估计 0.158/0.192 与 0.8224 一致，错误是标注不是计算。不得把区间端点除以 0.192 当成比例 CI。未跑比例 bootstrap 前，不得在稿中写“比值不稳定”。同一处注明：82.2% 是 45 个 TF 中未做选择校正的最大值点估计，且不同于 57×50 药级筛选（median 0.18，无一 >58%）。这是消歧，不是把 45/57/572 对齐成同一个分母。
SI-N16：补限定句不够，因为主句仍把 ~40 倍写成发现。复现成功后用合并主句，把 artifact 定性放进主句、匹配定义紧随为所用估计。复现失败则删 ~40 倍断言，且不把未复核的 0.126 写进 SI。引用主文已有标量不需要逐癌表；Kimi 把“引用标量”和“发表逐癌表”绑在一起是错的。
SI-N2：现句 “applied to the 239-gene expression matrix … 15 directed causal edges” 与 CSV/已改图注（9 节点含 3 个评分）事实不符。追加 caveat 而保留该句仍是假句，必须改写原句。NetITH 是同一样本表达的确定性函数，入射 NetITH 的边不是 LiNGAM 可识别因果效应。Proliferation 与 DrugSensitivity 在事实包中是评分/表型，不是已证实的确定性函数，不得与 NetITH 合并写成 construction-dependent。AP-1 主导不能靠叙事维持：ext_d1 已在仓库，投稿前只需点计 15 条边中基因–基因 vs 评分入射各多少，再决定 “dominated by the AP-1 family” 是否加分母；这不是重跑。去评分节点重跑仅在脚本可运行时做，且为 P1；不重拟合就删节点（方案 C）是伪造子图。ρ 与 “directional confidence” 在事实包中未定义，只要求对照脚本补一个定义，不猜测其含义。
“~2 倍衰减”另有未决口径：事实包未证明 0.126 是 GDSC 模型在 TCGA 上的转移 R²，还是 TCGA 内部 in-sample R²。在该句写明之前，不得把两个队列的 R² 差称为 attenuation。32 vs 33 癌种也未解释，两套分母不能写成同一总体。
可落稿句（2 与 4 不依赖复现；1 与 3 仅在 0.126 复现后使用）：
(2) “PAX5, strongest of 45 TFs (selection-unadjusted point estimate): 82.2% mediated (indirect 0.158 / total 0.192). The bootstrap 95% CI [0.10, 0.23] is for the indirect effect, not the proportion, and is distinct from the 57 TF × 50 drug screen.”
(4) “DirectLiNGAM was fit to the 239-gene matrix plus three score nodes, giving 15 edges among nine nodes; it was not applied to the gene matrix alone. Edges incident to NetITH are construction-dependent because NetITH is a deterministic function of that matrix; proliferation and drug-sensitivity edges remain exploratory under the already stated LiNGAM violations.”
优先级：P0 = EDFig4B 去百分号改注；以及“不核验仍印刷 0.126，或保留 0.007 柱投稿”。P1 必须做、零新模型 = SI-N16 主句、SI-N2 改写、32/33 与 in-sample/转移口径、边类型计数、ρ 定义。P2 = 比例 bootstrap、33 癌分布图、去评分节点敏感性（脚本不可运行则不做）。
[异议] DeepSeek 把撤 0.007 柱说成“隐藏 TCGA 结果”不成立：被撤的是正文已否定的表达层柱，匹配定义的 0.126 本来就不在图上。其“标待复核”不能进入投稿稿。GLM 的合并句在复现后可用，但 relabel 与 C 不等价；把三个评分节点都写成 construction-dependent 超出事实包。Kimi 的核验门槛正确，但用缓存缺失来保住 SI 的 ~40 倍主句，是用一个风险掩盖另一个已证实的矛盾。Mistral 对函数依赖和“缓存缺失≠可重画”的方向正确，但把 results/ 未命中直接升成“正文数字已假”的 P0 过早；“比例 CI 不稳定”也是未计算的推断，不能写入图注。Nemotron 反对凭空估计工时是对的，但“加强图注即可保留 0.007 柱”“C 损失信息”“SI 补一句即足够”“SI-N2 只需披露不必改原句”都不成立：最小字符改动不是最小充分修正，披露不能覆盖一个假的输入句。各席把 45/57/572 “对齐”也错：它们可以是不同分析，要消歧，不要捏成一个分母。
[修正] [改立] 放弃“正文 0.126 标待复核”；不可复现则重算或撤回，不带病投稿。[改立] 议题 3、4 的文字修正由 P0 降为 P1，行动不变；P0 只保留单位错误和“未核验仍使用该数字/该柱”。[改立] 在 0.126 复现的前提下接受 GLM 合并主句，替代纯 B；不接受 relabel 保柱。新增：NetITH 与另外两个评分必须拆开写；15 边先做 CSV 点计；“衰减”在转移/内部 R² 未写明前不得使用。
[收敛] NO
<<<END>>>

### intl-nvidia Nemotron 3.5 Super (nvidia/nemotron-3.5-super-vl)

<<<ANSWER>>>
[立场] 修正——基于事实包独立判断：(1) Fig3H 必须先做廉价标量核验（0.126/0.173 是否可由脚本复现），可复现则执行 B 重画，不可复现则 0.126 不得入图且正文 L64 本身成为 P0 复现性缺口，图面 fallback 为 C（撤 TCGA 柱）或 relabel 保柱并标注“definition-mismatched contrast, not the estimate used in text”；(2) EDFig4B 必须做 A，改注为 indirect effect 95% CI [0.10, 0.23]，保留 82.2% 点估计并标注 selection-unadjusted；(3) SI-N16 选 A（补限定）即可，无需改写主句为 B；(4) SI-N2 必须改写句子本身（“applied to the 239-gene … matrix” 与 9 节点事实不符），并披露 NetITH 作为同源表达矩阵的确定性函数进入 SEM 的构造性关联风险；敏感性分析严格条件化（脚本可低成本重跑则做，否则仅做描述修正+披露）；(5) 需一次全局口径审计（32 vs 33 癌种、235 vs 239 基因、45 vs 57 TF、n=572 vs 57×50、GDSC in-sample vs TCGA 外部队列、ρ 未定义、c′ 检验缺失、0.126 缓存缺失）。

[理由]
1. Fig3H：现面板 0.28 vs 0.007 正是正文 L64 已定性为“定义不匹配 artifact”的对比，保留现面板（A）构成图-文矛盾，不可接受。但 0.126/0.173 在 results/ 无缓存，事实包未证实脚本仍在或可一键复现，因此重画 B 不能作为默认选项，必须先核验标量。若不可复现，正文 0.126 不能带“待复核”状态投稿，必须在投稿前复核或删除；此时图面不应再展示 0.007 作为可比估计，relabel 保柱优于直接撤柱（避免选择性展示质疑），但正文数字必须同步处理。
2. EDFig4B：CSV 明确 ci95 [0.1017, 0.2252] 与 indirect_ab=0.158 同尺度，点估计 0.8224 在区间外，面板标注为百分比区间是尺度错误。最小充分修正是 A；不必做 C，因为事实包未提供 total effect SE，且比例 CI 在 total effect 较小时不稳定，但不可断言“比例 CI 极宽/无定义”（c′=0.034 不足以作为统计理由，c=0.192、c′=0.034 仅说明间接效应占多数）。应补充“strongest of 45 TFs, selection-unadjusted”并与 57×50 药级中介区分。
3. SI-N16：~40 倍句与正文 ~2 倍并存必被交叉阅读抓到。A（原句后补限定）成本最低且充分；B（改写主句）叙事更一致但非必须，且在缓存缺失时把 0.126/0.173 提为 SI 主数字会增加未经核验数字的曝光压力。
4. EDFig1/SI-N2：SI-N2 现句“applied to the 239-gene … expression matrix … identified 15 directed edges”与 CSV（15 边、9 节点：6 基因 + 3 评分）事实不符，这是口径错误而非仅缺 caveat，必须改写句子本身。NetITH 由同一表达矩阵与固定网络计算，作为确定性函数进入 SEM，独立误差假设受损，必须在 SI 披露，边仅作探索性解释。敏感性分析（去 3 评分节点重跑 DirectLiNGAM，报告 AP-1 边集是否保留）为 P1，条件性执行；不做 C（不重拟合删节点会伪造子图）。
5. 第 5 风险：上述口径差异均为待核验缺口，非已解释差异，应一次全局审计；其中 0.126 缓存缺失若不可复现升为 P0。

[异议]
- DeepSeek：同意其 (1) 条件性 B 和 (4) 事实错误修正。但 DeepSeek 推荐 SI-N16 B（改写主句），我认为 A 已足够，B 在缓存缺失时反而增加未经核验数字的曝光；DeepSeek 对 (1) 不可复现时的退路论述不足，正文 0.126 若不可复现不只是图注问题，是正文级 P0。
- GLM：GLM 合并措辞可落稿。但 GLM 断言“脚本存在、OLS 分钟级”超出事实包，事实包只证实正文已表述 0.126，未证实脚本或缓存可复用；缓存缺失原因未知，不能把重画当默认可行。GLM 对议题 1 退路未明确偏好，我认为若不可复现，relabel 保柱优于撤柱，但正文 0.126 必须同步复核。
- Kimi：Kimi 支持 SI-N16 A 与 Fig3H 先核验，基本与我一致。Kimi 对 SI-N2 表述为“更正输入描述”，力度不足，应明确指出现句是事实错误，必须改写句子本身而非仅追加说明。
- Mistral：Mistral 正确指出“分钟级/管线存在”是推断，且第 5 风险全局口径审计有价值。但 Mistral 推荐 SI-N16 改写主句而非只补限定，我认为 A 即可，B 属偏好差异；Mistral 对 (4) 若脚本可低成本重跑则 B，与我一致。
- Grok：Grok 反对在核验前重画/重跑，正确；Grok 指出 SI-N2 9 节点 vs 239-gene 口径冲突必须先核验输入变量集，正确；Grok 反对把比例 CI 不稳定归因于 c′≈0，正确。Grok 将 (4) 敏感性分析定为值得做而非可选，在输入集未确认前预写结果是编造，这一批评正确。

[修正] 无修改（本席位首轮回应其他方立场，以下为独立判断；相对各方立场，差异化见[理由]与[异议]）。

[收敛] NO
<<<END>>>

# 收敛信息

- cn-deepseek DeepSeek: NO
- cn-glm GLM: YES
- cn-kimi Kimi: NO
- intl-mistral Mistral Large 4: NO
- intl-xai Grok 4.7: NO
- intl-nvidia Nemotron 3.5 Super: NO

# 输出

<<<ANSWER>>>
[共识] 团队真正一致同意的点
[多数意见] 多数但非一致的点
[少数意见] 被压制但值得保留的异议
[未解决问题] 仍无法收敛或证据不足的点
[建议方案] 可落地的下一步
<<<END>>>
