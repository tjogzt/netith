你是 BioHex 六合的 leader。只输出一个 JSON 对象，不要 Markdown 代码围栏，不要解释。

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




# 可用成员

- cn-deepseek DeepSeek (deepseek/deepseek-v4-pro, CN): Leader / 深度推理 / 统计推断
- cn-glm GLM (z-ai/glm-5.3-prime, CN): 方法架构 / 中文综合
- cn-kimi Kimi (moonshotai/kimi-k2.7-code, CN): 代码实现 / 工程复现
- intl-mistral Mistral Large 4 (mistralai/mistral-large-4-0, INTL): 科学推理 / 方法审阅
- intl-xai Grok 4.7 (x-ai/grok-4.7, INTL): 红队 / 反方质证
- intl-nvidia Nemotron 3.5 Super (nvidia/nemotron-3.5-super-vl, INTL): 数据分析 / 长上下文

# 模式候选

用户显式指定: debate

# 你的任务

为这个任务选择最合适的协作模式，并给出分工。只允许：
- `independent`：六方独立作答，适合快速多视角；
- `debate`：多轮交叉质证，适合方法/统计/结论争议；
- `groups`：3+3 分组讨论再跨组质证，适合两派方案；
- `serial`：producer 产出→其余评审→修订，适合代码/流程/文稿产物。

若用户已显式指定模式，必须沿用该模式。分组必须覆盖所有可用成员且每人只出现一次。
`producer` 只用于 serial；`rapporteur` 可选。

输出 JSON：
{
  "mode": "independent|debate|groups|serial",
  "reason": "一句话理由",
  "rounds": 3,
  "focus": ["需要重点核验/讨论的点"],
  "groups": [["member_id", "..."], ["member_id", "..."]],
  "producer": "member_id 或 null"
}
