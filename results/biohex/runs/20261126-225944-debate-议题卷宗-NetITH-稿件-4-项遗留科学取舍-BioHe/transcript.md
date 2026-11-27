# BioHex 六合 · 协作过程档案

- 团队：BioHex 六合 · AI 生物信息学研究团队
- 模式：debate
- 开始：2026-11-26T22:59:44
- Leader：cn-deepseek
- 任务 SHA256：`c9f648f26c03af1e1349ac925bdc1bd7dbfc99383570a235f4f26687c7594159`

## 成员

- cn-deepseek DeepSeek（deepseek/deepseek-v4-pro，DeepSeek，CN）— Leader / 深度推理 / 统计推断；effort=max
- cn-glm GLM（z-ai/glm-5.3-prime，Z.ai（智谱），CN）— 方法架构 / 中文综合；effort=max
- cn-kimi Kimi（moonshotai/kimi-k2.7-code，Moonshot（月之暗面），CN）— 代码实现 / 工程复现；effort=max
- intl-mistral Mistral Large 4（mistralai/mistral-large-4-0，Mistral AI（法国），INTL）— 科学推理 / 方法审阅；effort=max
- intl-xai Grok 4.7（x-ai/grok-4.7，xAI（美国），INTL）— 红队 / 反方质证；effort=max
- intl-nvidia Nemotron 3.5 Super（nvidia/nemotron-3.5-super-vl，NVIDIA（美国），INTL）— 数据分析 / 长上下文；effort=max

## 任务原文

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

## Leader 计划

```json
{
  "mode": "debate",
  "reason": "用户显式指定debate模式，且四项遗留科学取舍涉及统计口径、因果推断方法学等争议，需多轮交叉质证以达成稳健裁决。",
  "rounds": 3,
  "focus": [
    "Fig3H面板口径：表达层 vs 匹配定义的数据可得性与审稿风险",
    "EDFig4B CI标注：比例尺度置信区间的统计正确性及最小修正",
    "SI-N16措辞：~40倍与~2倍并存是否构成正文矛盾",
    "EDFig1/SI-N2表型节点：评分变量进入因果发现SEM的方法学合法性及对AP-1结论的影响"
  ],
  "groups": [
    [
      "cn-deepseek",
      "cn-kimi",
      "intl-xai"
    ],
    [
      "cn-glm",
      "intl-mistral",
      "intl-nvidia"
    ]
  ],
  "producer": null,
  "source": "leader",
  "raw_plan": "{\n  \"mode\": \"debate\",\n  \"reason\": \"用户显式指定debate模式，且四项遗留科学取舍涉及统计口径、因果推断方法学等争议，需多轮交叉质证以达成稳健裁决。\",\n  \"rounds\": 3,\n  \"focus\": [\n    \"Fig3H面板口径：表达层 vs 匹配定义的数据可得性与审稿风险\",\n    \"EDFig4B CI标注：比例尺度置信区间的统计正确性及最小修正\",\n    \"SI-N16措辞：~40倍与~2倍并存是否构成正文矛盾\",\n    \"EDFig1/SI-N2表型节点：评分变量进入因果发现SEM的方法学合法性及对AP-1结论的影响\"\n  ],\n  \"groups\": [\n    [\"cn-deepseek\", \"cn-glm\", \"intl-mistral\"],\n    [\"cn-kimi\", \"intl-xai\", \"intl-nemotron\"]\n  ],\n  \"producer\": null\n}",
  "effort": {
    "cn-deepseek": "max",
    "cn-glm": "max",
    "cn-kimi": "max",
    "intl-mistral": "max",
    "intl-xai": "max",
    "intl-nvidia": "max"
  },
  "round_effort": {}
}
```

## 第 0 轮 · 独立作答

### cn-deepseek DeepSeek（deepseek/deepseek-v4-pro）  ·  91.0s, effort=max

<<<ANSWER>>>
[结论] 四项议题中，议题2（EDFig4B CI标注）为投稿阻断级错误，必须立即修正；议题3（SI-N16措辞）和议题4（表型节点方法学披露）为高优先级应改项；议题1（Fig3H面板口径）建议在确认数据可得性后尽量统一，否则以强化图注作为最低替代。整体上，图-文-图注-SI 的数字口径一致性是当前稿件的最大脆弱点，审稿人极易从这些裂缝发起致命攻击。

[理由]
**议题1 — Fig3H 面板口径**  
推荐方案B（若缓存可复算）或A（若不可复算）。核心理由：现面板展示的 TCGA 0.007（表达层）与正文 L64 采用的 0.126（匹配定义）尺度不同，尽管图注已做说明，但柱状图本身传递的视觉信息与正文核心数字矛盾，审稿人可能直接判定“数据选择不透明”或“图-文不一致”。方案B（重画为匹配定义）可彻底消除矛盾，且信息量最大（展示33癌种分布/中位），符合方法学导向期刊对透明度的要求。数据可得性约束：仓库未找到 0.126/0.173 缓存，需确认原始脚本是否可一键复现。若复算成本低于 2 小时，强烈建议 B；否则采用 A 并进一步在图注中用粗体强调“matched-definition estimate reported in main text”，但风险残留。方案C信息损失过大，不推荐。

**议题2 — EDFig4B 的 CI 标注**  
推荐方案A（改注为 indirect effect 95% CI [0.10, 0.23]，保留 82.2% mediated）。核心理由：当前面板将间接效应 bootstrap CI 标注在比例点估计旁，造成“点估计落在 CI 外”的明显统计谬误，审稿人一旦发现将直接质疑分析严谨性，甚至触发对全文中介分析可信度的连锁否定。方案A仅需修改图注/面板文字一行，成本极低，且如实披露了 CI 的真实尺度，同时保留了比例点估计作为效应量解读。方案B（删 CI）损失信息且显得回避；方案C（重做比例 CI）可能因分母 total effect 接近零而导致 CI 爆炸或不可靠，且新增分析成本高，非必要；方案D过度。最小充分修正即 A。

**议题3 — SI-N16 的 ~40 倍措辞**  
推荐方案B（改写原句，以匹配定义数字为主，0.007 作为历史对照）。核心理由：SI 当前仅报告 0.007（~40 倍坍缩），与正文 L64 的“匹配定义后 ~2 倍衰减”直接矛盾，且未提及后者。审稿人交叉阅读时必然发现 SI 与正文叙述分裂，可能要求解释“为何 SI 隐瞒了更合理的比较”。方案B将匹配定义结果作为主数字，既符合正文结论，又通过历史对照保留了方法学演进叙事，是最干净的一致化处理。方案A（保留原句+补充）仍让错误数字占据主位，削弱正文说服力。英文改写建议见后。

**议题4 — EDFig1 / SI-N2 的表型节点**  
推荐方案B（A + 敏感性分析），若重跑成本不可接受则退至 A。核心理由：NetITH 本身由 239 基因表达矩阵构建，将其与同一基因表达矩阵一同输入 DirectLiNGAM 进行因果发现，存在循环论证风险（NetITH 是基因表达的函数，而非独立观测变量）。此外，Proliferation 和 DrugSensitivity 评分也可能与基因表达存在反馈，违反 DirectLiNGAM 的“无隐藏混杂、非循环”假设。SI-N2 虽已承认假设违背，但未具体披露表型节点的构建方式及其引入的循环风险，审稿人（尤其是方法学审稿人）极可能将此视为致命缺陷，质疑“AP-1 主导”结论的可靠性。方案B 的敏感性分析（去掉 3 个表型节点重跑）可直接检验基因-基因边集是否稳健，若 AP-1 边保留，则核心结论不受影响，极大增强防御力。若原始脚本可快速修改（仅需更换输入矩阵），成本可控；否则方案A 至少需在 SI 中明确说明：“NetITH is a derived score from the same expression matrix, thus its inclusion creates circularity; edges involving NetITH should be interpreted as associational rather than causal.” 方案C 过度，且可能丢失 NetITH→DrugSensitivity 等有意义的探索性边。

[风险与不确定]
- **议题1 数据可得性**：若 0.126/0.173 的复算需重新运行完整 pipeline（如涉及批次校正、癌种重分类），成本可能超预期，且可能引入与正文数字的微小差异，需额外核验。
- **议题2 比例 CI 需求**：审稿人仍可能要求提供 prop_mediated 的 CI；若被要求，需准备说明 indirect effect CI 已充分，或提供 bootstrap 比例 CI（但需警惕分母接近零时的极端值）。
- **议题3 历史叙述**：若改写 SI，需确保与其他 SI 部分（如 SI-N15）对 0.007 的引用同步更新，避免产生新的不一致。
- **议题4 敏感性分析结果**：若去掉表型节点后 AP-1 边集发生显著变化（如边消失或方向反转），则“AP-1 主导”结论需大幅弱化，可能引发正文修改连锁反应。此风险需提前评估。
- **遗漏风险点**：需全局搜索正文、图注、SI 中所有涉及 JUN-only R²、中介比例、因果边数的数字，确保无其他口径不一致（如 32 vs 33 癌种数量差异的说明）。另外，EDFig4 面板 B 的 82.2% 是否与正文 L61 “无一 TF >58%” 矛盾？需确认前者是单 TF 对单药，后者是 57×50 药级中介，两者不同分析，但图注应明确区分，避免读者误读。

[建议]
1. **立即修正议题2**：将 EDFig4B 面板文字改为 “PAX5: 82.2% of total effect mediated (indirect effect = 0.158, bootstrap 95% CI [0.102, 0.225])”。同时检查图注是否同步更新。
2. **核验议题1 缓存**：搜索 results/ 或联系原分析者，确认匹配定义重算的逐癌 R² 文件是否存在。若存在，用其重画 Fig3H 为方案B（GDSC 0.28 vs TCGA pan-cancer 0.126 + 33 癌种分布箱线图）；若不存在，评估重算成本，若 <2 小时则执行，否则采用方案A 并在图注首句加 “(Note: the TCGA bar shows expression-level R² for historical reference; the matched-definition pan-cancer R²=0.126 is reported in the main text)” 。
3. **改写 SI-N16**：建议英文句：“When JUN-only R² is recomputed under matched definitions (edge-contribution metric, fixed 239-gene CollecTRI network), the TCGA pan-cancer estimate is 0.126 (median 0.173 across 33 cancer types), representing an ~2-fold attenuation relative to GDSC (0.28). The previously noted ~40-fold collapse (to a median of 0.007 across 32 cancer types) arose from a definitional mismatch (expression-level regression vs. edge contribution) and is retained here for methodological context.” 同时检查 SI-N15 等相关段落，统一数字。
4. **执行议题4 敏感性分析**：若原始 DirectLiNGAM 脚本可快速修改，去掉 NetITH、Proliferation、DrugSensitivity 三列，重跑并报告基因间边集是否保留（尤其 JUN→FOS/FOSL1/ATF3 及 STAT3→JUN）。若 AP-1 边全部保留且方向一致，则在 SI-N2 增补一句：“Removing the three phenotype/score nodes and re-running DirectLiNGAM on the 239-gene expression matrix alone preserved all AP-1 edges with consistent directions, indicating that the core AP-1 architecture is not driven by circularity with the derived scores.” 若无法重跑，则至少增补方法学风险披露：“NetITH was computed from the same expression matrix; thus, its inclusion in the causal discovery SEM introduces circularity. Edges involving NetITH, Proliferation, and DrugSensitivity should be interpreted as exploratory associational patterns rather than causal claims.”
5. **全局一致性扫描**：在完成上述修改后，由一人专项通读全文，核对所有数字（R²、CI、癌种数、边数）在图、图注、正文、SI 之间的一致性，并确保所有“32 vs 33”癌种差异有明确解释（可能因数据过滤或癌种定义更新）。

【总体编辑判断】议题2 必须改（P0），议题3 和 4 应改（P1），议题1 视数据可得性决定（P1 或 P2）。当前无第 5 个阻断级风险点，但需警惕 EDFig4 面板 B 的 82.2% 与正文 L61 “无一 TF >58%” 的潜在读者误解——建议在图注中显式注明 “single-TF mediator analysis (distinct from the 57 TF × 50 drug screen in main text)”。
<<<END>>>

### cn-glm GLM（z-ai/glm-5.3-prime）  ·  33.5s, effort=max

<<<ANSWER>>>
[结论] 四项均需处理但程度不同：(1) Fig3H 现面板是“表达层 vs edge-contribution”的异质双柱对比，属投稿阻断级内部矛盾，优先按匹配定义重画（B），复算成本低（OLS 回归，脚本已在正文中产出 0.126/0.173，说明分析管线存在）；(2) EDFig4B 的 CI 不含点估计是确定性红旗，最小充分修正 = A（改标为 indirect effect CI）+ 一句比例 CI 不报的理由；(3) SI-N16 加一句限定（A，一句话成本）；(4) 至少做 A，若 DirectLiNGAM 重跑可行则做 B——且必须额外披露 NetITH 是 239 基因表达矩阵的确定性函数这一循环性风险。

[理由]

**议题 (1) Fig3H —— 推荐 B（条件可行），fallback C；P0**
- 现面板把 GDSC 的 edge-contribution R²（0.28，in-sample）与 TCGA 的表达层每癌中位（0.007/32 型）并排成两柱，图注虽已加注，但“图形本身呈现的对比”仍是定义不匹配的 artifact——正文 L64 已明确称其为 artifact，图形却仍在视觉上放大它（~40 倍视觉落差 vs 正文结论 ~2 倍）。审稿人对照图注与正文第一句话就能指出“图在展示作者自己声明为误导的对比”。
- 数据可得性：正文已报告 0.126/0.173/33 型，说明匹配定义分析已跑过、脚本存在；逐癌缓存未命中只意味着需重跑，不意味着不可复现。对 11,069 肿瘤 × 33 癌种做 NetITH~JUN edge-contribution 的 OLS，是分钟级计算，成本远低于其审稿收益。若重跑遇到不可复现（脚本/随机性/数据版本问题），那本身就是必须投稿前发现的更严重问题。
- 残留混杂须在图注披露：GDSC 0.28 是 in-sample（模型拟合同一数据），TCGA 是跨队列迁移；即使匹配定义，两柱仍非严格同口径，应写明。
- 英文改写（B 方案图注）："Bars show JUN-only R² under the matched edge-contribution definition on the fixed 239-gene network: GDSC in-sample R² = 0.28 (n = 1,013) versus TCGA pan-cancer R² = 0.126 (n = 11,069; per-cancer median 0.173 across 33 cancer types, shown as individual points). The previously reported ~40-fold contrast (0.28 vs 0.007) arose from a definition mismatch (expression level vs edge contribution) and is retained in SI-N15/N16 for transparency."
- C 方案（只留 GDSC 柱）信息量损失明显且图形显得残缺，仅作 fallback。

**议题 (2) EDFig4B —— 推荐 A（增强版），C 为可选非必须；P0**
- 事实包已证明 [0.10, 0.23] 与 indirect_ab=0.158 同尺度，是 indirect effect 的 bootstrap CI 被误标在比例旁边。CI 不含点估计是任何审稿人 10 秒内能抓到的硬伤，必须修。
- 最小充分修正 = 改标注 + 说明为何不报比例 CI：total_c=0.192、direct_c′=0.034，直接效应接近零，比例（indirect/total）在 bootstrap 重采样中分母不稳定，比例 CI 会极宽甚至无定义——这是方法学上站得住的理由，如实披露优于硬算一个难看的区间。因此 C 不是必须；若数据在手且 bootstrap 脚本现成，可低成本补做，但预期结果（极宽区间）反而支持 A 的披露逻辑，属锦上添花。
- B（删 CI）次优：丢掉了 indirect effect 显著性这一有用信息；D（删面板）过度反应，单 TF 最强中介是有信息量的结果。
- 英文改写："PAX5: 82.2% of the total effect mediated (indirect effect = 0.158; bootstrap 95% CI of the indirect effect [0.10, 0.23]). A confidence interval for the proportion itself is not reported, as the ratio is unstable when the direct effect is near zero (c′ = 0.034)."

**议题 (3) SI-N16 —— 推荐 A；P1（必做，一句话成本）**
- SI 说 ~40 倍坍缩、正文说这是定义不匹配 artifact 且匹配后 ~2 倍——两处并存即 SI 与正文矛盾，审稿人（尤其方法学导向刊）必抓。A 是最小改动 + 如实披露的标准解；B（改写以匹配定义为主）也可，但 A 保留历史数字的透明性更符合“如实披露”原则，且与主文 L64 的叙事结构（先报 artifact 再报匹配估计）一致。
- 英文改写（A，接在原句后）："When definitions are matched (JUN edge-contribution on the fixed 239-gene network), the TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types); the ~40-fold expression-level contrast therefore attenuates to approximately twofold (main text; SI-N15)."

**议题 (4) EDFig1 / SI-N2 —— 推荐 B（若重跑可行），否则 A；P1**
- 方法学判断：Proliferation 与 DrugSensitivity 是外部表型变量，作为随机变量进入 LiNGAM SEM 本身合法（LiNGAM 不要求变量同类型）；真正的红旗是 **NetITH**——它是 239 基因表达矩阵经固定 Laplacian 的确定性函数，与 SEM 中的自变量存在函数依赖。STAT3→NetITH、ATF3→NetITH 这类边不是独立发现，而是部分“内建”的；且确定性函数关系可能违反 LiNGAM 的非高斯/独立噪声假设。这一点当前 SI-N2 完全未披露，比“表型节点混入”更严重。
- 对“AP-1 主导”结论的影响：该结论依赖的是基因–基因边（JUN→FOS/FOSL1/ATF3 等），去掉 3 个评分节点后若 AP-1 边集保留，结论稳固；DirectLiNGAM 在 239 变量 × 1,013 样本上重跑是小时级以内成本，B 的性价比很高。若重跑后 AP-1 边集改变，那是投稿前必须知道的事。
- 英文改写（A 部分）："NetITH, proliferation, and drug-sensitivity scores were included as auxiliary outcome variables in the DirectLiNGAM SEM. Because NetITH is a deterministic function of the 239-gene expression matrix, edges directed into NetITH are descriptive rather than independent causal discoveries."（若做 B，追加："A sensitivity analysis excluding the three score nodes retained the AP-1 edge set (SI-N2x)."）
- C（移除表型节点重画）会改变图与 SI 数字且丢掉 NetITH→DrugSensitivity 等有叙事价值的边，不必要。

[风险与不确定]
- (1) 重跑匹配定义逐癌回归可能暴露不可复现问题（缓存缺失的原因未知：可能是从未逐癌缓存、也可能是管线变更）——这本身是投稿前必须澄清的缺口；无法确认 0.126/0.173 的逐癌分布形状，若分布高度偏态，“中位 0.173”与泛癌 0.126 的关系需在图注说清。
- (1) 残留混杂：GDSC in-sample vs TCGA 跨队列迁移的不对称，即使 B 方案也存在，审稿人可能进一步要求 GDSC 内 cross-validation R² 作对照——需预备回应但不必然新增分析。
- (2) 若审稿人坚持要比例尺度 CI，A 的披露理由（分母近零）是标准辩护，但需确认 c′=0.034 的显著性检验结果在手（CSV 中未见 direct effect 的 p 值/CI——这是事实包内的信息缺口）。
- (4) 无法确认去掉表型节点后边集是否稳定——这正是 B 敏感性分析要回答的；若不稳定，“AP-1 主导”需降格为条件性表述。
- **第 5 个风险点（卷宗未列）**：EDFig4 图注写 "strongest single-TF mediator among **45 TFs**"，而主文 L61 写 "**57 TF** × 50 drugs"，且 CSV n=572 与 57×50=2,850 不符——三处 TF 数量/样本量口径不一致，审稿人极易追问“45 vs 57、572 vs 2,850 是什么关系”。需一个廉价核验：确认 45/57/572 各自的筛选条件并在图注或 SI 一句话对齐。
- 所有数字均以事实包为准；未假设任何未列出的缓存文件存在。

[建议]
1. **必须改（投稿阻断）**：议题 (1) 与 (2)。执行顺序：先花半天重跑匹配定义逐癌 OLS（议题 1 的 B）；若顺利，重画 Fig3H 并同步 SI-N15/N16；若受阻，降级为 C 并在图注明确说明。EDFig4B 立即执行 A 增强版标注（1 行代码 + 图注一句）。
2. **必做（低成本）**：议题 (3) 一句话限定（A）；议题 (4) 至少 A 的方法学披露句，重点写明 NetITH 的确定性函数循环性。
3. **强烈建议的廉价核验**：(a) DirectLiNGAM 去表型节点重跑（议题 4 的 B，小时级）；(b) 对齐 45/57/572 三个口径（第 5 风险点）；(c) 确认 direct effect c′ 的检验统计量是否在手，以备议题 (2) 的审稿追问。
4. 总体编辑判断：四项全部应处理，无一项可原样保留；其中 (1)(2) 是图形层面的硬矛盾（P0），(3)(4) 是文本/披露层面（P1）；外加第 5 点 TF 数量口径对齐（P1）。全部修正均属“最小改动 + 如实披露”范畴，唯一可能的新分析（DirectLiNGAM 敏感性重跑、比例 bootstrap）均为低成本可选项，不构成投稿延迟理由。
<<<END>>>

### cn-kimi Kimi（moonshotai/kimi-k2.7-code）  ·  83.9s, effort=max

<<<ANSWER>>>
[结论] 以可复现为约束的最小充分修改路径是：先核验 Fig3H 匹配定义数值是否可复现，能复现则重画，否则保留现面板并强化图注交叉引用；将 EDFig4B 的 CI 标注改为间接效应尺度；在 SI-N16 补一句匹配定义的限定；在 SI-N2 增加表型节点进入 SEM 的方法学说明，并视脚本可得性低成本重跑去表型节点的 DirectLiNGAM 敏感性分析。

[理由]
1. Fig3H：正文已采用匹配定义结果（0.126 泛癌 / 0.173 中位 / 33 癌种），而现图面板仍是表达层 0.007/32，容易被审稿人视为图-文矛盾。若原始脚本可复现该数值（成本通常较低），重画为匹配定义是最干净的方案；若缓存/脚本缺失，则保留现面板并明确图注“正文所用为匹配定义估计”是次优但可接受的最小改动。
2. EDFig4B：CSV 中 ci95_low/high 与 indirect_ab 同尺度（[0.10, 0.23]），而 82.2% 是比例尺度点估计，CI 不含点估计是明显红旗。把面板标注改为 “indirect effect 95% CI [0.10, 0.23]” 即可与数据和图注口径一致，无需重新 bootstrap。
3. SI-N16：单独保留 “~40-fold collapse” 会与正文 L64 的 “定义不匹配 artifact” 解释冲突。在原句后追加一句给出匹配定义结果并引用正文，可在不删除历史对照的情况下消除矛盾。
4. EDFig1/SI-N2：NetITH、Proliferation、DrugSensitivity 是派生评分而非随机基因表达变量，将其与基因表达一起放入 DirectLiNGAM 的 SEM 会违反无隐混、无循环等假设，必须披露其探索性。若脚本可得，去掉这三个节点重跑并报告 AP-1 边集是否保留，是低成本稳健性检验。
5. 全局：四项均为图-文/披露一致性议题，改动以代码、图注、SI 文字为主；但任何进入正文或图面却找不到可复现缓存的数值，都是投稿阶段的复现性红旗。

[风险与不确定]
- Fig3H 的 0.126/0.173/33 在 results/ 中未找到缓存，若原始分析脚本无法定位或重跑失败，重画方案将受阻，需先进行廉价核验再决定。
- EDFig4B 仅修改标注后，审稿人仍可能要求报告比例尺度的 CI；需准备解释 prop_mediated = ab/c 在总效应较小时区间不稳定，报告间接效应 CI 是常规做法。
- 去掉表型节点后 DirectLiNGAM 的 AP-1 边集可能变化，若关键边消失，则 “AP-1 主导” 表述需进一步弱化。
- 还可能被追问的隐藏点：GDSC 0.28 是 in-sample、TCGA 是 out-of-sample；32 vs 33 癌种数量差异；这些需在图注/SI 中明确样本量与定义。

[建议]
1. 【P0/P1 | Fig3H】先做 30 分钟复现性检查：定位生成 0.126/0.173/33 的脚本，重跑并输出逐癌 CSV。若成功，按匹配定义重画 Fig3H（GDSC 0.28 vs TCGA 0.126 泛癌 + 33 癌种分布）；若失败，则保留现面板并升级图注交叉引用。
2. 【P1 | EDFig4B】将面板文字改为 “PAX5 / 82.2% mediated / indirect effect 95% CI [0.10, 0.23]”，确认图注已说明 CI 为间接效应尺度；无需新分析。
3. 【P1 | SI-N16】在原句后插入：*“When definitions are matched (edge-contribution, fixed 239-gene network), the TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types), i.e. the ~40-fold expression-level contrast attenuates to ~2-fold (main text).”*
4. 【P1 | SI-N2】在方法段增补：*“NetITH, proliferation, and drug-sensitivity scores were included as auxiliary observed variables in the DirectLiNGAM SEM; because these derived scores violate the no-hidden-confounding and acyclicity assumptions in principle, this graph is treated as exploratory directional analysis, not causal validation.”* 若脚本可得，追加去表型节点敏感性分析并报告 AP-1 边集稳定性（预计数小时）。
<<<END>>>

### intl-mistral Mistral Large 4（mistralai/mistral-large-4-0）  ·  80.5s, effort=max

<<<ANSWER>>
[结论] 第 (2) 项是投稿阻断级硬伤（CI 不含点估计），必须改标注；第 (1)(3)(4) 项均可用"最小改动 + 如实披露"解决，不建议为重画 Fig3H 而重跑原始分析脚本（缓存未命中，临投稿引入新数字风险高）。

[理由]
(1) Fig3H 推荐 **C**（面板只留 GDSC 0.28 柱，TCGA 数字只留正文/SI），备选 A 仅当团队认为现图注已足够强。理由：图上 0.28 vs 0.007 的视觉主张就是 "~40 倍坍缩"，与正文 L64 的 "~2 倍（0.126）"直接矛盾——审稿人先看图后读注，图注解释缓解不了图面本身的跨定义比较；方案 B 需要重算（results/ 未命中 0.126/0.173/33 型缓存），成本高且有复算失败/数字漂移风险。C 的信息损失极小（TCGA 数字仍在正文和 SI-N16）。英文图注可落稿："Fig. 3H shows the GDSC in-sample JUN-only R² (0.28; n=1,013 cell lines). TCGA estimates are reported in the main text and SI-N16: expression-level median 0.007 across 32 cancer types; matched edge-contribution definition, pan-cancer R²=0.126 (median 0.173 across 33 cancer types). The two TCGA quantities use different JUN-contribution definitions and are therefore not plotted on a common axis."
(2) EDFig4B 推荐 **A**（改标注，1 行代码）。理由：CSV 明确显示 CI [0.102, 0.225] 与 indirect effect 0.158 同尺度，而 0.822（prop_mediated）在区间外——任何审稿人一眼看出 "CI 不包含点估计"，这是红旗级错误；只需把 CI 标注改指 indirect effect。英文面板文字可落稿："PAX5 — strongest single-TF mediator: 82.2% of the total effect mediated (point estimate); bootstrap 95% CI of the indirect effect (absolute scale): [0.10, 0.23]." 不必做 C（比例尺度 bootstrap 需新分析，且比例 CI 在边界附近本身不稳）；D 删面板损失最强结果，过度。
(3) SI-N16 推荐 **A**（原句保留 + 补一句限定）。理由：SI 与正文并存 "~40 倍" vs "~2 倍" 会被审稿人视为内部矛盾；补句把匹配定义数字引入 SI 即可消除。英文补句可落稿："When JUN's contribution is defined on the matched edge-contribution scale within the fixed 239-gene network, the TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types); the ~40-fold expression-level contrast (0.28 → 0.007) thus attenuates to ~2-fold under matched definitions (main text)."
(4) EDFig1/SI-N2 推荐 **A**（增补方法学说明，无新分析）；B 作为 P2 可选——仅当 DirectLiNGAM 脚本能低成本重跑时做"去 3 个表型节点"敏感性，否则不做，避免新数字改变图与 SI。理由：NetITH 由同一 239-gene 表达矩阵的 Laplacian 计算，基因→NetITH 边（STAT3→NetITH, ATF3→NetITH）是构造性关联而非因果，混入评分节点还可能引入循环/混杂；SI-N2 已有 "exploratory, not causal validation" 的限定，补一句方法学披露即可。英文补句可落稿："NetITH, proliferation and drug-sensitivity scores were entered as auxiliary variables in the DirectLiNGAM SEM; because NetITH is computed from the same 239-gene expression matrix, edges involving score nodes reflect construction-dependent association rather than causal direction and are interpreted exploratorily only."

[风险与不确定]
- 审稿人最可能的质疑：(2) 原标注下 "CI 不含点估计" 必被抓（P0）；(1) 若保留 A，会被问"图上 40 倍坍缩与正文 2 倍如何自洽"；(3) SI-N16 不改会被视为与正文矛盾；(4) 会被问"衍生评分变量进入因果 SEM 是否合法、NetITH 节点边是否循环定义"。
- 证据缺口：0.126 / 0.173 / 33 型的逐癌缓存在仓库中未找到，本席无法核验该数字，若审稿人索要底层逐癌数据，唯一途径是重跑原始脚本——这是方案 B 的隐性成本，已因此降权。
- 未解释的口径差异（潜在第 5 风险）：表达层分析为 32 癌种、匹配定义为 33 癌种，差 1 型的纳入标准来源不明；正文重算用 "235/239 基因表达" 而网络称 "239-gene"——这两个口径差异若不加注，会被眼尖的审稿人抓到。
- GDSC R²=0.28 为 in-sample（n=1,013），与 TCGA in-sample 泛癌 0.126 跨数据集比较，本身受样本量与异质性影响，正文叙述框架已接受这一点，但审稿人仍可能质疑跨数据集 R² 可比性。

[建议]
1. 立即修改 EDFig4B 标注为 indirect-effect CI（P0，1 行代码，零新分析）。
2. Fig3H 走方案 C（去 TCGA 柱）或至少强化图注明确"两柱不同定义，匹配定义见正文"（P1，只重画一张图，不重算）。
3. SI-N16 补一句匹配定义限定（P1，纯文字）；SI-N2 补一句表型节点方法学说明（P1，纯文字）。
4. 补充核验两个口径差异（32 vs 33 癌种；235 vs 239 基因）的来源并在图注/SI 加一句说明（P2）；仅当脚本可低成本重跑时，做去表型节点的 DirectLiNGAM 敏感性分析（P2），否则不做。
<<<END>>>

### intl-xai Grok 4.7（x-ai/grok-4.7）  ·  419.0s, effort=max

<<<ANSWER>>>
[结论] 不能按“图注已披露就保留”投稿：否决现行 Fig3H-A、SI-N16 的 ~40 倍主句、以及 SI-N2 把 15 条边写成 239 基因纯表达结果；EDFig4B 是标注尺度错误而非分析算错，改注即可，不必先重做比例 bootstrap。
[理由] 1) Fig3H：审稿人读的是柱，不是脚注。0.28 对 0.007（约 40 倍）正是正文 L64 已撤回的“定义不匹配 artifact”；图注再指向 0.126/0.173 仍构成图–文内部矛盾。领域常识：方法刊把主视觉当作主张。0.126 与 0.173 在 results/ 无逐癌缓存，故不能把“重画含 33 癌种分布”当成已具备的数据产品；但两标量对照只依赖正文已写数字，分布不是纠错所必需。2) EDFig4B：点估计自洽——0.158/0.192≈0.823，且 0.158+0.034=0.192；区间 [0.1017, 0.2252] 覆盖 indirect effect、不覆盖 0.822。面板把该区间写成 [10.2%, 22.5%] 并贴在 82.2% 旁，是单位错误，CI 不含表观点估计会直接被抓。删 CI（方案 B）是掩盖；删面板（D）过度。正式比例 CI 未估计，不能把区间除以 0.192 当成比例 CI（该换算只是推断，且会 >1）。3) SI-N16：首句 “collapses … ~40-fold” 与 L64 矛盾；句后补限定（方案 A）仍让被撤回的数字当主句；不改（C）不可接受。32 型对 33 型、0.007 对 0.126 必须显式分成两个量。4) EDFig1/SI-N2：CSV 为 9 节点、15 条边，且含 Proliferation→JUN、STAT3→NetITH、JUN→DrugSensitivity、ATF3→NetITH、NetITH→DrugSensitivity；SI 却写算法用于 239 基因表达矩阵并得到这 15 条边。这是事实口径错误，不是少一句 caveat。NetITH 按定义是 239 基因网络 Laplacian 的 von Neumann 熵，属表达的确定性函数；将其与基因放进 DirectLiNGAM SEM，边不能按“无隐混淆的线性非高斯 SEM”解释（我的推断；他们已承认混合组织在原则上违反假设）。未做去评分重跑前，“AP-1 主导”只是含评分节点联合拟合里的例子，不是基因–基因边稳定。方案 C（不重拟合就删节点）会伪造子图。拟合变量集究竟是 242 个再过滤、还是预先 9 个，卷宗无法确认。
[风险与不确定] 0.126/中位 0.173/33 型没有逐癌缓存，正文数字本身不可从 results/ 复核；把它们画进图或写进更多句子会放大既有可复现缺口，但留着 SI 的 40 倍并不会减小该缺口。GDSC 的 0.28 是 in-sample，TCGA 是外部队列，匹配定义后残余约 2 倍不一定是生物学衰减。泛癌 0.126 低于癌种中位 0.173 可被大样本低 R² 癌种拉动解释，但是推断，卷宗无逐癌 n 与 R²。PAX5 的 82.2% 是 45 个 TF 中的最大值，未做选择校正，且与药级中介“无一 TF>58%、中位 0.18”不是同一分析。ρ 贴在有向边上，卷宗未定义是 Pearson 还是结构系数。DirectLiNGAM 原调用是否可一键复现，卷宗未证实。
[建议] 1) 【P0·否决现行 A】先做廉价核验：定位生成 L64 的脚本，只确认能否复现标量 0.126（不必先做 33 癌种分布）。能复现则 Fig3H 改为两柱：GDSC in-sample 0.28 vs matched TCGA 0.126，0.007 不作为结果柱；分布/中位 0.173 为 P2。不能复现则不要新画 0.126：面板标题必须改成 artifact，而不是“TCGA 表现”。可用：“Mismatched-definition contrast, not the estimate used in the text: expression-level JUN-only R² is 0.28 (GDSC, in-sample) versus a median 0.007 across 32 TCGA types; the matched-definition estimate is reported in the main text.” 2) 【P0·方案 A，C 非阻断】面板改为 indirect-effect 区间并去掉百分号；82.2% 降为未校正的最大值点估计。若仍把 82.2% 作主数字，比例 bootstrap 升为 P1，否则 P2。落稿：“PAX5 was the strongest of 45 TFs (selection-unadjusted), with 82.2% of the total effect mediated at the point estimate (indirect 0.158, total 0.192); the interval shown is the bootstrap 95% CI for the indirect effect, [0.10, 0.23], not for that proportion. This is distinct from the drug-level screen (57 TFs × 50 drugs; none above 58%, median 0.18).” 3) 【P0·方案 B，不要只加限定从句】SI-N16 主句改为匹配定义；0.007 仅作非可比历史对照，并写明 32 与 33 不是同一分母。落稿：“The drop from 0.28 to a median 0.007 across 32 TCGA types is an expression-level, definition-mismatched contrast, not the matched estimate. With a fixed 239-gene network and JUN edge-contribution, TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 types), about 2-fold below the in-sample GDSC R² (main text).” 同步把逐癌表存档；存档失败则正文 0.126 也要标成待复核，而不是只改 SI。4) 【P0 改正输入描述；P1 做去评分重跑；否决不重拟合的方案 C】若保留 “dominated by the AP-1 family” 作为结果句，去 3 个评分节点重跑升为 P0。重跑前可用：“The 15 directed edges are those displayed among 9 nodes (six genes plus NetITH, proliferation, and drug sensitivity), not an expression-only run on the 239-gene matrix; NetITH is a deterministic function of that expression, so edges incident to it are not LiNGAM causal effects. AP-1 gene–gene directions come from this joint exploratory fit and are not evidence of stability after the score nodes are removed.” 第 5 点：把“in-sample GDSC 对外部 TCGA”和“45 选 1 的 82.2% 对药级无一>58%”写进上述两句，避免审稿人当成未披露的第 5 处矛盾。
<<<END>>>

### intl-nvidia Nemotron 3.5 Super（nvidia/nemotron-3.5-super-vl）  ·  43.7s, effort=max

<<<ANSWER>>>
[结论] EDFig4B 的置信区间标尺错误和 SI-N16 的 ~40 倍表述必须立即修正（P0）；Fig3H 应在确认可复算后优先重画为匹配定义（P1，若脚本/缓存不可用则退为带明确标注的现面板）；EDFig1/SI-N2 需至少在 SI 中披露表型节点进入方式并建议做去表型节点敏感性分析（P1）；此外存在匹配定义数值无缓存导致的可复现性缺口，以及 NetITH 作为同源衍生变量进入因果发现 SEM 的潜在循环/双重套用风险（第 5 风险）。

[理由]
1. EDFig4B 面板标注的 CI95 [10.2%, 22.5%] 对应 CSV 中 indirect effect（0.158）的尺度，而非 prop_mediated（0.8224）尺度；点估计 0.82 落在区间外，是明显红旗。仅将面板文字改为“indirect effect 95% CI [0.10, 0.23]”（Option A）即可消除不一致，无需新分析。
2. SI-N16 原句只陈述表达层量的 ~40 倍坍缩，未提及主文 L64 已以匹配定义重估为 0.126/0.173（~2 倍）。两处并存会被审稿人视为正文与 SI 矛盾。在原句后补一句限定（Option A）是最小改动且如实披露。
3. Fig3H 现面板展示的是表达层 TCGA 中位 0.007，而正文主推匹配定义的 0.126；若能以低成本重算或定位缓存，按 Option B 重画为匹配定义并展示 33 癌种分布，信息量最大且图文一致；若无法在短时间内复算，则保留现面板但必须在图注中显式标注 0.007 为“表达层/不匹配定义”，并把匹配定义数字置前。
4. EDFig1/SI-N2 中 3 个表型/评分节点（NetITH、Proliferation、DrugSensitivity）已进入 DirectLiNGAM SEM，但 SI 未说明其进入方式，也未做去掉这些节点后的边集稳定性检验。DirectLiNGAM 本身已在 SI 中承认因混杂组织来源而假设受损，仅做 exploratory 分析。增补方法学说明（Option A）是必须；若脚本可在低成本下重跑，做敏感性分析（Option B）最稳；直接移除节点（Option C）会改变图与 SI 数字，属过度反应。
5. 仓库中未找到 0.126/0.173/33 类型的缓存文件，若原始脚本亦不可用，主文关于“匹配定义后仅 ~2 倍衰减”的核心主张缺乏可复现支撑，属可复现性缺口。

[风险与不确定]
- 审稿人可能仍质疑 Fig3H 可视化突出 40 倍坍缩而正文称其为定义不匹配 artifact，即使图注已披露；若无法重画，需在图注中更显式地降级 0.007 条的地位。
- EDFig4B 若审稿人坚持要求比例尺度的 prop_mediated 95% CI（Option C），则需要原始数据和重新 bootstrap，成本高且未必能改变结论；目前最小充分修正是 Option A。
- SI-N16 措辞修改可能被解读为改变叙事重心，但 Option A 仅补充语境，不改变原事实陈述。
- DirectLiNGAM 敏感性分析依赖原始脚本和随机种子；若不可用，只能退到 Option A，无法提供边集稳定性证据。
- 第 5 风险：NetITH 是由同一 CollecTRI 子集与表达矩阵构建的 per-sample 评分，将其与构成基因同置于 DirectLiNGAM SEM 中可能构成循环或双重套用，SI 未讨论此点；若审稿人追问，可能削弱“AP-1 主导”因果方向的说服力。

[建议]
1. 立即在仓库中检索能重算 0.126/0.173/33 癌种的脚本或缓存；若存在，按 Option B 重画 Fig3H 并同步更新图注；若不存在，按 Option A 保留面板，但将 TCGA 0.007 明确标注为“表达层/不匹配定义”，并把匹配定义数字置于图注首位。
2. 将 EDFig4B 面板 B 文字改为“indirect effect 95% CI [0.10, 0.23]”，保留“82.2% mediated”（Option A，约 1 行代码）。
3. 在 SI-N16 原句后插入 Option A 的限定句，使 SI 与主文 L64 一致。
4. 在 SI-N2 增补一句说明 3 个表型/评分节点作为辅助变量纳入 DirectLiNGAM 及其解释风险（Option A）；若 DirectLiNGAM 脚本可在 1 小时内重跑，执行 Option B（去掉 3 个表型节点重跑，报告 AP-1 边集是否保留）。
5. 核验 NetITH 构建是否使用了同一 CollecTRI 子集与表达矩阵；若是，在 SI 中补充说明其作为衍生评分进入因果发现 SEM 的潜在循环/双重套用风险，或将其从 SEM 节点中移除并仅在后处理中关联。
<<<END>>>

## 第 1 轮 · 交叉质证

### cn-deepseek DeepSeek（deepseek/deepseek-v4-pro）  ·  70.1s, effort=max

<<<ANSWER>>>
[立场] 修正：以 cn-glm 与 intl-xai 的框架为主体，但 (1) 必须将“核验 0.126 可复现性”作为决策节点而非可选建议，(3) 应改写主句而非仅补限定，(4) 必须修正 SI-N2 中“applied to the 239-gene expression matrix”的事实错误——该错误多数席位未明确指出。
[理由]
- (1) Fig3H：图形展示的 0.28 vs 0.007 是正文已声明为 artifact 的对比，构成图-文矛盾。intl-mistral 的 C 方案（去 TCGA 柱）信息损失并非“极小”——TCGA 对比是核心跨队列验证，删柱会引发审稿人追问“为何隐藏 TCGA 结果”。但 mistral 对重算风险的顾虑合理：0.126 无逐癌缓存，若脚本不可复现，贸然画入图形会放大可复现性缺口。因此正确路径是：先做 30 分钟核验（定位脚本、重跑标量），可复现则重画为 GDSC 0.28 vs TCGA 0.126（匹配定义），并文字标注中位 0.173；不可复现则正文数字本身存疑，需标记为待复核，并暂时采用 C 或 A 的加强版（明确标注“不匹配定义对比”）。cn-glm 和 xai 均正确指出了这一逻辑，但 cn-glm 未将核验作为强制前置步骤，xai 则明确要求“不能复现则不要新画 0.126”——我采纳 xai 的严格版本。
- (2) EDFig4B：CI 尺度标注错误是硬伤，五席一致推荐 A（改注为 indirect effect CI），无分歧。我补充采纳 xai 的建议：将 82.2% 标注为“未校正选择偏差的最大值点估计”，并主动与药级中介（57×50）口径区分，预防审稿人追问。
- (3) SI-N16：cn-glm、kimi、mistral、nvidia 均推荐 A（保留原句 + 补限定），xai 推荐 B（改写主句）。我支持 B。SI 作为独立阅读单元，其主句若仍以“~40 倍坍缩”为陈述核心，与正文 L64 的“定义不匹配 artifact”直接矛盾；补限定句虽能缓解，但审稿人可能仍认为 SI 与正文叙事框架不一致。xai 的改写方案将匹配定义数字前置、0.007 降为历史对照，更符合“正文主推匹配定义”的叙事一致性，且改动成本相同（一句话）。
- (4) EDFig1/SI-N2：多数席位推荐 A（增补方法学说明），但遗漏了一个关键事实错误：SI-N2 现句写“applied to the 239-gene CollecTRI focused-set expression matrix … identified 15 directed causal edges”，而实际 DirectLiNGAM 的输入包含 3 个表型/评分节点（共 9 节点），并非仅对 239 基因矩阵运行。这是事实口径错误，不是仅靠增补 caveat 就能解决——必须修正描述。xai 明确指出此点，我完全同意。此外，NetITH 作为表达矩阵的确定性函数进入 SEM，构成循环性风险，cn-glm 和 nvidia 已指出，需在 SI 中披露。敏感性分析（去表型节点重跑）建议作为 P1，若脚本可低成本复现则执行，否则仅做描述修正与披露。
- 第 5 风险（45 vs 57 TF、572 vs 2850 样本量口径不一致）：cn-glm 首先提出，xai 进一步要求在图注中主动区分。我采纳：需在图注或 SI 中一句话对齐三个口径，避免审稿人视为未披露的矛盾。

[异议]
- intl-mistral 在 (1) 上推荐 C 为首选，理由“信息损失极小”不成立：TCGA 对比是文章关键卖点，删柱会削弱图形说服力，且可能被审稿人质疑选择性展示。其“重算风险高”的推断缺乏依据——0.126 已是正文数字，重算只是复现验证，不是引入新分析；若连标量复现都失败，说明正文数字不可信，这本身就是投稿前必须解决的致命问题，不应通过隐藏图形来规避。
- cn-glm、cn-kimi、intl-nvidia 在 (4) 上均未指出 SI-N2 的“applied to the 239-gene expression matrix”是事实错误，仅建议增补方法学说明。这属于遗漏：描述不实比缺少 caveat 更严重，必须修正句子本身。
- cn-glm 在 (3) 上推荐 A，我认为在 SI 独立语境下不够彻底，但非错误，属偏好差异。

[修正] 无修改（本轮为首轮发言）。

[收敛] NO
核心分歧未解决：
1. (1) Fig3H：intl-mistral 坚持 C（不重画），其余四席支持条件性 B（重画）。需 Leader 裁决：是否接受重算风险以换取图-文一致？我裁决为“先核验，可复现则 B，不可复现则降级为 C 并标记正文数字”。
2. (3) SI-N16：intl-xai 坚持 B（改写主句），其余四席推荐 A（补限定）。我支持 B，需 Leader 裁定叙事一致性优先级。
3. (4) SI-N2 描述修正：仅 intl-xai 明确提出，其余席位未触及。我判定为必须修正的事实错误，需纳入最终方案。
<<<END>>

### cn-glm GLM（z-ai/glm-5.3-prime）  ·  57.6s, effort=max

<<ANSWER>>>
[立场] 修正——五席在“EDFig4B 为 P0、SI-N16 必须消除与正文矛盾、SI-N2 必须补披露”上已一致，但 Fig3H 不可复算时的退路（保柱加注 vs 撤柱）与 SI-N16 主句归属（A vs B）仍有实质分叉；我给出合并决策树与合并措辞供收敛。

[理由]
**议题2（全场无分歧，A）**：CI [0.102, 0.225] 与 indirect_ab=0.158 同尺度、不含 0.822，是单位/标注错误而非计算错误，改注即可。两点加固应吸收：(a) 82.2% 是 45 个 TF 中的最大值、未做选择校正，面板应写 "strongest of 45 TFs (selection-unadjusted)"；(b) 图注显式区分单 TF 中介与正文 57×50 药级筛选（DeepSeek 已提，其余席应采纳）。不必做 C：bootstrap 比例 CI ≠ 端点相除（[0.10, 0.23]/0.192 = [0.53, 1.17]，上限>1，Grok 判断正确），重做属新分析且非阻断；审稿人索要时再补。落稿："PAX5 — strongest single-TF mediator of 45 TFs (selection-unadjusted): 82.2% of the total effect mediated (point estimate; indirect 0.158, total 0.192); bootstrap 95% CI of the indirect effect: [0.10, 0.23]."

**议题1（合并决策树）**：① 先做 30–60 分钟廉价核验：定位生成 L64 数字的脚本，只要求复现标量 0.126（Grok 方案，正确）；② 复现成功 → 方案 B 重画（GDSC 0.28 vs TCGA 0.126；33 癌种分布为 P2）；③ 复现失败 → 0.126 不上图，且现面板必须改造：撤 TCGA 柱（C）或把面板标题改为 "definition-mismatched contrast, not the estimate used in the text"（Grok 式 relabel），二者皆可接受；唯一不可接受的是维持“0.28 vs 0.007”的无限定视觉主张、靠脚注补救——方法刊审稿人先读柱后读注，图面主张即正文已撤回的 40 倍 artifact。Mistral 反对 B 的“新数字漂移风险”被核验门槛化解：脚本精确复现则风险不存在；C 与 relabel 重画成本相同，C 并无成本优势，只损失外部验证信息。

**议题3（合并 A/B）**：保留 0.007 但把 artifact 定性写进主句，匹配定义紧随其后为主估计——内容上同时满足 B 派（匹配定义为主张）与 A 派（历史对照保留）。落稿："Under an expression-level (definition-mismatched) JUN definition, JUN-only R² falls from 0.28 in GDSC to a median 0.007 across 32 TCGA cancer types; this ~40-fold contrast is a definitional artifact rather than a comparable estimate. Under matched definitions (JUN edge contribution, fixed 239-gene network), TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types), i.e., an ~2-fold attenuation relative to the in-sample GDSC estimate (main text)."

**议题4（先改事实错误，再谈敏感性）**：所有席位除 Grok 外均低估一点——SI-N2 现句 "applied to the 239-gene CollecTRI focused-set expression matrix" 与 CSV/已修订图注（9 节点含 3 个表型节点）**事实不符**，这是口径错误而非 caveat 缺失，必须改写该句本身（纯文字、零成本、投稿前必做）。落稿："DirectLiNGAM was applied to the 239-gene focused-set expression matrix together with three derived score nodes (NetITH, proliferation, drug sensitivity) across 1,013 GDSC cell lines; the 15 directed edges connect nine nodes (six genes plus the three scores). Because NetITH is a deterministic function of the same expression matrix, edges incident to score nodes reflect construction-dependent association rather than LiNGAM-identifiable causal effects and are interpreted exploratorily only." 若脚本可低成本重跑，做去 3 表型节点敏感性并报告 AP-1 边集稳定性（P1）；不做方案 C（不重拟合删节点=伪造子图，Grok 正确）。

[异议]
- **DeepSeek / Kimi / Nemotron**：议题1 退路“保面板+加粗图注”低估视觉主张问题（脚注救不了已被正文撤回的图面数字）；三者均未指出 SI-N2 存在事实性描述错误，只按“缺 caveat”处理。
- **Mistral**：议题1 一律反对重画的理由被“先核验标量”门槛化解；但其抓到的 32 vs 33 癌种、235/239 基因两个未解释口径差是全场最有价值的第 5 风险点，应列为投稿前 P1 核验并加注。
- **Grok**：把议题3、4 全标 P0 稀释了“阻断级”定义（两者是纯文字修正，成本近零，标 P1 即可，行动不变）；“正文 0.126 标成待复核”不可操作——投稿稿件不能带待复核数字，正确做法是把核验设为投稿硬性前置（这一点我同意其方向）。其对“不能端点相除得比例 CI”及“45 选 1 未校正”的判断正确。
- **Kimi**：SI-N2 建议只追加 "auxiliary variables" 句，未修正原句的错误表述，需改写原句而非仅追加。
- **各席通病**：除 Grok/Mistral 外均未处理 GDSC 0.28 in-sample vs TCGA 外部队列的可比性限定（应在图注/正文一句带过）。

[修正] 无修改（本轮为本人首次作答，以上为对五席第 0 轮立场的合并裁决）。

[收敛] NO——剩余两处实质分叉：① Fig3H 不可复算时退路为 relabel 保柱还是撤柱（Mistral 倾向 C，其余可接受 relabel，未显式合流）；② SI-N16 主句归属 A vs B（DeepSeek/Grok 主 B，Kimi/Mistral/Nemotron 主 A）。我提出的合并措辞（artifact 定性入主句 + 匹配定义紧随为主估计）在内容上同时满足两派，若各席接受即可收敛；建议 leader 按上述决策树执行，并将“32 vs 33 癌种、235/239 基因来源核验 + 0.126 复现核验”列为投稿前 P1 硬性前置。
<<<END>>>

### cn-kimi Kimi（moonshotai/kimi-k2.7-code）  ·  131.6s, effort=max

<<<ANSWER>>>
[立场] 修正：以“可复现性核验优先、最小改动次之”为原则，EDFig4B 立即改标注；Fig3H 不直接选 A/B/C，而是先做廉价脚本/缓存核验，能复现则 B，不能则 C；SI-N16 选 A；SI-N2/EDFig1 选 A 并视脚本可及性做 B。
[理由]
1. Fig3H：正文 L64 的 0.126/0.173/33 型在 results/ 无逐癌缓存。重画 B 必须复现这些值；在未定位生成脚本/输出前直接重画，会放大可复现风险。建议先做廉价核验：grep 生成 L64 的脚本并检查是否输出 per-cancer R²。能复现则 B；不能则 C（去掉 TCGA 柱）优于 A，因为 A 仍让 0.007 柱在视觉上主张正文已否定的 ~40 倍坍缩。
2. EDFig4B：CSV 显示 CI 与 indirect effect（0.158）同尺度，82.2% 落在区间外，是标注单位错误。选 A：改注为 indirect effect 95% CI [0.10, 0.23]，保留 82.2% mediated。无需重做比例 bootstrap；比例 CI 因 direct effect 接近零而不稳定，可备审稿人追问。
3. SI-N16：与正文 L64 矛盾。选 A（原句后补限定）成本最低：说明 0.007 是表达层/定义不匹配量，匹配定义后见正文。B 虽更干净，但把 0.126/0.173 提升为 SI 主数字会要求底层逐癌表可及；在缓存缺失时 A 更稳妥。
4. SI-N2/EDFig1：SI 写算法用于 239-gene 表达矩阵，但 CSV 含 9 节点（6 基因 + 3 评分），属事实口径错误。必须选 A：更正输入描述，并披露 NetITH 是同源表达矩阵的确定性函数，进入 SEM 会产生循环/构造性关联，边仅作探索性解释。B（去评分节点敏感性）若脚本可低成本重跑则做，否则仅 A；C 不重拟合就删节点会伪造子图，不可接受。
5. 额外廉价核验：32 vs 33 癌种、235 vs 239 基因、45 vs 57 TF / 572 样本的口径差异需在图注/SI 一句话对齐。
[异议]
- GLM 断言“正文已报告 0.126/0.173/33 型，说明脚本存在”不可核验；缓存未命中时不能假设管线可一键复现，OLS “分钟级”也仅是推断。
- DeepSeek 以“2 小时”作为是否重画的阈值过于主观；应以能否定位并复现脚本/输出为准。
- Mistral 的 C 是可行 fallback，但不必完全排除 B；核验通过后 B 信息量更大。
- Nemotron 建议在 A 中“把匹配定义数字置前”仍保留 0.007 柱，视觉误导未根本消除。
- Grok 对 issue 3 的 B 更干净，但把未缓存数字写进 SI 主句前应先确认可复现；否则 A 更保守。
[修正] 无修改（首次发言）。
[收敛] NO
<<<END>>>

### intl-mistral Mistral Large 4（mistralai/mistral-large-4-0）  ·  153.4s, effort=max

<<<ANSWER>>>
[立场] 修正——同意四项都不能原样保留，但必须把“复现性核验”置于 Fig3H 决策最前：能复现 0.126 才重画匹配定义，不能复现则 0.126 不得入图且正文该数字本身需复算/降级；EDFig4B 是 P0 标注错误，SI-N16 与 SI-N2 是 P1 一致性/披露修正，并加一次全局口径审计。
[理由] 1) Fig3H：主图在方法学期刊中是主张（领域共识），现两柱 0.28 vs 0.007 正是正文 L64 称为定义不匹配 artifact 的对比，留在图面会被读作图-文矛盾；但 0.126/0.173/33 在 results/ 无缓存，是否可复现无法确认，因此先做廉价核验：定位脚本、重跑标量 0.126，不必先要 33 癌分布。能复现：重画为 GDSC in-sample 0.28 vs TCGA matched pan-cancer 0.126（n=11,069），33 癌点/中位 0.173 仅在有缓存时叠加；不能复现：不画 0.126，现面板标题/图注必须降级为“expression-level, definition-mismatched contrast, not the estimate used in text”，且正文 0.126 若不能由脚本复现属于 P0 复现性缺口。2) EDFig4B：CSV 证明 [0.1017, 0.2252] 与 indirect_ab=0.158 同尺度，点估计 0.8224 在区间外，CI 不含点估计是硬伤；最小充分修复是面板改为“82.2% mediated (point estimate); indirect effect 0.158, bootstrap 95% CI [0.10, 0.23]”，并说明比例 CI 未报因 total=0.192、c′=0.034 使比值不稳定；C 非必须，B/D 过度或丢信息；同时 82.2% 是 45 选 1 最大值，须标 selection-unadjusted，并与 57 TF × 50 药级分析区分。3) SI-N16：~40 倍句与正文 ~2 倍并存必被交叉阅读抓到；最小有效改写是改写主句而非只在句后补限定，明确 0.007/32 是表达层、定义不匹配、分母 32，0.126/0.173/33 是匹配定义、分母 33。4) EDFig1/SI-N2：CSV 为 9 节点（6 基因 + 3 评分）15 边，SI “239-gene matrix 得到 15 边”的口径不清；NetITH 是同一表达矩阵经固定 Laplacian 的确定性函数，纳入 SEM 会使 STAT3→NetITH / ATF3→NetITH 类边部分内建、非独立因果发现（我的推断，基于定义），必须披露；至少 A 加方法学说明，若脚本可低成本重跑则 B 去 3 评分节点检验 AP-1 基因-基因边是否保留，若不稳则“AP-1 主导”降级；C 不重拟合删节点会伪造子图。5) 第 5 风险：全局数字口径审计——45 vs 57 TF、n=572 vs 57×50、32 vs 33 癌种、GDSC in-sample vs TCGA 外部队列、边上 ρ 未定义、direct effect c′ 的检验/CI 缺失、0.126 缓存缺失——应一次核对，P1；其中缓存缺失若不可复现升 P0。
[异议] 对 glm：“分钟级/管线存在”是推断，事实包只说正文已表述 0.126，未证脚本存在，缓存缺失原因未知；不能把重画当默认可行。对 deepseek：议题 1 fallback A 仅加粗图注不足，若 0.126 不可复现，正文 L64 本身暴露，不只是图注风险；议题 4 若表述成“LiNGAM 不要求变量同类型所以表型节点合法”会误导，真正红旗是 NetITH 与自变量的函数依赖。对 grok：P0 否决现行 A 应条件化——若 0.126 可复现，现行 A 确为 P0；若不可复现，P0 落在正文数字可复现性而非仅图面；其“9 节点 vs 239-gene”事实口径质疑正确且重要。对 kimi/nemotron：重跑成本“通常较低/数小时”属推断，应先做 30–60 分钟脚本定位核验再承诺；nemotron 保留现面板的 fallback 也需同步处理正文 0.126 不可复现情形。共同遗漏：多数方未把 0.126/0.173 无缓存上升为正文级 P0，也未把 45/57/572、32/33、in-sample vs external 列为同等审计项。
[修正] 无修改（本席位首轮，无既有立场可改；本轮立场即上述修正版）。
[收敛] NO
<<<END>>>

### intl-xai Grok 4.7（x-ai/grok-4.7）  ·  168.9s, effort=max

<<<ANSWER>>>
[立场] 修正：同意(2)只改标注、(3)必须加限定，但反对在核验缓存与 DirectLiNGAM 实际输入集之前重画/重跑，也反对为“不报比例 CI”补一句事实包不支持的统计理由。
[理由] (1) 现图注已写明 0.007 是表达层、0.126/0.173 属正文估计，因此“图注缺失”不是 P0；真正的缺口是 results/ 无 0.126/0.173/33 型缓存，正文 L64 与任何重画都依赖同一未落盘数字。B 的成本不是已知的分钟级：事实包只证明仓库未命中缓存，不证明脚本仍在、可一键复现、且重跑不会漂移。C 不解决该缺口，只是删掉 TCGA 柱，图注/正文仍引用无缓存数字，并丢掉论文正在主张的比较。顺序应是：先定位产出该数字的脚本或中间表；复现成功再 B（P1）；复现失败则正文 L64 本身是 P0，不能用 A/C 掩盖。GDSC 0.28 与 TCGA 0.126 按事实包都是各自队列内 OLS 的 R²，不是跨队列迁移/out-of-sample 性能；图注不得改写成 transfer。32 与 33 型、235/239 基因的差异来源未知，英文句只能并列报告，不能解释成因。
(2) 最小充分修正是 A，且是 P0：面板把 0.8224 与 [0.1017, 0.2252] 并列，后者含 0.158、不含 0.8224，再写成 [10.2%, 22.5%] 是尺度加百分号的双重误导。图注已称该区间是 indirect effect，故不是缺分析，是面板标注错误。不必做 C。不得断言比例 CI 会极宽或无定义：事实包没有 total effect 或 c′ 的 SE/CI。比例不稳定的经典来源是分母 total effect 接近 0 或 bootstrap 穿 0，不是 c′=0.034；此处 c=0.192、c′=0.034，c′ 约为 total 的 18%，不能称为使比值无定义。可写的只有：“标注区间是 indirect effect 的 bootstrap CI，不是 prop_mediated 的 CI；比例尺度 CI 未估计。”
(3) 不改（候选 C）不成立：SI 独留 “~40-fold” 与正文 “定义不匹配 artifact、匹配后 ~2 倍” 直接冲突。A 是与“最小改动+如实披露”一致的充分修正（P1，一句）。B 更抗断章取义，但是措辞偏好，不是另一项科学事实。不要把这一句升为与(2)同级的 P0。
(4) 各方跳过了更硬的口径冲突：CSV 是 9 节点、15 边，图注/SI 却写 DirectLiNGAM 用于 239-gene 矩阵并“identified 15 directed edges”。事实包不能区分“输入就是 6 基因+3 评分”与“239+3 输入后经未报告的剪枝只剩 15 边”。这两种解释下，“AP-1 主导”含义相反：若输入已是 JUN/FOS/JUNB/FOSL1/ATF3/STAT3，该结论部分由变量选择造成，不是从 239 基因中发现的结构。因此 B 不能按“239 变量、小时级”直接开跑；先用脚本/输入矩阵做廉价核验。NetITH 由同一表达矩阵与固定网络计算，作为确定性函数进入 SEM，独立误差假设不成立，此句必须写入 SI（P1，纯披露）。评分变量本身可以进 SEM，但不得把“违反无隐混杂/无环”写成已证实。敏感性分析在输入集确认后值得做，且不应为避免新数字而降为可选项；在确认前预写 “retained the AP-1 edge set” 是编造结果。
[异议] DeepSeek：把 B 的决策阈值写成“<2 小时”不可核验；把 82.2% 与 “无一 TF>58%” 仍列为潜在矛盾，事实包已标明是不同分析。其分母不稳定的方向是对的，但“total effect 接近零”并未被 0.192 证明。建议 4 的英文句预写了敏感性结果。GLM：三处不严谨——“脚本存在、OLS 分钟级”超出事实包；“TCGA 是跨队列迁移”与“重算”不符；用 c′≈0 解释不报比例 CI，统计对象错了。把(1)定为 P0、并把未跑的敏感性写成 “retained the AP-1 edge set”，后者不可落稿。45/57/572 的口径缺口指出得对，但是缺口不是已证实的矛盾。Kimi：把 TCGA R² 称为 out-of-sample，事实包不支持；SI 增补句把派生评分直接说成违反无隐混杂和无环，假设类型张冠李戴。Mistral：C 被高估。缓存缺失提高的是“正文数字不可复现”的风险，不是“因此不要核验、改为删柱”的理由；用避免新数字来把(4)的敏感性降为 P2，是在保护现稿而非保护结论。32 vs 33、235 vs 239 的提醒成立，但这两项仍是待核验缺口，不是已解释的差异。Nemotron：把 SI 一句限定定为 P0，优先级膨胀；“NetITH 同源双重套用”方向对，但未先处理 9 节点 vs 239 基因这一更优先的输入口径问题，敏感性分析的对象因此未定义。无一方把“先核验输入变量集”列为(4)的前置步骤。
[修正] 无修改
[收敛] NO
<<<END>>>

### intl-nvidia Nemotron 3.5 Super（nvidia/nemotron-3.5-super-vl）  ·  45.1s, effort=max

<<<ANSWER>>
[立场] 修正：四项均须改动，但具体方案应以“最小改动+如实披露”为原则，且不可接受他方中若干未经核验的成本估计与优先级判断。
[理由]
1) Fig3H：现面板把定义不同的两柱并列，视觉上传递正文已否定的~40倍坍缩，必须改。方案B（匹配定义重画）是最干净的，但前提是廉价核验：定位生成0.126/0.173/33的原始脚本并确认可运行。若可运行，按B重画并披露GDSC为in-sample、TCGA为跨队列；若不可运行，采用A并显著加强图注，不可凭空放入未复核数字。方案C造成不必要的信息损失。他方对B成本的“分钟级/2小时内”估计在事实包中无依据，属不可核验断言。
2) EDFig4B：CI [0.10,0.23]与indirect_ab=0.158同尺度，而非比例尺度；82.2%落在区间外是明显统计谬误。方案A（改标注为indirect effect 95% CI，保留82.2%点估计）是最小充分修正，必须执行，优先级P0。方案C非必须，因比例CI在total effect较小时不稳定，且非最小改动。
3) SI-N16：保留原句并补一句匹配定义限定（方案A）即可消除与正文矛盾，属最小改动。方案B虽可接受但改动更大，非必须。方案C不可接受。
4) EDFig1/SI-N2：NetITH是同一239基因表达矩阵的确定性函数，与基因同入DirectLiNGAM SEM存在循环论证风险，必须在SI披露（方案A，P1）。若脚本可低成本重跑，去掉三个评分节点做敏感性分析并报告AP-1边集是否保留（方案B，P1而非P0，除非正文将AP-1边当作因果验证而非探索性方向）。方案C过度。
5) 第5风险：EDFig4图注“45 TFs”与正文“57 TF×50 drugs”、CSV n=572与57×50=2850不一致，以及32 vs 33癌种、235 vs 239基因的口径差异，需廉价核验并在图注/SI中一句话对齐。
[异议]
- DeepSeek：Fig3H方案B成本“<2小时”不可核验；SI-N16推荐B却给出A式英文改写，自相矛盾；EDFig1敏感性分析成本“小时级”未经证实。
- GLM：Fig3H方案B成本“分钟级”同样不可核验，且忽略了可能的批次/数据版本问题；未充分强调EDFig4B为P0而非P1。
- Kimi：将EDFig4B定为P1过低，CI不含点估计是审稿人可立即抓到的硬伤；遗漏了45/57/572口径不一致。
- Mistral：Fig3H推荐C会丢失TCGA对比信息且非必要；对方案B成本与复现风险估计过高；遗漏45/57/572。
- Grok：Fig3H若不可复现则将面板标注为“artifact”过于激进，会削弱已在正文报告的0.126；SI-N16方案B比A更侵入性，非最小改动；EDFig1敏感性分析定为P0过高，除非AP-1结论被表述为因果验证。
[修正] 无修改（本轮为独立首轮作答）。
[收敛] NO
<<<END>>>

## 第 2 轮 · 交叉质证

### cn-deepseek DeepSeek（deepseek/deepseek-v4-pro）  ·  114.7s, effort=max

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

### cn-glm GLM（z-ai/glm-5.3-prime）  ·  43.7s, effort=max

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

### cn-kimi Kimi（moonshotai/kimi-k2.7-code）  ·  121.6s, effort=max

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

### intl-mistral Mistral Large 4（mistralai/mistral-large-4-0）  ·  817.3s, effort=max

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

### intl-xai Grok 4.7（x-ai/grok-4.7）  ·  191.7s, effort=max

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

### intl-nvidia Nemotron 3.5 Super（nvidia/nemotron-3.5-super-vl）  ·  27.0s, effort=max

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

## 收敛情况

- 第 0 轮：DeepSeek:— | GLM:— | Kimi:— | Mistral Large 4:— | Grok 4.7:— | Nemotron 3.5 Super:—
- 第 1 轮：DeepSeek:NO | GLM:NO | Kimi:NO | Mistral Large 4:NO | Grok 4.7:NO | Nemotron 3.5 Super:NO
- 第 2 轮：DeepSeek:NO | GLM:YES | Kimi:NO | Mistral Large 4:NO | Grok 4.7:NO | Nemotron 3.5 Super:NO

## 成本

```json
{
  "total_cost_usd": 0.627566,
  "total_tokens": 310613,
  "by_member": {
    "cn-deepseek": {
      "calls": 5,
      "tokens": 63593,
      "cost": 0.072144154036
    },
    "cn-glm": {
      "calls": 3,
      "tokens": 38651,
      "cost": 0.122705376
    },
    "cn-kimi": {
      "calls": 3,
      "tokens": 38407,
      "cost": 0.06838705
    },
    "intl-mistral": {
      "calls": 3,
      "tokens": 42808,
      "cost": 0.05065606
    },
    "intl-xai": {
      "calls": 3,
      "tokens": 68782,
      "cost": 0.295536
    },
    "intl-nvidia": {
      "calls": 3,
      "tokens": 58372,
      "cost": 0.0181374
    }
  }
}
```
