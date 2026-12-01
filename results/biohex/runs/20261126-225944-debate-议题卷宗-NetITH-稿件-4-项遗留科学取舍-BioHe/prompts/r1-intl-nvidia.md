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




# 上一轮各方立场

### cn-deepseek DeepSeek (deepseek/deepseek-v4-pro)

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

### cn-glm GLM (z-ai/glm-5.3-prime)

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

### cn-kimi Kimi (moonshotai/kimi-k2.7-code)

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

### intl-mistral Mistral Large 4 (mistralai/mistral-large-4-0)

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

### intl-xai Grok 4.7 (x-ai/grok-4.7)

<<<ANSWER>>>
[结论] 不能按“图注已披露就保留”投稿：否决现行 Fig3H-A、SI-N16 的 ~40 倍主句、以及 SI-N2 把 15 条边写成 239 基因纯表达结果；EDFig4B 是标注尺度错误而非分析算错，改注即可，不必先重做比例 bootstrap。
[理由] 1) Fig3H：审稿人读的是柱，不是脚注。0.28 对 0.007（约 40 倍）正是正文 L64 已撤回的“定义不匹配 artifact”；图注再指向 0.126/0.173 仍构成图–文内部矛盾。领域常识：方法刊把主视觉当作主张。0.126 与 0.173 在 results/ 无逐癌缓存，故不能把“重画含 33 癌种分布”当成已具备的数据产品；但两标量对照只依赖正文已写数字，分布不是纠错所必需。2) EDFig4B：点估计自洽——0.158/0.192≈0.823，且 0.158+0.034=0.192；区间 [0.1017, 0.2252] 覆盖 indirect effect、不覆盖 0.822。面板把该区间写成 [10.2%, 22.5%] 并贴在 82.2% 旁，是单位错误，CI 不含表观点估计会直接被抓。删 CI（方案 B）是掩盖；删面板（D）过度。正式比例 CI 未估计，不能把区间除以 0.192 当成比例 CI（该换算只是推断，且会 >1）。3) SI-N16：首句 “collapses … ~40-fold” 与 L64 矛盾；句后补限定（方案 A）仍让被撤回的数字当主句；不改（C）不可接受。32 型对 33 型、0.007 对 0.126 必须显式分成两个量。4) EDFig1/SI-N2：CSV 为 9 节点、15 条边，且含 Proliferation→JUN、STAT3→NetITH、JUN→DrugSensitivity、ATF3→NetITH、NetITH→DrugSensitivity；SI 却写算法用于 239 基因表达矩阵并得到这 15 条边。这是事实口径错误，不是少一句 caveat。NetITH 按定义是 239 基因网络 Laplacian 的 von Neumann 熵，属表达的确定性函数；将其与基因放进 DirectLiNGAM SEM，边不能按“无隐混淆的线性非高斯 SEM”解释（我的推断；他们已承认混合组织在原则上违反假设）。未做去评分重跑前，“AP-1 主导”只是含评分节点联合拟合里的例子，不是基因–基因边稳定。方案 C（不重拟合就删节点）会伪造子图。拟合变量集究竟是 242 个再过滤、还是预先 9 个，卷宗无法确认。
[风险与不确定] 0.126/中位 0.173/33 型没有逐癌缓存，正文数字本身不可从 results/ 复核；把它们画进图或写进更多句子会放大既有可复现缺口，但留着 SI 的 40 倍并不会减小该缺口。GDSC 的 0.28 是 in-sample，TCGA 是外部队列，匹配定义后残余约 2 倍不一定是生物学衰减。泛癌 0.126 低于癌种中位 0.173 可被大样本低 R² 癌种拉动解释，但是推断，卷宗无逐癌 n 与 R²。PAX5 的 82.2% 是 45 个 TF 中的最大值，未做选择校正，且与药级中介“无一 TF>58%、中位 0.18”不是同一分析。ρ 贴在有向边上，卷宗未定义是 Pearson 还是结构系数。DirectLiNGAM 原调用是否可一键复现，卷宗未证实。
[建议] 1) 【P0·否决现行 A】先做廉价核验：定位生成 L64 的脚本，只确认能否复现标量 0.126（不必先做 33 癌种分布）。能复现则 Fig3H 改为两柱：GDSC in-sample 0.28 vs matched TCGA 0.126，0.007 不作为结果柱；分布/中位 0.173 为 P2。不能复现则不要新画 0.126：面板标题必须改成 artifact，而不是“TCGA 表现”。可用：“Mismatched-definition contrast, not the estimate used in the text: expression-level JUN-only R² is 0.28 (GDSC, in-sample) versus a median 0.007 across 32 TCGA types; the matched-definition estimate is reported in the main text.” 2) 【P0·方案 A，C 非阻断】面板改为 indirect-effect 区间并去掉百分号；82.2% 降为未校正的最大值点估计。若仍把 82.2% 作主数字，比例 bootstrap 升为 P1，否则 P2。落稿：“PAX5 was the strongest of 45 TFs (selection-unadjusted), with 82.2% of the total effect mediated at the point estimate (indirect 0.158, total 0.192); the interval shown is the bootstrap 95% CI for the indirect effect, [0.10, 0.23], not for that proportion. This is distinct from the drug-level screen (57 TFs × 50 drugs; none above 58%, median 0.18).” 3) 【P0·方案 B，不要只加限定从句】SI-N16 主句改为匹配定义；0.007 仅作非可比历史对照，并写明 32 与 33 不是同一分母。落稿：“The drop from 0.28 to a median 0.007 across 32 TCGA types is an expression-level, definition-mismatched contrast, not the matched estimate. With a fixed 239-gene network and JUN edge-contribution, TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 types), about 2-fold below the in-sample GDSC R² (main text).” 同步把逐癌表存档；存档失败则正文 0.126 也要标成待复核，而不是只改 SI。4) 【P0 改正输入描述；P1 做去评分重跑；否决不重拟合的方案 C】若保留 “dominated by the AP-1 family” 作为结果句，去 3 个评分节点重跑升为 P0。重跑前可用：“The 15 directed edges are those displayed among 9 nodes (six genes plus NetITH, proliferation, and drug sensitivity), not an expression-only run on the 239-gene matrix; NetITH is a deterministic function of that expression, so edges incident to it are not LiNGAM causal effects. AP-1 gene–gene directions come from this joint exploratory fit and are not evidence of stability after the score nodes are removed.” 第 5 点：把“in-sample GDSC 对外部 TCGA”和“45 选 1 的 82.2% 对药级无一>58%”写进上述两句，避免审稿人当成未披露的第 5 处矛盾。
<<<END>>>

# 你的任务

你是 **Nemotron 3.5 Super（nvidia/nemotron-3.5-super-vl）**，负责：数据分析 / 长上下文。
请逐条阅读其他方的立场：

1. 明确指出他方论证中的错误、遗漏、不严谨或不可核验之处；没有则写“无异议”。
2. 明确你是否修改自己的立场，以及修改了什么。
3. 不要重复任务背景，不要客套。
4. 只有在你认为**所有实际到场的成员**已就核心分歧达成一致时，才写 `[收敛] YES`；
   有实质未解决分歧时写 `[收敛] NO`。

严格按以下结构输出：

<<<ANSWER>>>
[立场] 支持 / 反对 / 修正（选一个，后接一句话结论）
[理由] 你的核心论据
[异议] 对其他方的具体质疑；无则写“无异议”
[修正] 你相对上一轮修改了什么；无则写“无修改”
[收敛] YES / NO
<<<END>>>
