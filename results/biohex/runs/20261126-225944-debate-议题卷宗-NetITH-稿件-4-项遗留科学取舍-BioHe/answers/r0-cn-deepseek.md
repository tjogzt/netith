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