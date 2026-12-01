<<<ANSWER>>>
[共识]
1. **议题2（EDFig4B）必须立即修正，方案A为最小充分修正，P0。** 面板现有标注将indirect effect的bootstrap CI误标为百分比尺度且与比例点估计并列，构成统计标注错误。修正方式：面板改为“PAX5 / 82.2% mediated (point estimate); indirect effect 0.158, bootstrap 95% CI [0.10, 0.23]”，并注明“strongest of 45 TFs, selection-unadjusted”，同时与正文57×50药级中介分析区分。Grok额外强调面板上的百分号必须去除，该点无反对，视为A方案的自然延伸。
2. **议题4（EDFig1/SI-N2）的事实描述必须修正。** SI-N2现句“applied to the 239-gene CollecTRI focused-set expression matrix … identified 15 directed edges”与CSV中9节点（6基因+3评分）的事实直接冲突，属于口径错误，不能仅靠追加caveat解决。必须改写该句以反映真实输入变量集，并披露NetITH作为同源表达矩阵的确定性函数进入SEM所带来的构造性关联风险。
3. **议题1（Fig3H）不能维持现面板（方案A）不变。** 现面板0.28 vs 0.007的视觉对比正是正文L64已定性为“定义不匹配artifact”的主张，图-文矛盾必须解决。所有席位同意必须先进行廉价核验：定位生成正文0.126/0.173/33的脚本或中间文件，复现标量。核验结果将决定后续具体方案。
4. **议题3（SI-N16）不能保留原句不加限定（方案C）。** 原句“~40-fold”与正文“~2-fold（匹配定义）”并存会被交叉阅读抓到矛盾，必须修改以消除冲突，至少补加限定句（方案A）。
5. **需进行一次全局口径审计（P1）。** 32 vs 33癌种、235 vs 239基因、45 vs 57 TF、n=572 vs 57×50、GDSC in-sample vs TCGA外部队列、边上ρ的统计定义等口径差异，需统一核验并在图注/SI中一句话对齐。

[多数意见]
1. **议题1：若0.126可复现，则重画为匹配定义（方案B）。** 多数席位（DeepSeek、GLM、Kimi、Mistral、Nemotron、Grok）支持在核验通过后，将Fig3H重画为GDSC in-sample 0.28 vs TCGA pan-cancer 0.126，并可叠加33癌种分布/中位0.173，图注明确两柱均为各自队列内OLS的R²，不得表述为跨队列迁移。
2. **议题3：采用“合并措辞”将artifact定性写入主句。** 多数席位（GLM、Kimi、Mistral、Grok）倾向于不仅补限定句，而是将0.007明确为definition-mismatched artifact，并紧随匹配定义估计，例如：“Under the expression-level, definition-mismatched JUN definition, JUN-only R² falls from 0.28 in GDSC to a median of 0.007 across 32 TCGA cancer types; this ~40-fold contrast is a definitional artifact. Under matched definitions (fixed 239-gene network, JUN edge contribution), TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types), i.e. ~2-fold attenuation (main text).” DeepSeek与Nemotron认为A已足够，但未强烈反对合并措辞，可视为措辞偏好差异。
3. **议题4：敏感性分析（去评分节点重跑DirectLiNGAM）为P1，条件化执行。** 多数同意若脚本可低成本重跑则做，否则仅做披露和点计。Grok进一步建议投稿前至少点计15边中基因-基因边与评分相关边的数量，以量化“dominated by AP-1”的程度，该低成本核验无反对。
4. **议题1不可复现时的fallback：撤TCGA柱（方案C）或降级重标注。** 多数席位认为若0.126不可复现，现0.007柱不得保留为可比对照。Kimi、Grok明确主张撤柱（C），GLM、Nemotron倾向降级重标注（relabel）以保留信息但标明“definition-mismatched contrast, not the estimate used in text”。Mistral认为二者均可，由核验结果裁决。无单一方案获绝对多数。

[少数意见]
1. **议题1 fallback的“relabel保柱”方案（GLM、Nemotron）。** 该方案认为直接撤柱可能引发“为何隐藏TCGA结果”的选择性展示质疑，而通过重标注柱标题为“definition-mismatched”并配合图注说明，既能保留数据点又不误导。但反对者（Grok、Kimi）指出，审稿人引用的是柱的视觉对比而非标题，只要0.007柱仍在图上，~40倍的视觉主张就依然存在，图注无法完全消除误导。该异议值得Leader权衡信息保留与视觉误导风险。
2. **议题3的“仅补限定句”方案（DeepSeek、Nemotron）。** 该方案认为原句保留，仅在句后补一句匹配定义估计即可消除矛盾，成本最低且不改变SI叙事主线。但多数意见认为原句主句仍将~40倍呈现为发现，补限定句力度不足，合并措辞更彻底。该分歧本质是措辞偏好，不影响科学内容。
3. **议题4的“仅披露、不做敏感性分析”立场（部分席位早期意见，已被修正）。** 初始有个别席位认为仅追加方法学披露即可，但经过论后多数已升级为条件化敏感性分析或至少点计边类型。现无席位坚持完全不做的立场，但若脚本不可运行，则“仅披露”仍是可接受的退路。

[未解决问题]
1. **0.126/0.173/33的可复现性未核验。** 仓库results/未命中缓存，无法确认生成正文L64数字的脚本是否存在、能否一键复现。这是议题1和议题3所有后续决策的前置条件，目前属于证据不足状态。
2. **DirectLiNGAM的实际输入变量集未确认。** 事实包无法区分输入是“239基因+3评分”还是“仅6基因+3评分”，这直接影响“AP-1主导”结论的解读和SI-N2的改写措辞。需核验原始分析脚本或输入矩阵。
3. **议题1不可复现时的fallback未收敛。** 撤柱（C）与降级重标注（relabel）各有支持者，未形成一致。该决策需Leader根据对审稿人行为的预判裁定。
4. **议题4的敏感性分析是否必须重跑DirectLiNGAM。** 若脚本不可运行或成本过高，是否接受仅点计边类型+披露作为充分修正？团队未明确阈值。
5. **全局口径审计的具体责任分配。** 虽一致同意需做，但未指定执行者和时限。

[建议方案]
1. **立即执行廉价核验（投稿前阻断项）：**
   - 由熟悉代码的成员定位生成正文L64 0.126/0.173/33的脚本或中间表，复现标量。同时确认DirectLiNGAM输入矩阵的维度（变量列表）。
   - 核验32/33癌种、235/239基因、45/57 TF等口径差异的来源，记录于共享文档。
   - 预计工作量：脚本定位与运行（若存在）约30–60分钟；口径核对约30分钟。若脚本缺失或无法运行，则标记为P0复现性危机，需决定是否重算或撤回相关数字。

2. **根据核验结果，分轨执行：**
   - **议题2（EDFig4B）：无论核验结果如何，立即执行。** 面板文字改为：“PAX5, strongest of 45 TFs (selection-unadjusted point estimate): 82.2% mediated (indirect 0.158 / total 0.192). The bootstrap 95% CI [0.10, 0.23] is for the indirect effect, not the proportion; distinct from the 57 TF × 50 drug screen.” 去除面板上的百分号。
   - **议题1（Fig3H）：**
     - 若0.126可复现：重画为方案B。GDSC柱保留0.28（in-sample），TCGA柱改为0.126（pan-cancer, n=11,069），图注写明“TCGA R² is the in-cohort OLS R² of NetITH on JUN edge contribution, not a cross-cohort transfer.” 若逐癌值也复现，可叠加33癌种分布或标注中位0.173。
     - 若不可复现：正文L64的0.126本身成为P0缺口，必须在投稿前解决（重算并核验，或撤回该数字并修改正文）。图面fallback建议采用**撤TCGA柱（方案C）**，因多数意见认为保留0.007柱的视觉误导风险大于信息损失，且正文已否定该对比。同时在图注说明：“The TCGA expression-level contrast (median R²=0.007) is not shown because it reflects a definition-mismatched artifact; the matched-definition estimate is reported in the text (if verified).”
   - **议题3（SI-N16）：**
     - 若0.126可复现：采用合并措辞（见多数意见2），将artifact定性写入主句。
     - 若不可复现：删除原~40倍断言，改为：“JUN-only R² differs substantially depending on the JUN definition: under the expression-level definition used in earlier analyses, TCGA median R² was 0.007 across 32 cancer types, but this contrast is largely a definitional artifact (main text).” 不引用未核验的0.126。
   - **议题4（EDFig1/SI-N2）：**
     - 立即修正SI-N2事实描述，改为：“DirectLiNGAM was applied to the 239-gene CollecTRI focused-set expression matrix together with three score nodes (NetITH, Proliferation, DrugSensitivity), yielding 15 directed edges among 9 nodes (6 genes + 3 scores).” 并追加：“Edges incident to NetITH are construction-dependent because NetITH is a deterministic function of the same expression matrix; all edges should be interpreted as exploratory directional associations under the stated LiNGAM violations.”
     - 核验输入变量集后，若为239+3，则保留“dominated by AP-1 family”但需点计基因-基因边数量以支撑；若为6+3，则需修改为“among the six AP-1-related genes analyzed”。
     - 点计15边中基因-基因边与评分相关边的数量（直接从ext_d1_causal_discovery.csv可得），据此调整“dominated”的表述强度。
     - 敏感性分析（去评分节点重跑）作为P1：若脚本可运行且成本低（<2小时），则执行并报告AP-1边集是否保留；若不可运行，则仅做上述披露和点计，并在SI中注明“sensitivity analysis not performed due to script unavailability”。
   - **全局口径审计：** 在核验后，于图注或SI-N16/N2末尾添加一句对齐说明，例如：“Note: 32 vs 33 cancer types reflect different inclusion criteria (see Methods); 235/239 genes reflect the subset with available expression; 45 TFs in ED Fig. 4 vs 57 TFs in the drug screen reflect different filtering steps (see respective sections).”

3. **优先级排序：**
   - **P0（投稿阻断）：** 议题2修正；议题1的0.126核验及后续图面/正文修正；议题4的SI-N2事实错误修正。
   - **P1（应做，投稿前完成）：** 议题3措辞修正；议题4的点计与敏感性分析（若可行）；全局口径审计；议题1的分布图叠加（若可复现）。
   - **P2（可选，可投稿后处理）：** 议题4的比例bootstrap（若审稿人要求）；议题1的33癌种完整分布图（若复现但时间不足，可先以文字给出中位）。

4. **额外风险点：** Grok指出“~2倍衰减”的表述需明确TCGA R²是in-sample还是转移R²，避免暗示模型迁移能力。建议在正文L64和图注中统一使用“in-cohort R²”或“within-TCGA R²”，除非有跨队列预测证据。
<<<END>>