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