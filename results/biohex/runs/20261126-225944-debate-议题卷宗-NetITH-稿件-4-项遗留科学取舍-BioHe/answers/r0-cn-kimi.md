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