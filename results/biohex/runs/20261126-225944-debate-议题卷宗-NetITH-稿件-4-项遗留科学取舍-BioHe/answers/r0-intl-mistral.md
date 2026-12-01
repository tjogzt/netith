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