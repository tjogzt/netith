# 裁决报告：NetITH 稿件标题（主 agent 撰写）

日期：2026-11-30。两次讨论：第一次（debate，2 轮，六席全到，未收敛）否决了原 A/B/C；第二次（debate，1 轮，六席全到）在更新事实后重选。

## 共识（六席一致）
- "readout-specific / IC50-only" 类标题不再成立：CTRPv2 的面积型读出 AAC 原始中位 ρ=+0.133（322/544 FDR<0.05）。
- 跨面板最一致的事实是谱系依赖：四种读出谱系调整后中位 |ρ|≤0.06，FDR<0.05 的药物 ≤4。
- 审计清单在标题中须带 "provisional"。保留 "NetITH" 名称（五席；Grok 第一次主张去掉，第二次保留）。

## 分歧
- DeepSeek、Nemotron 选 T4（"Lineage, not regulatory-network state, explains most…"）；GLM 选 T4 改写（"Lineage-dependent, proliferation-independent…"）。
- Kimi、Mistral 给出几乎相同的改写（"lineage-dominant/-dependent, readout- and panel-dependent/-variable"）。
- Grok 给出更长的保守表述（"attenuated after lineage adjustment and not uniform across readouts and panels"）。

## 裁决
采用 Mistral 版（Kimi 版同义）：

> **NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list**

理由：
1. T4 的 "not regulatory-network state" 是排他性因果表述，证据不支持：谱系调整去掉了大部分关联，但谱系本身就决定调控网络状态，二者不是对立解释；度保持零模型下策展拓扑仍有增量（0.232 对 0.140）。
2. GLM 版把 "proliferation-independent" 放进标题，而该结论只基于 399 个有实测倍增时间的细胞系，分量不够进标题。
3. Grok 版准确但过长（超过 25 词）。
4. Mistral/Kimi 版把三件已核实的事按证据强度排序：谱系依赖（四读出一致）在前，读出与面板差异在后。

配套摘要首句（主 agent 起草，数字均来自 code/R/19 的输出）：

> The von Neumann entropy of a sample-specific transcription-factor network (NetITH) tracks drug resistance in two pharmacogenomic panels (median Spearman ρ=0.23 for GDSC and 0.19 for CTRPv2 ln(IC50)), but most of the association lies between lineages (median partial ρ≤0.06 after lineage adjustment) and it is not seen for GDSC AUC or in PRISM.

## 保留的少数意见
- DeepSeek/Nemotron：T4 更有冲击力。若目标刊编辑偏好结论式标题，可改回，但需把 "not regulatory-network state" 换成不排他的说法。
- Grok：标题里不要出现任何可被读成"读出决定一切"的词。已通过把 lineage 放在首位来回应。

## 最可能被审稿人攻击的点（各席提出，未解决）
- "谱系调整"用的是癌型哑变量；若谱系内部仍有亚型结构，残余关联的解释不唯一。
- GDSC-AUC 与 CTRP-AAC 为什么不一致，目前没有解释。
