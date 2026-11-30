# 议题（第二次）：NetITH 稿件标题与摘要首句——事实基础已更新

上一次讨论中六方都否决了原 A/B/C 候选，并提出了改写版。此后裁决者用真实数据新跑了三项分析，其中一项改变了"读出特异（IC50-only）"这一事实前提。请基于**更新后的事实**在下面的短名单中选定一个，或提出改写（须说明更好在哪）。

## 新结果（裁决者用真实数据计算，脚本 code/R/19、21、22）
同一批 GDSC 表达算出的 NetITH 值，按细胞系身份带入三个药敏面板，逐药 Spearman，BH-FDR；"谱系调整"= 对秩做谱系哑变量残差化后的偏相关。符号统一为正=耐药方向。

| 面板 / 读出 | 细胞系 | 药物数 | 原始中位 ρ | 正向比例 | FDR<0.05 | 谱系调整后中位 ρ | 调整后 FDR<0.05 |
|---|---|---|---|---|---|---|---|
| GDSC2 ln(IC50) | 918 | 286 | +0.231 | 100% | 274 | +0.051 | 4 |
| GDSC2 AUC | 918 | 286 | +0.019 | 55% | 185（方向正负混杂） | −0.015 | 0 |
| CTRPv2 ln(IC50) | 573 | 497 | +0.194 | 95% | 357 | +0.061 | 1 |
| CTRPv2 AAC（面积型） | 573 | 544 | +0.133 | 87% | 322 | +0.043 | 1 |
| PRISM log2 AUC | 486 | 1,482 | +0.002 | 51% | 0 | 未算 | — |

要点：
1. 原始关联在独立面板 CTRPv2 中**复现**，而且在 CTRP 的面积型读出（AAC）上也存在。因此"只在 IC50 上有、换 AUC 就消失"不再是普遍事实：GDSC-AUC 与 PRISM 为零，CTRP-AAC 不为零。
2. 四种读出在谱系调整后**全部**塌到中位 |ρ|≤0.06、FDR<0.05 的药物 ≤4 个。跨面板最一致的事实是**谱系依赖**，其次才是读出/面板依赖。
3. 实测倍增时间（CCLE 注释，399 个细胞系）：NetITH 与倍增时间 ρ=0.045（p=0.37）；逐药偏掉倍增时间后 ln(IC50) 中位 ρ 0.185→0.181。**增殖速率不能解释该关联**。
4. TCGA 生存荟萃改用每 SD 连续编码、无惩罚 Cox、REML+Hartung–Knapp（20 个 ≥50 事件的癌型，7,822 患者，2,742 事件）：HR=0.953 [0.896–1.013]，p=0.118，I²=56.5%。此前稿件中"连续编码 I²=0%"来自带惩罚项的 Cox，不成立。

其余事实不变：度保持零模型均值 0.140（经验 p=0.002）、同基因集 MAD 基线 0.274 高于 NetITH、ΔR²=0.0019、两个新辅助队列无关联、GDSC 训练系数到 GSE25066 ρ=−0.06、审计清单规则为 provisional 且已在六描述子普查上运行、结论定位为描述子而非生物标志物、bulk NetITH 不度量瘤内异质性。

## 短名单
- **T1**（上次 DeepSeek，调整语序）：NetITH: a transcription-factor network entropy with lineage- and readout-dependent drug associations, and a provisional four-test audit list
- **T2**（上次 Grok）：Transcription-factor network entropy with readout-fragile, lineage-fragile drug-response associations and a provisional four-test audit
- **T3**（上次 Kimi）：NetITH: a transcription-factor network entropy with readout-specific drug associations and a provisional four-test audit list
- **T4**（新）：Lineage, not regulatory-network state, explains most drug associations of a transcription-factor network entropy: NetITH and a provisional four-test audit list

## 要求
1. 选定标题（英文），并判断 T3 以及上次的 "IC50-only" 类标题在新事实下是否还站得住。
2. 给出配套摘要首句（英文，只用上表和上述已核对数字，不用 vanishes/absent/collapses 之类绝对化动词）。
3. 指出该标题最可能被审稿人攻击的一点。
不得编造材料以外的数值或文献。
