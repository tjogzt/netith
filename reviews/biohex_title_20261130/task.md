# 议题：NetITH 稿件的标题与摘要首句

请在下面三个候选中选定一个标题（可提出改写版本，但须说明比三者好在哪里），并给出与之配套的摘要首句。答案不唯一，请独立判断。

## 候选
- **A**：A network-entropy score that passes construct controls but not readout or transfer checks: NetITH and a four-test audit list
  摘要首句：A transcription-factor network entropy tracks higher ln(IC50) for all 286 GDSC compounds, yet the association vanishes when the same cell lines are scored by AUC.
- **B**：Readout-specific drug associations of a transcription-factor network entropy, with a four-test audit list for network-state scores
  摘要首句：Sample-level network descriptors are easy to build and hard to validate; we take one through a full audit.
- **C（现标题）**：NetITH: a characterized spectral-entropy descriptor of transcription-factor networks, with a four-test audit list for network-state scores
  摘要首句保持现状。

## 稿件事实（已核对，可直接引用；除此之外不得编造数值或文献）
- NetITH = CollecTRI 有符号 TF→target 图（239 聚焦基因）上样本特异拉普拉斯矩阵的 von Neumann 熵；边权 w·|z(TF)|·|z(target)|。
- GDSC：与 ln(IC50) 的 Spearman ρ 在 286/286 药物为正（中位 0.232，276 个 FDR<0.05；药物间高度相关，约 19 个有效独立检验）。同一批细胞系换成 AUC 读出后中位 ρ=0.022。PRISM 面板（log2 AUC 读出，488 个匹配细胞系，沿用同一批 NetITH 值）中位 ρ=0.002，0/1,482 FDR<0.05。谱系内秩残差化后中位偏 ρ=0.052，仅 5/286 仍 FDR<0.05。ΔR²=0.0019。
- 构造对照：度保持零模型（1,000 次）均值 0.140，经验 p=0.002；符号置换零模型均值 0.006；同基因集 MAD 基线 0.274（高于 NetITH）；纯度 |ρ|≤0.093。
- 组织队列：TCGA 26 癌型荟萃 RE HR=0.827，p=0.121，I²=60%；两个新辅助队列固定网络下无关联（合并 OR=0.96，p=0.67）；IMvigor210 多变量无关联。
- 迁移：GDSC 训练的 TF 系数到 GSE25066 ρ=−0.06；JUN-only R² 0.28→0.126。
- 单细胞患者级信号 d=0.62（p=0.017），调整每患者细胞数后 OR 1.68→1.26（p=0.58）。空间梯度经空间块置换后不显著。
- 审计清单：四项检验（拓扑+符号零模型、标量基线、混杂、外部系统迁移），已在六个描述子的普查和七成员对照面板上运行；作者自己声明规则为 provisional，面板阳性臂只有 2 个。
- 结论定位：描述子而非生物标志物；不推荐临床采纳。
- 目标期刊梯队：Patterns（首选）→ Genome Biology；Nature Computational Science 仅作 presubmission 试探。

## 评判标准
1. 标题是否如实反映最硬的证据，不夸大也不自贬到让编辑认为"没有结果"。
2. 对 Patterns / Genome Biology 编辑与审稿人的吸引力和可检索性（关键词）。
3. 标题中是否保留名称 "NetITH"（注意：ITH 意为瘤内异质性，而 bulk 量并不度量瘤内异质性，肿瘤与正常样本无差别）。
4. "audit list" 在标题中的位置与分量是否与其证据强度相称（规则仍是 provisional）。
5. 长度：期刊通常希望标题不超过约 15–20 个英文单词。

## 输出
给出：选定标题（英文）、配套摘要首句（英文）、三条以内的理由、你认为最大的风险。
