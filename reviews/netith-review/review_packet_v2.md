# NetITH Review Packet v2(修复后终态,2026-08-23)

**标题(已改)**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
**作者**: Tao Zhu(Tongji Hospital);目标期刊:Nature Computational Science(Article,投稿前 enquiry 阶段)

## 终态关键数字(经 4-agent 评审 + R1-R3 重算修复后,全部可复现)
- **定义**: NetITH = 非归一化 Laplacian L=D−A 的 vN 熵;边权重 w·|z(TF)|·|z(target)|(w∈{−1,+1} 带符号 CollecTRI 权重;负特征值 clip 为 0 + trace 归一化);239 聚焦基因(64 TF + 175 target);z 为参考队列内标准化 clip [−3,3]
- **GDSC 药物**(1,013 系/286 药): median ρ=0.232、286/286 正向、**276 BH-FDR**(已修 Bonferroni 误标);**测定特异**:PRISM 独立筛选 1,482 药 median ρ=0.002、0 FDR;focused-MAD 标量基线 median ρ=0.274 > NetITH(网络贡献=方向一致性 286/286 vs 270/286,非强度)
- **TCGA 生存**(11,069 样本/26 癌种 meta): RE HR=0.827 [0.651–1.051] p=0.121 I²=60%;治疗分层交互 p=0.54;列线图无独立预后价值
- **GSE25066 新辅助**(306 例): 固定 239 基因/567 边构造 **OR=0.855 [0.64–1.14] p=0.29**(与 GDSC 耐药同向);此前"方向反转" OR=1.27 系 top-300/62 边构造伪影(已证伪)
- **JUN 跨平台**: 固定构造+匹配定义 R²=0.28→**0.126**(pan-cancer)/0.173(癌种中位),方向一致;原 0.007 是定义+构造双重错配
- **构造有效性**: degree-preserving null(0.232 vs 0.130,z=3.45)、CRISPR 109/18,435、表达分层 max|Δ|=0.23、GRN 消融 <±1%、62 收敛基因(11 免疫/B 细胞)、EMT ρ=0.03/mRNAsi −0.14/DTP p=0.96
- **NER 假说**: DrugComb 6/11 permissive、1/11 strict、置换 p=0.75(无富集);93% 预测为新
- **单细胞/空间**: 31,777 细胞;患者结局 d=0.69 p=0.017(exploratory);Visium ρ=+0.152 vs Xenium 反转(单切片)
- **四步报告协议**(形式化): Test1 拓扑 vs null ✓ / Test2 标量基线 △(强度相当,方向一致性胜) / Test3 混杂 ✓ / Test4 固定网络转移 ✗(PRISM null、JUN 部分衰减)

## 评审后已完成
R1(带符号 w 决策+对比表)、R2(固定构造重算)、A 批次 12 项实锤修复、R3(PRISM 入主文、EDFig7 重排、协议形式化、声明补齐)、标题修改;17 图 R/ggplot2 全达标;23 项一致性检查全过;文档 22/21/3 页 0 缺字

## 待四方团队评审的维度
1. 主题/选题价值(负结果叙事在 NCS 的适配性)
2. 方法(带符号 w 构造、四步协议的方法学贡献)
3. 学术价值与新颖性(与 Teschendorff SR/SCENT/TF-activity 的区分度)
4. 进度/投稿就绪度
5. 结果与结论的一致性(声称边界)
6. 叙事主线(六节 Results + Discussion 结构)
7. 缺陷与需深入研究/扩展的方向
8. 期刊推荐(IF/APC)
