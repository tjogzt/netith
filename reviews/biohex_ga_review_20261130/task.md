# 评审任务：NetITH 论文的 Graphical Abstract（投稿 Cell Press《Patterns》用）

## 背景

NetITH 论文即将投《Patterns》（Cell Press 数据科学期刊）。Graphical abstract 是
必需组件：一张高分辨率单图（4800×2700 px, 300 dpi），要求读者一眼看懂论文核心。
文稿核心信息（已核实数字，见下方图面内容）：

- NetITH = 样本特异性 TF–target 网络的符号拉普拉斯特征值谱的 von Neumann 熵（bits）。
- 主要发现：与药敏的关联在 GDSC/CTRPv2 多个读出上复现，但谱系（lineage）调整后
  中位 ρ 从 ~0.2 塌缩到 <0.06；PRISM 上完全为 0；倍增时间、肿瘤纯度、生存荟萃
  均不相关 → 结论是"谱系依赖"而非细胞状态信号。
- 产品：一个四检验审计清单（four-test audit list），NetITH 的表现是
  PASS / not superior / PASS / FAIL。

## 图的当前设计（三栏网格，已迭代到第 4 版）

- 16×9 in 画布，三栏等宽（各 4.733 in）等间距（0.45 in），浅灰分隔线，
  共享内容带 y∈[约1.0, 7.6]。配色：钢蓝 (#3b6ea5) 主色 + 琥珀 (#d9943b) 强调，
  与正文图一致。
- **左栏 "The score"**：构造流水线从上到下——CollecTRI 先验小网络图标
  （2 个 TF 方块 + 3 个靶基因圆点，+/− 边）→ "per-sample weighted graph
  A = w·|z_TF|·|z_target|" → "signed Laplacian L = D − A" → 7 根递减条形模拟
  特征值谱 → "NetITH = −Σλ̃ᵢlog₂λ̃ᵢ (bits, clipped spectrum)"（琥珀底公式框）。
- **中栏 "The finding"**：副标题 "drug-response association recurs across panels
  but sits largely between cell lineages"。6 行水平条图，行标签为两行
  （面板名粗体 + 读出名灰）：GDSC ln IC50 / GDSC AUC / CTRPv2 ln IC50 /
  CTRPv2 AAC / CTRPv2 GR_AOC / PRISM log2 AUC。蓝条=原始中位 ρ，琥珀条=谱系
  调整后，数值直接标注（0.23/0.05、0.019/−0.015、0.19/0.06、0.13/0.04、
  0.063/0.03、0.002/(not computed)）。底部图例 + 三行小注
  （orthogonality checks: doubling time ρ=0.05; purity |ρ|≤0.09;
  survival meta-analysis null HR 0.95, p=0.12）。
- **右栏 "The product"**：四个带色边框的框（编号圆点 + 检验名 + 关键数字 +
  右下角判定词）：1 topology+sign vs null → PASS（绿）；2 scalar baseline
  (MAD) → not superior（琥珀）；3 confounding (purity) → PASS（绿）；
  4 external-system transfer → FAIL（红）。底部蓝底框 "run the audit on any
  proposed score before claiming transfer"。
- 最小字号 13pt，栏标题 22pt，副标题 14pt。

## 请评审并给出具体修改建议

按以下维度逐席给出独立意见（图形设计、信息层级、科学准确性、期刊契合度）：

1. **信息层级**：三个栏标题（The score / The finding / The product）是否
   最有效地概括了论文？读者扫一眼能否抓住"警示故事 + 审计清单"的主旨？
2. **左栏**：流程中"7 根递减条形模拟特征值谱"是示意性的（非真实数据画的谱），
   这样呈现是否合适？公式排版是否清楚？
3. **中栏**：6 个读出全列出来是否信息过载？蓝/琥珀双条+直接标数字的方式
   是否一眼能看出"谱系调整后塌缩"？是否有更好的呈现（如强调调整后）？
4. **右栏**：四个判定词混用 PASS / not superior / FAIL，not superior 用琥珀色
   而非红/绿是否恰当？
5. **遗漏或冗余**：有没有该画没画、或该删的东西（例如副标题文字、底部
   三行小注、网络图标）？
6. **期刊契合**：按 Cell Press graphical abstract 惯例（单图、少字、
   一眼看懂），这版还有什么不达标的风险点？

输出格式：每席给出 "保留的优点 / 必须改 / 建议改" 三段，必须改和建议改要
具体到元素和改法。不要泛泛而谈。
