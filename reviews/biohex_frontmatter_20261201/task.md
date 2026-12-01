# BioHex 评审任务 — NetITH 稿件主文稿第 1–45 行（Patterns 前置区块）

## 背景

NetITH 稿件已按 Cell Press *Patterns* 格式重排。本任务审查 `results/MANUSCRIPT_DRAFT.md` 的
第 1–45 行，即：**标题、作者/单位/ORCID、The bigger picture、Highlights、Summary、
Data science maturity、Introduction 开头**。原文见 `context/manuscript_lines_1-45.md`。

## Patterns（Cell Press）格式要求（评审基准）

- **Summary**：单段，≤150 词。
- **The bigger picture**：1–2 段、≤300 词、面向非专家。
- **Highlights**：3–4 条，每条 ≤85 字符（含空格）。
- **Data science maturity**：DSML 1–5 评级加一句理由（本刊特有）。
- 标题建议信息型；作者区块格式按 Cell Press 惯例。

## 已核实的数值事实（用于核查前置区块中的主张，不要质疑这些数本身）

- GDSC ln(IC50) 主管线：median ρ=0.232，286/286 正，276 FDR<0.05（调和 918 集为 0.231、
  285/286、274，已在 SI-N25/Table 30 披露——正文首次出现处已注明 "primary pipeline"）。
- GDSC AUC：median ρ=0.022（主分析）；0.019（918 调和集）。
- CTRPv2：ln(IC50) 0.194（474/497 正；357 FDR）、AAC 0.133（322/544 FDR）、
  GR_AOC 0.063（102/537 FDR）。
- PRISM log2 AUC：median ρ=0.002，0/1,482 FDR<0.05。
- 谱系调整后各读出中位 |ρ| ≤0.061。
- 泛癌生存荟萃：HR=0.953 [0.896–1.013]，p=0.118，I²=56.5%。
- "two panels"（Highlights 第一条）指 GDSC + CTRPv2（PRISM 为空、GSE25066/25065 为迁移检验）。

## 请各位审查（第 0 轮独立作答）

1. **合规性**：Summary 词数、bigger picture 段数与词数、每条 Highlights ≤85 字符、
   DSML 评级是否匹配稿件实际（多级数据集评估过的方法 → DSML 3 是否合理）。
2. **准确性**：前置区块中的每个定量/定性主张是否与上面事实一致（尤其 "every drug"
   类绝对化表述、"two panels" 的说法）。
3. **一致性**：bigger picture / Highlights / Summary 三者口径是否互相吻合、与标题
   的 "lineage-dependent, readout- and panel-variable" 框架是否吻合。
4. **清晰度**：bigger picture 对非专家是否可读；Summary 是否单段自洽。
5. **遗漏**：前置区块有无缺失的 Cell Press 惯例要素（如无，不必硬找）。

## 输出要求

每人列出：必改项（blocking）/ 建议项（non-blocking）/ 明确说"无问题"的方面；
凡指出问题须给出具体措辞建议。**不要虚构 Patterns 规则**，规则以上面清单为准；
**不要虚构数值**，数值以上面事实表为准。中文或英文作答均可。
