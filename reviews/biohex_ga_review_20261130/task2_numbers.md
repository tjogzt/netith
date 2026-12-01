# 议题：NetITH 稿件中 GDSC 原始中位 ρ 的两组不一致数值如何统一

## 已核实的事实（主 agent 核验，数据真实可查，勿再猜测）

稿件投《Patterns》。同一个量——NetITH 与 GDSC ln(IC50)/AUC 的逐药 Spearman
中位 ρ——在稿件中出现两组不一致的数：

**GDSC ln(IC50) 原始中位 ρ**
- 正文 + SI 多处写 **0.232**，并反复声称"all 286 compounds positive"。
  来源：`scripts/01_core/run_gdsc_drug_sensitivity.py`（主流程，Python）→
  `results/gdsc/gdsc_drug_netith_correlations.csv`（权威主表）：median ρ =
  0.231714，286/286 positive，median n_cells=840。**核实：正文写法正确。**
- `Supplementary_Table_30_readout_panels.csv` 写 **0.231**，且 positive 列填 "100%"。
  来源：`code/R/19_readout_panels.R`，为跨面板可比在统一的 918 条 name-matched
  细胞系集合（剔除歧义名归一化的系）上重算：median ρ = 0.230608（→0.231 正确），
  但 n_rho_pos = 285/286 = 99.65%——**Table 30 的 "100%" 格子与其自身摘要
  （readout_comparison_summary.json）不符，是填报错误，应为 99.7% 或 285/286。**

**GDSC AUC 原始中位 ρ**
- SI 正文写 **0.022**。来源：`code/R/09_auc_sensitivity.R`，用
  `netith_r_cell_lines.csv`（R 复算 NetITH 表）：0.022241。
- Table 30 写 **0.019**。来源：同一 `19_readout_panels.R` 流程：0.019055。

**两张 NetITH 表**：`netith_r_cell_lines.csv`（R 复算）与
`gdsc_netith_cell_lines.csv`（Python 主流程产物、即 Supplementary Table 1）
都含 1,013 条系，逐条 Spearman ρ=0.99999915，最大绝对差 5.6e-4——数值末位
不同导致逐药 ρ 在第三位小数漂移。

**核心性质**：两组数在各自输入集上都是正确计算结果，差异来自 (a) 匹配集
（918 条剔除歧义 vs 主流程匹配）、(b) NetITH 表末位差异。需要决定的是
**呈现/披露方案**，不是"哪个对"。

## 候选方案

- **A（双轨披露，最小改动）**：正文保留权威主表 0.232 / 286/286 不动；
  Table 30 修 "100%"→"99.7%（285/286）"；Table 30 加表注 "recomputed on a
  common 918-line name-matched set for cross-panel comparability; the
  primary-pipeline GDSC values are ρ=0.232 (286/286) for ln(IC50) and ρ=0.022
  for AUC"；SI-N25 在 0.022 处加同款注。所有数都真、口径都写清。
- **B（统一到 Table 30 口径）**：正文/ SI 全改 0.231 / 0.019，"all 286" 改
  "285/286"。代价：修改量大、弱化"全部 286 药"这一表述，且权威主表
  （Supplementary Table 1、correlations CSV）数字不变仍会与正文不一致。
- **C（统一到主流程口径）**：Table 30 的 GDSC 两行改用权威主表输出
  （0.232、286/286；AUC 用权威表重算），放弃 Table 30 的统一方法集——代价：
  GDSC 行与 CTRP/PRISM 行不再可比（不同匹配集/方法），破坏该表的设计目的。

## 请讨论并给出裁决建议

1. 三案选哪个，或提出第四方案。
2. 若选 A，表注/SI 注的具体措辞建议。
3. 是否需要额外动作：如在 SI-N25 中披露"0.231 vs 0.232 末位差由匹配集
   与 NetITH 表末位差造成"、或在复核清单中把此类末位差列为已知项。
4. "100%" 格子改成什么最合适（99.7% / 285/286 / "99.7%（285/286）"）。
