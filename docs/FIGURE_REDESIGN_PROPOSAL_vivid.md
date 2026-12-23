# 全篇图形再设计方案（vivid-figure-skill 审阅版）

> 审阅工具：`vivid-illustration-skill`（vivid-figure-skill 数据图通道，145 配方 + 3 组合模板）。
> 日期：2026-12-08。状态：方案稿，待用户确认后执行。
 > 样张：`results/vivid_demo/style_preview_forest.pdf/.png`（`empirical.forest` 配方 + 项目 olive-apricot 色板，数据取 `results/tcga/tcga_survival_results.csv` 与 `multicancer_meta_analysis.csv`）。
>
> 样张 v2 修正：打印尺寸画布（180 mm 宽）、统一小圆点（3.6 pt，不再随权重放大）、行距 0.29 in 防重叠、字号层级 9/9.5/10 pt、CI 越界用截断箭头（THCA/KICH/CHOL）、RE 菱形 + I²=60.0% 异质性框。为风格锚点仅展示 HR∈[0.35, 2.6] 的 26 个癌症；正式版保留全部 29 癌症并按相同截断箭头约定。

## 1. 全篇审阅结论

**已达标的项目**（上一轮修复后）：21 幅图全部 300 dpi PNG、PDF 无 Type 3 字体、全英文标注、面板字母齐全、图幅基本统一为 510 pt、配色已切换为 olive-apricot 系。

**仍存在的三类问题**（按 vivid 口径）：

1. **风格双轨**：R（ggplot）与 Python（matplotlib）两套管线的字号层级、网格、误差棒帽样式、图例形式不统一；三张 matplotlib 遗留图（S3/S9/S11）为 PDF 级换色，版式仍偏"默认模板"感。
2. **信息密度偏高**：多幅图为"每面板塞多个统计量"的论文型排布（Fig1、Fig3、FigS10），与顶刊"一图一信息 + 留白 + 短注释"的观感有差距；个别图（FigS16 森林、Fig2A 森林）数值列对齐与权重编码不规范。
3. **注释体系不齐**：误差条含义（SE/SD/95% CI）未在图内标注；显著性记号（*/**/***）与 p 值格式不统一；高亮色使用无固定层级（显著、对照、参考线各图自定）。

## 2. 全局设计规范（顶刊级，一次定稿全篇沿用）

| 项目 | 规范 |
|---|---|
| 画布 | 主图与 SI 数据图统一 180 mm 全宽（510 pt）；单面板子图 85 mm；`FigS16` 类三面板图保持约 580 pt 内 |
| 字体 | 无衬线统一 Arial（matplotlib `rcParams['font.family']='Arial'` + `pdf.fonttype=42`；R `cairo_pdf`），轴标 7 pt、面板题 8 pt bold、面板号 9 pt bold、数值列等宽 8 pt |
| 配色 | vivid `olive-apricot` 七色固定语义映射（已写入 `code/R/00_global_config.R`）：NetITH `#606C38`、GDSC `#DDA15E`、TCGA `#BC6C25`、方法/对照 `#4A5A2B`、AP-1/NER `#936639`、次要 `#A68A64`、参考线 `#8A7B6C`、背景点 `#E4DFD6`；连续色阶用 `sequential`（计数）与 `diverging`（正负偏差），禁用 matplotlib 默认蓝 `#1f77b4` 与饱和红 |
| 高亮层级 | 显著=原色实心；不显著=白填充+中性描边；参考线=虚线 `#8A7B6C` 0.4 pt；每图最多 2 个额外高亮色 |
| 误差与检验 | 误差条一律真实 95% CI 并标注；p 值统一"两位有效数字或 `<1e-3` 科学计数"；森林图菱形为 RE 汇总 + I²/Q；成组比较标注 n 与检验名（Mann–Whitney/Spearman/Cox） |
| 网格与留白 | 仅保留 y 轴浅网格 0.2 pt `#EDEDED`；面板间距 6 mm；图内不放大段文字（>20 词移入图注） |
| 导出 | PDF（嵌入 TrueType）+ PNG 300 dpi 白底 RGB；`figure_check.py` 自检 + 页面复核，每图 ≤3 轮修复 |

## 3. 逐图方案（21 幅）

### 主图 4 幅

| 图 | 核心信息 | 方案（vivid 配方/资产） | 关键改动 |
|---|---|---|---|
| Fig1 定义与分布 | NetITH 构造 + GDSC/TCGA 分布差异 | A 示意 → `ARCHITECTURE` SVG 资产（顶刊机制图风格，A/B 候选）；B/C → `advanced.multi_y_gradient_hist` | 双组渐变直方 + 正态拟合，去掉密度双轴叠画；A 面板重绘为留白充分的节点—边—熵示意 |
| Fig2 药物与临床 | 泛癌生存 meta + 286 药方向一致性 + 新辅助化疗 | A → `empirical.forest`（样张已出）；B → `basic.hist` + 方向着色；C → `empirical.subgroup_forest`（MD Anderson / I-SPY 分层） | 权重点编码统一为样本量圆点；菱形 RE 汇总 + I² 标注框；右列 HR [95% CI] 等宽对齐 |
| Fig3 稳健性与效度 | 置换/子集/消融/benchmark 四证据 | `basic.grouped_bar` 为主，消融面板保留 custom 条形 | 统一误差棒帽与显著性记号；JUN 高亮固定 dark olive；面板题改为短结论句 |
| Fig4 NER 假说 | TF 贡献 → 组合预测 → 验证链 | `basic.multipanel` 骨架 + `basic.scatter_regression`；因果链示意 → `ARCHITECTURE` SVG | 每面板删减至 1 个核心统计量；预测-验证链重画为有向 SVG 流程 |

### 补充图 16 幅

| 图 | 方案 | 关键改动 |
|---|---|---|
| FigS1 空间 | `basic.scatter_regression`（+边际密度可选） | 三点图统一回归线样式与 ρ/p 标注位置 |
| FigS2 流程 | custom（保留） | 180 mm 三列流程化 + 统一橄榄色，去网格 |
| FigS3 子集稳健 | `advanced.grouped_violin` 或 `basic.raincloud_violin` | 从直方改为小提琴+箱线+散点，兼容 50 子集分布 |
| FigS4 分解 | `basic.grouped_bar` | 四通道柱 + 误差棒 + 数值标注统一 |
| FigS5 单细胞森林 | `empirical.forest` ×2 | 与 Fig2A 同模板，d 与 HR 两面板 |
| FigS6 census | `basic.grouped_bar` | 四检验统一基准线/显著性层 |
| FigS7 因果图 | `advanced.network`（有向箭头自定义） | AP-1 源边 dark olive 高亮，权重=线宽 |
| FigS8 火山 | `advanced.volcano` | 显著性分层统一（Bonferroni 虚线 + 双色点） |
| FigS9 中介 | custom + `empirical.forest`（B 面板） | 中介比例条图 + 森林面板统一 |
| FigS10 扰动 | `advanced.volcano`（A）+ `basic.hist`（C）+ `basic.grouped_bar`（D） | 三面板统一网格与显著性记号 |
| FigS11 phospho | `basic.scatter_regression` | 回归线 + ρ 标注 + 对角参考线 |
| FigS12 benchmark | `basic.grouped_bar` + 分布子图 | 与 Fig3 同模板，保证横向可比 |
| FigS13 anchoring | `basic.scatter_regression` ×2 + `advanced.volcano` + `basic.grouped_bar` | 四面板统一色标；D 面板按角色配色 |
| FigS14 分层生存 | `empirical.subgroup_forest` | 处理组 × 癌症分层菱形 + 交互 p |
| FigS15 校准/DCA | custom（临床专用图保留） | 仅统一配色与标注字体，不改图型 |
| FigS16 bulk 交叉验证 | `empirical.forest` + 水平 KD 条（`basic.bar`）+ `competition.hexbin_joint` | 森林面板对齐 Fig2A 模板；KD 条统一橄榄色 |

## 4. 实施计划

1. **规范落地**（0.5 天）：`00_global_config.R` 已含新色板；新增 matplotlib `style/fig_theme.py`（Arial + fonttype42 + 同色板 + 同网格），全部 Python 绘图脚本改为引用该主题。
2. **主图先跑**（1 天）：按上表重做 Fig1–Fig4，出 PNG/PDF 后交您确认风格基准（`results/figures/redesign_v1/`，不覆盖现行提交目录）。
3. **SI 批量**（1–1.5 天）：16 幅按表执行；S3/S9/S11 用重写脚本从原始数据重出（摆脱 PDF 级换色）；S2/S15 保留图型仅统一主题。
4. **对账与回填**：全部通过 `figure_check.py` 与页面复核后，再替换 `results/submission/figures/` 并重编译主文稿/SI（图注中面板字母与统计量保持不变，正文无需返工）。

## 5. 风险与保留

- FigS13 依赖 Xena stemness 原始文件（外接盘；本站下载被拒）——执行阶段若数据仍不可用，仅对现有图做主题统一（现状已换色）。
- 图注与正文引用不变；所有统计量与显著性数值与现行版本完全一致，仅视觉层重做。
- 样张为风格锚点：正式版将按 180 mm 画布、26 行癌症数据微调行高与裁剪。
