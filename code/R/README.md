# NetITH 课题 R 重构说明(中文)

## 目的
按项目规范(r-research-standards)将 NetITH 课题的核心分析与全部图表用 R 重构:
R 优先开发语言、真实数据、SCI 投稿图表规范(180mm 直出、字号≥7pt、NPG 统一配色)、
防御性统计编码。Python 流水线作为数字验证基准保留(scripts/ 目录)。

## 目录结构(三层:data/ code/ results/)
- `data/`         原始与中间数据(CollecTRI 网络、GDSC 表达、缓存结果)
- `code/R/`       R 分析脚本(本目录)
- `results/`      分析输出(包括 results/figures/r/ 下 R 生成的图)

## 脚本一览(按执行顺序)
| 文件 | 内容 | 状态 |
|---|---|---|
| `00_global_config.R` | 全局配置:NPG 配色、180mm 画布常量、theme_pub、save_fig/save_panels、工具函数 | ✓ |
| `01_data_import.R` | 数据导入:CollecTRI、GDSC 表达(ENSG→symbol、CEL→cell line)、缓存结果 | ✓ |
| `02_netith_core.R` | **NetITH 核心计算**(vN 熵,L=D−A);R vs Python ρ=0.999999,GDSC 中位数 5.6987 一致 | ✓ |
| `03_gdsc_drug_sensitivity.R` | GDSC2 药物关联:286 药物 Spearman+BH-FDR;与 Python ρ=0.999993、FDR=276 一致 | ✓ |
| `04_tcga_validation.R` | TCGA 生存验证:中位数 2.9619(论文 2.96)、29 癌种 Cox | ✓ |
| `figures/fig01_definition.R` | Fig1:定义/分布/肿瘤-正常/null 对照(4 panels) | ✓ |
| `figures/fig02_drug_response.R` | Fig2:生存森林图/GDSC 药物/GSE25066/IMvigor210(4 panels) | ✓ |
| `figures/fig03_robustness.R` 等 | 其余主图与 ED 图(生成中) | 进行中 |

## 图输出
- 组合图:results/figures/r/{图名}.pdf(矢量)+ .png(300 dpi)
- 单 panel:results/figures/r/panels/{图名}_panel{字母}.pdf/.png(供审查与 patchwork 重组)

## 数字一致性
所有图中统计量均来自 results/ 下缓存 CSV/JSON,与论文数值一致;
核心重算(R vs Python)验证结果记录在各脚本运行输出与 REVISION_CHECKLIST.md。

## 随机种子一致性说明(R 49 vs Python 42)
- R 重实现与 Python 管线使用**不同的全局随机种子**:R 为 49(`00_global_config.R` 中 `SEED <- 49L`),
  Python 为 42(`scripts/01_core/run_gdsc_drug_sensitivity.py` 等处的 `SEED = 42`)。
- 该差异**仅影响**涉及随机子采样/绘图的环节(如 30,000 细胞的 Xenium 分层子样本、图内抽样散点),
  **不影响核心熵计算**:NetITH 的 von Neumann 熵是确定性函数(给定表达矩阵与边集,
  eigvalsh 谱分解 + 迹归一,无随机性),因此 R 与 Python 的 NetITH 一致 ρ=0.999999,
  药物关联一致(median ρ=0.232、276 FDR<0.05),一致性结论不受种子差异影响。
- 具体种子披露见主文 Online Methods(Statistical Analysis):"Random seeds: 42 (Python pipeline),
  49 (R re-implementation); DrugComb cell-line permutation seed 7; Xenium 30,000-cell subsample seed-fixed"。
- 如需复现 R 图与论文完全一致,直接运行本目录脚本即可(每个脚本入口 `set.seed(SEED)`)。


## 复现
```bash
cd /Volumes/thinkplus/network/subject10
Rscript code/R/figures/fig01_definition.R      # 单图
Rscript code/R/run_all.R                       # 全部(待补)
```
依赖:R ≥ 4.3、ggplot2、dplyr、data.table、patchwork、survival、scales、jsonlite。
