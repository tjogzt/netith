# JUN 转移固定构造重算报告（评审 R2 任务 2）

**日期**: 2026-08-23
**目的**: 评审指出"JUN R² 0.28→0.007 迁移失败"在 GDSC 端(固定 239 基因/613 边)与 TCGA 端(top-300 可变基因构造)使用了**不同网络构造**,且两端预测变量定义也不同(GDSC 端为 JUN **边权贡献和**,TCGA 端为 JUN **表达量**回归),违反 four-test 协议第 4 条。本报告在**固定 239 基因构造 + 与 GDSC 完全相同的 JUN 边权贡献定义**上重算 TCGA 端,报告事实。

## 1. 定义(与 GDSC 端 run_tf_combinatorial.py 完全一致)

- **JUN 边权贡献(activity)**: Σ 边(JUN→t) w·|z_JUN|·|z_t|,对 JUN 在聚焦基因内的所有出边求和,w 为 CollecTRI 带符号权重(±1)。
- **R²**: Pearson(activity, NetITH)²(与 `run_tf_combinatorial.py` L165 的 `pearsonr(...)[0]**2` 相同)。
- **TCGA NetITH**: 固定构造 —— 239 聚焦基因中表达者(235/239)+ `data/collectri_network.csv` 内边(641 条,106 条负权重)+ 带符号 w·|z|·|z'| + L = D − A + vN 熵,与 GDSC 主构造同公式。

## 2. GDSC 端验证(定义正确性)

用同一套固定构造与 activity 定义在 GDSC(1,013 细胞系,224 基因/613 边/97 条 JUN 出边)上重算:
- 固定构造 NetITH vs 缓存 GDSC NetITH: **Spearman = 0.999999**(n=1013)——构造复现。
- **JUN activity R² = 0.2797**(Pearson r = −0.529)——与缓存/稿件 GDSC 端 0.28 完全一致,证明 TCGA 端所用定义与 GDSC 端同构。

## 3. TCGA 固定构造重算结果(n=11,069)

| 指标 | 值 |
|---|---|
| 聚焦基因覆盖 | 235/239(缺失 CXCL8, DCSTAMP, PRKN, ZSCAN26) |
| 固定构造边数 | 641(106 条负权重) |
| JUN 出边数 | 101 |
| **JUN activity R²(全癌种,pan-cancer)** | **0.1261**(Pearson r = −0.355,Spearman ρ = −0.339) |
| JUN activity R²(癌种内中位数,33 癌种 ≥30 例) | **0.1731**(范围 0.0001–0.5305) |
| 稿件口径对照:JUN 表达量 R²(癌种内中位数,固定构造) | 0.0281 |
| 稿件报告值(top-300 构造 + JUN 表达量,癌种中位数) | 0.007 |

## 4. 结论:"迁移塌缩"(0.28→0.007)在固定构造 + 匹配定义下**大幅减弱,不再成立**

1. **固定构造 + 匹配定义下,R² 未塌缩至 0.007,而是 0.126(pan-cancer)~ 0.173(癌种中位数)**: 相对 GDSC 0.28 约下降一半(R² 比 0.45–0.62),但远非"不可迁移"。
2. **方向在两平台一致(均为负)**: GDSC Pearson r = −0.529,TCGA r = −0.355。JUN 边权贡献与 NetITH 的关联方向未翻转,仅幅度减弱。
3. **0.007 的来源分解**:
   - **定义差异(主因)**: 稿件 TCGA 端用 JUN **表达量**回归(非边权贡献),该定义本身 R² 低 —— 在固定构造上按稿件口径重算,癌种中位数仅 0.0281;改用与 GDSC 相同的 activity 定义后升至 0.1731。
   - **构造差异(次因)**: top-300 构造与固定构造的 TCGA NetITH 几乎正交(Spearman = **0.034**),top-300 构造上计算的任何 R² 与固定构造结论不可比。
4. **因此**: "poor transferability / JUN-only R² 0.28→0.007"作为标题级负结论**不成立**;跨平台 JUN-NetITH 关联在固定构造下保留(方向一致、幅度约半),应改写为"幅度减弱但仍可检测"而非"迁移失败"。

## 5. 局限与说明

- TCGA 端 4 个聚焦基因缺失(CXCL8, DCSTAMP, PRKN, ZSCAN26),641 边 vs GDSC 613 边;JUN 出边 101 vs 97 —— 平台覆盖差异,非构造选择差异。
- z 标准化在队列内(TCGA 11,069 例 / GDSC 1,013 系)分别进行,与两平台原始管线一致;跨队列尺度差异仍存在,但本重算满足协议第 4 条的最小要求(同基因集、同公式、同定义)。
- per-cancer R² 为样本内 Pearson²(与稿件口径一致,未做 CV);GDSC 端 0.28 亦为样本内值,两者可比。

## 6. 输出文件

- `results/tcga/tcga_netith_fixed_network.csv`(11,069 例固定构造 NetITH + JUN activity)
- `results/tcga/tcga_jun_activity_fixed_network.csv`
- `results/tcga/tcga_jun_activity_r2_per_cancer_fixed.csv`(33 癌种)
- `results/tcga/tcga_jun_expression_r2_per_cancer_fixed.csv`(稿件口径对照)
- `results/tcga/jun_transfer_fixed_network_summary.json`(全部数字)
- 脚本: `code/R/06_tcga_jun_fixed_network.R`
