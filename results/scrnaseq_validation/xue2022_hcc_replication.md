# Xue 2022 肝癌 OS 结局复制报告(SexTumorDB 26 例子集)

**日期**: 2026-08-25 | **数据集**: Xue et al. 2022 *Nature* 肝癌图谱(SexTumorDB LIHC_Xue2022 子集,26 例 13M/13F)
**脚本**: code/R/16_xue2022_hcc_convert.R + code/R/18_xue2022_hcc_replication.py + R survival Cox | **种子**: 49

## 数据与处理
- **223,117 细胞 × 239/239 聚焦基因**,658 CollecTRI 边;全肿瘤(gCT:Immune 167,876 / Tumor 28,670 / Stromal 26,571)
- **ID 桥接**:SexTumorDB DonorID(HRR#)→ GSA-human runDetail 公开页 → A###_HCC 样本名 → Nature Table S1a 生存表(**26/26 全部匹配**,22 例死亡/4 删失,OS 13.3–30.2 月)
- 同构管线:队列 z-clip ±3、带符号 w·|z|·|z'| vN 熵、患者级 NetITH_E = Shannon(n_bins=20);熵范围 [3.31, 10.20]

## 结果:NetITH_E → OS(n=26,22 事件)
| 指标 | 值 |
|---|---|
| Cox HR(per SD)[95% CI] | **1.083 [0.681, 1.721],p=0.737** |
| log-rank(中位分层) | p=0.382(High 11/13 事件 vs Low 11/13) |
| 中位 OS | High 25.4 月 vs Low 26.2 月 |
| Spearman(NetITH_E vs OS 时间) | ρ=−0.028,p=0.891 |

## 解读
1. **OS 复制阴性**:HR≈1.08 接近零效应,CI 宽泛含 1;两个分层组中位 OS 几乎相同(25.4 vs 26.2 月)
2. **方向**:HR>1 与主 compendium"高熵→有利结局"相反,但与 GSE120575 OS(HR=1.39)同向——免疫细胞/肿瘤混合队列中未见主信号方向
3. **局限(如实声明)**:
   - 仅 26 例子集(SexTumorDB 性别平衡选择,非随机子集),22 事件但 n 小
   - OS 时间整体偏短(13–30 月),事件率 85%——选择偏倚可能压缩变异
   - 124 例全矩阵在 GSA-human HRA001748 受控(DAC),本分析为子集可行性验证
4. **结论(四方决策树)**:第 6 队列(肝癌)OS 复制阴性;所有结局级复制(GSE120575 OS、GSE115978 Res-Unt、本队列)均未获得显著信号 → 单细胞 NetITH_E 结局信号维持"单 compendium 探索性",跨队列复制仍不成立;信号定位于肿瘤细胞的假说(来自 GSE72056 肿瘤vs免疫)尚待全肿瘤+大样本队列检验

## 产物
- results/scrnaseq_validation/xue2022_hcc_replication.{json,md}
- data/external/xue2022_hcc/(RDS、expr.tsv.gz、meta.tsv、hrr2sample.json、metadata_sample.csv)
- data/external/xue2022_hcc_survival.csv(Nature Table S1a 124 例)
