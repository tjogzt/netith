# GSE120575 独立复制报告(四方裁决步骤 1 执行)

**日期**: 2026-08-23 | **数据集**: GSE120575(Sade-Feldman et al., **Cell 2018**, DOI 10.1016/j.cell.2018.10.038;黑色素瘤免疫治疗;原记 Science 有误已更正)
**脚本**: code/R/11_gse120575_replication.py | **种子**: 49

## 数据与处理
- 16,291 免疫细胞(CD45 分选,"T cell states associated with response to checkpoint immunotherapy")
- 236/239 聚焦基因覆盖,643 CollecTRI 边;per-cell vN 熵(带符号 w·|z|·|z'|,队列 z-clip ±3,L=D−A);患者级 NetITH_E = 患者内 per-cell 熵直方图 Shannon 熵(n_bins=20,base 2)——与主 compendium 完全同构
- 48 个采样点(Pre/Post 治疗,17 Responder / 31 Non-responder),每采样点 ≥50 细胞

## 结果
| 指标 | 值 |
|---|---|
| n_Responder / n_Non-responder | 17 / 31 |
| **Cohen d(pooled-SD)** | **0.091 [95% CI −0.453, 0.684]** |
| Mann-Whitney p | **0.714** |
| per-cell 熵范围 | 4.26–6.13(与主 compendium 同量级) |

## 解读(四方裁决框架)
1. **方向一致**:d>0(与主 compendium 的"高 NetITH_E → 有利结局"同向)
2. **效应量缩小约 7 倍且不显著**(0.09 vs 0.62;CI 含 0,p=0.71)——**未复制出显著信号**
3. **关键差异**:GSE120575 为**纯免疫细胞**(CD45 分选),主 compendium 为全肿瘤单细胞(含肿瘤/基质/免疫混合)。免疫细胞亚群中 NetITH_E 与 ICI 响应的关联弱——这本身是对主信号的重要**边界刻画**:信号可能由肿瘤细胞或混合微环境驱动,而非免疫细胞内在状态
4. **结论(按四方决策树)**:复制不显著 → 单细胞结局信号维持"单 compendium 探索性"定位;期刊定位维持 Briefings/Bioinformatics;不宣称跨队列复制
5. GSE123139 同为免疫细胞分选数据,与 GSE120575 高度同构,复制价值低,不重复执行

## 产物
- results/scrnaseq_validation/gse120575_replication.json(全部数字)
- data/external/gse120575/TPM.txt.gz + patient_ids.txt.gz(已下载)+ focused_expr.npz(缓存)
