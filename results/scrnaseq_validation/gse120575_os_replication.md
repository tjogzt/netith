# GSE120575 OS 结局复制报告(首次 OS 级复制)

**日期**: 2026-08-25 | **数据集**: GSE120575(Sade-Feldman et al., **Cell 2018**(更正:原记"Science 2018"有误,DOI 10.1016/j.cell.2018.10.038,PMID 30388456);黑色素瘤 ICI,16,291 CD45+ 免疫细胞,48 采样点/32 例)
**脚本**: code/R/15_gse120575_os_replication.py(python 计算熵/NetITH_E)+ R survival 包(Cox/log-rank)
**OS 来源**: Cell 2018 Table S1(supplement-10.xlsx,"Patient-scRNA data" sheet);32 例患者 OS(54–1340 天),9 例死亡/23 例删失

## 结果
| 层面 | n | 事件 | Cox HR(per SD)[95% CI] | Wald p | log-rank p(中位分层) |
|---|---|---|---|---|---|
| **患者级** | 32 | 9 | **1.394 [0.635, 3.063]** | 0.408 | 0.499 |
| 采样点级(OS 重复计数) | 48 | 15 | 1.103 [0.661, 1.841] | 0.707 | 0.792 |
| 参考:R vs NR(采样点) | 48 | — | d=0.091 | 0.714 | — |

KM 中位:High-NetITH_E 组 6 事件 vs Low 组 3 事件(均未达中位)

## 解读
1. **OS 结局复制阴性**:患者级 HR=1.39 方向为"高 NetITH_E → 略高风险"(与主 compendium"高熵→有利结局"相反),但 CI 宽泛含 1,p=0.41
2. **功效极低**:仅 9 个 OS 事件(n=32),即使存在中等效应也无法检出;本结果只能支持"免疫细胞队列中 NetITH_E 与 OS 无显著关联"
3. **与既有边界结论一致**:GSE120575(免疫细胞)中 NetITH_E 与 ICI 结局(R/NR 及 OS)均无显著关联 → 免疫细胞不携带结局信号(3 个免疫队列一致:120575/123139/221553)
4. **R/NR 参考复现**:d=0.091 p=0.714 与 11 脚本完全一致 ✓(内部一致性验证通过)

- 患者级 R/NR(Table S1 RECIST):11 R / 15 NR / 4 混合响应 / 2 Resistance;5 个采样点 GEO 标注与患者级 RECIST 不一致(已披露,OS 分析不依赖响应标注)
## 技术说明
- 患者级:同一患者全部采样点细胞合并 → 患者内熵直方图 Shannon(n_bins=20)——与主 compendium 同构
- OS 时间:同患者多采样点取中位数;事件状态一致
- 5 个采样点 GEO 响应标注与 Table S1 RECIST 不一致(子代理核查),Cox 用 OS 表不依赖响应标注
- Python 手写 Cox 数值发散(HR=0.000),已用 R survival::coxph 替代并覆盖 json

## 产物
- results/scrnaseq_validation/gse120575_os_replication.{json,md}
- data/external/gse120575/os_clinical_cell2018_TableS1.tsv + sample_to_os_mapping.tsv(OS 原始数据)
