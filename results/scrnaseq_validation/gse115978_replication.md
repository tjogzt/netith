# GSE115978 独立复制报告(首个全肿瘤+ICI 结局队列)

**日期**: 2026-08-25 | **数据集**: GSE115978(Jerby-Arnon et al., Cell 2018,"A Cancer Cell Program Promotes T Cell Exclusion and Resistance to Checkpoint Blockade";黑色素瘤**全肿瘤** scRNA-seq)
**脚本**: code/R/17_gse115978_replication.py | **种子**: 49

## 数据与处理
- 7,186 细胞/32 样品/31 例患者;SMART-seq2;全肿瘤 10 类细胞(Mal 2,018 / T.CD8 1,759 / T.CD4 856 / B 818 / T 706 / Mac 420 / CAF 106 / Endo 104 / NK 92)
- 237/239 聚焦基因,644 CollecTRI 边;per-cell vN 熵(带符号 w·|z|·|z'|,队列 z-clip ±3);样品/患者级 NetITH_E = Shannon(n_bins=20)——与主 compendium 完全同构
- **对比设计**:Post-ICI resistant(15 样品/3,478 细胞)vs Untreated(14 样品/3,387 细胞)(Table S1A);**OR 响应组仅 1 样品(78 细胞)**,无法做严格 R/NR 对比——本队列的"结局"实为 ICI 抵抗 vs 未治疗
- 熵范围 [2.72, 14.39](SMART-seq2 亦有稀疏离群,同 GSE123139 情形)

## 结果:Resistant vs Untreated
| 层面 | n_R / n_U | Cohen d [95% CI] | MW p |
|---|---|---|---|
| **样品级(全肿瘤)** | 15 / 14 | **−0.503 [−1.37, 0.19]** | 0.198 |
| 患者级 | 15 / 14 | −0.503 [−1.39, 0.19] | 0.198 |
| 恶性细胞(样品级) | 8 / 11 | −0.040 [−1.14, 0.81] | 0.904 |
| 非恶性细胞(样品级) | 14 / 14 | −0.328 [−1.04, 0.44] | 0.909 |

## 解读
1. **方向与主信号一致**:d<0 意味着 ICI 抵抗组 NetITH_E 低于未治疗组(主 compendium:低熵 → 不利结局)。效应量中等(|d|≈0.5)但 n=15/14 功效不足,p=0.198 不显著
2. **第一个全肿瘤+结局对比队列**:与 GSE72056(全肿瘤但无结局)不同,本队列有 ICI 结局(虽非严格 R/NR)
3. 恶性/非恶性分层均阴性——样本量太小时无法复现 GSE72056 的"肿瘤细胞驱动"分层信号(该分层信号在 19 例全肿瘤队列的对比设计中显著,本队列 8/11 例)
4. **结论(四方决策树)**:方向支持但不显著 → 全肿瘤队列的结局信号仍未获得独立显著复制;维持"单 compendium 探索性"定位
5. OR 组仅 1 样品是硬限制;若未来找到该队列的 R/NR 或 OS 标注(TableS1C ValCo2 为验证队列非本队列),可补做

## 产物
- results/scrnaseq_validation/gse115978_replication.{json,md}
- data/external/gse115978/(counts/tpm/annotations/TableS1A + P# 表)
- 参考: docs/GSE115978_data_sources_verified.md(子代理核实记录)
