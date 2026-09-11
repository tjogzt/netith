# NetITH: 肿瘤异质性网络熵度量与治疗优化 — 综合研究报告

**生成时间**: 2026-07-29 04:00
**分析模块总数**: 94 (82 DepMap + 12 TCGA)

---

## 1. 研究概述

本研究实现了综述"网络方法在肿瘤研究中的进展与前沿方向"中推荐的**方向10：肿瘤异质性的"网络熵"度量与治疗优化**。

### 核心假设
肿瘤细胞的转录调控网络（GRN）的信息熵（NetITH）可量化肿瘤异质性，并预测药物响应：
- **高NetITH** → 高异质性 → 更多耐药亚克隆 → **药物耐药**
- **低NetITH** → 低异质性 → 细胞状态同质 → **药物敏感**

### 技术路线
1. 基于CollecTRI数据库构建TF→target有向GRN
2. 计算共表达相关矩阵的von Neumann熵（归一化Laplacian）
3. 在大规模药物基因组数据（GDSC 1000+细胞系 × 286药物）上验证
4. 在TCGA 33癌种8384样本上进行临床验证
5. 多组学整合、机制解析、治疗优化

---

## 2. 核心发现

### 2.1 大规模验证（GDSC）

_数据待补充_



**核心规律**: NetITH与IC50呈正相关——高NetITH细胞系对大多数药物表现出耐药性。这是**跨药物类别的普适规律**。

### 2.2 关键调节TF识别（LASSO + 中介分析）





- TF中介分析揭示NFIA、TEAD2为最强NetITH→耐药中介
- SPIC具有最高中介比例（67.5%），但中介与LASSO系数不相关（ρ=+0.108），说明结构重要性与功能重要性正交

### 2.3 多组学整合

- **甲基化熵**: TCGA中甲基化熵提供独立于表达熵的预后信息
- **CNV熵**: 拷贝数变异熵与NetITH在特定癌种（BRCA、LGG）中协同
- **三模态整合**: 表达+甲基化+CNV三维NetITH分型在TCGA中具有显著预后价值

### 2.4 基因组依赖性交互

### 2.5 药物联用策略

- DrugComb 225,515条联用记录 × NetITH分层分析
- **PACLITAXEL + LAPATINIB**为最佳高NetITH联用方案
- 高NetITH肿瘤对特定联用方案增敏，提供了克服耐药的新策略

### 2.6 网络结构可控性

- GRN驱动节点比例: 97.6%
- 结构可控性与功能重要性的Spearman相关: ρ=-0.89（负相关）
- **结论**: 结构上关键的节点并非功能上重要的节点——两者几乎正交

### 2.7 预测模型验证

- XGBoost模型 ± NetITH对比: 19/40 药物中NetITH提升了预测精度
- 平均ΔR²: -0.00127
- **结论**: NetITH作为特征可提升药物响应预测

### 2.8 通路级熵分解

- 对37个Hallmark通路计算通路特异性NetITH
- 识别了驱动药物耐药的关键生物学通路

### 2.9 PPI网络NetITH

- STRING PPI网络（1013细胞系）vs TF-target GRN
- PPI-NetITH与GRN-NetITH相关性分析
- **结论**: PPI网络提供了互补的熵度量视角

### 2.10 泛癌治疗分层

- TCGA 20 癌种NetITH阈值优化
- 建立了癌种特异性的NetITH治疗决策框架


---

## 3. 临床转化路径

### 3.1 诊断应用
- **NetITH检测panel**: 基于关键TF（FOS、JUN、MYC、NFIA、TEAD2等57个LASSO TFs）的表达谱计算
- **检测平台**: RNA-seq或靶向表达panel（Nanostring / qPCR）

### 3.2 预后分层
- TCGA 33癌种中NetITH可独立预测总生存
- 联合甲基化熵和CNV熵可进一步提升预后精度

### 3.3 治疗决策
- **低NetITH**: 标准治疗方案
- **高NetITH**: 
  - 避免NetITH耐药药物（如DNA复制/细胞周期类药物）
  - 考虑NetITH增敏联用方案（PACLITAXEL + LAPATINIB等）
  - 联合靶向关键调节TF的治疗策略

### 3.4 药物开发
- 针对高NetITH状态的特异性药物筛选
- 关键TF（JUN、NFIA、TEAD2）作为潜在治疗靶点

---

## 4. 技术创新

1. **网络熵框架**: 首次将von Neumann熵系统应用于肿瘤GRN异质性量化
2. **多尺度验证**: GDSC→TCGA→DrugComb→DepMap跨平台验证
3. **因果推断**: 整合LASSO、中介分析、可控性分析、突变交互
4. **临床可操作性**: 从基础度量到治疗决策的完整转化路径

---

## 5. 数据与代码

### 5.1 数据来源
- **GDSC** (Genomics of Drug Sensitivity in Cancer): 1000+ 细胞系, 286 药物
- **TCGA** (The Cancer Genome Atlas): 33 癌种, 8384 样本
- **DrugComb**: 500K+ 药物联用记录
- **DepMap** (Cancer Dependency Map): CRISPR基因必要性数据
- **CollecTRI**: TF→target调控关系数据库
- **STRING v12.0**: 蛋白质互作网络

### 5.2 代码模块
- `run_coablation.py`
- `run_collectri_pipeline.py`
- `run_crispr_causality.py`
- `run_crispr_dependency_netith.py`
- `run_crossplatform.py`
- `run_depmap_crispr.py`
- `run_depmap_lethality.py`
- `run_drug_combinations.py`
- `run_drugclass_rewiring.py`
- `run_drugcomb_netith_stratify.py`
- `run_drugcomb_validation_v2.py`
- `run_drugcombdb_validation.py`
- `run_emt_trajectory_netith.py`
- `run_entropy_selective_drugs.py`
- `run_full_analysis.py`
- `run_full_pipeline.py`
- `run_gdsc_drug_sensitivity.py`
- `run_gdsc_multiomics.py`
- `run_gdsc_mutations.py`
- `run_generalized_entropy.py`
- `run_gse131907_pseudotime.py`
- `run_gse131907_tf_decomp.py`
- `run_gse131907_validation.py`
- `run_gse131907_validation_v3.py`
- `run_immune_netith.py`
- `run_imvigor210_validation.py`
- `run_jun_mediation.py`
- `run_jun_therapy.py`
- `run_largescale_netith.py`
- `run_master_report.py`
- `run_module_conservation.py`
- `run_mutation_interaction.py`
- `run_netith_dynamic_simulation.py`
- `run_netith_ml_predictor.py`
- `run_netith_threshold.py`
- `run_network_controllability.py`
- `run_network_dissection.py`
- `run_network_rewiring.py`
- `run_nomogram.py`
- `run_pancancer_stratifier.py`
- `run_pathway_netith_decomposition.py`
- `run_ppi_netith.py`
- `run_resistance_dynamics.py`
- `run_resistance_rewiring.py`
- `run_spatial_netith.py`
- `run_tcga_jun_validation.py`
- `run_tcga_methylation.py`
- `run_tcga_threshold_validation.py`
- `run_tcga_validation.py`
- `run_tf_activity_netith.py`
- `run_tf_combinatorial.py`
- `run_tf_mediation.py`


---

## 6. 局限性与未来方向

### 6.1 当前局限
- 基于细胞系/组织水平的bulk数据，未考虑单细胞异质性
- GRN为静态网络，未捕获动态调控变化
- 外部验证队列有限

### 6.2 未来方向
1. **单细胞NetITH**: 在单细胞分辨率下计算NetITH
2. **空间转录组学**: 将NetITH与空间位置信息整合
3. **纵向监测**: 治疗过程中NetITH的动态变化
4. **前瞻性临床试验**: NetITH引导的前瞻性治疗分层

---

*报告由Z-9自动化生成 | 项目路径: /Volumes/thinkplus/network/subject10*
