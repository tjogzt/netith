# BioHex 六合讨论：审稿剩余项的执行建议

**日期**：2026-12-29  
**任务**：对上一轮 Major Revision 的 8 个 residual items 做六模型交叉讨论  
**运行**：`biohex.py run --mode debate --rounds 5 --effort max`；6 席 × 5 轮；总成本 **$0.5289** / 364,548 tokens  
**最终收敛**：**5/6 席 YES**；`intl-xai` 对 Q1 的冻结时序与 Q4 的分层敏感性保留 **NO**。其余五席（DeepSeek、GLM、Kimi、Mistral、Nemotron）同意下列方向。  
**约束**：BioHex 没有仓库工具；本报告的所有具体数字/路径均已由 chair 在本地复核，未把模型自述当作事实。

## 总裁决

1. **优先做 Q2 + Q4**，这是目前最实质的统计缺口：
   - **Q2**：cancer-type 固定效应 / within-lineage 置换 / 排除造血系敏感性 / lineage R²；按 assay 的真实受检全集分别做 BH-FDR。若关联消失，**删除 “irreducibility” 这一 claim**。
   - **Q4**：以 **1,013 条细胞系**为唯一独立重抽单位做联合 bootstrap；同一 replicate 的同一细胞系索引复用于 286 个药物，重算 ρ/partial ρ/ΔR² 后再取跨药中位数/均值；B=2,000–5,000，固定 seed，percentile 95% CI。**不要用药物级 bootstrap**；“≈19 effective tests”只作背景，不能当样本量或换算 CI。
2. **Q5–Q7 是文档/展示整理**：NER 移 SI 并明确标 “primary validation failed”；Tables 3–4 合并为一张 SI provenance 表；TCGA 全部归档 meta-analysis 进 SI 表，主文只留短段落指针。
3. **Q1 降为可选**：如做，只能在 SI 做一个明确标注 **retrospective** 的 illustrative example；不能称 validation，不产生跨描述符 AUC；Test 3 不可执行则记 NA。由于六描述符结果已经存在，**无法诚实地追认为预注册**。
4. **Q3 不是 P0**：239-gene set 的循环性已在 Methods 披露，单细胞关联已标 exploratory；LOCO 只作为减泄漏敏感性，不作为独立验证。
5. **Q8 的顺序必须是最后一步**：先完成分析 → 冻结 commit → `git tag v5.10` → 用 Zenodo 的 “new version” 生成真实 version DOI → 解析核验 DOI → 回填 Data Availability / cover / checklist；v5.9 保留为 prior version。**DOI 未生成前不得写占位 DOI，也不得先 tag 后补分析。**

## 逐项结论

| 项 | 结论 | 优先级 | 执行要点 | 不可做 |
|---|---|---|---|---|
| Q1 checklist 第二示例 | SI 内 retrospective illustrative；或不做 | P2 | 新计算前以书面 commit 冻结规则；Test 3 不可执行记 NA；不产 AUC | 称 validation；事后改规则；把已有 census 说成预注册 |
| Q2 lineage-adjusted DepMap | 重做；按 assays 分开 FDR；若信号消失删 irreducibility | **P0** | cancer-type FE；within-lineage permutation；exclude hematopoietic；lineage R²；differential dependency 18,435；expression 按实际受检集（当前 manuscript 为 3,106 tested in both） | 把 pan-cancer 高/低当 lineage-adjusted；混用 FDR 分母；信号消失仍称 irreducibility |
| Q3 239-gene 循环性 | 非 P0；保留披露与 exploratory | P2 | 可选 LOCO sensitivity；不称独立验证 | 声称 independent recomputation；用 LOCO 作 validation |
| Q4 median CI | 细胞系联合 bootstrap | **P0** | B=2,000–5,000；固定 seed；percentile；same index all drugs；记录缺失 replicate；cancer-type 分层仅敏感性 | 药物级 bootstrap 作为主 CI；用 ≈19 当 n；忽略缺失结构 |
| Q5 NER / checklist 展示 | NER 移 SI 并标 failed；checklist 在正文展示 | P1 | 建议扩 Table 2（AUC 0.4、per-test specificity/sensitivity、pass matrix）而非新增大图；如做新 Fig 4 需重编号 | 把 NER 继续放在主图而不标 negative；用 checklist 图暗示 validation |
| Q6 Tables 3–4 | 合并为一张 SI provenance 表 | P1 | 保留 pre-specified/post-hoc、timing 字段 | 删除 provenance；把 QA log 留作主表 |
| Q7 TCGA meta 表 | SI 全表 + 主文短段落 | P1 | 列 k/n/events/coding/estimator/HR/CI/p/I²/timing；标注 exploratory | 把 phantom “26-cancer tertile”放进归档结果行（只放更正说明） |
| Q8 版本发布 | 重投前 v5.10 tag + 新 Zenodo version DOI | **P0（发布门）** | 分析收口后冻结 commit；tag；new version DOI；解析核验；回填；v5.9 prior | DOI 未生成写占位；先 tag 后改分析；把 v5.9 覆盖掉 |

## 对 BioHex 输出的 chair 修正

- Leader synthesis 的“先完成 Q8 版本冻结与 DOI，再依次实施 Q2…”顺序**不采纳**。版本冻结必须在分析收口之后，否则 v5.10 会归档一个未完成修订。正确顺序：**Q2/Q4 →（可选 Q1）→ Q5–Q7 → build/verify → commit → tag v5.10 → Zenodo version DOI → 回填**。
- `intl-xai` 的 Q1 反对意见有效：现有六描述符 census 结果已经在 workspace，无法声称“看到结果前冻结”。因此 Q1 只能标 retrospective，或直接不做；不能把其写成 pre-specified validation。
- Q4 采纳细胞系联合 bootstrap，**不采纳**任何药物级 bootstrap 作为推断；cancer-type 分层只作 SI 敏感性，明确不替代主 estimand。
- Q2 的 expression-stratification FDR 分母必须从脚本实际输出读取；当前 manuscript 写的是 “3,106 tested in both modalities”，不要把它与 differential-dependency 的 18,435 混用。

## 本地可行性核对（chair）

- `results/gdsc/gdsc_netith_cell_lines.csv`：1,013 cell lines；`GDSC2_IC50_all.csv` 可读（242,037 行）；`results/gdsc/lineage_adjusted_drug_rho.csv`：286 drugs，含 raw/lineage-adjusted ρ；`scripts/02_controls/run_lineage_adjusted_gdsc.py` 可直接复用为 bootstrap 骨架。
- `results/depmap/depmap_cell_level.csv`：605 matched lines（NetITH/JUN_CERES）；`results/control/depmap_26q1_differential.csv` 有 gene-level d/p/n；但当前 workspace 未找到 `Model.csv`（DepMap OncotreeLineage）；Q2 需要先解决 lineage 注释来源，不能在没有映射的情况下编造 group。
- `results/control/census/descriptor_census.json` 存在，可作为 Q1 的六描述符数据源；其已有结果意味着 Q1 只能 retrospective。
- 当前 v5.9 DOI 为 10.5281/zenodo.25721367；尚未创建 v5.10 tag 或新 version DOI。

## 建议执行顺序

**P0（重投前）**
1. Q2：补 lineage 注释 → cancer-type FE/within-lineage permutation/exclude hematopoietic/lineage R²；按 assay 重算 FDR；据结果决定是否删 “irreducibility”。
2. Q4：细胞系联合 bootstrap（B≥2,000；优先 5,000）→ 主文/ SI 报告 median ρ、median partial ρ、mean ΔR² 的 95% percentile CI；seed/缺失规则写入 SI。
3. Q8：所有分析收口后 commit → tag v5.10 → Zenodo new version DOI → 回填。

**P1（版面/透明度）**
4. Q5：NER 移 SI + “primary validation failed” banner；扩 Table 2 展示 checklist/calibration。
5. Q6：Tables 3–4 合并入 SI provenance 表。
6. Q7：SI 加 TCGA meta-analysis 全表 + 主文指针。

**P2（可选）**
7. Q1：如做，先写 commit 冻结规则，SI 标 retrospective illustrative，Test 3 不可执行记 NA；否则不做。
8. Q3：LOCO sensitivity 只在资源允许时做；不称 validation。

## 结论

BioHex 的核心判断是：**不要再用更多展示或更多声明掩盖统计缺口；先用现有原始数据补 Q2/Q4，再按结果诚实降级 claim**。Q5–Q7 是展示整理，Q8 是发布卫生，Q1/Q3 是可选的诚实边界说明。当前 revision 已把 checklist 定位为 proposed；下一步若执行 Q2/Q4，必须把“若信号消失就删 irreducibility”写入分析前规则，而不是结果出来后再解释。
