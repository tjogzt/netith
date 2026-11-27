# BioHex 六合 · 4 项遗留取舍 · 主 agent 最终裁决报告

- 运行目录:`runs/20261126-225944-debate-议题卷宗-NetITH-稿件-4-项遗留科学取舍-BioHe/`
- 模式/轮次:debate × 3 轮;六席全部到场(无缺席);成本 $0.63 / 310k tokens
- 过程:r0 独立 → r1 交叉质证 → leader 整合(**未收敛,NO**;leader-brief 明确交主 agent 裁决)
- 主 agent 核验补充(团队未见):匹配定义数据有缓存;EDFig1 方法实现并非 DirectLiNGAM

## 一、核验结论(推翻/修正团队核心前提)

1. **Fig3H 的匹配定义数据存在**(团队多席以"缓存缺失"为由要求先核验/保留 0.007 柱,此前提不成立):
   - `results/tcga/jun_transfer_fixed_network_summary.json`:GDSC JUN 活性 R²=0.2797;TCGA 泛癌 R²=0.12615;每癌中位 0.17305(33 癌种);(脚本 `code/R/07_tcga_jun_fixed_network.R`,输出 `tcga_jun_activity_r2_per_cancer_fixed.csv` 33 行)
   - 附:同构造"表达层"回归中位数 0.0281(33 型,`tcga_jun_expression_r2_per_cancer_fixed.csv`)→ 0.007 的"40 倍"主要是**定义**而非构造造成的(见议题 3)。
2. **EDFig1 实际算法不是 DirectLiNGAM**(P0 级事实错误,团队未发现):
   - 生成脚本:`scripts/03_drugs_ner/ext_d1_causal_validation.py`
   - 变量集 = 6 个 TF(默认 **硬编码** JUN/FOS/JUNB/FOSL1/ATF3/STAT3;代码中"top TF by importance"分支因列名 `importance` 不存在而抛 KeyError 被 except 静默回退)+ NetITH + 增殖 metagene(14 基因)+ 药敏(50 药 lnIC50 中位);complete cases n=572;**不是 239 基因矩阵**
   - 方法 = 手写 PC 骨架(偏相关 Fisher-z,α=0.01,条件集 ≤3)+ "LiNGAM-style"残差独立性方向规则(比较 |corr(因,残差)|);**未调用 lingam/DirectLiNGAM 包**,`confidence` 列实为 |r| 差(非 p 值/非置信度)
   - 边构成:15 边 = 7 基因-基因 + 7 基因-评分 + 1 评分-评分;AP-1 家族为源的边 10/15(基因-基因子集内 5/7);NetITH 是 239 基因表达的确定性函数 → 凡入射 NetITH 的边是构造依赖,不可作可识别因果效应
3. **SI 内部编号不一致**(P1):SI 用 "Supplementary Fig. 7–15" 嵌入 ED 图注,而主文/图文件用 "Extended Data Fig. 1–10";SI 第 7 行误差棒约定举例 "Fig. 1B medians ± SD" 与图实际 "median ± 3 SE" 冲突。

## 二、逐项裁决(共识/多数/异议标注)

### 议题 1 · Fig3H 面板口径 → **执行 B(重画为匹配定义),P0**
- 六席共识:现面板 0.28 vs 0.007 的视觉主张 = 正文已定性 artifact,图-文矛盾必须消除;全部要求先"廉价核验"(已由主 agent 完成,数据可得)。
- 主 agent 裁决:**B**。新面板:GDSC(in-sample, n=1,013)JUN 活性 R²=0.28 vs TCGA 匹配定义泛癌 R²=0.126 + 33 癌种散点/中位 0.173。图注明确:两者均为队列内 OLS 重拟合(固定 239-gene 网络、JUN edge-contribution 定义;GDSC in-sample / TCGA 泛癌),**不是跨队列迁移 R²**;0.007 柱撤除(保留为 SI 历史注记)。
- 依据:数据/JSON/逐癌 CSV 均可复核;审稿人读柱不读脚注;B 同时消除 SI/正文/图三处口径分裂。
- 异议处理:GLM/Nemotron 的 "relabel 保柱" 与 Grok/Kimi 的撤柱争议随 B 一并解决(0.007 不再上图)。

### 议题 2 · EDFig4B CI 标注 → **执行 A+(去百分号),P0**
- 六席一致(含红队):标注错误(区间与点估计并列且标 %),非计算错误;A 为最小充分修正。
- 落稿:面板改为 "PAX5 · strongest of 45 TFs (selection-unadjusted): 82.2% mediated (indirect 0.158 / total 0.192); bootstrap 95% CI [0.10, 0.23] for the indirect effect (not the proportion)"。图注加一句与 57 TF × 50 drug 药级筛选的区分。不新做比例 bootstrap(C,非必需);不删面板(D,过度)。

### 议题 3 · SI-N16 措辞 → **执行"合并主句"改写(A+),P1**
- 多数(GLM/Kimi/Mistral/Grok)主张把 artifact 定性写入主句;DeepSeek/Nemotron 认为补限定句即可(措辞偏好)。
- 主 agent 裁决:改写为(可落稿,含缓存数字):
  "Under the earlier expression-level, definition-mismatched comparison, JUN-only R² fell from 0.28 in GDSC to a median of 0.007 across 32 TCGA cancer types; this ~40-fold contrast is definitional rather than biological (on the fixed 239-gene construction the expression-level regression still gives a median of 0.028 across 33 types). Under the matched edge-contribution definition, TCGA JUN-only R² is 0.126 pan-cancer (median 0.173 across 33 cancer types), i.e. a ~2-fold attenuation relative to GDSC in-sample R²=0.28."
- 需新增 truth-table 行(0.126/0.173、0.028)以免口径失衡。

### 议题 4 · EDFig1 / SI-N2 → **P0 文字纠错(方法名/变量/边构成/披露)+ P1 可选新分析**
- 六席共识:SI-N2 现句为"假句",必须改写;NetITH 确定性函数进入 SEM 需披露。
- 主 agent 裁决(P0,纯文字,零新分析):
  1) 全文把 "DirectLiNGAM causal discovery" 改为 "PC-stability skeleton (Fisher-z partial correlation, α=0.01) followed by a LiNGAM-style residual-independence direction rule (a simplified approximation, not the full DirectLiNGAM algorithm)";图内标题/ED1 图注/SI-N2 标题与正文同步;
  2) 变量集如实写:6 个**预指定** AP-1/STAT 家族 TF + NetITH + 增殖 metagene + median ln(IC50);n=572 complete cases;不含 239 基因矩阵;
  3) 边构成:15 边 = 7 基因-基因 + 7 基因-评分 + 1 评分-评分;AP-1 源 10/15(基因-基因 5/7);标 "AP-1-dominant" 时给分母;
  4) "confidence" 改称 "directionality margin";删 "carry non-zero directional confidence under the DirectLiNGAM assumptions" 这类暗示统计显著性的措辞;
  5) 披露:NetITH 为同矩阵确定性函数 → 入射边不可识别;增殖/药敏为派生评分 → 探索性;混合组织违反假设(保留)。
- P1(可选,需用户批准):a) 真 DirectLiNGAM 敏感性(`pip install lingam` 后同 9 变量重跑,报告边集重叠);b) 数据驱动选 TF(`rf_impurity` 重跑)或明确写"pre-specified";c) 去评分节点重拟合。

## 三、共识的全局口径审计(P1/P2)
- 32 vs 33 癌种(module conservation vs 固定网络重算);224/613(GDSC 固定构造)vs 235/641(TCGA)——"基因数"两套分母需在图注/SI 说明;
- 45/46/57 TF 三个计数(n=572 中介、SI-N9 的 46 可估 TF、57×50 药级筛选)相互区分;
- GDSC in-sample vs TCGA 外部队列;边上 ρ 为边际 Pearson;confidence 实为 |r| 差;
- SI 图号 S7–S15 与 ED Fig 1–10 映射;SI 第 7 行误差棒约定(mean ± SD)与 FigS1B(median ± 3 SE)冲突。

## 四、执行优先级(待用户批准后执行)
- **P0(投稿阻断)**:ED4B 面板改注(1 行)、ED1 图内标题+图注+SI-N2 方法纠错(纯文字)、Fig3H 重画(数据已有)+图注。
- **P1(应做,低成本)**:SI-N16 合并改写 + truth-table 两行;全局口径审计文档;SI 图号/误差棒约定清理。
- **P2(可选,需批准)**:真 DirectLiNGAM 敏感性;数据驱动 TF 选择重跑;比例 bootstrap;33 癌分布图的重叠呈现方式微调。

## 五、未解决与保留意见
- 未收敛点(leader):Fig3H fallback(撤柱 vs relabel)已由数据可得性消解;B 方案六席多数支持。
- 少数意见保留:DeepSeek/Nemotron 认为 SI-N16 仅补限定即可(措辞偏好,不改变科学内容);Grok 要求"0.126 不可复现则撤柱并撤正文数字"——本报告以缓存复核结果为前提,0.126 可复现,该分支不触发。
- 需用户定夺:是否把"方法名纠错"扩为实际重跑 DirectLiNGAM(P1),以及 SI-N16 是否引入 0.028(新增缓存数字)。
