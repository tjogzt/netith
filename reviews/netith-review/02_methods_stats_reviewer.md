# 方法与统计评审报告(Methods & Statistics Reviewer Report)

**稿件**: Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state(朱涛;拟投 Nature Computational Science)
**评审人**: 方法与统计评审人(评审委员会第二位)
**评审日期**: 2026-08(投稿前评审)

---

## 1. 一句话总结

NetITH 作为"网络状态描述子"的负结果论证总体诚实、控制链完整、多数组件可复现,但存在一个**定义-实现不一致的根本性问题(稿件公式写 |w|,两套代码均用带符号 w,二者结果仅 ρ≈0.81 相关)**、若干**无法复现的统计量(IMvigor210 的两个 CI 与 OS HR)**、以及 **1 处与数据产物直接矛盾的正文声明(20 个 lineage 内 median ρ 全部为正)**,加上 3 处 SI 目录数值错误与 Python 主流程中 Bonferroni 误标为 FDR 的残留——均须在投稿前修正。

---

## 2. 主要优点(锚定)

1. **负结果框架的诚实性**:增量 R²=0.003、JUN-only R² 0.28→0.007、DrugComb p=0.75、PRISM 无关联(SI-N19)等"不利"结果全部如实报告,未被美化;表达 MAD 基线(mean |ρ|=0.2475)实际**略高于** NetITH(0.2187,Supplementary_Table_13),作者并未回避这一对自身不利的比较。
2. **对照体系完整且层次分明**:degree-preserving null(SI-N14a)、expression-permutation 对照(ρ=1.000→0.000)、MAD rank-partial(261/286 FDR)、purity 5 估计量 + depth 代理(SI-N14c)、Teschendorff SR 基准(ρ=0.193)、TF-activity 三估计量(SI-N16)、5 个 ITH 指标基准(Table 13)——覆盖面达到"网络描述子报告规范"的水准,与正文提出的 four-test 协议自洽。
3. **meta 分析执行规范**:RE(DerSimonian–Laird)与 FE 并列、I²=60.0%/τ²=0.198、Hartung–Knapp 校正 CI(0.645–1.062,p=0.130)、LOO(HR 0.79–0.89)全部给出;我独立用生存数据重算的 RE/FE 汇总估计与稿件逐位一致(RE HR=0.827 [0.651–1.051] p=0.121;FE HR=0.852 p=0.023)。
4. **关键临床数字可复现**:GSE25066 全部数字(pooled OR=1.271 [0.931–1.736] p=0.131;MDACC OR=1.435 p=0.050;ISPY OR=0.780;pCR tertile 14.7/17.6/23.5%)与单细胞 NetITH_E(d=0.62–0.69,MW p=0.017)、CRISPR(109/18,435)、convergence(62/3,106)、CGC(0/170)、DrugComb(6/11、1/11、p=0.75)均经我独立重算/复核一致。
5. **数据版本与审计纪律**:DepMap 26Q1 版本审计(SI-N17)、eigvalsh 对称化审计(D-19)、GSE131907 早期非规范结果的显式作废声明(SI-N11)——这类透明性在同类稿件中少见。

---

## 3. 重大关切(Major Concerns)

### M1. 定义-实现不一致:稿件公式为 |w|,实现为带符号 w(根本性问题)★
- **问题**:稿件 Online Methods 与主文明确写"edge weight = |w|·|z(TF)|·|z(target)|",并称"|w| is taken because von Neumann entropy requires non-negative weights;the signed direction of the curated prior is therefore not encoded"。但两套实现(`code/R/02_netith_core.R` L33–34 `vals <- w*za`;`scripts/01_core/run_gdsc_drug_sensitivity.py` L166 `A[...] = e['weight']*tf_a*tgt_a`)均使用**带符号**的 CollecTRI weight 列(data/collectri_network.csv weight ∈ {+1, −1},其中 −1 有 5,822/42,990 行;focused 613 条边中 99 条为负)。我以规范管线函数对全部 1,013 系重算:**带符号 w 与缓存 NetITH 完全一致(ρ=0.999999,median 5.6987)**,而按稿件的 |w| 公式计算仅 ρ=0.813——即**已发表数字依赖的是带符号权重构造**,与正文公式矛盾。
- **后果**:(i)"von Neumann entropy requires non-negative weights"的数学依据不适用于实际计算对象——带负边的 L=D−A 非半正定,负特征值被 clip 为 0(稿件将其描述为 "negative eigenvalues from numerical noise",但在带符号权重下它们是**结构性**的),Σλ̃ᵢ 可能 <1,"density matrix" 归一化不成立,熵的物理解释被破坏;"NetITH is mathematically well defined"的声明被削弱。(ii)SI-N16 signed-edge sensitivity 的表述方向错误("Because NetITH uses |w| … 保留 514 条激活边、丢弃 99 条")——实际主构造并未取 |w|,该"敏感性"实际是从带符号构造切换到 activation-only 构造。
- **建议**:二选一,并全文统一:(a)若按稿件意图取 |w|,则必须改代码重算全部数字(药物关联、meta、单细胞、空间等会系统性变化,因两种构造仅 ρ=0.81);(b)若保留带符号实现(更可能贴近作者真实意图,因其与缓存完全一致),则必须改写定义公式为 w·|z|·|z'|(w∈{−1,+1}),删除/改写"|w| 使权重非负"的论证,如实说明负特征值 clip 与 trace 归一化在带符号权重下的数学含义,并反转 SI-N16 的叙述。无论哪种选择,请报告两种构造在关键终点(286 药 median ρ、meta HR、GSE25066 OR)上的对比表。

### M2. IMvigor210 两个 CI 与 OS HR 无法从提供数据复现 ★
- **问题**:(i) 正文与 Fig 2D 图注报告 response OR=0.88 per SD [**0.39**–1.16],p=0.36;我用 Supplementary_Table_21 全表(298 例,68 responder)重算单变量 logistic(三种 z 归一化方式)均得 **OR=0.875 [0.659–1.162],p=0.356**——点估计吻合,但 CI 下界 0.39 与 0.66 不符;log 尺度上 [0.39–1.16] 的中心(exp(−0.397)≈0.67)与 OR=0.88 不一致,该 CI 不可能是 OR=0.88 的对称 Wald CI。NUMBER_TRUTH_TABLE.csv 将 0.39–1.16 记为 "recomputed",但库内没有任何产物能复现它。(ii) 正文/SI-D2 报告 OS HR=1.18 [1.00–1.39],p=0.051(n=348);我重算单变量 Cox(无惩罚、z 化)得 **HR=1.138 [1.008–1.283],p=0.036**;加 TMB 双变量 HR=1.169 [1.016–1.346],p=0.029;均不能复现 1.18/1.00–1.39/0.051。若真实 p≈0.03–0.04,则 Discussion Table 2 中 IMvigor 行"neutral-to-resistance (n.s.)"的定性及"non-significant, resistance-consistent trends"表述需要修改(HR 方向一致但**显著**)。
- **建议**:给出可运行脚本/模型规格(协变量集、是否惩罚、z 化范围、事件定义),核对后修正正文、Fig 2D 图注、ED Table 2、SI-D2、Discussion Table 2 与 truth table;若采用惩罚 Cox 或其它规格,请明确说明并给出该规格下的完整数字。

### M3. SI-N3(i) lineage 声明与当前数据产物直接矛盾 ★
- **问题**:SI-N3(i) 与主文 Results 均称 "median NetITH–IC50 Spearman ρ was positive in every lineage (range 0.02–0.26;20 lineages with ≥15 cell lines)"。但 `results/depmap/p08_drug_robustness/lineage_stratified.csv`(即该声明引用的产物)显示 **25 个 lineage(≥15 系)中 12 个 median ρ 为负**(B-ALL −0.257、B-NHL −0.231、Other Sarcomas −0.193、Gastric −0.167、Ewing −0.146、Pancreatic −0.142、Myeloma −0.121、HNSCC −0.063 等),全距 **−0.26 ~ +0.26**;最强正向确为 Small Cell Lung Carcinoma(0.264,与"strongest in small-cell"一致)。"positive in every lineage"与"range 0.02–0.26"均不成立。
- **建议**:核对 lineage 分析(注意 25 vs 20 个 lineage 的差异),按当前产物改写 SI-N3(i) 与主文("persisted within all 20 lineages")表述,如实报告 12/25 负向、全距 −0.26~+0.26;B 系/淋巴系 lineage 的负向恰与 convergence 分析中 B 细胞系基因富集(SI-N7)呼应,建议正面讨论免疫组分混杂。

### M4. 多重检验:286 药 FDR 口径与"~19 个有效独立检验"的张力
- **问题**:286 药两两高度相关(median |ρ|=0.43,有效独立检验 ≈19,均已核实),在此结构下:(i) 头部数字 "276/286 FDR<0.05 (BH)" 正确(我重算 BH=276),但并未给出**符号检验**——286/286 全正向在 ρ=0 原假设下的 p=2×2⁻²⁸⁶,这其实是比 FDR 计数强得多的统计量,稿中未报告;(ii) 应同时给出按有效检验数(~19)或药物类别层级的校正,以支撑"276 FDR 反映的是药物类别"的陈述(该陈述目前无对应数字);(iii) BH 在 PRDS 下对正相关检验族仍保守有效,可明确写一句以回应"独立性假设"质疑。
- **建议**:报告符号检验 p;补充按 Cheverud–Nyholt 有效检验数的 Bonferroni 计数;给出 per-drug ρ 的全距/IQR 与 CI,而不只 median。

### M5. degree-preserving null 的 "empirical p=0.000" 与 50 次重连的稳健性
- **问题**:SI-N14a 报告 50 个重连网络,real median ρ=0.232 超过全部 50 个 null → "empirical p=0.000"。50 个置换下最小可达双侧经验 p 为 1/51≈0.0196,"0.000" 必然来自 z=3.45 的正态近似 p=5.7×10⁻⁴;两种 p 的语义不同且正文 Fig 1d 图注混用(z=3.45, p=5.7×10⁻⁴ 与 empirical p=0.000 并列)。50 个 null 对 null 分布 SD 的估计也不稳。
- **建议**:明确区分并同时报告经验 p(记作 p<0.02,1/51)与 z 检验 p;将 B 提升到 ≥1,000 以稳定 null 分布(计算成本允许,单次重连+286 药关联在当前管线规模下可行)。

### M6. GRN ablation 检验描述冲突 + 原假设过弱
- **问题**:Fig 3F 图注写 "Wilcoxon",SI-N7 写 "change tested against 1,000 degree-preserving shuffles (permutation p)"——两种描述矛盾;且实际产物 `grn_ablation_results.csv` 的 p 列为 **wilcoxon_p**(n=200 系,JUN p=5.85×10⁻⁴,与正文 5.9×10⁻⁴ 一致),而 p<10⁻²³(FOS/STAT1/SPI1)不可能来自 1,000 次置换。方法学上,Wilcoxon 对 0 的原假设过弱:任何节点移除都会使熵微小偏移,效应仅 ±0.7–0.9% 时 p<10⁻²³ 并不能证明"该 TF 的移除效应超过随机同度节点移除"。
- **建议**:统一检验描述;将原假设改为"随机移除同度节点/随机 TF"的置换或配对比较,报告 JUN 等效应在该 null 下的位置(而非对 0 的 Wilcoxon);若保留 Wilcoxon,请删除 SI-N7 的 permutation 表述。

### M7. 单细胞 compendium 的跨癌种合并与 outcome 异质性
- **问题**:113 例(7 癌种,每癌 3–36 例)的 pooled Mann–Whitney(d=0.62–0.69,p=0.017)把不同研究、不同定义(由 collection curators 统一为 Favourable/Unfavourable)、不同治疗背景的 outcome 标签直接合并;未做癌种分层/混合效应;共表达构造(d=0.22,p=0.37)不显著且两种构造仅 ρ=0.34——"directionally consistent with TCGA"的推论主要依赖单一构造。
- **建议**:补癌种分层的效应量(如 stratified Mann–Whitney / 以癌种为随机效应的模型)、报告各癌种 n 与方向;把共表达构造的结果(及其与主构造的差异)作为对主结论的敏感性边界正式讨论,而不只并列报告。

### M8. 空间分析:单切片 + 空间自相关的推断
- **问题**:3,377 spots 的径向梯度 ρ=+0.152,p=8.6×10⁻¹⁹ 与 Xenium 30,000 细胞的 Mann–Whitney p=2×10⁻⁹⁵ 均把空间上强自相关的单元当作独立观测;有效样本量远小于名义 n(作者在 SI-N12/图注中已声明 "descriptive",但正文 Fig 1/图注与 ED 数字仍以这些 p 值呈现)。
- **建议**:对径向梯度采用保持空间结构的置换检验(如按组织区域块置换)或报告空间自相关校正后的有效 n(Moran's I / 空间块 bootstrap);至少给出"名义 p 仅描述性"的显著标注统一进入主图注。

### M9. GSE25066 的 NetITH 构造与 GDSC/TCGA 不同(62 vs 613 条边)
- **问题**:GSE25066 用 "top-300 variable CollecTRI genes;62 CollecTRI edges"(Online Methods),而 GDSC/TCGA 主构造为 613 条边;SI-M1 显示子集构造与全构造相关性可低至 ρ=0.37、绝对尺度随 TF 集大小改变,因此"GDSC 耐药方向 vs GSE25066 pCR 方向相反"的比较涉及**不同构造的 NetITH**;"computed exactly as for TCGA"的表述有误导性。
- **建议**:说明 62 边构造与主构造的关系(如两构造在该队列上的 ρ),并做构造敏感性(如以主构造可用基因重算);在正文明确"方向相反"是跨平台、跨构造的比较。

### M10. 中介分析数字自洽性
- **问题**:SI-N3 称 "Sobel mediation across **200** GDSC drugs",但同段报告 "indirect-effect CI excluding zero for **274/286** drugs"(274>200,自相矛盾);且以增殖 metagene 为单一中介对**复合暴露**(NetITH 本身由表达 z 构造)做横断面中介,方向性与 a·b/c 的稳定性均弱(SI-N3 自述 normal-approximation 出现 −37.2 的病态值)。
- **建议**:统一药物数(286 或 200);补充中介模型规格(暴露-中介-结局方向、标准化);对 "14.8% mediated" 加注"单中介、横断面、观测性"的限定,并报告直接效应占比的 bootstrap CI。

---

## 4. 次要关切(Minor Concerns)

1. **z-clip 阈值(±3)敏感性未测**:稿件测试了相关阈值(0–0.3)与 TF 子集,但未对 clip 阈值(如 ±2、±4、不 clip)做敏感性分析——这是参数选择敏感性的直接缺口。
2. **239 基因聚焦集的选择程序未完全规格化**:"present and variably expressed" 的方差过滤阈值未给出;各数据集实际节点/边数不同(224 基因/613 边 GDSC、266 基因/511–695 边单细胞、top-300/62 边 GSE25066),建议给出统一的选取规则与各数据集参数表。
3. **CollecTRI 计数内部矛盾**:Online Methods 写 "21,291 signed interactions;982 TFs",而 Data Provenance 写 "42,990 signed interactions",数据文件为 42,990 行、1,185 个 source TF——两处正文数字互相矛盾且 982/1,185 对不上(建议统一为数据快照实际计数)。
4. **TCGA 正常样本计数**:Data Provenance 为 737 matched normals(11,069 = 9,702 primary + 737 normal + 630 other),Fig 1C 图注为 n=744 normals / 9,710 tumours;摘要 "11,069 tumours" 实际含 737 例正常组织,建议改称 "11,069 tumour and matched-normal samples" 并统一 737/744、9,702/9,710。
5. **Egger's test 结果未报告**:meta 表含 egger_p=0.898,正文仅写 "assessed publication bias"——请把 p=0.898(26 项 meta 中该检验功效有限)写入正文或 SI。
6. **"1 of 23 testable cancer types violated PH (BLCA)"**:26 癌种 meta 为何只有 23 个可检验?请说明(其余 3 个的事件数/结构原因)。
7. **Cohen's d 公式未定义**:我重算 NetITH_E 的 d 时,pooled d=0.62 而 sqrt-avg-var d=0.69——稿件报 0.69,应明确 d 的定义(分子分母、SD 池化方式),并为关键 d(0.69、1.69 Bortezomib+Tretinoin、0.58/0.63 等)补 95% CI。
8. **Fig 2C/D 比例无 CI**:tertile 率(14.7/17.6/23.5%)为比例,应给 Wilson CI 或每 tertile 的事件数/总数(事件数未给出)。
9. **校准部分**:quantile normalization 后 KS p=1.0/Wasserstein 0.002 由构造保证(把 TCGA 分位数映射到 GDSC),属循环验证;建议弱化该处作为"可比性证据"的表述(正文已加 "without establishing biological transferability",可保留但 SI-N4 应点明这一点)。
10. **per-cancer 连续 Cox 表含 <50 事件癌种**(TGCT 4、PCPG 8、PRAD 10、THCA 20 等),而 meta 用 ≥50 事件的 26 癌种——请提供与 meta 一致的 26 癌种逐癌表,否则读者无法由提供表格重建 meta。
11. **"982 TFs" vs 数据 1,185 TFs**(同第 3 条);"published collection describes 1,186 TFs" 与快照 1,185 的关系应注明。
12. **n=348 OS 分析的事件定义**:232/348 事件,OS 截尾处理未说明(是否 24 月截断),建议补。

---

## 5. 必须修改项(Must-fix,含统计报告规范)

1. **[M1] 解决 |w| vs 带符号 w 的定义-实现矛盾**:改代码重算或改正文定义(两者选一),全文(公式、Online Methods、SI-N16、Statistical assumptions 中 "negative eigenvalues from numerical noise" 一句)统一;提供两种构造在关键终点的对比表。
2. **[M2] 修正 IMvigor210 两个 CI 与 OS HR**:response OR CI 应为 ~[0.66–1.16](或给出可复现的模型规格),OS 结果按可复现模型重报(我重算为 HR≈1.14 [1.01–1.28],p≈0.036),并同步 Discussion Table 2 与摘要的定性("n.s."→按实报)。
3. **[M3] 改写 lineage 声明**:按当前产物如实报告 25 个 lineage 中 12 个 median ρ<0、全距 −0.26~+0.26;同步 SI-N3(i) 与主文 "persisted within all 20 lineages"。
4. **[M6] 统一 GRN ablation 检验描述并改用有意义的 null**。
5. **统计报告规范补齐**:
   - 检验名称/样本量/检验统计量/P/效应量/CI:补 Egger's p(0.898);补 286/286 符号检验 p;补 per-drug ρ 分布;补 d 的公式与 CI;补 Fig 2C/D tertile 率的事件数与 Wilson CI;补 meta 逐癌表(26 癌种)与 n/events。
   - 全文数字一致性:SI 目录 Supplementary Table 14 的 ρ=0.067 → 应为 0.193;SI 目录 Supplementary Table 25 的 d=0.687/p=0.017 → 应为 d=0.22/p=0.37(正文正确);Supplementary Table 14 CSV 中残留的 netith_sig_drugs=247 一并更新为 276。
6. **可复现性**:`scripts/01_core/run_gdsc_drug_sensitivity.py` 仍用 `fdr = p×n`(Bonferroni 误标)生成 `results/gdsc/gdsc_drug_netith_correlations.csv`(缓存 CSV fdr 列 247 条 <0.05);请把该脚本与全部缓存 CSV 改为标准 BH(p.adjust/false_discovery_control)并重生成,使"运行规范 Python 管线"即得 276,与 R 版及正文一致。
7. **数字一致性**:737 vs 744 normals、9,702 vs 9,710;CollecTRI 21,291 vs 42,990 vs 数据文件 42,990/1,185 TFs;统一。

---

## 6. 置信度

- 高(对下列的判断我独立重算了原始数据):M1(带符号权重实现与缓存完全一致 ρ=0.999999,|w| 仅 ρ=0.813)、M2(IMvigor CI/HR 不可复现)、M3(lineage 12/25 负向)、GSE25066/单细胞/CRISPR/CGC/convergence/DrugComb/meta 主要数字的复现、276 vs 247(Bonferroni 残留)。
- 中(依赖工件而非原始数据):M4(符号检验未报)、M8(空间有效样本量)、M10(中介 200 vs 286)——这些基于稿件文本与产物自洽性,未逐项重算。
- 关于 M1 的后果方向(改 |w| 后药物关联是否仍为正):未重算,因为涉及全量 286 药 × 1,013 系,但 SI-N16 的 activation-only 敏感性(median ρ=0.170 vs 0.232)提示方向性可能保留、强度下降——作者必须自行重算。

---

## 7. 初步建议

**Major revision(大修)**

理由:科学框架(负结果、控制链、four-test 协议)成立且大部分数字可复现,但 M1(定义-实现矛盾)触及方法的数学定义本身,必须在投稿前以"改代码重算"或"改定义"二选一解决;M2/M3 属于可查证的数字错误;其余为报告规范与表述问题。这些问题均可在一次大修内解决,不构成拒稿理由;但若 M1 选择改代码重算,则全部下游数字(摘要、正文、SI、图表)需系统性更新并经再验证,工作量与风险均高,故给 major 而非 minor。

---

## 8. 给作者的具体统计问题(2–4 个)

1. **定义问题**:请确认 NetITH 的实际构造究竟取 |w| 还是带符号 w。若为带符号 w(与缓存一致),为何稿件公式写 |w|,且"von Neumann entropy requires non-negative weights"的论证如何成立?两种构造在 286 药 median ρ 与 TCGA meta HR 上的差异是多少?
2. **IMvigor210**:response OR=0.88 的 95% CI 与 OS HR=1.18 的 CI/p 由哪个模型规格产生(协变量、惩罚、z 化范围、事件/截尾定义)?能否提供可运行脚本?我按提供表格重算的单变量结果(OR=0.875 [0.66–1.16] p=0.36;OS HR=1.14 [1.01–1.28] p=0.036)与稿件不一致,请说明差异来源。
3. **多重检验**:286 药仅 ~19 个有效独立检验,稿件如何向读者辩护 "276/286 FDR<0.05" 的解释力?是否可补符号检验 p 与按有效检验数/药物类别的校正计数?
4. **lineage 声明**:SI-N3 声称 "median ρ positive in every lineage (range 0.02–0.26)",但 lineage_stratified.csv 显示 12/25 lineage 为负(全距 −0.26~+0.26)。哪个是当前版本?若 CSV 为当前版,正文与 SI 如何修改,并如何解释 B 系/淋巴系 lineage 的负向(是否与免疫组分混杂相关)?

---

## 9. 独立重算/抽查清单(全部基于库内原始数据/产物)

| # | 项目 | 我的结果 | 稿件 | 判定 |
|---|---|---|---|---|
| 1 | NetITH 构造(带符号 w)vs 缓存 1,013 系 | ρ=0.999999,median 5.6987 | ρ=0.999999,median 5.70 | ✓ 一致(但见 M1) |
| 2 | NetITH 构造(|w|)vs 缓存 | ρ=0.813 | 稿件公式为 |w| | ✗ 定义-实现矛盾(M1) |
| 3 | GDSC 286 药 FDR | 缓存 fdr 列=Bonferroni 247;正确 BH=276;median ρ=0.2317;286/286 正向 | 276/286 FDR<0.05 | ✓ 正文正确;脚本/CSV 残留 Bonferroni |
| 4 | MAD rank-partial | 284/286 正向,261 FDR,median ρ_partial=0.155 | 同 | ✓ |
| 5 | 增殖 partial | 276 FDR | 276 | ✓ |
| 6 | 有效独立检验 | 19,median inter-drug |ρ|=0.433 | ≈19、0.43 | ✓ |
| 7 | lineage | 25 lineage,12 个 median ρ<0,全距 −0.26~+0.26 | "positive in every lineage,0.02–0.26" | ✗ 矛盾(M3) |
| 8 | ITH 基准 | NetITH 276/286(mean|r|=0.219);MAD 272/286(0.2475) | 同 | ✓ |
| 9 | TCGA meta | RE HR=0.827 [0.651–1.051] p=0.121;FE 0.852 p=0.023;I²=60%;HK [0.645–1.062] p=0.130;LOO 0.79–0.88;n_better 14;egger_p=0.898 | 同(除 Egger's 未报告) | ✓(Egger 缺失) |
| 10 | 逐癌 Cox | KIRC/LAML/LGG/LUSC/KIRP 保护;OV/BRCA/PAAD 风险;BLCA PH 违例 | 同 | ✓ |
| 11 | GSE25066 | OR=1.271 [0.931–1.736] p=0.131;MDACC 1.435 p=0.050;ISPY 0.780 p=0.496;tertile 14.7/17.6/23.5% | OR=1.27 [0.93–1.74] p=0.13 等 | ✓ 完全一致 |
| 12 | GSE25066 DRFS | HR=1.171 [0.906–1.513] p=0.227 | HR=1.11,p=0.32 | ⚠ 数值不完全一致,需核对(可能模型规格差异) |
| 13 | IMvigor response OR | 0.875 [0.659–1.162] p=0.356(n=298) | 0.88 [0.39–1.16] p=0.36 | ⚠ 点估计一致,CI 不可复现(M2) |
| 14 | IMvigor OS | HR=1.138 [1.008–1.283] p=0.036(n=348);+TMB:1.169 [1.016–1.346] p=0.029 | 1.18 [1.00–1.39] p=0.051 | ✗ 不可复现(M2) |
| 15 | IMvigor MV(ED Table 2) | 未重算(依赖 statsmodels 规格) | OR=0.91 [0.63–1.32] p=0.62;TMB OR=1.11 | 未判定 |
| 16 | 单细胞 NetITH_E | Fav 40/Unf 73;pooled d=0.62,sqrt-avg-var d=0.69,MW p=0.0173 | d=0.69,p=0.017 | ✓(d 公式需注明) |
| 17 | 共表达构造 | d=0.215,p=0.373 | 正文 d=0.22,p=0.37;SI 目录 d=0.687,p=0.017 | ✓ 正文;✗ SI 目录(次要#5) |
| 18 | CRISPR | 18,435 基因,109 FDR<0.05(Table 4 复核) | 109 | ✓ |
| 19 | convergence | 62/3,106 both_sig & concordant | 62 | ✓ |
| 20 | CGC | 170 基因,0 FDR<0.05 | 0/170 | ✓ |
| 21 | 基因组 ITH | n=681;NetITH–TMB ρ=−0.002;NetITH–MutShannon ρ=0.010 | n=681,ρ≈0 | ✓ |
| 22 | GRN ablation | JUN +0.74%(Wilcoxon p=5.85×10⁻⁴,n=200);FOS −0.90/STAT1 −0.90/SPI1 −0.88/CEBPD −0.61% | 同 | ✓ 数字;✗ 检验描述(permutation vs Wilcoxon,M6) |
| 23 | DrugComb | 154 预测、11 匹配、6/11 permissive、1/11 strict、permutation p=0.749、null mean 1.23、global 13.1% | p=0.75 等 | ✓ |
| 24 | Teschendorff SR | CSV ρ=0.1931,p=1.19×10⁻⁵,n=507 | 主文 0.193;SI 目录 0.067 | ✓ 主文;✗ SI 目录 |
| 25 | 中介数字 | 未重算(无中介脚本输出规格) | "200 drugs" 与 "274/286 CI" 并存 | ⚠ 内部矛盾(M10) |

**注**:#12 GSE25066 DRFS(HR=1.11 vs 我重算 1.171)与 #15 IMvigor MV 未在核心结论链上,但建议作者给出可复现脚本;#13/#14 为核心结论链,必须解决。

---

*评审人声明:本报告基于库内稿件、SI、代码与数据产物的独立核对;未编造任何数字;所有"✗/⚠"均指向可复现的证据链。*
