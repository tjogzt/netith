# 怀疑论评审报告(Skeptical Reviewer)— NetITH 投稿前评审

**稿件**:Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state(作者:朱涛;目标:Nature Computational Science,Article)
**评审人角色**:评审委员会第三位评审人,怀疑论评审人
**评审范围**:MANUSCRIPT_DRAFT.md、Supplementary_Information.md、COVER_LETTER.md、review_packet.md;并抽查了脚本与缓存结果以核对关键数字(scripts/01_core、scripts/02_controls、scripts/03_drugs_ner、scripts/04_singlecell、scripts/06_clinical、code/R 及 results/ 下缓存 JSON/CSV)
**评审日期**:2026-08-23

---

## 1. 一句话总结

我最致命的担忧是:**"情境依赖"叙事的全部前提——GDSC 药物信号是一个真实、可被生物学解释的效应——从未被建立**:该信号在数值上被一个零拓扑成本的标量(expression MAD,mean |r|=0.247 vs NetITH 0.219)匹配甚至超越,在唯一的独立药物筛选(PRISM,1,482 化合物)中完全消失(median ρ=0.002,0 FDR<0.05),且使用的是作者自己引用[18] Hafner 等已证明受生长速率混杂的 ln(IC50)指标;与此同时,支撑"方向反转"与"不可迁移"两项核心负结论的证据(GSE25066、JUN 转移)全部建立在**不同的网络构造**(62 vs 613 条边;top-300 vs 239 基因)之上,违反作者自己提出的 four-test 协议中的 fixed-network 测试。

---

## 2. 最薄弱的 3 个环节(按致命程度排序)

### 环节 1(最致命):药物维度没有增量价值,"情境依赖"的第一性前提存疑——GDSC 关联更像测定伪影/增殖混杂,而非生物学情境依赖

**为什么致命**:摘要的第一句实质性发现是"tracks higher drug IC50 for all 286 GDSC compounds(276 with FDR<0.05)",整个"context-dependent"叙事(Table 2 的五行对比)以 GDSC 耐药关联为"真"、其他系统"不复制"为结构。但三条独立证据使这个"真"信号站不住:
- (a) **MAD 基线已匹配甚至超过 NetITH**:缓存的 ITH benchmark(`results/submission/tables/Supplementary_Table_13_gdsc_ith_benchmark_summary.csv`)显示 NetITH 276/286 FDR<0.05、mean |r|=0.219、286/286 正向;而 expression MAD 272/286 FDR<0.05、**mean |r|=0.247、286/286 正向**。即:不带任何图拓扑、任何基因都算的标量离散度,在药物的"方向全一致"和"显著数量"上持平,在效应量上更强。摘要"the effect size matches an expression-dispersion baseline"是准确的——但这句话的推论是 NetITH 在药物维度上没有可辩护的增量。
- (b) **PRISM 独立验证为零**:SI-N19 报告 PRISM Repurposing 19Q4(727 细胞系×1,482 化合物,487 匹配)median ρ=0.002、759/1,482 正向、**0 个 FDR<0.05**(缓存 `prism_validation.json`:n_lines=488,median_rho=0.0022,n_fdr05=0)。如果 NetITH 捕获了真实的调控状态-药物响应属性,在第二个独立细胞系药物筛选中至少应有部分化合物方向一致;零关联与 GDSC 的 276/286 之间的鸿沟,最简解释是 **GDSC 的 ln(IC50) 关联是测定特异伪影**。稿件把 PRISM 归因于"assay design(AUC vs IC50)、化合物重叠、队列组成"——但"assay-specific"恰恰就是伪影的定义,而且没有任何证据排除"GDSC 是伪影、PRISM 是真相"的相反方向。
- (c) **生长速率混杂未被真正处理**:GDSC 用的是 ln(IC50),这是 [18] Hafner 等(2016,被稿件引用)明确证明与增殖速率混杂的指标,作者推荐 GR 指标;稿件引用该文却未使用任何 GR 度量。增殖中介分析(SOBEL 法,4 基因 metagene,median 14.8%,IQR 11.9–18.9%)是同一数据上的观测中介,不能排除未测混杂;而 SI-D1 自己承认主导 NetITH 的 AP-1/Stress 模块"is a canonical proliferation-associated program"。综合起来:NetITH≈focused-gene 表达离散度/增殖轴,GDSC IC50 关联≈生长速率伪影,是比"生物学情境依赖"更简洁的假设。

**锚点**:摘要;"Cell-line drivers do not transfer"段;SI-N19 PRISM;SI-N3;SI-D1;`Supplementary_Table_13`(MAD mean |r|=0.247 > NetITH 0.219);`prism_validation.json`;方法引用 [18] Hafner 却未用 GR 指标。

**最小修复方案**:(i) 用 Hafner 的 GR50/GRmax(或 GDSC 生长数据)重算药物关联,报告 IC50 vs GR 的一致性;(ii) 将 PRISM 零关联从 SI-N19 提入主文并在 Table 2 明确标注"cell-line 耐药关联为 GDSC 测定特异",删去或改写"the GDSC resistance association is cell-line- and assay-specific"的轻描淡写;(iii) 报告 **focused-set MAD(仅 239/613 基因上算的 MAD)** 作为匹配标量基线,证明拓扑在"同基因集"上仍有增量——现在缺失这个对照,等于没有检验"网络先验在匹配输入上是否优于离散度"。

### 环节 2:两项核心负结论("neoadjuvant 反转"与"poor transferability")全部建立在不同网络构造上,违反作者自己的 four-test 协议,且"JUN-only R²=0.28"不可复现、近乎同义反复

**为什么致命**:标题的一半是 "poorly transferable",讨论的核心卖点是 GDSC 耐药 vs GSE25066 pCR 的"方向反转"和 JUN R² 0.28→0.007 的"迁移失败"。但我核对代码后发现:
- **三个数据集用了三种不同构造**:GDSC 用固定 239 基因 focused set(613 边,`run_gdsc_drug_sensitivity.py` 读 `results/focused_genes_collectri.txt`);TCGA 用 **top-300 最可变 CollecTRI 基因**(`run_tcga_validation.py` 的 `N_TOP_GENES=300`,按方差自适应挑选);GSE25066 用 **top-300 最可变基因、仅剩 62 条 CollecTRI 边**(`run_neoadjuvant_validation.py`;缓存 `gse25066_summary.json` 确认 n_edges=62、n_genes=300)。而主文 Methods 声称 "A focused set of 239 CollecTRI genes … was used for primary analyses"。因此:
  - "neoadjuvant 方向相反"(OR=1.27, p=0.13)是在 62 边/微阵列 vs 613 边/RNA-seq 两个不可比量之间比方向;
  - "JUN R² 0.28→0.007"的 GDSC 端(239 集)与 TCGA 端(top-300 集)也是不同图;
  - GDSC(median 5.70)与 TCGA(median 2.96)的 ~1.9 倍尺度差部分由构造差异造成,却被当作"生物学平台差异"来解释。
- **"JUN-only R²=0.28"的预测变量从未被定义,且与 JUN 表达无关**:主文同时声称"JUN expression itself is uncorrelated with NetITH(ρ=0.037)"和"JUN-only R²=0.28"。若预测变量是 JUN 表达,单变量线性模型 R²=ρ²≈0.001,不可能为 0.28。代码(`run_tf_combinatorial.py` L165-172)显示该 R² 是 **JUN 的边权贡献和(Σ|w|·|z_JUN|·|z_target|,即 NetITH 邻接矩阵的构造组分)与 NetITH 的 Pearson ρ 平方**——这是"用 NetITH 的部件预测 NetITH"的部分同义反复,不能作为"JUN/AP-1 regulon 在生物学上主导 NetITH"的证据。SI-N15 的"AP-1/Stress 模块贡献 ~50% 解释方差"同为样本内 R² 分解,而缓存 `module_conservation_summary.csv` 显示 TCGA 全 TF 模型 CV R² 中位数 **-0.224,28/32 癌种为负**——模块故事在样本外不成立。
- **four-test 协议自身未被遵守**:协议第 4 条是 fixed-network cross-platform recomputation,而本稿最依赖跨平台比较的两处(neoadjuvant、JUN 转移)恰恰没有固定网络。

**锚点**:主文 Methods(NetITH Computation、Within-system neoadjuvant validation);"Cell-line drivers do not transfer"段;SI-N7、SI-N15;`run_tcga_validation.py` N_TOP_GENES=300;`run_neoadjuvant_validation.py`(62 边);`run_tf_combinatorial.py` L165-172;`gse25066_summary.json`;`module_conservation_summary.csv`(r2_cv 中位数 −0.224)。

**最小修复方案**:按协议自身,在**固定 239 基因/613 边构造**上重算 GSE25066 pCR 与 JUN 转移分析(同基因集、同公式,只换平台),报告结果是否仍反转/仍塌缩;在正文明确定义"JUN-only R²"的预测变量并讨论其与 NetITH 构造的重叠;补充 TCGA 端 JUN 边权贡献的样本外(CV)而非仅样本内 R²。

### 环节 3:"拓扑贡献"被过度解读——degree-preserving null 只证明边集微调了幅度,而"286/286 全正"这一招牌方向性是表达幅度+度序列的基线性质

**为什么致命**:Construct Controls 的第一条声称"the edge set, not degree or expression magnitude alone, carries the association"。但 SI-N14(a) 自己的数字与缓存 `random_graph_null_summary.json` 显示:50 个 degree-preserving 重连网络中 **平均 281.7/286(98.5%)药物方向为正**,即方向性几乎全部由度序列+表达幅度携带;真实边集的贡献只是把 median ρ 从 0.130 抬到 0.232。而完全无拓扑的 MAD 达到 0.247(见环节 1)。三数并排:NetITH(0.232)≈MAD(0.247)>随机拓扑(0.130)——"edge set carries the association"这一句与作者自己的分解和 MAD 基准都不一致;z=3.45 检验的是 median ρ 强度,不是方向性。此外,该 null 只在 GDSC 药物维度做了,TCGA 生存、单细胞结局、neoadjuvant 均无拓扑 null;而 curated 先验本身由共调控/文献关系构建,"curated 对随机的增量"部分是构造的必然(先验边连接的基因本就共变),不能直接读作"调控参与度"。

**锚点**:Construct Controls 第一条;"edge set, not degree or expression magnitude alone, carries the association";SI-N14(a)("98.5% 方向一致"的明确分解);`random_graph_null_summary.json`(null_n_pos_mean=281.7,empirical_p_npos=0.06);`Supplementary_Table_13`(MAD mean |r|=0.247)。

**最小修复方案**:改写该句为"curated 边集在度/表达幅度之上显著提升关联强度(median ρ 0.130→0.232),但方向性(98.5%)由度结构与表达幅度携带,且无拓扑的 MAD 达到相当效应量";把 null 扩展到 TCGA 生存关联;报告 focused-set MAD 的匹配对照(与环节 1 同一修复)。

---

## 3. 替代解释清单

| 核心结论 | 替代解释 | 稿件是否排除 |
|---|---|---|
| GDSC 药物关联(286/286 正向,276 FDR<0.05) | (a) 生长速率对 ln(IC50) 的混杂(Hafner 2016;未用 GR 指标);(b) 表达离散度代理(MAD mean |r|≥NetITH);(c) 谱系/批次构成("residual lineage confounding cannot be excluded" 主文已承认);(d) 药物间相关(≈19 有效独立检验)使 276 个 FDR 大量冗余 | **未排除**;PRISM 零关联(SI-N19)与 (a)-(c) 一致而与"真实生物学效应"不一致;增殖中介 14.8% 是弱检验 |
| TCGA 生存 HR=0.83(p=0.12) | (a) 无效(I²=60% 时 FE p=0.023 不适用,RE 才是诚实值);(b) "14/26 保护"≈抛硬币;(c) 治疗异质——interaction p=0.54 不成立 | 部分排除(c);(a)(b) 即稿件立场 |
| "连续编码 NetITH 跨癌稳定(I²=0%)" | 稳定的是"无效"(continuous HR=0.964 [0.923–1.008],p=0.109 与 1 无法区分);"stable" 是给 null 加正面包装 | 未排除;主文却表述为优于 TMB 的卖点 |
| neoadjuvant pCR 方向反转(OR=1.27) | (a) 构造差异:62 边 vs 613 边、微阵列 vs RNA-seq——量不同,方向不可比;(b) 偶然(p=0.13;MD Anderson p=0.050 临界、两亚组之一) | **未排除**;违反协议第 4 条 |
| JUN R² 0.28→0.007 迁移失败 | (a) 构造差异(239 vs top-300)+ 队列内 z 标准化;(b) "JUN-only R²" 是 NetITH 构造部件的近同义反复;(c) TF 间共线导致的系数不稳定;而非"生物学不可迁移" | **未排除**;生物解释("different selective environments")是断言 |
| 空间梯度反转(Visium +0.152 vs Xenium −0.091) | (a) 两种不可比的构造(Visium:k=50 邻域共表达、8,942 边;Xenium:单细胞 |z||z′|、142 边、280 基因面板);(b) 细胞组成:B 细胞/CAF 反相关=肿瘤含量代理,未做 spot 去卷积/组成校正;(c) 单切片 n 驱动的 p 值(Xenium d≈0.27,p=2×10⁻⁹⁵) | 部分承认("single-section case studies"),但"gradient inversion"在 Results/Discussion 中被赋予解释性结论 |
| 单细胞结局 d=0.69(p=0.017) | (a) 7 个研究、不同 Favourable/Unfavourable 定义经 curator 调和(异质结局);(b) 构造敏感:co-expression 变体 d=0.22,p=0.37 不显著;(c) 版本抖动:缓存 `validation_stats.json` 显示 pooled d=0.598、仅 5 癌种,与正文 7 癌种/9 癌种(Methods)及 d=0.69 不一致 | **未排除**;稿件承认构造敏感,但以"分别报告"替代了复现要求 |
| NER 假说(组合排名、DrugComb) | (a) 4-TF LASSO 样本内 R²=0.05(SI-N7),从 5% 方差模型预测 6,175 组合的 ΔNetITH≈噪声;(b) NER-2 声称 R²=0.739 与 SI-N7 的 0.05 矛盾;(c) DrugComb p=0.75 是唯一外部检验,为 null;NER-1/3/4 的"收敛"来自同一 GDSC 矩阵,非独立证据 | **未排除**;"93% novel" 的另一面是 143/154 预测无法被任何外部数据检验 |

---

## 4. 次要弱点

1. **摘要"11,069 tumours"不准确**:Methods 明确 11,069 含 737 个 matched normals(9,702 原发肿瘤)。"tumours" 一词超出数据。
2. **癌种数不一致**:SI-N11 说 7 癌种,Methods 说 9 癌种(iCCA、HCC 只在 Methods);缓存仅 5 癌种条目。
3. **"NetITH 跨癌稳定(I²=0% vs TMB 70.2%)" 的包装问题**:两个 I² 来自不同编码(tertile vs continuous Z-score),主文已承认,但 Discussion 仍将其作为优点陈述;且"稳定"的是无效效应。
4. **"JUN-only R²=0.28" 与 4-TF 模型数字链混乱**:主文"rising to 0.60 with all focused TFs under LASSO"、Fig 3E"4-TF LASSO nested-CV 0.04"、SI-N7"in-sample Lasso R²=0.05"、NER-2"LASSO R²=0.739"——四个数字无法互相推导,读者无法重建。
5. **缓存内一致性问题**:`mad_purity_summary.json` 含字段 `gdsc_drug_raw_fdr_lt_005: 0`(与 R 表 276 冲突,疑为过期字段);`validation_stats.json`(d=0.598)与正文 d=0.69 不一致;DrugComb summary CSV 显示 `drugcombdb_available=False, 0 matched` 与正文 11 对不符——这些缓存残留与"every number recomputed"的声明并存,说明版本治理仍有漏洞(尽管 SI-N11/SI-N17 已诚实披露两处 superseded 值)。
6. **Egger 检验无解读**(p=0.898 未解释;对 26 癌种单研究 meta 意义有限)。
7. **IMvigor210 响应 OR 置信区间极宽**[0.39–1.16],MV 仅 n=205 完整病例;主文与 ED Table 2 的 OR(0.88 vs 0.91)来自不同模型,未注明。
8. **four-test 协议无形式化**:无决策阈值、无对已知好/坏描述子的校准验证,"distilled protocol" 目前是叙事装置而非方法学贡献;degree-preserving null 与纯度检查在同类网络熵文献中已是常规实践。
9. **GSE131907 伪时序**:主文/摘要未提,SI-N11 诚实披露早期强阳性(ρ=+0.237,p=5×10⁻¹³)因"非规范管道"被推翻——好透明,但也再次说明该指标对管道细节极端敏感。

---

## 5. 必须修改项(Must-fix)

1. **用 GR 度量(或 GDSC 生长数据)重算药物关联**,并报告 IC50 与 GR 的一致性;否则删除/降格"286/286 方向一致"的因果性表述。
2. **将 PRISM 零关联写入主文/Table 2**,明确"GDSC 耐药关联是测定特异、未在其他独立筛选复现",而不是藏在 SI-N19。
3. **在固定 239 基因/613 边构造上重算 GSE25066 pCR 与 JUN 转移分析**(遵守自身 four-test 协议);若反转/塌缩消失,必须重写标题与核心叙事。
4. **定义"JUN-only R²=0.28"的预测变量**;若为 JUN 边权贡献和,须声明其与 NetITH 构造的重叠,并删除"JUN/AP-1 regulon 主导 NetITH"的生物学断言。
5. **报告 focused-set MAD(239/613 基因)匹配基线**;改写"the edge set … carries the association"一句以匹配 null 的 98.5% 方向性分解与 MAD 效应量。
6. **统一主文与代码的构造声明**(239 focused vs top-300),在 Methods 逐数据集写明构造,并解释尺度差(5.70 vs 2.96)的构造成分。
7. **统一 NER-2 R²**(0.739 vs 0.05);若排名来自 R²≈0.05 的模型,须明示预测为噪声级并删去"top combination"表述。
8. **统一单细胞 compendium 数字**(d=0.69 vs 缓存 0.598;7 vs 9 vs 5 癌种;113 vs 107 患者)。
9. **修改摘要"11,069 tumours"→"11,069 samples(9,702 primary tumours)"**。
10. **清理过期缓存字段**(mad_purity、DrugComb summary、validation_stats),使"22 项一致性检查"覆盖这些文件,否则 reproducibility 声明与产物矛盾。

---

## 6. 置信度

- **高置信**(代码/缓存核实):MAD≥NetITH 效应量(Supp Table 13);PRISM 零关联(prism_validation.json);null 98.5% 方向性、empirical p_npos=0.06;TCGA top-300 vs GDSC 239 构造差异;GSE25066 62 边/300 基因;TCGA 全 TF 模型 CV R² 中位数 −0.224(28/32 负);增殖中介 14.8%;meta HR 0.827/p=0.121/I²=60%;药物 FDR 276(R 表)。
- **中高置信**:"JUN-only R²=0.28"为 JUN 边权贡献和的 Pearson 平方(代码定位,但正文从未定义,无法 100% 还原其 0.28 的精确输入集)。
- **中等置信**:缓存 d=0.598 与正文 0.69 的差异(可能是已披露的版本更替残留,需要作者确认终版产物)。

---

## 7. 初步建议

**Major revision**(倾向 major_revision 边缘,若 3 号 Must-fix 重算后反转/迁移结论不成立,则应为 **reject** 建议,理由见第 9 节)。

理由:稿件在"诚实报告负结果"上的努力是真实且罕见的(PRISM、DrugComb null、purity 对照、superseded 值的披露都值得肯定),但**目前文本的两项核心负结论(GDSC↔GSE25066 方向反转;JUN 迁移失败)及其"情境依赖/不可迁移"标题均建立在未固定网络的跨平台比较上**,而"药物维度"这一唯一的强信号在匹配基线(MAD)与独立验证(PRISM)面前无法立足。不经过 1、3、4、5 号 Must-fix,稿件不能进入审稿流程;但这些修复在原则上是可执行的,故不直接判 reject。

---

## 8. 我会向编辑提的 3 个尖锐问题

1. **如果在一个零拓扑成本的标量(expression MAD,mean |r|=0.247)上,GDSC 药物关联的显著数量(272/286 vs 276/286)与方向一致性(均 286/286)持平甚至更强,且唯一独立药物筛选 PRISM(1,482 化合物)显示 median ρ=0.002、零 FDR<0.05,那么 NetITH 在药物维度上增量科学主张是什么?** 摘要把"276 FDR<0.05"作为首要发现呈现,这个数字是否已构成对读者的误导?

2. **"方向反转"(GDSC 耐药 vs GSE25066 pCR)与"迁移失败"(JUN R² 0.28→0.007)分别是在 613 边/RNA-seq 与 62 边/微阵列、239 基因与 top-300 基因的不同构造上计算的——作者自己的 four-test 协议第 4 条要求 fixed-network recomputation,而这两处恰恰未固定网络;既然协议是本文声称的方法学贡献,本文是否满足了自己的协议?若不满足,反转与迁移是否应被解释为测量不一致而非生物学?**

3. **如果去掉 four-test 协议(一个无决策阈值、无校准验证的"distilled checklist",其组成项在既有网络熵文献中均为常规实践),本文剩余的核心贡献是什么?** 一个在药物维度被 MAD 匹配、在临床维度全部不显著(生存 p=0.12、pCR p=0.13、ICI p=0.36)、在外部验证中全部为 null(PRISM、DrugComb)的负结果表征,是否符合 Nature Computational Science Article 的"computational discovery"标准,还是更适合方法学短报/预印本?

---

## 9. 明确区分:可修复的修订项 vs 可能致命的设计缺陷

### 可修复(修订项,原则可执行)

| 项目 | 修复 | 失败后果 |
|---|---|---|
| 缺失 matched baseline(focused-set MAD) | 补算 239/613 基因 MAD 的匹配对照 | 若增量消失,药物章节需降格为"离散度的图版本" |
| 未用 GR 度量 | 用 Hafner GR50/GRmax 重算 | 若 IC50 关联消失,Table 2 第一行作废 |
| PRISM 零关联的呈现 | 提入主文并改写因果语气 | 无(诚实性修复) |
| 构造不一致(239 vs top-300;62 边) | 固定网络重算 neoadjuvant 与 JUN 转移 | **若反转/塌缩消失,标题与核心叙事需重写——半致命** |
| "JUN-only R²" 未定义/近同义反复 | 明确定义预测变量,声明构造重叠 | 机制解释章节(AP-1 主导)需删除 |
| NER-2 R² 矛盾(0.739 vs 0.05) | 统一并明示模型能力 | 假说生成章节失去量化支撑 |
| 单细胞 d/癌种数/缓存不一致 | 统一终版数字并清理缓存 | reproducibility 声明受损 |
| 摘要"11,069 tumours" | 改为 samples | 无 |
| 四测协议的形式化 | 加决策规则与校准演示 | 协议沦为通用建议(见下) |

### 可能致命的设计缺陷(若成立,修订无法挽救)

1. **GDSC 药物关联是 IC50 生长速率伪影 / 表达离散度代理**:若 GR 重算或 PRISM 一致性检验确认,则"276/286 正向"是伪信号,"情境依赖"失去第一性前提,摘要与 Table 2 的主体崩塌——这由 SI-N19 的零关联和 MAD≥NetITH 的既有数字强烈暗示,是最大的致命风险。
2. **跨平台"情境依赖/不可迁移"在固定网络下不成立**:若 62 边→613 边重算后 pCR 方向不再反转、JUN R² 不再塌缩,标题的两半("context-dependent""poorly transferable")都是构造伪影,稿件退回为一个"被 MAD 匹配的熵描述子的负表征",NCS Article 门槛(计算发现+普适教训)达不到。
3. **four-test 协议不是实质方法学贡献**:若协议只是"随机网络 null+标量基线+混杂检查+固定网络重算"的通用良好实践汇编(无形式化、无验证),则 cover letter 宣称的三大卖点之二(协议、量化警告)退化为叙事;稿件变成"负结果表征"单卖点,编辑部定位价值大幅下降。

---

## 附:核实记录(供作者对质)

- `Supplementary_Table_13_gdsc_ith_benchmark_summary.csv`:NetITH 276/286 FDR、mean |r|=0.219;MAD 272/286、mean |r|=0.247;两者均 286/286 正向。
- `results/control/prism_validation.json`:n_lines=488,median_rho=0.0022,n_rho_pos=759/1482,n_fdr05=0。
- `results/control/random_graph_null_summary.json`:real_median_rho=0.2318,null_mean=0.1301(SD 0.0295),null_n_pos_mean=281.7,empirical_p_npos=0.06,n_rewire=50。
- `scripts/01_core/run_tcga_validation.py`:N_TOP_GENES=300,按方差取 top-300 CollecTRI 基因。
- `scripts/06_clinical/run_neoadjuvant_validation.py` + `results/neoadjuvant/gse25066_summary.json`:n=306,n_pcr=57,OR=1.271[0.931–1.736],p=0.131,n_edges=62,n_genes=300。
- `scripts/03_drugs_ner/run_tf_combinatorial.py` L165-172:`r2_jun_simple = pearsonr(tf_act_df['JUN'], netith)²`,其中 tf_act 为 JUN 的 Σ|w|·|z_TF|·|z_target| 边权贡献和。
- `results/tcga/module_conservation_summary.csv`:r2_jun 中位数 0.007;r2_full 中位数 0.391;r2_cv 中位数 −0.224,28/32 癌种为负;n_samples 36–766。
- `results/control/mediation_bootstrap.json`:median_prop=0.1483,IQR 0.119–0.189,n_ind_ci_excl0=274。
- `results/tcga/multicancer_meta_analysis.csv`:k=26,n=9,633,events=3,073,RE HR=0.827[0.651–1.051],p=0.121,I²=60.0%,HK p=0.130,Egger p=0.898,LOO 0.790–0.885。
- `results/gdsc/gdsc_drug_netith_correlations_r.csv`:286 药物,FDR<0.05 计数=276,正向=286。
- `results/scrnaseq_validation/validation_stats.json`(归档脚本产物):pooled d=0.598,p=0.017,仅 5 癌种条目(13/19/21/36/18 患者),n_cells=24,943,n_patients=113——与正文 d=0.69、7 癌种不一致。
- `results/control/mad_purity_summary.json` 含过期字段 `gdsc_drug_raw_fdr_lt_005: 0`(与 R 表 276 冲突)。
