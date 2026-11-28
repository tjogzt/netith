# 投稿就绪核对(Bioinformatics / OUP)— 2026-11-27

依据:本地交付件实测 + 期刊公开指南(OUP 页面被 Cloudflare 拦截,以下用归档/镜像条款并标注"待官网确认")。

## A. 已通过(证据)

| 项 | 状态 | 证据 |
|---|---|---|
| 交付件齐全 | ✅ | 正文 md/pdf/tex(docx 保留)、SI md/pdf/tex、Cover Letter tex/pdf、manifest、reporting summary、AI disclosure |
| 图形质检 | ✅ | `verify_r_figures.py` 19/19(8pt、300dpi、尺寸);Fig3/FigS7/FigS10 几何目检:无越界、无可见重叠(仅剩 0.3–0.4 pt 行距级差异) |
| 数据一致性质检 | ✅ | `verify_consistency.py` 23/23 全过 |
| 摘要结构 | ✅ | Motivation / Results / Availability and implementation / Contact / Supplementary information 五段齐备 |
| 声明齐备 | ✅ | Data availability、Code availability、Author contributions、Competing interests、Funding、Ethics 均在正文;通讯作者邮箱与 ORCID(0009-0001-0779-2245)在标题页 |
| SI 完整性 | ✅ | 15 张补充图全部有图注且主文均引用;Supplementary Table 1–28 全部有编号;15 个图像文件引用均存在 |
| 参考文献 | ✅ | 60 条,编号连续(正文 1–47 + SI 48–60 口径) |
| 期刊名一致 | ✅ | 正文/SI/Cover Letter 无 Genome Biology / NCS 残留 |
| Cover Letter 要素 | ✅ | 期刊名 Bioinformatics、非重复投稿声明、Funding、无利益冲突、建议审稿人、Methods 类型 |
| 哈希清单 | ✅(已重生成) | `scripts/08_tests/regen_sha256_manifest.py` → `SHA256_MANIFEST.txt`(167 条,含 latex_final 与 md 源) |
| PDF 构建 | ✅ | legacy 25/40 页、journal 44/59 页,0 缺字(legacy 保留 hyperref 书签警告,仅影响书签) |

## B. 待决缺口(按投稿阻断程度排序)

### G1. 摘要超长(高)
- 实测 **345 词**(去掉粗体小标题亦 337);Cover Letter 自述 "~287 words",两者均与正文不符。
- OUP Bioinformatics 采用五段式结构化摘要;可检索到的 *Bioinformatics*(ISSN 1367-4803)归档指南写明 "structured abstract … a maximum of 150 words is recommended"(2004 版;现行页面被拦截,需官网确认)。即便按宽松的 250 词,当前仍超。
- 处置建议:压缩到 **≤200 词**(若官网仍为 150 则再压);建议保留:MOTIVATION 1 句、RESULTS(核心数字 286/276、0.0019、HR 0.83/0.12、OR 0.86/0.29、0.28→0.126、DrugComb p=0.75、four-test)、Availability/Contact/Supplementary information 原样。**附录 A 给出 205 词草稿待批**。

### G2. 正文没有 Introduction 章节(高)
- 章节序列为 ABSTRACT → RESULTS → DISCUSSION → Online Methods;无 INTRODUCTION。
- Cover Letter 却写 "Main text: Introduction through Discussion" —— 自相矛盾。
- 处置建议(二选一):(a) 在 RESULTS 前补 1–2 段 Introduction(~250 词,选题缺口 + 本文定位 + 三项预指定问题);(b) 把 Cover Letter 改为 "Abstract through Discussion" 并保留现状。建议 (a),更符合 OUP 结构预期。

### G3. Zenodo DOI 仍为占位符(投稿阻断)
- `DATA_PACKAGE_MANIFEST.md` 与 SI(表格清单段)各 1 处 "Zenodo DOI placeholder / DOI to be inserted"。
- 处置:需先完成 Zenodo 冻结存档;拿到 DOI 后我替换两处并在 Data Availability 中回填。**此步需你操作账号/授权。**

### G4. Cover Letter 需更新(中)
- 日期仍是 **September 14, 2026**(今日 2026-11-27)。
- 自述 "abstract: ~287 words"(实测 345;改摘要后需同步)。
- 正文 740 词(偏长,建议压到 ~450–550 词,删去与正文重复的方法细节)。
- 未含 **AI 使用披露**句(OUP 要求披露生成式 AI 的使用;仓库有独立 `AI_use_disclosure.md`,但信中没有提及)。

### G5. 正文缺少 Acknowledgements / AI 使用声明(中)
- 正文无 Acknowledgements 段,也无 AI 使用声明;仓库仅有独立文件 `results/submission/AI_use_disclosure.md`(内部留痕口径,非期刊声明)。
- 处置建议:在 Competing interests 前加一段:"Acknowledgements. We thank …; Generative AI (large language model) assistance was used for language editing and code drafting; all analyses, interpretations and the final text were verified by the authors."(措辞待你定;若期刊要求具体到工具/用途,可按 disclosure 文件细化)。

### G6. 篇幅口径待官网确认(低–中)
- 实测:Results 3,604 词 + Discussion 2,201 + Online Methods 2,939 = **8,744 词**(另图注 822 词、参考文献 1,272 词)。OUP Bioinformatics 对 Original Paper 有页数/篇幅期望(常见 ~8–10 印刷页),当前 4 主图 + 60 文献的体量可能接近上限。
- 处置:确认官网限制;若超,优先压缩 Online Methods(可下沉 SI)而不动 Results/Discussion 论点。

## C. 建议执行顺序
1. G3 Zenodo 存档(你)→ 回填 DOI。
2. G1 摘要压缩(我出稿 → 你批准)。
3. G2 补 Introduction(我起草 → 你批准)。
4. G4/G5 文案更新(日期、字数自述、AI 声明、Acknowledgements)。
5. 全链重建(4 份 PDF)+ 重生成 SHA256 + 终检(verify 19/19 与 23/23)。

---

## 附录 A. 摘要压缩草稿(205 词,待批准)

**Motivation:** Transcriptomes differ not only in abundance but in how transcription-factor–target interactions are engaged, and network-state scores have proliferated faster than their mathematical characterization. A score intended for cross-system use should be characterized against explicit null expectations before being advocated as a biomarker.

**Results:** We define NetITH, the von Neumann entropy of a sample-specific Laplacian on a curated CollecTRI TF–target graph (239 nodes) with cohort-level expression weights, and characterize it in 1,013 cell lines, 11,069 tumour and matched-normal samples, and 31,777 single cells. NetITH passes topology-null and confounding tests, only partially satisfies a scalar-baseline test, and fails a fixed-network transfer test. Its drug-response association — higher NetITH with higher ln(IC50) across all 286 GDSC compounds (264/286 after lineage adjustment; 276 FDR<0.05) — is readout-specific, matches an expression-dispersion baseline in strength (incremental R² 0.0019) and shows no DrugComb enrichment (p=0.75). TCGA survival is directionally protective but inconclusive (HR=0.83, p=0.12); a neoadjuvant cohort shows no association under fixed-network recomputation (OR=0.86, p=0.29); *JUN*-only R² attenuates from 0.28 to 0.126 in tumours. NetITH is a characterized regulatory-graph score, not an intratumoural-heterogeneity biomarker; its transferable contribution is a four-test reporting protocol.

**Availability and implementation:** Code (R and Python): https://github.com/tjogzt/netith; data on Zenodo (DOI in Data Provenance).

**Contact:** zhutao@tjh.tjmu.edu.cn

**Supplementary information:** Supplementary data are available at *Bioinformatics* online.

---

## 审稿驱动重构执行(2026-11-27,按审稿包与用户授权执行)

| 项 | 状态 | 落地内容 |
|---|---|---|
| G1 摘要 | ✅ | 210 词(五段式),保留全部核心数字;Cover Letter 自述同步 210 词 |
| G2 Introduction | ✅ | 新增 272 词、3 段(缺口—做法—三项预指定问题) |
| G3 Zenodo DOI | ⏳ 待用户 | 数据/代码清单已改为 accession/identifier 级;Zenodo 冻结后回填 DOI |
| G4 Cover Letter | ✅ | 重写:Original Paper、日期 2026-11-27、~500 词、AI 披露、format-free 说明、display items 更新 |
| G5 声明 | ✅ | Acknowledgements + AI 使用声明在正文 |
| G6 篇幅 | ✅ | 主文(Intro+Results+Discussion+Methods summary,排除声明/图注/参考文献)≈4,920 词,符合 Original Paper ~5,000 词指南;Methods 细节下沉 SI-M4(2,463 词) |

**审稿修复(科学表述)**
- 定位:标题/摘要/正文改为 characterized descriptor + four-test evaluation checklist;协议降级为 provisional checklist,新增 Table 2(每项检验的 estimand/设计/判据/状态),原边界表改为 Table 1。
- 构造:两种 Laplacian 共同报告;删除 not a tuning decision but a precondition 矛盾;dynamic-range 理由按 laplacian_comparison.json 重写;符号分解重标为 nested constructions(random-sign 0.006 → unsigned 0.174 → signed 0.232;25%/72% 对比并注明不可加),SI-N14e/S4 图注同步。
- Test 4:重定义为 external-system transfer;GSE25066 OR 1.27→0.86 与 JUN refit(0.28→0.126)移出 Test 4,作为构造/定义敏感性;冻结系数迁移以 ρ=−0.06 为准。
- 一致性修复(20 项):Fig1 positive-control 矛盾、12,687→12,082、MAD-800 277/272 口径、扰动-药物 −0.311/283、4-TF R² 0.739→0.05/0.71/0.04、compendium 9/7、0.232/0.235 标注、Table 28→21(去重)、equation 1、S16/占位符/Former Fig note 清理、SI-D2 四限、GDSC microarray 标注、31,777 细胞口径等。

**合规**
- Original Paper 定位;主文词数达标;ML 报告子节;数据可用性改为数据集清单(accession/identifier,声明 [dataset] 参考文献在格式阶段补全);代码 GitHub tag + reviewer archive(代码 Zenodo DOI 于格式阶段补);摘要 210 词(五段式;OUP 摘要长度限制未取回,若投稿系统有 150 词硬限需再压)。
- SI:新增 SI-M4 Detailed Online Methods;Supplementary Tables 1–27(Table 28 与 21 重复已合并);图 15、表 27、S1–S27。

**构建与验证**
- canonical PDF:MANUSCRIPT_DRAFT.pdf(20 页)、Supplementary_Information.pdf(43 页)、Cover_Letter.pdf(2 页);正文两端对齐(2026-11-28 按用户要求由 \raggedright 改为 justified+microtype),0 缺字、0 Overfull hbox。
- verify_consistency.py 23/23;R 图 19/19 未受影响。
- latex_final/* 标记为 style draft(见 results/submission/latex_final/README_STATUS.md),待 acceptance 用期刊模板重生成。
- SHA256 清单重生成(167 条)。

**遗留需用户/后续处理**:①Zenodo 冻结存档并回填 DOI(数据+代码);②若期刊摘要硬限 150 词需再压缩(现 210 词);③acceptance 后按 OUP 模板重排 latex_final 并把数据集引用转为 [dataset] 条目;④建议用户通读压缩后的 Results/Discussion(约 −1,000 词),确认未损科学要点。

---

## BioHex 六合独立审查(2026-11-28,四轮收敛至 CONSISTENT)

在压缩重构完成后,用 BioHex 六合团队(6 个 OpenRouter 模型 + leader,主 agent 最终裁决)对
主文稿/SI/封面信做了四轮独立一致性审查,全部档案在 `results/biohex_runs/`:

| 轮次 | 审查对象 | 出席 | 结论 | 费用 |
|---|---|---|---|---|
| 第 1 轮 | 重构后初版(D1–D27 为修复目标) | 5/6(nvidia TLS 失败) | 4×INCONSISTENT + 1×CONSISTENT WITH MINOR NOTES → 不通过 | $0.7606 |
| 第 2 轮 | D1–D27 修复后 | 5/6(kimi 空输出) | 4×CONSISTENT WITH MINOR NOTES + 1×INCONSISTENT → 修复 R1–R16 | $0.6926 |
| 第 3 轮 | R1–R16 修复后 | 5/6(glm 无结构输出) | 2×CONSISTENT + 3×CONSISTENT WITH MINOR NOTES,无 INCONSISTENT | $0.5906 |
| 第 4 轮 | R17–R21 证据级修复后 | 3/3(deepseek/xai/mistral) | **3×CONSISTENT** | $0.2564 |

合计 $2.3002 / 1,721,374 tokens。关键裁决(均先回源核验再采纳):符号分解、SR 头对头 0.217、
MAD-800 277、SVD 熵误差 0.022 bits、SI-M4 旧文本(RNA-seq/4–7-bit/9-vs-7 癌种)、Test 4 口径、
图编号/指针(S6C→S4D、Table 7=656、S8 CERES→Chronos)、TF-activity 三重数值标注、空间
Moran's I/block-permutation 等。每轮 final-report 与 transcript 入库;各轮缺席均如实记录
(未把缺席当同意)。最终第 4 轮全体 CONSISTENT:包内一致,可作 Original Paper 投稿。

剩余非文本事项(不变):Zenodo DOI 需用户冻结存档后回填;acceptance 后按 OUP 模板重排
`latex_final`;Fig. S1 图注可选择性标注 radial p 为 nominal(正文/SI-N12 已给 block-permutation 限定)。


---

## 审稿后修订(2026-11-29,按学术审稿建议执行)

按 `review_package_2026-11-29/REVIEW_PACKAGE.md` 的三席意见与取证审计,已完成:
- **R1-M5 lineage 校正分析**(新脚本 `scripts/02_controls/run_lineage_adjusted_gdsc.py`):raw median ρ=0.230(277/286 FDR<0.05)→lineage-adjusted median partial ρ=0.052(IQR 0.030–0.080),267/286 positive,仅 5/286 FDR<0.05;已写入 abstract/Results/Table 1/SI-N3/CL。
- **构造 caveat**(R1-M1/R2-M3)写入 abstract/Intro/Limitations;清单降级为 **four-test audit list illustrated on one score**(标题/摘要/正文/CL),加入 ROC AUC=0.4 与"control panel 只校准方向检测"说明。
- **可读性**(R3):Definition 增加操作化解释(谱分散;最大熵 log₂239≈7.9 bits;GDSC/TCGA 范围差异来源)与命名说明;摘要/引言重写并补齐引用(58/58 refs 全被引,引言不再零引用)。
- **单细胞归属**(R1-M2)改为 NetITH_E 并标注 p/CI 口径;**复现重叠**(R1-M3)披露 GSE72056/GSE115978 为 compendium 成员;**null 标签**(R1-M6)改为 joint topology+sign null / rank-equalized (scale-free);benchmark/census caveat 加入。
- **包装/合规**:S2/S10 正文引用;SI Contents 顺序与 SI-N21 位置修正;内部流程标签/过时句删除;IMvigor/Table 1/Fig 2B/900 子集/Hlog₂n 等 minor 修复;CL 长度声明改为 ~5,470 词(诚实口径),摘要 242 词。
- **构建**:MS 21 页 / SI 43 页 / CL 3 页,0 缺字, justification 保留;consistency 23/23;SHA 清单 170 条。
- **仍余**:[dataset] 引用与代码 Zenodo DOI 待格式/用户阶段;R1-M1 的 selection-adjusted null 与 Test-4 冻结参数校准等larger re-analysis未执行(已在 Limitations/清单中明示)。
