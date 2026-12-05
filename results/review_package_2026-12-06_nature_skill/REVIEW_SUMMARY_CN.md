# NetITH 稿件 Nature-style 审查摘要（中文）

**审查日期** 2026-12-06
**审查方式** nature-reviewer 技能模拟的 reviewer-style 评审。三位审查者在相互隔离的上下文中独立审阅同一份稿件、SI 与 cover letter。本文件是中文摘要，完整三份报告见 `R1_report.md`、`R2_report.md`、`R3_report.md`，综合意见见 `CROSS_REVIEW_SYNTHESIS.md`。

## 总体结论

三项独立报告均认为，这是一项**透明、控制设计扎实但范围有限的单分数边界刻画**，不是 Nature 级别的 broad-interest 概念或方法突破。

- **Reviewer 1**（技术有效性与统计推断）：**"目前证据不足以建立核心主张"**。3 个 blocking 问题：跨队列构造不可比（R1-M1）、panel/外部迁移结论不成立（R1-M7）、四项审计清单尚未校准（R1-M8）。
- **Reviewer 2**（原创性与 prior-work 定位）：**"有前景但 broad-interest 论证不足"**。唯一 blocking 问题：Test 4 外部迁移测试设计不成立（R2-M3），不能用 "fails transfer" 作为 headline。
- **Reviewer 3**（跨学科读者与可读性）：**"有前景但 broad-interest 不足"**，对 bounded negative claims 不设 blocking。主要问题：领域级前提未证实（R3-M1）、审计清单不可操作/未验证（R3-M2）、阳性关联表述过强（R3-M3）、非专业读者难读（R3-M4）、数据/代码尚未真正公开（R3-M5）、临床转化材料过度延伸（R3-M6）。

## 共识 strengths

1. 对 outcome-chosen construction 的披露罕见且诚实。
2. construct-control 套件非常全面（层级保持 null、sign permutation、amplitude-equalized、随机子网、purity/depth 等）。
3. 阴性/零结果完整报告，不隐藏。
4. matched signaling-entropy（同节点同边）与 published SCENT（自身 scaffold）对照做得对。
5. Discussion/Limitations 的 claim moderation 很好。
6. 可重复性设计思路正确（tagged code、checksums、双语言实现），只是尚未真正公开可验证。

## 共识 blocking concern

**CB1 外部系统迁移结论与跨队列构造可比性**（R1-M1、R1-M7；R2-M3；R3 同意迁移框架不成立但不将其列为 bounded case 的 blocking）：

- 分数按队列内 z-score 归一化，外部重算的 reference moments 未统一说明；节点数在 224/235/213/224/266 之间变化。
- 迁移测试使用的 4-TF 模型 out-of-fold R² 约 0.039，本身没有 in-system predictive validity；neoadjuvant 又更换了 endpoint；独立重算 PRISM NetITH 与 GDSC NetITH 仅 ρ=0.43，不是同一测量。
- 因此 "fails an external-system transfer test" 过强；应改为 "no evidence of transfer of a moderate-or-larger effect under tested conditions"，并重新定义 Test 4。

## 其他 consensus major concerns

1. **四项审计清单未校准/不可操作**（R1-M8, R2-M2, R3-M2）：expanded panel sensitivity 0.5（95% 下限 0.10）、specificity 1.0；两个新增 positive 未迁移；Test 2 specificity 0.57；Test 3 未扩；summed pass/fail ROC AUC 0.4。R1 认为 blocking，R2/R3 认为 non-blocking major。需要 pre-specified protocol + 匹配 comparator 验证，或明确降级为 retrospective checklist。
2. **阳性关联表述与 selection-adjusted p 的解释过强**（R1-M2, R2-M4, R3-M3/R3-M9）：selection 99% 选择 unclipped signed construction，从未选择声明的 ±3 primary；normalized construction null。Title/Summary/Highlights 仍像在说 robust positive core。应改为 conditional observation。
3. **"scaffold 决定 sign" 归因过早**（R2-M5, R1-M1/M5）：matched comparator 共享节点/边但不共享 weighting；SCENT 同时改变 scaffold、实现、weighting、gene coverage。更稳妥的结论是 construction-dependent，需要 factorial comparison。
4. **原创性/领域前提**（R2-M1, R2-M6, R3-M1, R2-m12）：分数是既有 spectral/signaling-entropy 的变体；matched functional 已复现 ~相同关联；"most scores are proposed as biomarkers" 没有 survey 支持；"mathematical characterization" 没有解析结果。
5. **数据/代码可重复性承诺未兑现**（R2-M7, R3-M5/R3-M6）：Zenodo DOI/license 尚未提供；Code Ocean link 占位；purity matrix 不可复现；SI-N16 与 SI-N19 的 PRISM 可得性叙述矛盾；"reproducibility from raw data to every figure" 过强。
6. **非专业读者可读性弱**（R3-M4，R2/R1 同向）：正文长、技术密度高、hedging 重复；核心 boundary matrix/audit list 没有 workflow figure/Box。
7. **临床/转化材料扩大 scope**（R3-M6, R2-m7）：临床结果均为 null/exploratory，nomogram/decision curve 未验证，NER 未实验验证；建议压缩或移入明确 bounded section/SI。

## 单 reviewer 但重要的 major concerns

- R1-M3：两个 null design centre 不同、draw 数不等、real value 接近 canonical null 边缘。
- R1-M4：286 drugs 高度相关（约 19 个有效独立检验）；276/286 与 286/286 是描述统计，不是 286 次独立复制。
- R1-M5：normalized Laplacian CV=0.0014，其 null 可能是退化 artifact；MAD 比较没有 paired uncertainty。
- R1-M6：lineage 分解没有 variance component/ICC/per-lineage slopes，"largely between lineages" 未量化。
- R1-M9：survival 多 specification 无预指定层级；fixed/random effects 结论不同；per-cancer 未多重校正；TMB 对比依赖 I²=0% shrinkage artifact。
- R1-M10：perturbation 分析在 reduced gene set 上进行，部分库不靶向 JUN/FOS/ATF3，"mechanistic validation" 过强。
- R2-M6：没有真正数学刻画；clipped spectrum 不是严格 von Neumann entropy；score reference-cohort-normalized。

## 共识 minor 修正重点

- 统一术语（clipped spectral entropy vs von Neumann entropy；audit list/checklist/protocol）。
- 建立 number/version ledger，至少修正：Take-home "seven expression signatures" vs 11；Experimental procedures "five z-clip/sign constructions" vs 6；PRISM 1,448 vs 1,482 两条分析；top-1,000 R² 多处精度；98.3 vs 98.5 等。
- 定义 "EL"、Figure 2A 改用 primary per-SD specification、800-TF scaling claim 补分析或删除。
- spatial p 值全部标注 descriptive；IMvigor210 OS 标 unadjusted exploratory；nomogram/decision curve 移 SI。
- 增加 dataset-level governance、spatial accessions、DOI/license。
- 用 neutral provenance wording 替换 SI 中 reviewer-response artifacts。
- 增加 workflow Box/Figure 展示 four-test audit list。

## Broad-interest readout

三位审查者均认为：当前稿件更适合作为 **specialist/data-science case study**（比 Nature broad-interest 更接近当前 *Patterns* 定位），主要读者是 network science、cancer pharmacogenomics、TF/GRN methods 和 reproducibility 研究。有临床转化读者价值很低。若目标仍是 Nature-style，至少需要：领域前提的证据、可操作且验证过的 audit list、非专业读者可读的主文、以及真正公开的 code/data。

## 最优先修改（按顺序）

1. 修正/重定义 Test 4 与 "fails transfer" 表述；用 equivalence/formal test 替代当前推断。
2. 把阳性关联改为 conditional observation；重写 title/Summary/Highlights；修正 selection-adjusted p 解释。
3. 校准或降级 four-test audit list；pre-specify protocol，matched comparator，equal draws，报告 sensitivity/specificity 置信区间。
4. 统一跨队列 scoring rule（z-score reference、node set、normalization），再称 "frozen-construction"。
5. 公开 code/processed data（DOI + license + accessions），增加 analysis-status/provenance table，调和所有数字。
6. 重构主文可读性，压缩/分流 clinical、NER、spatial 材料，突出 boundary matrix 与 audit list。
7. 补充或软化领域级 adoption premise 与 prior-work positioning。

## 文件

- `REVIEW_PACKAGE.md`：完整包索引
- `REVIEW_REPORTS_COMBINED.md`：setup + 三份报告 + synthesis + risk + QA 的合并文件
- `R1_report.md`、`R2_report.md`、`R3_report.md`：逐字冻结的独立报告
- `CROSS_REVIEW_SYNTHESIS.md`：交叉综合
- `RISK_UNSUPPORTED_CLAIMS.md`：不支持/过强声明与内部不一致清单
- `POST_REVIEW_QA.md`：隔离、冻结、校准与证据核验记录
