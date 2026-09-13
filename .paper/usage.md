# .paper 使用留痕

## 2026-09-10 · ARS 5 席位面板审稿执行（Minor Revision 条目落稿）

- 环节：阶段 B/C｜研究推进（正式面板审稿、审稿意见执行、S9 重算、投稿包重建）
- 辅助级别：构思讨论 + 分析执行 + 成句生成（全部修改条目源于面板报告且逐条批准）
- AI 承担：academic-paper-reviewer v1.11.1 全流程（Phase0 领域分析 + 5 席报告 + 编辑综合，
  产物 reviews/netith-review/ars_5seat_panel/）；编辑决定 Minor Revision 的 must_fix×3 +
  should_fix×8 执行；S2 增殖关联新分析（GSE25066 实测）；S9 验证版重连重算（SR p=0.137/
  DNE 0.059 边际）+ activity 500 抽稳定化 null（p=0.114）；三文档重编译 + checksum 重建
- 用户决定：面板审稿请求 + "请继续"（执行批准）；期刊终选仍待风险协商会
- 产物：ars_5seat_panel/（7 文件）、gse25066_prolif_power.json、null_activity_500draws.json、
  run_null_activity_500.py、D-74
- 披露提示：本阶段 AI 辅助属构思讨论+分析执行级；投稿前按期刊政策在 AI 声明中如实列明

## 2026-09-10 · 四方第5轮辩论与四步协议普查执行

- 环节：阶段 B/C｜研究推进（期刊辩论、系统基准分析执行、稿件整合、投稿包锁定）
- 辅助级别：构思讨论 + 分析执行 + 成句生成（新段落均基于实测产物数字，作者审核框架内落地）
- AI 承担：三方辩论（journal 议题，3 轮，c 末轮空输出按预案 a+b+主席裁决，
  产物 reviews/four-way-team/round5_journal_verdict.md）；四步协议描述子普查
  （7 描述子×4 测全链实测，scripts/02_controls/run_descriptor_census.py，
  FigS6）；后续 A（NetITH 同款重连 null，run_control_netith_census_rewire_null.py）；
  稿件事实修正（SR scaffold 描述）与 Discussion 重构（普查校准/readout 普适性/
  为何不用 Shannon/GSE25066 披露）、SI-N20/SI-M3/FigS6 集成、三文档重编译、投稿包锁定
- 用户决定：批准必做 4 项；期刊终选（Bioinformatics 直投 vs 冲 BiB）待风险协商会
- 产物：round5_journal_verdict.md、results/control/census/*（含 DESCRIPTOR_CENSUS_REPORT.md、
  null_netith_census_rewire.json）、FigS6、REVISION_CHECKLIST D-73
- 披露提示：本阶段 AI 辅助属构思讨论+分析执行级；投稿前按期刊政策在 AI 声明中如实列明

## 2026-09-08/09 · 四方团队第4轮评审与 gatekeeper 执行

- 环节：阶段 B/C｜研究推进（课题评审、分析执行、投稿准备）
- 辅助级别：构思讨论 + 分析执行 + 成句生成（稿件新增段落在作者审核框架内落地）
- AI 承担：四方评审（三 CLI 模型并行独立评审+两议题多轮辩论，主席汇总裁决，
  产物 reviews/four-way-team/round4_full_review_report.md）；两项 gatekeeper 分析
  （PRISM 三因子归因 code/R/22、E2 幅度匹配 null code/R/21，全数字由实测产物生成）；
  FigS5 七队列森林图；文档硬伤修复与投稿材料重定向（Bioinformatics）
- 用户决定：评审报告四决策点全部确认（期刊改 Bioinformatics 直接首选、gatekeeper
  执行、硬伤修复、扩展优先级）；投稿/发送 enquiry 等动作未执行
- 产物：round4_full_review_report.md、results/control/prism_root_cause.{json,md,csv}、
  amplitude_equalized_null.{json,md,csv}、FigS4(面板D)/FigS5、REVISION_CHECKLIST D-72
- 披露提示：本阶段 AI 辅助属构思讨论+分析执行级；投稿前按期刊政策在 AI 声明中如实列明

## 2026-08-15 · paper-style 风格校准

- 环节：阶段 C｜成文（风格一致性校准）
- 辅助级别：构思讨论 + 语言润色（用户明确要求示例改法，AI 给出 3 句示例改写，标「示例、非定稿」）
- AI 承担：markdown 预处理与切句、五类特征机械计算（style_metrics.py）、章节间偏移与 CV 排序、着力点陈列、示例改法 3 句（摘要/§2 开场/§2 结论）
- 用户决定：校准范围与模式（模式 a 全文）、是否改写、改哪里、章节间偏移是否属于问题、示例是否采纳
- 模式：a 全文一致性校准（results/MANUSCRIPT_DRAFT.md，12 节 / 476 句 / 67,904 有效字）
- 近似项声明：术语密度（重复串近似；英文正文未检出）与四字格密度为近似值
- 示例改法：AI 给出 3 句示例改写（标「示例、非定稿」），用户是否采纳由其自定
- 产物：manuscript/风格校准报告.md、manuscript/风格校准报告.html

## 2026-08-15 · paper-style 示例改法采纳记录

- 用户决定：回复「全部采纳」，按修订工作单逐条确认
- AI 承担：26 处机械落稿（替换仅限用户采纳条目）、重跑 style_metrics.py 前后对比
- 落稿结果：破折号 106→102；"To assess/test/evaluate whether…" 开场 8→1（保留 Methods 锚点 1 处）；"consistent with" 13→1；摘要句长标准差 91.1→67.9；全文句数 476→484
- 产物：results/MANUSCRIPT_DRAFT.md v5.3（26 处改写均来自用户确认的示例改法）
- 披露提示：成句改写属披露第三/四级，投稿前请用 /paper-disclose 如实汇编

## 2026-08-15 · paper-disclose AI 使用说明

- 环节：阶段 E｜发表与发表后（环节 21，署名 / 基金声明 / AI 披露）
- 辅助级别：构思讨论（汇编披露文档，无新研究内容生成）
- AI 承担：扫 .paper/ 留痕、按四级归类、整理披露文档、产双产物
- 用户决定：留痕取舍（隐去哪条）、读者标签分配、对外披露口径——全部披露决策
- 产物：results/submission/AI使用说明.html、AI使用说明.md

## 2026-08-15 · paper-submit 投稿准备

- 环节：阶段 E｜发表与发表后（环节 20，投稿、期刊适配、格式转换）
- 辅助级别：构思讨论（整理投稿 checklist + 陈列期刊要求 + cover letter 要点骨架、未替用户选刊/写整段正文）
- AI 承担：读已有研究产物、整理材料 checklist、陈列期刊常见要求类目、产 cover letter 要点骨架、产双产物
- 用户决定：选刊、期刊要求原文提供、cover letter 整段定稿（回 draft）、推荐审稿人、真实投稿动作——全部投稿决策
- 目标期刊：Nature Computational Science（文稿声明）
- 期刊信息来源：通用陈列（未粘贴作者须知）
- 学科梯队：第一梯队（实证理工）
- checklist 项数：共 14 项（已就绪 8 / 待补 4 / 待用户决定 2）
- 产物：results/submission/投稿准备-20260815-2204.md / .html

## 2026-08-15 · crossref-lookup 参考文献解析

- 环节：阶段 E｜发表与发表后（投稿准备配套，参考文献表）
- 辅助级别：构思讨论（API 元数据解析与整理、无新研究内容生成）
- AI 承担：提取正文行内引用 13 条、Crossref/DBLP API 解析、生成编号参考文献节与草稿文件
- 用户决定：是否采纳草稿、最终格式（编号化）、待核项处理
- 产物：results/submission/references_draft.md；文稿新增 ## REFERENCES 节（v5.3 内）

## 2026-08-15 · paper-submit 期刊要求精确化（官网检索）

- 环节：阶段 E｜发表与发表后（投稿准备升级）
- 辅助级别：构思讨论（官网页面检索与要求整理、未替用户做投稿决策）
- AI 承担：抓取 NCS 官网 3 页（Content Types / AIP and formatting / Nature Portfolio AI 政策）、提取 Article 格式与 AI 分级、实测文稿字数差距
- 用户决定：差距项处理（压缩/转换/披露措辞）、投稿决策
- 产物：投稿准备-20260815-2204.md/.html 更新；REVISION_CHECKLIST D-15

## 2026-08-15 · 摘要压缩（NCS 限额）

- 环节：阶段 E｜发表（格式适配）
- 辅助级别：成句生成（摘要改写压缩，用户确认方向）
- AI 承担：199→149 词压缩（保留核心声明、逐句可追溯正文）
- 用户决定：是否采纳压缩版、后续主文本压缩方案
- 产物：results/MANUSCRIPT_DRAFT.md v5.4

## 2026-08-15 · 主文本压缩与 SI 下沉（NCS 限额）

- 环节：阶段 E｜发表（格式适配）
- 辅助级别：成句生成（主文本逐节压缩改写、SI 内容搬移；用户确认方案后执行）
- AI 承担：11 节压缩（7,612→1,694 词、全节达标）、SI 附件组装（SI-Methods/Results/Discussion）、交叉引用核验
- 用户决定：压缩方案确认（「按方案执行」）、后续措辞取舍
- 产物：results/MANUSCRIPT_DRAFT.md v5.5；results/submission/Supplementary_Information.md

## 2026-08-15 · paper-typeset 格式转换（v5.6）

- 环节：阶段 E｜发表与发表后（环节 20，投稿·格式转换）
- 辅助级别：构思讨论（只换容器、未修改正文，无内容生成）
- AI 承担：环境探测、pandoc 命令组装、执行转换、可校验部分的一致性比对、降级报告
- 用户决定：目标格式（Word/TeX，第⑮步明确要求）、著录制式、期刊格式要求的确认、产物是否用于投稿
- 转换：results/MANUSCRIPT_DRAFT.md → results/submission/正文.docx、results/submission/正文.tex；著录未启用 CSL（无 .bib）；校验：docx 二进制无法字符级比对（md5 未变）、tex 跳过汉字比对（英文稿）
- 降级：无
- 产物：results/submission/正文.docx、results/submission/正文.tex、results/submission/转换记录.md

- 补记（同日）：页脚版本行 v5.6 同步后重新转换一次（docx 34,804 B / tex 61,296 B），转换记录.md 已更新为最终版；源 md5 1a6508927c92198abd5b0da1cd283ad3。

## 2026-08-15 · paper-typeset 产物英文化（作者要求）

- 用户要求：转换产物文件名不用中文；SCI 文稿不需要中文。
- 执行：产物重命名为 results/submission/MANUSCRIPT_DRAFT.docx、MANUSCRIPT_DRAFT.tex、conversion_record.md（删除 正文.docx/正文.tex/转换记录.md）；Supplementary_Information.md 的 20 处中文标题/说明全部英文化（复核零中文）；主文稿本就零中文。
- 同步：REVISION_CHECKLIST D-18、投稿准备清单路径更新。

## 2026-08-15 · 语言原则落地（作者原则：提交内容一律英文，内部文档保留中文）

- 作者原则原文：「我的使用原则是，不提交的可以保留中文，方便我审核。需要提交的内容一律英文，和期刊要求接轨。」
- 审计结论：主文稿/SI/封面信/数据清单/图/表格数据文件本就全英文；SI 20 处中文已英文化（上一轮）；references_draft.md 中文仅为待核项标注（内部草稿，保留）。
- 新增：results/submission/AI_use_disclosure.md（AI使用说明.md 的逐字英文翻译，未新增内容；如随稿提交用此版）。
- 投稿准备清单新增「语言原则对照表」，标注每个文件的 提交/内部 类别与语言。

- 补记：AI_use_disclosure.md（英文版）按作者指示保留备用，待确定提交方式后再定稿；投稿准备清单对照表已标注「备用」状态。

## 2026-08-16 · paper-typeset PDF 编译（v5.6）

- 用户要求：把 LaTeX 文稿编译成 PDF。
- 执行：xelatex 两遍编译 results/submission/MANUSCRIPT_DRAFT.tex → MANUSCRIPT_DRAFT.pdf（19 页）。
- 字体修复：首次编译发现 145 处 Missing character（lmodern 缺希腊字母/上下标/数学符号等 20 类字形）；改用主字体 STIX Two Text + latex_header.tex（newunicodechar 映射 → ↓ ≥ ≤ ≈ ∈ ✓ ᵢ ⱼ ᵀ）重新生成 tex 并编译，最终 0 缺失字符；pdf 文本抽取抽查（ρ≈0、≤150、I²=58.7%）渲染正确。
- 产物：results/submission/MANUSCRIPT_DRAFT.pdf、latex_header.tex（可复现）；conversion_record.md 已更新。
- 校验边界如实声明：pdf 二进制无法字符级比对；字形级校验（Missing character 计数）单独报告。

## 2026-08-16 · paper-typeset SI + Cover Letter 转换与 PDF 编译

- 用户要求：投稿附件文稿（SI）与 cover letter 都用 LaTeX 准备并编译 PDF。
- 依据：NCS 投稿除主文稿外需 SI 附件（投稿系统单独上传）与 cover letter（投稿系统必填；Nature AI 政策 Amber 级披露须在其中声明）。
- 执行：pandoc（STIX Two Text + latex_header.tex）→ xelatex 两遍 → 产物：
  - results/submission/Supplementary_Information.tex/.pdf（10 页；SI 曾缺 ↑/∝ 共 4 处，header 扩充映射后 0 缺字）
  - results/submission/Cover_Letter.tex/.pdf（4 页；0 缺字）
  - latex_header.tex 已更新（新增 ↑ ∝ 映射）
- 校验：两 PDF 均 0 Missing character；pdftotext 抽查（SI：ρ=0.181、Δ=–0.058、p=1.30×10⁻⁴²；CL：HR=1.27、p=1.6×10⁻⁴、R²=0.56）渲染正确。
- conversion_record.md 已更新。

## 2026-08-16 · 投稿附件装配（用户要求：除三文档外的投稿附件备入 submission/）

- 用户要求：「投稿是否还需要单独的附件文件？请帮我一起准备在 submission 文件夹里面。」
- 依据：NCS/Nature Portfolio 投稿系统单独上传项——图（主图+补充图，单独文件）、补充表数据文件、主图 source data（Nature figure source-data 政策）。
- 执行：submission/figures/（26）、submission/tables/（44，S1–S26 映射，S4 弃用文件排除）、submission/source_data/（31）；ASSET_PREPARATION_LOG.txt 留复制清单；DATA_PACKAGE_MANIFEST.md 升 v5.6（S3–S11、行数、S13/S14 路径修正）。
- 待作者：数据/代码沉积 DOI、作者/ORCID/致谢/基金、数据可得性声明、推荐审稿人确认、cover letter v5.3 措辞复核。

## 2026-08-16 · eigvalsh 审核修复全流程（v5.7）

- 触发：用户审核意见第一项（eigvalsh 非对称矩阵误用）；数值实验证实（索引顺序任意性 Δ=0.263、eigvalsh 静默取下三角）。
- 执行：11 脚本对称化补丁（含 scrnaseq 变量名 bug 修复）→ 回归测试 → 恢复共享输入 → 39 脚本三批重跑 → 图重生成 → 新旧差异报告（results/RERUN_DIFF_REPORT.md）→ 稿件/SI/cover letter 数字与叙事同步（含 Phospho 结论反转、治疗分层叙事重写、DCA 癌症依赖表述）→ v5.7 重编译。
- 用户决定：修复方案 A（对称化）拍板；叙事表述调整如实呈现新数字。

## 2026-08-16 · 结构规范修改（审核意见格式项，v5.7 收尾）

- 9 个 Results 标题改描述性（A Regulatory-Network Entropy Score / Context-Dependent Associations with Survival and Drug Response / Practical Irreducibility of the Network Metric / Cell-Line-Specific Regulatory Determinants / Hypothesis Generation for Entropy-Modulating Interventions / Cross-Platform Calibration and Clinical Utility / Single-Cell Resolution and Regulatory Architecture / Clinical Prognostic Nomogram / Spatial Transcriptomics: Resolution-Dependent Gradients）
- Discussion 去加粗标题改 6 连续段；正文/SI 全部 §N 引用改写为描述引用
- 删除内部信息：Status 行、Target Journal 行、页脚版本块（Draft generated/Last modified/Version/路径/Checklist）
- Methods 数据可得性改写为通用表述（去项目路径）；Phospho 残留句更新；z-score 句错位修复
- 三文档重编译：主文稿 18 页 / SI 11 页 / cover letter 4 页，0 缺字

## 2026-08-16 · 投稿类型与排版落地（作者拍板）

- 投稿类型：NCS Analysis（作者选定 2026-08-16）；清单已标注。
- 排版：latex_header.tex 升级（11pt/1.5 行距/行号/2.5cm 边距），三文档统一重编译（主稿 17 页、SI、CL 0 缺字）。
- cover letter 实事求是校准：删除 first-of-its-kind/algorithmic innovation/exemplifies 等过度表述，改为事实性措辞（用户原则：不夸大、不缩手缩脚）。
- 参考文献待核项（Hatzis 作者列表/结束页、Sobel 结束页）标记为最后统一审核。

## 2026-08-16 · 图表规范 + 参考文献扩充（审核意见第 4/5 部分）

- 图重组：Fig1-4 新布局（Fig2 临床关联含新 GSE25066/IMvigor 面板；Fig3 7 面板鲁棒性；Fig4 NER 假设生成）；空间/校准/DCA/nomogram 移补充（FigS12/13）；图注 v3.0 系统化；正文图引用补全。
- 参考文献：13→28 条（真实 API），正文 [1]-[28] 闭环；CollecTRI 版本说明；cover letter 创新性表述修改。
- 用户决定：投稿类型 Analysis、排版参数、图重组方案按审核意见执行、cover letter 实事求是原则。

## 2026-08-16 · P0 方法学十项（审核意见第二部分）

- 文字修正：P0-2/3/4/6/8/9/10 全部落稿（含命名体系与方法表、unsigned 声明、因果章节改名、不可约性拆分、药敏谨慎表述）。
- 方法修正：P0-1 补 eigvals 交叉验证 + 对称化说明；P0-5 reference-cohort 表述；P0-7 真实 SE 重算链（tcga_validation 输出 cox_se → meta 用真 SE + HK + LOO），结果稳定（RE 0.827 不变、HK CI 0.645-1.062、LOO 0.79-0.89）。
- 待作者：标题修改（P0-3 两个候选）、P0-8 增量分析（lineage 调整、独立数据集验证）建议。

## 2026-08-16 · 标题定稿 + P0-8 分析（作者拍板）

- 标题：采用候选 B "NetITH quantifies context-dependent diversity of tumour regulatory networks"（用户拍板，突出方法名）；主文稿/cover letter/manifest 同步。
- P0-8 分析完成（真实数据）：lineage 分层（20 系全正）、lineage 调整偏相关（264/286 ρ>0）、增量预测（ΔR²=0.003，如实报告小增量）、有效检验数 ~19、CTRP/PRISM 不可得声明。
- 三文档重编译 0 缺字。

## 2026-08-16 · 数据一致性 + 逐章节写作（审核意见第三/四部分）

- 一致性核对（真实数据）：meta n 更新、TCGA 构成、CRISPR 链条、虚拟扰动、panel 逻辑、单细胞构成、PAX5 修正、ρ>0 核对、cover 词数口径。
- 写作：摘要重写（审核意见框架，150 词）、引言四段、§2/§3 术语与表述、§1 SVD 熵误差实测（GDSC 5 样本 mean 0.016 bits）。
- 三文档重编译 0 缺字。

## 2026-08-16 · 数据审计工程化（审核意见推荐流程）

- master_results.yaml（33 id）、verify_consistency.py（22 项检查全过）、SHA256_MANIFEST.txt、ENVIRONMENT.txt、FigS14 样本流图。
- 修复：YAML numpy 类型、radial n_spots 列、manifest 复合路径。

## 2026-08-16 · 逐章节修改 7–12（审核意见）

- §4 四层区分 + limited transferability；§5 NER 定位/组合规则/DrugComb 措辞/CRISPRa 降级；校准 harmonizes 表述；单细胞/空间 case-study 表述；Discussion 删弱化；paradox 全稿清零；词数回限（3,482/139）。

## 2026-08-16 · Methods 完整性 + Cover letter 重写 + 对照表（审核意见五/六/七/八）

- Methods Data Provenance/QC/统计假设节；Data/Code availability 分开；cover letter 压缩重写（444 词）；MAPPING_TABLE.md。
- 五~八部分全部落地；P0/P1/P2 清单核对：除作者执行项（GitHub/Zenodo DOI、作者信息、参考文献 Hatzis/Sobel 人工核对、PH 检验等 P1 建议）外全部完成。

## 2026-08-16 · P1 稳健性分析（用户确认执行）

- PH 检验 1/23 违反；4-TF nested CV R²=0.041（揭穿原 0.74 过拟合）、GSE25066 不迁移（ρ=-0.057）；DrugComb 度数匹配因原始库不可得如实声明待下载后执行。
- 稿件/SI/Methods 全部如实更新；词数 3,4xx/139。

## 2026-08-16 · DrugComb v1.4 官方库（用户要求指导下载，做到最好）

- 官方源：Zenodo 10.5281/zenodo.11102665（DrugComb v1.4，与稿件引用一致）；193.2 MB 校验 SHA-256；1,175,220 记录确认。
- 度数匹配置换完成；发现并撤回 8/14（官方库不可复现）；双阈值如实报告（6/11 permissive / 1/11 strict）；Fig4D/稿件/SI/cover 全部同步。

## 2026-08-16 · 8/14 处理原则（作者指示）

- 作者指示：既然找到权威数据集（Zenodo v1.4），既往错误数据集的结果完全不用提——投稿物中不出现"8/14""withdrawn""earlier figure"等字样（避免引起审稿人怀疑）。
- 执行：主文稿 NER-5 bullet / SI-N10 / Fig4D 标注 / cover letter 全部改写为仅呈现官方 v1.4 结果（11 匹配、6/11 permissive、1/11 strict、置换检验），零旧数字痕迹（grep 复查 0）。
- 内部记录（本文件、REVISION_CHECKLIST D-29）保留完整审计轨迹，供作者自查；投稿物不含。

## 2026-08-16 · DrugComb 细胞系级验证 + 置换 bug 修正

- 用户指示"继续补验证"→ 细胞系级匹配验证（762 共享细胞系，10 对 257 单元）：观测 5/257 (1.9%) vs 度数匹配 null 9.68 (3.8%)，p=0.97——无细胞系级富集。
- 发现并修正 str.split 正则 bug（" + " 未转义致度数全 0 → degree permutation 假 null=0/p=0.001）→ 修正后 null mean=1.23、p=0.75（严格阈值无富集）。
- SI-N10 完整写入两级分析（pair 级 + 细胞系级）；主文稿 NER-5 表述"no strict-threshold enrichment"仍准确；master_results 更新。

## 2026-08-16 · NCS 评审 A 系列执行（21 条中的核心项）

- P0：Fig4D 图注冲突修复（8/14 旧图注 → 官方库双阈值）；A-11 TCGA[15]→[17]；A-12 [8,12,14]→[8,14]+谱熵谱系（Braunstein/De Domenico）；A-13 [2]→[3]；A-14 DerSimonian[4]→[5]+Higgins；A-16 CERES→Chronos 全链+引 Dempster；A-17 GSE131907 平台/样本数修正（10x Chromium、58 样本/44 患者、208,506→6,834 QC 说明）；A-03 残留清理；A-02 删副标题/Keywords。
- 文献工程：36 条重编号（按首现顺序，主文 33 + SI-only 3），全稿闭环；参考文献表转 Nature 风格（姓+缩写、期刊缩写斜体、卷粗体）；新增 11 条真实 DOI（MC3/GISTIC2/TOIL/TCGA-CDR/Chronos/Higgins/ZIP/Nyholt/Cheverud/Braunstein/De Domenico）。
- A-21 共表达重复段压缩。
- 待办：A-01 投稿类型（Article 待作者拍板）、A-02 标题候选、A-04 排版、A-07 Table S2 冲突、A-08 图编号、A-09 图注精简、A-10 投稿要件、A-18 compendium accession、A-20 近 5 年文献、B/C 系列。

## 2026-08-16 · NCS 评审 A 系列第二批（用户拍板 1,2 + 继续执行）

- A-01 投稿类型 Analysis→Article（用户同意）；A-02 标题采用评审建议版（用户同意）："Spectral entropy of transcription-factor networks is a context-dependent, poorly transferable descriptor of tumour regulatory state"（主文稿/cover/manifest 同步）。
- A-04 排版：latex_header 加 raggedright 防断字；IC₅₀→IC50 全链（主文 11+SI 9 处）。
- A-07 构造表 Table S2 → Supplementary Table 27（消除与 NetITH 矩阵表编号冲突）。
- A-08 补充图全链重排 S3–S14 → S1–S12（正文/SI/图注/cover 引用 + 图文件按内容映射重命名 + 图脚本 savefig 名 + manifest）；S14 样本流图注补写；cover display items 计数修正。
- 重编译：主文稿 22 页、SI 12 页、cover 2 页，0 缺字。
- 待办：A-09 图注精简、A-10 投稿要件、A-18 compendium accession、A-20 近 5 年文献、B/C 系列。
- A-20（完成）引言动态 GRN 句修复：A-20 插入造成的重复/断裂句（"incorporate network structuresignaling-entropy..."）修复为完整句（CellOracle [4]; Dictys [5] 并入），并同步压缩主文本 3,517→3,498 词（5 处无损压缩：GSE25066 句重构 −6、连续效应 I² 限定语 −3、More broadly −2、(above) −1、DrugComb 双阈值句 −7）。
- 重编译三文档（重复句修复 + 词数达标后）：MANUSCRIPT_DRAFT 22 页、SI 12 页、Cover_Letter 2 页，0 缺字；submission/figures 同步（32 文件，._ 元数据清理）。
- REVISION_CHECKLIST 追加 D-33。
- 待办：A-10 投稿要件（作者/ORCID/Reporting Summary）、A-20 剩余文献（CytoTRACE2/SCENIC+/Sharifi-Noghabi 正式版）、B/C 系列与评审〇路线决策。
- 用户拍板路线 A（争取投 NCS）：起草 presubmission enquiry（docs/PRESUBMISSION_ENQUIRY.md，497 词，含标题/摘要/三点价值/计算科学定位/内部编辑须知）；cover letter 同步修正旧标题与词数（3,482→3,498、摘要 139→121）。
- 评审〇三对照全部执行（scripts/02_controls/run_control_random_graph_null.py + run_control_mad_purity.py + run_control_depth.py，结果 results/control/）：① 随机网络零模型（配置模型 50 网络，混合充分性验证）；② MAD 增量偏相关；③ 纯度（Aran 2015 via TCGAbiolinks Tumor.purity，9,364 样本）与深度（Xena expected counts 总 reads 代理）混杂。GDC 本地 UUID 已失效、pancanatlas/xenahubs 403 → 改用 TCGAbiolinks 内置纯度表与 Xena counts。
- 主文：§4 编辑残留修复（"across platforms Testing this..." 断裂 + 重复段压缩 −47 词）；Benchmarking 补三对照句；3,468/3,500。SI 新增 SI-N14。master_results +21 result id。REVISION_CHECKLIST D-34。
- 待办：A-10 投稿要件、B/C 系列、enquiry 发送前作者核对。
- C 系列（写作表达 14 条）全执行（D-35）：摘要重写 149 词、Introduction 5 段重构、irreducibility 去重、nomogram/SI-N9 笔误修复、标点 9 处、术语统一（tumour/ρ-r/IC50/代码变量/d 声明）、药敏段拆句、5 过渡句、Fig1 四联图 + Fig3 八 panel 重排（generate_manuscript_figures_v2.py 修改，重生成 0 错误）、局限段/take-home/four-test protocol、CTRP/PRISM 如实表述、词数 3,579→3,497/3,500。
- 重编译三文档（22/13/2 页，0 缺字）；submission/figures 同步 32 文件；cover letter 词数/摘要更新（3,497/149）；SI 版本说明清理。
- 待办：A-10 投稿要件、B 系列（核心内容）评审意见待贴出。
- D 系列 + E 系列 + 24 项数字对照全执行（D-36）：数字逐项以数据源重算为准（详见 D-36）；SI 重构为自包含 PDF（29 页：封面/TOC/Notes/Methods/12 图嵌入/26 表/Code map，主文 SI 列表与 S10-12 图注移至 SI）；SI-N15 模块节、SI-N13 TRIPOD 化（nomogram bootstrap .632 校正，7 癌）；cover letter 重写（794 词，E-01..E-08 全执行）。
- 待办：A-10 投稿要件（作者/ORCID/Reporting Summary、建议审稿人邮箱核实、Code Ocean capsule 创建）；DepMap 最新版稳健性复算（投稿前）；presubmission enquiry 发送前核对。
- 用户最后两点建议（D-37）：enquiry 重写为 170 词聚焦版（四要素 + 直接问 scope + 内部诚实声明解析刻画未完成）；P0 两项（图 4D 冲突、SI 无图表）确认已闭环。
- 下一步（作者执行）：发 enquiry → 若鼓励即提交；投稿前仍待 A-10 要件（作者/ORCID/Reporting Summary/建议审稿人核实/Code Ocean capsule）；解析刻画可作后续增强（enquiry 未承诺）。
- NCS 规范核查（D-38, F1-F16 + C1-C10 全执行）：文献升级（CellOracle/Dictys 正式版 + 谱系 4 篇 + decoupleR,50 条全稿重排）；239-TF 表述修正；ED 升格（12→Supplementary Fig. 7-10 + SI Fig 1-2,Table 1→Supplementary Table 2）；结构（无标题 Introduction/Results 首段）；主文 3,322 词；基因斜体/公式编号；作者信息入主文；P1 分析（TF activity 基线 + bootstrap 中介）。
- 待办：基金/致谢/作者贡献占位（作者填）；Reporting Summary（F14）；Zenodo/GitHub/Code Ocean 真实链接（F15）；DepMap 最新版复算；建议审稿人邮箱核实。
- DepMap 26Q1 版本审计（D-39）：确认分析所用文件实为 26Q1（SHA-256 核实 + paralog_sl 项目清单佐证），更正全稿 "23Q4" 标注；精确复算 differential dependency 得真实数字（18,435 tested/129 FDR/FERMT2 最大效应），删除无来源旧稿数字（3,456/14/NCKAP1L −1.56），Table S4 换真文件，SI-N17 记录。
- 待办：Reporting Summary、基金/致谢、Zenodo/GitHub/Code Ocean 链接、建议审稿人核实。
- 全量重跑验证（D-40, results/RERUN_VERIFICATION_REPORT.md）：备份后分批重跑 ~40 个核心脚本；24 项复现、17 项孤儿数字修正（详见报告）；Xenium 环境崩溃已声明（备份验证一致）。
- 待办：Reporting Summary、基金/致谢、Zenodo/GitHub/Code Ocean、建议审稿人核实、top-1k Lasso 补跑（可选）。
- Xenium 重跑成功（2026-08-17 第二次尝试）：首次因并发负载瞬时崩溃,复跑完成,核心统计与稿件逐位一致（MW p=2.07e-95;肿瘤径向 ρ=−0.0909, p=7.2e-29;tumor 2.422±0.198 vs non-tumor 2.364±0.235）。RERUN_VERIFICATION_REPORT 已更新。
- top-1,000 Lasso 重跑（后台,1s 完成）:in-sample R²=0.34/CV 0.21,修正稿件 0.10;SI 段 4-TF in-sample 统一为 Lasso 0.05/RF 0.71(原 0.739/0.894 无法复现)。全量重跑至此 100% 完成。
- 可复现性附件装配（D-41）：REPRODUCIBILITY_REPORT.md 入包、manifest Repro 章节、SHA256 全包重生成（131 文件）、cover letter 声明。
- 待办（作者）：Reporting Summary、基金/致谢、Zenodo/GitHub/Code Ocean、建议审稿人核实、enquiry 发送。
- Reporting Summary 要点起草（D-42,results/submission/REPORTING_SUMMARY.md）。
- 待办（作者）:按投稿系统表单终稿 Reporting Summary、基金/致谢/贡献、Zenodo/GitHub/Code Ocean、建议审稿人核实、enquiry 发送。
- B 系列执行（D-43）：数字真理表 89 行;FDR 三口径（276/261/276,原 247=Bonferroni 误标）全链修正;D1/D4/D7 术语与图号;L3-L6/L9/L10/L12;新分析 PRISM（无关联,如实报）、表达置换（信号消失）、拉普拉斯对比。主文 3,499。
- 待办（作者）:Reporting Summary 终稿、基金/致谢、Zenodo/GitHub/Code Ocean、建议审稿人核实、enquiry 发送。
- L7 补全（D-43 补充）：TF-activity 三变体（mlm/true-ulm/wm）+ 熵 + JUN 单变量（SI-N16 重写）+ signed-edge 敏感性（514/613,283/286）。数字真理表 91 行。

- D-44（W1–W9 + S1–S11 + CL1–CL7 全执行）：主文 3,486 词/摘要 143 词;SI 重排+表格命名规范化（Supplementary_Table_NN_*,SHA256 44 项重算一致）;SI_MAPPING_TABLE.md + INVENTORY_OF_SUPPORTING_INFORMATION.md + GITHUB_README.md 新建;50% TF 子集真实重算（FigS3,SI-M1 夸大声明修正为 median 283/286,ρ 0.168 vs 0.235）;247→276 FDR 三处修复;封面信 De Domenico 单位核实（帕多瓦大学,ref.15）;三文档 22/21/3 页 0 缺字,verify 22 项全过。新增 7 文件入 SHA256 清单（现 138 文件）。
- 待办（作者）:Reporting Summary 终稿、基金/致谢/贡献、Zenodo/GitHub/Code Ocean 创建、建议审稿人邮箱核实、presubmission enquiry 发送。

- D-45（主文六节重组 + 投稿前自检）:Results 按建议目录重组(Construct Controls 新节;§3+§4 合并;§7+§9 合并;校准/DCA/nomogram 压一段);词数 3,349 ≤3,350;摘要 143;基因符号全斜体;Supplementary Fig. 13 补引用;方括号占位清零;封面信同步;三文档 21/21/3 页 0 缺字,verify 22 项全过。
- 待办（作者）:Reporting Summary 终稿、基金/致谢/贡献、Zenodo/GitHub/Code Ocean 创建、建议审稿人邮箱核实、presubmission enquiry 发送。

- D-46（代码库 GitHub 整理）:107 脚本重组为 9 个流水线子目录;92 核心脚本英文注释+ROOT/DATA_ROOT 相对路径(106+74 处替换);archive 30 个遗留脚本不提交(README 记录);README/LICENSE/environment.yml/.gitignore/data README/archive README 全套;50 处文档引用同步;121 脚本 py_compile 全过 + verify 22 项全过;git init + 2 commits(331 文件)。
- 待办（作者）:GitHub 远程创建并 push、Zenodo DOI、Code Ocean、报告 URL 占位。

- D-47（代码库二次精简）:32 探索性脚本→archive;TF-activity baseline+ext 合并(函数化,字节级验证);26Q1 audit 归档;主结构 92→59;文档引用同步;verify 22 项全过。
- 待办（作者）:数据盘挂载后重跑合并版 TF-activity 脚本对比输出;GitHub 远程 push。

- D-48（合并脚本实跑验证）:数据盘挂载后,合并版 TF-activity 脚本实跑,4 输出与合并前逐位一致;修复 DATA_ROOT 位置 bug 与双重 data 路径(42 脚本);tf_activity_ulm_true.json 复现缺口补上(clip±3 后 ρ=−0.28637 逐位复现);NETITH_DATA_ROOT 机制实测通过。

- D-49（代码注释专项）:59 脚本统一模板 docstring(Summary/Inputs/Outputs/Usage)+ 关键部位注释(~1,300 行,0 代码行修改);清理 30 个重复旧 docstring;编译+verify 全过;57 文件提交。

- D-50（图形全面修复）:全部图脚本改为 180mm 真实画布+字体≥7pt+统一 NPG 配色+300dpi PNG;修复 mathtext 上标 4.9pt 与 rcParams tick 5.6pt 两个隐藏字号问题;移除 tight 超宽;16/17 达标,EDFig7 待数据盘。

- D-53（R 全量重构）:按 r-research-standards 规范用 R 重构课题——NetITH 核心(R vs Python ρ=0.999999)、GDSC 药物、TCGA 验证全部复现;17 图全 ggplot2(180mm/7pt/300dpi/单 panel 导出);修复 EDFig6 FDR 247→276(Bonferroni 误标)与 EDFig7 图注错位;Fig3D '7 genes' vs 数据 62/3,106 待确认。
