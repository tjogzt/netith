# NetITH 统一执行清单：GitHub 提交整理 + 文稿去 AI 味

- 日期：2026-12-24
- 项目根目录：`/Volumes/Mac DS/subject10`
- 状态：清单已建立；代码修改、文件移动与代码运行仍须按本清单的审批门执行
- 权责：用户负责审批与授权；BioHex 六方负责审查结论；执行方负责按计划修改与验证；文稿润色负责英文表达，不改事实、数据与引用

## 0. 已定决策（决策日志）

| 编号 | 决策 | 口径 |
|---|---|---|
| D1 | 发布结构 | A 发布边界 + B 长期架构：根工作树为 canonical 编辑源，`submission/` 为导出快照，禁止手工双改 |
| D2 | 公开分支 | 新建干净分支，`submission/` 内容提升至仓库根目录；`v5.8` 不重写、不删除，验收后标记 superseded |
| D3 | 身份清理 | 仅限代码文件与个人路径；代码头统一 `NetITH Project Team`；README、CITATION、manuscript 作者元数据保留（Patterns 为 single-anonymized 评审） |
| D4 | 运行授权 | 仅 Tier 1：编译检查、pytest、核心 NetITH/GDSC 重算、一致性检查；产物写时间戳新目录；`PYTHONDONTWRITEBYTECODE=1`，`pytest -p no:cacheprovider`；Tier 2 另行授权 |
| D5 | 历史提交 | 不清理历史身份，不 force-push，不删除旧分支 |
| D6 | 缺失数据集 | TCGA pan-cancer、CTRPv2、DepMap 26Q1 Chronos、DrugComb v1.4、GSE131907、Visium/Xenium 按 limitation 处理，先交付依赖表，标 `BLOCKED_DATA_UNAVAILABLE`，禁止模拟补值 |
| D7 | 代码合并 | P1 共享函数抽取推迟至投稿后；本轮不合并 R/Python 双实现与零模型 |
| D8 | 修改落点 | 全部修改只改 canonical 树，再同步导出到 `submission/`；130 对差异审计发现非声明性变换时暂停并报告 |

## 1. 工作流 A：代码整理与 GitHub 提交（阶段二至四）

### A0 前置冻结
- [ ] 记录当前分支、提交号与工作树状态；打回滚 tag
- [ ] 冻结文件清单：根工作树活跃代码 170 个，`submission/` 代码 169 个，差异为 `src/network_entropy/simulate.py`
- [ ] 只读审计脚本输出：文件规模、双树重复、身份/期刊名/非英文/模拟与随机调用逐文件命中数

### A1 P0 修改（仅 canonical 树）
- [ ] 身份清理：代码头作者统一 `NetITH Project Team`；删除个人姓名、机构、邮箱、ORCID、`/Users/taozhu` 路径、代码内期刊词；白名单扫描 + 人工复核，禁止无差别 sed
- [ ] `compare_manuscript_numbers.py` 中文输出改英文；全代码树 CJK 字符清零
- [ ] 模拟数据处置：`simulate.py` 反向引用检查后移入 `scripts/archive/`，不删除、不进 `submission/`；`run_crispr_causality.py` 模拟 CRISPRi 与 tests 合成矩阵在文件头、输出、文档三处标 `SYNTHETIC`；种子 42/49 保留
- [ ] 缺失数据集依赖表：17 个数据集 → 脚本 → 文稿 claim；6 个缺失标 `BLOCKED_DATA_UNAVAILABLE`；README 给出来源与获取方式
- [ ] 注册表修正：`by_category` 补齐新增 5 个数据集分类
- [ ] 清理构建/临时产物：`*.aux`、`*.log`、`*.out`、`texput.log`、缓存目录；不删除有效结果

### A2 导出与差异审计
- [ ] 130 对非字节一致文件规范化差异审计：剥离头注释/编号/路径后 AST 级 diff，输出分类表
- [ ] 非声明性变换逐项裁决；未裁决前不导出
- [ ] 导出脚本 + manifest schema 落地；`submission/` 由导出生成，重新生成 SHA-256 manifest
- [ ] 文档修正：`submission/README.md` 流程重复步骤、旧路径/旧文件名残留清零

### A3 P1 修改（投稿冻结期内仅低风险项）
- [ ] 分析参数外置：配置默认值逐字等于现值，零漂移；`graphical_abstract.py` 长数组人工判定后再处理
- [ ] 头注释与行内注释补齐：169/169 字段审计，Inputs/Outputs 与实际路径一致
- [ ] 文稿—代码静态核对：`master_results.yaml` ↔ 31 个 source_data ↔ 47 个 tables；3 项 UNVERIFIED、25 项近似映射逐项定位，不改稿件数字

### A4 阶段三运行验证（Tier 1 已授权口径）
- [ ] 编译门 + pytest + 核心 NetITH/GDSC 重算 + `11_verify_consistency.py`
- [ ] 产物写入时间戳新目录，不覆盖 `results/`；禁用字节码与 pytest 缓存
- [ ] Tier 2（11 个可用数据集重跑）待 Tier 1 报告后另行授权
- [ ] Tier 3 缺失数据脚本静态检查，标 `SKIPPED-MISSING-DATA`，不记通过

### A5 阶段四提交准备
- [ ] 新建干净发布分支，submission 内容提升至仓库根目录
- [ ] `git ls-tree` / `git ls-files` 核对公开树仅含发布内容
- [ ] 远端核对与回滚 tag 保留；`main` 不触碰（除非单独授权）

## 2. 工作流 B：文稿去 AI 味

### B0 输入定版（默认口径，用户可改）
- [ ] 源文件：`results/submission/MANUSCRIPT_DRAFT.tex`、`Supplementary_Information.tex`、`Cover_Letter.tex`
- [ ] 目标期刊：Patterns（Cell Press），原创研究，single-anonymized
- [ ] 交付：新建润色副本目录 `results/deai_polished_2026-12-24/`，原文件不动；附修改说明与两轮校验摘要
- [ ] 保真红线：数字、统计量、引用键、公式、表格数值、图注数值只核对不改写；`AI_use_disclosure.md` 披露不删减

### B1 AI 特征排查
- [ ] 机械化排比、空泛套话、生硬衔接词、模板化论证语气
- [ ] 语义重复、逻辑跳跃、举例泛化、句式单一
- [ ] 无法判断或可能改变原意处保留原表述并标注待确认

### B2 润色执行
- [ ] 主稿：摘要、引言、结果、讨论、方法、图注逐段润色
- [ ] 补充稿：叙述性注释与图注润色；表格与数值不动
- [ ] Cover letter 全文润色
- [ ] 风格：简洁、准确、克制；精确动词与主语变化；不口语化、不文学化、不加个人见解与比喻

### B3 两轮校验
- [ ] 第一轮：排比、套话、重复、生硬衔接、句式单一、模板化逐项复查
- [ ] 第二轮：核心观点、事实、数据、引用、术语、缩写首定义、格式保真核对；夸大与绝对化表述清零
- [ ] 输出：完整润色英文文本 + 缺失项/推断说明 + 两轮校验摘要

## 3. 两条工作流的衔接顺序

1. A0 冻结与审计先行；B0 文稿定版可并行。
2. B2 润色在文稿数字冻结后进行；A3 静态核对若发现数字不一致，先停 B2 相关段落，待用户裁决。
3. 投稿包 PDF 重建与 SHA-256 manifest 更新必须在 A 与 B 都完成后统一做一次，避免反复重建。
4. A5 公开分支在 A4 Tier 1 通过后建立；文稿润色不阻塞代码发布，代码发布不等待润色。

## 4. 验收表（逐项结论 + 证据 + 未决项）

| 验收项 | 结论 | 证据 | 未决项 |
|---|---|---|---|
| 代码可成功运行 | 待 Tier 1 | 运行日志（时间戳目录） | Tier 2 未授权 |
| 英文注释覆盖完整 | 待执行 | 169/169 字段审计 + CJK 扫描 | 无 |
| 无硬编码与模拟数据 | 待执行 | 配置清单 + SYNTHETIC 标注检查 | graphical_abstract 长数组待判定 |
| 无具体身份信息（代码树） | 待执行 | 白名单扫描命中为 0 | README/CITATION 按 D3 保留 |
| 路径引用适配 | 待执行 | 导出后相对路径检查 + Tier 1 | 无 |
| 文稿数据可溯源一致 | 待执行 | 静态核对对照表 | 3 UNVERIFIED、25 近似映射 |
| 提交目录仅含需上传产出物 | 待执行 | git ls-tree + manifest | 无 |
| 文稿去 AI 味两轮校验 | 待执行 | 校验摘要 | B0 默认口径待用户确认或改定 |
| 缺失数据集处理 | 待执行 | 依赖表 + BLOCKED 标注 | 是否补下载公开数据待依赖表后定 |

## 5. 停止条件

- 130 对差异审计发现非声明性变换：暂停导出并报告。
- 数据缺失、不可读或与文稿冲突：停止相关修改，列冲突项，不用模拟值填充。
- 润色可能改变原意或信息完整性：保留原表述并标注待确认。
- 未获授权的运行、force-push、删除分支：一律不执行。

## 6. 发给执行方的审批文本（可直接转发）

> 批准阶段一计划，按以下口径执行：Q1 采用 A 发布边界加 B 长期架构，根工作树为 canonical 编辑源，`submission/` 为导出快照，新建干净分支并将 submission 内容提升至仓库根目录，v5.8 不重写不删除；身份清理仅限代码文件与个人路径，README、CITATION、manuscript 作者元数据保留（Patterns 为单盲）；授权 Tier 1 运行，产物写时间戳新目录并禁用字节码与 pytest 缓存，Tier 2 另行授权；不清理历史提交、不 force-push；6 个缺失数据集按 limitation 处理并先交付依赖表；P1 代码合并推迟至投稿后；全部修改只改 canonical 树后同步导出。130 对差异审计若发现非声明性变换，暂停并报告。
