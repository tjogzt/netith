# 代码库系统性审查与修改计划(四方团队裁决版)

**日期**: 2026-09-04 | **审查对象**: code/R/ 全部代码(R + Python,39 脚本,5,507 行)
**机制**: 四方团队(lead/claude/codex/gemini)三轮辩论,第 3 轮全员一致收敛
**状态**: ⏸ 待用户批准——批准后方可执行任何代码修改

## 一、审查发现(七维度摘要,均经实测扫描)

| 维度 | 发现 | 严重度 |
|---|---|---|
| 1 代码质量 | per-cell vN 熵+eigvalsh+shannon_hist+contrast(bootstrap CI)在 11/12/13/14/15/17/18 **7 个 Python 文件逐字重复**;np.savez 缓存与 ROOT 常量重复 4–9 次;**无共享公共模块** | P0 |
| 1 代码质量 | `10_spatial_autocorrelation.R` 实为 **Python 代码但扩展名 .R**(R source 会哑火);code/R 混放 R 与 Python | P0 |
| 1 代码质量 | `run_all.R`(master runner)只 sys.source 02/03/04 + figures;**不覆盖 00/01/05–08 R 链与 09–18 Python 链**;不写 pipeline_run_log.csv | P0 |
| 1 代码质量 | recompute_abs_weight.R / recompute_tcga_meta.R 为一次性 R1 审计脚本(输入含 /tmp 临时文件),与主链部分重叠 | P2 |
| 2 数据真实性 | **无模拟/占位/虚假数据**(placeholder 均为注释文字);np.arange 仅位置向量;数据全部 read_csv/h5ad 经中间变量传递 ✓ | 合规 |
| 2 数据真实性 | 种子统一 49 合规 ✓;但 09–18 在**文件顶设置 RNG 一次**,bootstrap/置换循环内直接 RNG.choice,未按 r-research-standards 在**每个随机步骤前立即重置**(结果依赖随机调用顺序) | P0(裁决)/P1(两成员初判) |
| 2 数据真实性 | 硬编码绝对路径 `/Volumes/tjogzt4T/...`(05/06/figED7/figS_zclip/09 h5ad)与 Python 内重复 ROOT 常量——换机即崩 | P0 |
| 3 运行验证 | run_all 无 Python 子进程调用、无执行日志 → 一键复现覆盖率 ~0%(Python 侧)/30%(R 侧) | P0 |
| 4 数据核对 | MANUSCRIPT_DRAFT.md(351 行)含 40+ 统计数字;抽查主数字可溯源(statistical_hardening.json d=0.6211/p=0.0173 与文稿 0.62/0.017 一致 ✓);**完整机器核对未执行** | P1 |
| 5 注释规范 | 注释全英文(中文 0 行)✓;代码头注释多数齐全(Purpose/Inputs/Outputs);**少数缺完整头**(14/16/verify_r_figures) | P1 |
| 5 身份清理 | 无期刊名/作者名;仅含数据盘机器路径(非个人身份信息,参数化后即消除) | P1 |
| 6 辩论 | 三轮收敛,第 3 轮全员"是否一致=是" | ✓ |
| 7 规范符合 | 00_global_config.R 规范(SEED=49/NPG 配色/7pt/画布常量)✓ | 保持 |

## 二、四方辩论一致结论(第 3 轮)

全员一致修改方案(codex 首轮"不变"经核实为格式笔误,其论证全指修改):
- **P0 五项**:①抽 replication_common.py ②修 10_*.R 扩展名 ③run_all 扩全链 ④种子逐次重置 ⑤路径参数化
- 种子优先级曾有分歧(codex/gemini 判 P1:同机同种子可复现;claude 与组长判 P0:违反项目硬性规范+随机序列依赖调用历史)——**组长裁决 P0**
- claude 提出 P2 文稿核对、codex/gemini 提出 P1——**组长裁决:文稿核对升 P1**(用户显式需求第 4 项)

## 三、修改计划(组长裁决)

### P0 — 正确性/复现性阻断(批准后先执行)
| # | 修改项 | 理由 | 预期效果 | 风险与回滚 |
|---|---|---|---|---|
| P0-1 | 新建 `code/replication_common.py`:收敛 per-cell vN 熵(eigvalsh 构造)、shannon_hist、contrast(bootstrap CI)、数据加载/缓存、ROOT 解析;11–18 七个脚本改为 import | 7 份逐字重复,任何构造修改需改 7 处,漂移风险高 | Python 净减 ~300–500 行;单一事实源;后续队列复制脚本直接复用 | 高(触碰全部复制脚本)→ 修改后全量重跑 11–18,逐文件比对 json 数字与现有一致;回滚点 = git 提交 + 旧文件备份 |
| P0-2 | `10_spatial_autocorrelation.R` → `10_spatial_autocorrelation.py`(内容纯 Python),修正 README/引用处 | R source 哑火;维护者误判语言 | 语言/扩展名一致;README 准确 | 低;仅改名+引用修正 |
| P0-3 | `run_all.R` 扩为全链主入口:补 00/01/05–08 R 链,Python 链(09–18)以 system2 子进程调用,写 `results/pipeline_run_log.csv`(script/start/end/status/key_metrics) | 一键复现覆盖率 0→100% | 全链一键复现;日志可审计 | 中;不改变脚本本身,仅编排 |
| P0-4 | 09–18 每个随机步骤(置换/bootstrap/采样)前立即重置 RNG(文件顶部之外,循环内 `RNG = np.random.RandomState(49)`);R 侧核查 07 置换循环 | r-research-standards 硬性要求;结果独立于随机调用历史 | 种子合规;跨环境可复现 | 低;重置为固定种子,输出应逐位一致(重跑验证) |
| P0-5 | 路径参数化:ROOT 收敛入 common.py;`/Volumes/tjogzt4T/...`(05/06/figED7/figS_zclip/09)提取为 config 变量/环境变量(默认值保留、可覆盖);09 h5ad 路径参数化不内嵌 | 换机即崩;规范"数据先入变量再传递" | 可移植;路径单一来源 | 低;默认值不变则输出不变 |

### P1 — 数据溯源与注释收口
| # | 修改项 | 理由 | 预期效果 |
|---|---|---|---|
| P1-1 | 写 `code/R/compare_manuscript_numbers.py`:正则抽取 MANUSCRIPT_DRAFT.md 全部统计数字 → 与 results/**/*.json、*_r.csv、NUMBER_TRUTH_TABLE.csv 交叉核对 → 输出对照表(文稿值/代码值/来源文件/一致?) | 用户需求 4;确保文稿每个数字可溯源 | 40+ 数字逐项核验,不一致处全部标出并修复(修复须用户确认) |
| P1-2 | 补全 14/16/verify_r_figures.py 等文件头(Purpose/Inputs/Outputs);全库身份信息终扫(期刊/作者/邮箱/用户名),发现即清理 | 注释规范统一;投稿匿名化 | 头注释 100%;0 身份残留 |

### P2 — 结构优化(可选,低风险)
| # | 修改项 | 理由 | 预期效果 |
|---|---|---|---|
| P2-1 | 目录分置:code/replication/(Python 复制链)+ code/R 保持 R 主链(或加 code/python/) | 消除 code/R 名称误导 | 结构清晰 |
| P2-2 | recompute_*.R 标注"one-off 审计脚本"并归档(不删除,留审计痕迹) | 与主链区分 | 主链清晰 |

## 四、执行顺序与验证标准(批准后)

1. git 提交现状(回滚点)→ 建分支 `code-review-2026-09`
2. P0-2 → P0-5 → P0-1(common 抽取最后改 11–18)→ P0-3
3. **逐脚本重跑验证**:每个被改脚本重跑,输出 json 与修改前逐位比对(数字不变为通过);11–18 数字若 ±1e-3 漂移即回滚检查
4. P1-1 数据核对(输出对照表后,不一致处交用户确认再改文稿)
5. P1-2 → P2(可选)
6. 全链 run_all 端到端 + 更新 results/REVISION_CHECKLIST.md(记录本审查)

## 五、待批准确认项
1. 修改计划整体批准?(可逐项批准/否决/调整优先级)
2. 目录分置(P2-1)是否执行,还是保持现状仅改名?
3. P1-1 核对发现文稿数字不一致时,修复权是否在用户(推荐:是,只标不擅自改)?
