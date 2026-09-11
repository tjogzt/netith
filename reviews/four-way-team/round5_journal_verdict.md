# 第 5 轮四方辩论 · 主席裁决 — 投稿期刊选择（四步协议普查完成后）

日期:2026-09-10 · 辩论产物:`~/.fourteam/debates/20260910-012632`(3 轮,未机械收敛:c 末轮空输出复发,按预案 a+b+主席裁决)

## 1. 结论(一句话)

**首选维持 Bioinformatics(牛津,2025 JIF 5.5 / 5yr 7.5,订阅路径零 APC);升档 Briefings in Bioinformatics(7.3)由"后续 A"(NetITH 同款重连 null)的实测结果门控,通过后召开作者风险协商会定夺;Cell Systems 排除。**

## 2. 三方立场摘要与分歧点

| Agent | 终局立场 | 核心主张 |
|---|---|---|
| a 工程师(0.87) | 支持 Bioinformatics 首选 | 升档触发器="后续 A";文本件与 SR 修复为共享前置;驳回补小队列(dominated) |
| b 方法学家(0.90) | 支持 Bioinformatics 首选 | 叙事重构(纯度-稳健性权衡)+ A 显著 → "作者风险协商窗口";撤回自己的补队列建议 #6 |
| c 审查员(r0 0.78,末轮空) | Bioinformatics 首选,升档更保守 | 升档需独立临床验证;建议 TCGA 生存分析作 revise 备用筹码;排除 Cell Systems |

**分歧点**(已收敛/已裁决):
1. 升档触发条件:c 要求"独立临床验证"才开升档 vs a/b 的"后续 A 门控+作者风险协商"。→ 裁决:采用 a/b 的协议,但保留 c 立场为冲高前的最后门槛参考(见 §5)。
2. 补小型独立 neoadjuvant 队列(c r1 复活,b r0 原提议)→ a 驳回成立(b 撤回):GSE25066 已是该领域最大阵列队列之一,更小队列 CI 只会更宽,且未预注册第二队列自带 outcome-hunting 标签——决策价值≤0。已封口。
3. TCGA 生存分析:a/b 列为"不做"(已知阴性),c 列为"建议做"。→ 裁决:折中为"备用弹药,不预置正文"(见 §4 建议做)。

## 3. 采纳依据(引用实测论据)

1. **普查双刃剑的真实权重**:Shannon 0.357(274/286)+ Test-4 OR 1.67 p=0.007 是客观存在的"审稿人预设问题"——投 7+ IF 时 novelty 防守最薄弱,NetITH 仅剩"纯度最干净 0.093 + 方向满格 286/286 + 唯一通过自身 Test-1"三点,而后者正是 Bioinformatics"Methods"栏位的标准叙事,不是 Cell Systems 的概念性突破叙事。→ 支持首选 Bioinformatics。
2. **后续 A 的决策价值双分支均正**:成本 1 天(配置级改动,census 已产出 SR/DNE 的 50 次 rewired null 函数 `null_sr_dne_activity.json`);A 显著 → 堵住"跨行 Test-1 null 口径不一"的审稿风险并开启协商窗口;A 不显著 → 稿件获得同款 null 的诚实披露,直投不损失。→ 必做。
3. **期望值计算**:Bioinformatics 订阅路径零 APC、5yr IF 7.5 与 BiB(8.7)实际差 1.2、接受率 20-25% 且文体高度对口;作者临床背景无高 IF 急迫性。风险-收益比在现证据强度下最优。

## 4. 行动项清单

**必做(T0-T+2,任何档位共享前置):**
1. 修复 SR scaffold 描述错误(ED Fig 6 caption + Methods:实际为 800 基因相关网络回退路径,非 STRING scaffold),通过内部复现检查。
2. Discussion 重构三件套:(a) 读出特异性转为 readout 属性普适论述;(b) 新增"为何不用 Shannon"小节(防守:Test-1 幅度匹配 null p=5.7e-4 + Test-3 纯度 0.093 双检验);(c) GSE25066 阴性(OR 0.86 p=0.29)诚实披露 + 信号来源分解解释(拓扑承载 vs 静态强度)。
3. 执行后续 A:NetITH 239 基因 Laplacian 图接入同款 50 次重连 null(权重洗牌),产出与 SR/DNE 同口径的 emp p。
4. 锁定 Bioinformatics 投稿包(manifest/reporting/README/repro),订阅路径。

**条件执行(T+3,仅当 A 显著):**
5. 作者风险协商会(15 分钟):披露 GSE25066 结构性软肋 + 5yr IF 差 1.2 + BiB 全 OA APC US$3,885;作者拍板是否冲 BiB;无论结果,T+7 当周提交。

**建议做(不阻塞):**
6. 备用 response-to-reviewers 模板,预演"为何不用 Shannon"。
7. TCGA 生存分析备用弹药(KM + C-index 增量 vs Shannon/MAD),仅在收到"补临床数据"revise 意见时启用——已知 TCGA meta HR=0.827 p=0.121 阴性,不预置正文。

**不做:**
8. Cell Systems(78 篇/年,无概念性突破必 desk reject);9. 补小型临床队列;10. 阶梯投稿策略。

## 5. 保留的少数意见(供复核)

c 审查员:"A 显著仍不足以冲高 BiB——升档的充分条件是独立临床验证"。若后续 A 显著且用户选择冲高,此立场作为投稿前的最后门槛:冲高仅以"作者知情风险偏好"进行,团队不提供必胜承诺。

## 6. 状态

- 待用户批准后执行 §4 必做项(遵循 REVIEW_PROTOCOL:先报告批准后改)。
- 后续 A 的计算脚本复用 `scripts/02_controls/run_descriptor_census.py` 的 rewire 函数,输出 `results/control/census/null_netith_census_rewire.json`。

## 7. 终局决定(2026-09-10 作者批准)

- 用户决定:**冲 BiB**(Briefings in Bioinformatics,2025 JIF 7.3/5yr 8.7,全 OA APC US$3,885)。
  依据:PubMed 2025 实测 BiB 原创研究占 ≈89%(622 篇中综述 69 篇),benchmark 文体对口;
  后续 A 已通过(real 0.232 vs 同款重连 null 0.141,p=1/51);ARS 面板 Minor Revision
  条目已全部执行(S9 稳定化:SR p=0.137/DNE 0.059 边际/activity 500 抽 p=0.114 均未通过,
  "仅 NetITH 通过"结论成立)。
- 执行:封面信重定向 BiB(协议为第一卖点+七描述子普查校准句+原创研究方法定位);
  README/manifest/reporting/GITHUB/enquiry/email 目标期刊全链同步;Cover_Letter 重编译 3 页 0 缺字。
- 详见 reviews/four-way-team/journal_landscape_survey.md(候选全景)与 D-75。
