# 四方团队 L3 评审 + 主席全层核验 —— BiB 投稿前终审报告

**日期**: 2026-09-13 | **协议**: manuscript-review-protocol v2.0（L0-L5 + G1-G7）
**目标期刊**: Briefings in Bioinformatics（2025 JIF 7.3，作者已定）
**三方**: a 工程师（GLM-5.3，工具版——max-turns 触顶失败，主席代行其数字核验全部完成）
b 方法学家（Qwen3.6，内嵌，53.7s 完整）/ c 审查员（LongCat-2.0，内嵌，51s 完整）

---

## 一、三方结论

| 席 | 结论 | 关键发现 |
|---|---|---|
| a 工程师 | 未产出（触顶 40 轮） | 主席代行：15+ 处数字核验（结果见 §二） |
| b 方法学家 | **有条件通过** | 高×5：Test 4 判定歧义、L785 null 设计-数字错配、增量 R² 与 Test 2 张力、临床阴性叙事、DrugComb 证伪定位；中×3：普查措辞；低×1 |
| c 审查员 | **有条件通过** | 拼写体系混杂（实锤）、句式碎片化、"not a biomarker"语气、无 AI 强套句 |

## 二、主席逐条核验（证据为王）

### 确认真实（需修）
| # | 发现 | 证据 | 分级 |
|---|---|---|---|
| 1 | **L785 null 设计-数字错配**：协议段写"无向双边交换"设计却配有向配置模型数字（0.130/z=3.45/p=5.7e-4） | `random_graph_null_summary.json`（有向: 0.1301 sd 0.0295 z=3.45）vs `census/null_netith_census_rewire.json`（无向: 0.141 [0.055,0.193] p=1/51），两键分存 | **P1** |
| 2 | **6 个文献只有名字引用**（Sobel/DirectLiNGAM/Chronos/Nyholt/Cheverud/Yadav），BiB 编号制违规 | L1 闭包审计 uncited=[16,20,21,48,49,50] | **P1** |
| 3 | **BiB 格式适配未完成**：全稿 NCS 式 "Extended Data"（10 图+2 表），OUP 无此分类；封面信 Display items 段同步 | grep: MS 27 处 + SI 12 处 + CL 1 处 | **P1（需作者拍板）** |
| 4 | **拼写体系混杂**：signalling×2（L192 正文；L1526 为 Banerji 真题名不可改）+ artefact×6 英式 vs signaling/characterized 美式 | grep 实锤 | **P1** |
| 5 | **PRISM 匹配细胞系数 487 vs 488**：L413 写 487（源自 R 脚本硬编码 N_SUB←487L），权威存档实测 488 | `prism_validation.json` n_lines=488 | **P2** |
| 6 | Test 4 判定标准表述歧义（criterion="必须重算" vs 结论"fails Test 4"）| L780 vs L809 | **P2（措辞澄清）** |
| 7 | "stringency demonstrated" 循环论证 + "only robust pass" 过强（b 中#6/7）| L812/L820 | **P2（措辞软化）** |
| 8 | 摘要 "not a biomarker" 断言语气 + "SI-N15 孤悬" + 句式碎片（c）| 摘要 | **P2（措辞）** |

### 驳回的误报
| # | 指控 | 裁决 |
|---|---|---|
| 9 | FDR 三口径不一致（b 中#8） | **误报**：276=主口径 / 264=MAD 基线 / 261=偏调整后，L336-341 上下文明确 |
| 10 | 方向一致数 270 vs 274-275 矛盾 | **误报**：270=聚焦 224 基因 MAD（Test 2 基线）；274-275=普查面板 MAD-800/Shannon/CytoTRACE，两个不同描述子 |

### 全部通过的数字核验（主席代行 a）
E2: full 0.2318 ✓ / equalized 0.1576 ✓ / rewire 0.1021±0.0290 ✓ / emp p 0.0198≈0.02 ✓
PRISM: median ρ=0.0022 ✓ / 0/1,482 FDR ✓ / 共享药 97 归因三值 ✓
TCGA meta: RE HR=0.8274 p=0.1209 ✓（26 癌种、9,633 样本、3,073 事件 ✓）
MAD 基线: 0.2736 / 270 正 / 264 FDR ✓；两套 null 设计 JSON 分存清晰 ✓
L1 其余：50 文献编号连续 ✓ / 图编号 4+10+6 ✓ / SI-N1..20 连续 ✓ / SI-M1..3 ✓ / SI-D1..3 ✓ / 26 表连续 ✓ / em-dash 0 ✓ / 2 个 placeholder 为合法如实声明（PRISM 403、Zenodo DOI 待插）✓
L4 渲染：round-6 视觉终检已过（20 图 bbox 0 违规）

## 三、编辑决定（模拟）
**Minor Revision（pre-submission）**。无方法学硬伤、无数字造假、无假引用；P1×4（含 1 项作者决策）+ P2×4 文本级修复后即达 BiB 投稿放行标准。

## 四、行动清单（待作者批准执行）

**P1 必改（投稿阻塞）**：
1. L785 null 错配修复：协议段改引无向设计数字（real 0.232 vs null 0.141 [0.055-0.193], emp p=1/51），Results 段保留有向设计原执行（z=3.45, p=5.7e-4）并各表设计名
2. 6 文献补数值引用（在名字首次出现处加 {[}n{]}）
3. **作者决策**：Extended Data 处置——主席建议并 SI 重编号（ED Fig 1-10 → Supplementary Fig 7-16，ED Table → Supp Table 27-28），全稿替换 + 封面信同步；备选：确认 BiB 是否接受（主席判断：不接受）
4. 拼写统一美式：signalling→signaling（L192 仅）、artefact→artifact ×6
5. PRISM 487→488（L413；L772 的 487-line subsample null 保留但注为近似值）

**P2 建议（随 P1 批量落稿）**：
6. Test 4 判定标准一句话澄清（criterion = 重算并如实报告衰减，通过/不通过指"关联保持性"）
7. "stringency demonstrated" → "stringency is demonstrated on this panel; the high Test-4 failure rate across descriptors suggests the test may be overly stringent for context-dependent measures"（b 建议采纳）；"only robust pass" → "most consistent topology-null signal"（b 建议采纳）
8. 摘要措辞：c 的 5 条句式修正 + "not a biomarker" → "should not be interpreted as a biomarker"

**保留的少数意见（不执行，供作者知悉）**：
- b 建议 Test 4 重构为分级标准（4a 衰减率 + 4b 方向一致）——较大改动，建议留待审稿人提出后再上
- b 建议 TCGA meta 补事后功效分析——GSE25066 已有（S7）；TCGA 层可选加一句话
- c 建议全稿拼写统一"美式"——已采纳（见 P1-4）

**执行后收尾**：xelatex ×2 重编译（0 缺字）→ SHA256 重生成 → verify_consistency 23/23 → verify_r_figures 20/20 → 提交。ED 并入 SI 若获批准，需同步 20 图文件重命名 + G7 命名四维对账 + GitHub netith-public 同步（走既有仓库，勿另建 force-push）。
