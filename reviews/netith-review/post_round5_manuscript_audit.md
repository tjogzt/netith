# NetITH 课题 · round-5 变更后系统审计报告

日期:2026-09-10 · 协议:manuscript-review-protocol v2.0(L0-L5 + G1-G7)+ computational-paper-quality §8 四角色框架
触发:round-5 重大变更后回归复检(SR scaffold 事实修正、Discussion 重构、SI-N20/SI-M3/FigS6 新增、投稿包重建)
范围:主稿 MANUSCRIPT_DRAFT.md、Supplementary_Information.md/.tex、投稿包全部 md/tex、census 产物
原则:先报告批准后改——本报告不含任何未批准的修改。

## 1. 分层审计结果(证据逐项)

| 层 | 检查 | 结果 | 证据 |
|---|---|---|---|
| L1/G1 | 新项闭包(FigS6/SI-N20/SI-M3 主文+SI 引用) | ✅ PASS | 主文 4 处、SI 9 处引用;SI Contents 已更新(N1–N20/M1–M3/S1–S6) |
| L1/G1 | 旧计数残留(S1–S5/SI-N1–N19/SI-M1–M2) | ✅ PASS(主稿/SI) | 主稿与 SI 零残留;仅 conversion_record 历史条目(合规) |
| L2/G2 | 普查数字 ↔ 产物逐位核验(28 项) | ✅ PASS 28/28 | 所有正文/SI 数字与 results/control/census/* 一致(3 个疑似项复核为针句措辞,文本正确);NetITH null: real 0.232/mean 0.141/range [0.055,0.193]/emp p=1/51 ✓;Shannon OR 1.67 [1.15,2.42] p=0.007 ✓ |
| G3 | 参考文献 | ✅ PASS | round-5 未新增文献;[7] 等引用目标不变,无重排 |
| G4 | FigS6 渲染+嵌入 | ✅ PASS | SI PDF 6 图嵌入;FigS6 四标题 OCR 复核完整无截断(85mm/8pt) |
| G6 | 跨节一致性(新普查文本) | ✅ PASS | head-to-head 0.217(507 共享系)与面板 0.232 上下文区分明确;两种 null 设计(有向配置模型 0.130 vs 普查无向 0.141)分别描述不混淆;Limitations Shannon 防守与 four-test 段数字互洽 |
| G7 | FigS6 命名四维对账 | ✅ PASS | 文件名/label/文字引用/文件系统 四维一致 |
| L5 | 元数据对账 | ❌ FAIL ×1 | **COVER_LETTER.md L34 + Cover_Letter.tex L214:"Supplementary: 5 figures" → 应为 6** |
| G7 | 配套文档一致性 | ❌ FAIL ×1 | **SI_MAPPING_TABLE.md L3:"24 items SI-M1–SI-M2, SI-N1–SI-N19"(programmatically verified)→ 应为 26 项含 SI-M3/SI-N20** |

## 2. 发现清单(按优先级)

**P0(阻塞):** 无。

**P1(必须修,批准后执行):**
1. Cover Letter(投稿件):"Supplementary: 5 figures, 26 tables" → "6 figures, 26 tables";重建 Cover_Letter.tex/pdf 并重生成 checksum。
2. SI_MAPPING_TABLE.md(内部但被宣称"程序化核验"):24 items → 26 items(SI-M1–M3、SI-N1–N20);如该表逐项列出 SI 条目,需补 SI-M3 与 SI-N20 两行。

**P2(建议,作者取舍):**
3. GITHUB_README.md 图脚本清单缺 FigS6 行(复现性入口不完整)。
4. MAPPING_TABLE.md GSE25066 行残留"Fig S11"(现为 ED Fig 9),且 Reconstructability 行未挂 SI-N20。
5. docs/04_论文框架与投稿策略.md "5 figures" 为历史策略文档,可加注或忽略。

## 3. 四角色评审框架(课题级,computational-paper-quality §8)

| 角色 | 评分 | 证据与判断 |
|---|---|---|
| Editor(desk-reject 屏) | 8/10 | Bioinformatics 体裁高度对口(新方法+完整复现包+基准面板);叙事弧线完整(描述子→上下文依赖→四测协议→不可约性)。风险点:普查已证明"非最强关联",desk 屏须以"protocol+cleanness"开场而非强度——round-5 Discussion 已按此重构。desk reject 概率低。 |
| Methodologist(设计/协议) | 9/10 | 四测协议每测有先验判据;三种 null 设计互补(配置模型/符号置换/幅度匹配);纯度五估计;读出归因三因子;普查补齐跨描述子校准。残余弱点:跨行 null 口径不同已在文中声明为定性比较;SR scaffold 事实错误已修并留 SI-M3 复现验证(1e-12)。 |
| Statistician(统计可靠) | 8.5/10 | FDR 三口径显式区分(276/261/276);置换 p 分辨率 1/51 如实标注;CI 与 p 同源;PH 检验 1/23 披露;ΔR²=0.003 诚实报告;小样本声明(单切片、13–36 例)到位。扣分项:单细胞 d=0.69 未过 Bonferroni 五重校正(p=0.086,已披露);GSE25066 功效不足仅口头论证。 |
| Domain expert(新颖性边界) | 8/10 | NetITH 不是第一个网络熵描述子,但"purity-robust+方向满格+通过自身 null"的组合位点真实;真正的 moat 是**被校准的四测协议**(普查 7 描述子)——把"novelty"从描述子本身转移到评估标准。审稿人"为何不用 Shannon"问题的防守已备(Test-1+Test-3 双检验)。 |

## 4. 放行状态

- 数字层(L2)、渲染层(G4)、文件层(G7)、全局层(G6):**放行**。
- L5 元数据 + G7 配套文档:P1 ×2 待修(批准后 10 分钟内可完成并重编译封面信)。
- 结论:修复 P1 两项后,该投稿包达到投稿放行标准。

## 5. 待作者决策

- P1 两项是否批准修复?
- P2 三项是否一并处理?(建议 3/4 一并;5 可忽略)
