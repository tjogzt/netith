# Panel 级格式与文稿图形引用修订方案(待用户批准)

**来源**: Panel 级细审(机器扫描+视觉抽审+代码语义)+ 文稿图形引用核对(`results/panel_review_draft.md`、`results/figure_citation_check.md`)
**状态**: ✅ 2026-09 已按用户答复执行("按照你的建议来";A→删 EDFig1 B 描述 + SI-N2 15;B→EDFig2 图注迁就脚本;C→EDFig3 脚本改 median+bootstrap;D→EDFig5 图注 12;E→补引按语义锚点;F→默认批准)
**执行记录**: 语义色纪律 → commit 9e9607a/39b5fa3;图注+补引+纠错 → commit 6cfb80d(变更明细见 results/block2_citation_change_log.md);格式统一(§三.1-4)与 Fig3D 密度(§三.6)待块 3;§三.5 色纪律已执行;§三.7 Fig3H 量纲已在图注落地(面板口径取舍见 log 第 3 节,待用户)

## 任务 3 收尾(已执行)
- ✅ 数据盘挂载 → figED7 重渲染成功 → **verify 18/18 全通过**(8pt/300dpi/尺寸合规)

## 一、图注与脚本内容不一致(4 硬 + 2 轻;均需内容取舍)
| # | 位置 | 问题 | 选项(❓) |
|---|---|---|---|
| 1 | EDFig1 图注 | 图注写 (A)+(B) 两面板,脚本只有 A(B=幽灵) | ❓ 删图注 B 描述 或 补画 B 面板(Edge confidence distribution,需数据+设计) |
| 2 | EDFig2 图注 | 图注写"差速依赖 MW/BH/d/FERMT2/PTK2/18,435 基因";脚本实绘"CRISPR–NetITH 相关火山(17,931 基因,ρ,Bonferroni)" | ❓ 二选一:改图注适配相关火山,或改脚本画差速依赖(对应 Fig3B 数据) |
| 3 | EDFig3 图注 | 图注"bootstrap/median 14.8%";面板 A 实为 mean、面板 B 实为 Sobel p 瀑布 | ❓ 图注改"mean+Sobel(p 瀑布)",SI-N3 保留 bootstrap 补充说明;或脚本面板改 median+bootstrap |
| 4 | EDFig5 图注 | "Top 20 drugs" vs 脚本实际 top 12 | ❓ 图注改 12 或脚本扩展至 20 |
| 5 | EDFig4 图注 B(轻) | 图注描述 57×50 中介链;面板 B 仅为单 top 中介文本 | 建议图注收敛描述(按面板实际) |
| 6 | Fig3 正文 3f,g(轻) | 正文将 G(5-ITH benchmark)归入"topology 主题" | 建议正文措辞调整为"F ablation;G benchmark",或拆分引用 3f 与 3g 分开表述 |

## 二、正文漏引/清单(文稿修改,无内容取舍,可直接批)
| # | 修改 | 类型 |
|---|---|---|
| 1 | 正文补引 EDFig1/2/3/5/8(五张 ED 图正文零引用,现仅 SI 注记引用)——需在相应 SI 讨论处插入正文级引用 | 补引 ❓ 插入位置由你/我按语义建议 |
| 2 | 正文补引 FigS3(现以 SI-M1 引用)→ 建议正文首次语义点补 "Supplementary Fig. 3";FigS4 正文零引用 → 在符号置换 null 或构造对比处补引 | 补引 ❓ |
| 3 | SI 清单 "S1–S3" → "S1–S4"(两处:L298 与 SI 目录 L215) | 纠错 |
| 4 | EDFig10B 与 FigS1b/c 显式引用补齐(轻) | 补引 |
| 5 | Fig2 引用顺序 d→c 交换;ED 首次出现顺序 6,9,4,10,7 非递增——按 ED 图号重排正文引用顺序(编辑阶段处理,标记即可) | 顺序 |
| 6 | figS_zclip_sensitivity.R 不产图却在 code/R/figures/ → 移至 code/R/(分析脚本),头部注释更新 | 代码整理(直接执行) |

## 三、Panel 格式统一(Panel 级细审发现;直接可批后执行)
| # | 规则化修改 | 范围 |
|---|---|---|
| 1 | 小数位统一:ρ/r/d/HR/OR 一律 2 位(特殊 3 位如 p=0.400 类按量纲);百分比 1 位;坐标轴刻度保留 ggplot 默认 | 全部 18 图标注文本(改脚本 sprintf 格式) |
| 2 | p 值规则:p≥0.001 用小数(2-3 位,如 p=0.409),p<0.001 用科学计数(如 p=4.1×10⁻⁴³);统一 "p = x" 或 "p=x" 一种 | 全图 |
| 3 | 显著性星号仅在无具体 p 值处使用;图注统一声明阈值 | 全图(检查现有星号上下文) |
| 4 | 误差线标注含义(±SD/±SE/95% CI):在每条误差线图注/图内注明 | 全图 |
| 5 | 语义色纪律:COL_GDSC/TCGA/SIG/NER 仅限各自语义内容;Fig3D concordant 标记绿与 Fig3E nested-CV 柱色等挪用场景换无语义强调色(新增 COL_ACCENT) | 代码层排查+替换 |
| 6 | Fig3D 面板文字密度:精简注释(建议 "62/3,106 concordant (green)") | Fig3 |
| 7 | Fig3H 图注补量纲:TCGA R² 为 32 癌种**中位数**,与全局固定构造值(0.126,见 SI)区分说明 | Fig3H 图注/正文 SI 交叉说明 |

## 四、执行顺序(批准后)
1. 代码整理:figS_zclip_sensitivity.R 移出 figures(低风险先行)
2. ❓ 项回执后:改图注或改脚本(EDFig1/2/3/5)+ 语义色/格式统一 → 重渲染受影响图 → verify+抽检
3. 文稿修改:补引/纠错/顺序(逐处经你确认后改 MANUSCRIPT_DRAFT.md 与 SI)
4. git 提交 + REVISION_CHECKLIST 记录

## 五、请拍板(❓ 项汇总)
A. EDFig1:删图注 B,还是补画 B?补画需提供/同意使用 Edge confidence 数据(脚本外数据存在?)
B. EDFig2:图注迁就脚本(相关火山)还是脚本改画差速依赖?
C. EDFig3:图注改 mean+Sobel,还是脚本改 median+bootstrap?
D. EDFig5:图注 12 还是脚本 20?
E. 五张 ED 图正文补引位置:允许我按语义建议插入?(插入后给你过目)
F. 其余(一.5/6、二、三)无内容取舍项默认批准?
