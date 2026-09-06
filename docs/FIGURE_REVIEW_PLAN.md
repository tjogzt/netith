# 图形系统审查修改计划(四方辩论裁决版)

**日期**: 2026-09-06 | **对象**: results/figures/r/ 全套 18 图(Fig1-4 + EDFig1-10 + FigS1-4)+ 66 panel 文件 + 14 图脚本
**机制**: 四方辩论 3 轮(lead 轮次空置,claude/codex/gemini 实质参与;第 3 轮未全员一致,以下为组长裁决)
**状态**: ⏸ 待用户批准——批准后方可修改图脚本并重渲染

## 一、预审事实(实测;修正辩论中错误计数)
- 规范:18 图全宽 179.9mm(180mm 双栏)直出;PNG 300dpi;PDF 矢量;verify_r_figures 18/18 通过;**当前字号最小 7.0pt**
- 配色:9 命名语义色单源(00_global_config.R),无散落 hex;Fig1/Fig2A 视觉核验无红绿同框、标签清晰
- **修正 panel 计数(pdf 唯一,曾按文件 ×2 误计)**:Fig1=4、Fig2=4、Fig3=8、Fig4=4;EDFig1=1、EDFig2=1、EDFig3=3、EDFig4=4、EDFig5=3、EDFig6=4、EDFig7=4、EDFig8=6、EDFig9=3、EDFig10=3;FigS1=3、FigS2=5、FigS3=3、FigS4=3 → 总 66 唯一 panel 文件;单图最大 8(Fig3)、6(EDFig8)
- 图脚本:fig03 头声明 8 panels A-H ✓;EDFig8 脚本 6 panels

## 二、四方辩论分歧与组长裁决
| 议题 | gemini | claude | codex | **组长裁决** |
|---|---|---|---|---|
| 配色方案 | 中国风表(黛蓝#1D3B4F/朱砂#FF4C00/竹青#3D8B37…) | 表不可直接用:双深蓝不可分、缺灰黑映射、红绿对需形状辅助 | 修正 hex(#2B6B7F/#C23B22),dichromat 验证 | **采纳修正版全表(下方§三),单源替换;dichromat 双模拟验证;红绿不同框规则保留,同框处形状/纹理辅助** |
| 字号 | 8pt 全校准,不妥协 | 8pt 单源改+同批重渲染,family 用 Noto Sans SC | 8pt+内边距-10%/图例列+1 防溢出 | **FONT_BASE 7→8(config 一处);先重渲染 2 张试点测溢出,若溢出仅收紧内边距/图例列,不允许局部降字号;family 保持 sans(Noto Sans SC 若可用则启用)** |
| 画布 | 主图 180mm;FigS 单栏 89.5mm | 同 + EDFig1/2 单栏 | 同 + EDFig6/7 单 panel 评估 | **主图 Fig1-4 维持 180mm 双栏直出;FigS1-4 与 EDFig1/2(单/双 panel 小图)改 89.5mm 单栏;余 ED 维持双栏;直出禁止缩放** |
| Fig3/EDFig8 数量 | 精简不拆分 | 拆分优先、删减须用户批 | 混合:精简+拆 | **不分拆(实际 8/6 panels 未超 8 上限);内部只做排布精简与必要删减清单(交用户逐个批准);新增 EDFig 待用户决定** |
| CVD 验证 | 色相差>30° | dichromat/模拟器+重渲染复检 | dichromat R 包 | **dichromat::simulate 双模拟 + 全表明度差 ≥0.15 约束** |

## 三、中国风 CVD-safe 配色替换表(组长定稿)
| 语义 | 现色 | 新色(中国风) | 色名 | 说明 |
|---|---|---|---|---|
| COL_NETITH 主信号 | #4DBBD5 青 | **#2E6F8E** | 黛蓝 | 明度适中,与 TCGA 竹青区分 |
| COL_GDSC 药敏/红 | #E64B35 | **#C03A2B** | 朱砂 | 压暗防亮刺,与 NER 琥珀色差足够 |
| COL_TCGA 青绿 | #00A087 | **#4A7C59** | 竹青 | 与朱砂不同框为原则 |
| COL_SIG 藏蓝 | #3C5488 | **#374E6E** | 靛青(深) | 与黛蓝保持明度差 ≥0.15 |
| COL_NER 橙 | #F39B7F | **#D9922E** | 琥珀 | 与朱砂需明度差;同框加形状 |
| COL_NS 非显著 | #8491B4 | **#9C8AA5** | 藕荷(灰紫) | 中性 |
| COL_REF 参考 | #B09C85 | **#8A7B6C** | 赭石 | 参考线/次要 |
| COL_GREY | #E0E0E0 | #E0E0E0 | 月白灰 | 保留 |
| COL_BLACK | #000000 | #000000 | 墨黑 | 保留 |
- NPG_COLORS 10 色槽内其余色(#4DAF4A/#FF7F00/#984EA3/#A65628)仅备用,替换为 Okabe-Ito 式 CVD 安全补色(需用到时:绿→#668B6E、橙→同琥珀、紫→#7A6F9E、棕→#8C6D5D)
- 热图/连续色标(EDFig3-4 等):双端色标同步换中国风(如 低=月白#F2EFE9 → 高=黛蓝/朱砂),禁用彩虹
- 验证流程:00_global_config.R 单源替换 → dichromat 模拟(deutan/protan)过表 → 18 图重渲染 → verify_r_figures 复核 → Fig1/Fig2A/EDFig3(热图)/FigS4 四图视觉抽检

## 四、优先级与预期效果
| 优先级 | 修改项 | 理由 | 预期效果 | 风险/回滚 |
|---|---|---|---|---|
| P0 | §三配色全表单源替换 | 用户核心诉求:中国风+CVD-safe;config 单源一处改 | 18 图风格统一、CVD 达标 | 低:色映射不变仅 hex;重渲染后四图抽检 |
| P0 | FONT_BASE 7→8pt | 用户明确 ≥8pt;单源 config | 全图可读性提升 | 中:密度溢出 → 试点 2 图先行 |
| P1 | FigS1-4 + EDFig1/2 单栏 89.5mm | 附录阅读场景;双栏浪费 | 版面适配 | 低:仅尺寸常量 |
| P1 | family 核查:Noto Sans SC 可用则启(中英混排),否则 sans | 字体统一性 | 统一字体 | 低 |
| P2 | Fig3/EDFig8 内排布精简 + 删减清单(交用户批准);panel 间距/对齐统一(2mm、无手工 nudge) | 数量合规(已 ≤8);对齐美化 | 版面整洁 | 低 |
| 附 | 逐图复核清单(渲染后):Fig2A 点/菱形形状保留并验色;EDFig3-4 热图色标;FigS4 红蓝 vs 对比;全图 panel 标签 A-Z 清晰;坐标轴无截断 | 防改色引入新问题 | 0 回归 | — |

## 五、批准后执行顺序
1. 备份当前 PDF/PNG(archive 时间戳)
2. config 单源改(配色+8pt+family)→ 试点 Fig1/Fig3 重渲染 → 溢出与 CVD 检查 → 通过后全 18 图重渲染
3. verify_r_figures 全检 + 四图视觉抽检 + 面板间距统一(P2)
4. 更新 docs 记录与 REVISION_CHECKLIST

## 六、待确认
1. §三配色表(hex 与色名)是否批准?个别色可调
2. 8pt 方案同意?(若溢出采用收紧内边距而非局部降字号)
3. FigS1-4/EDFig1-2 改单栏 89.5mm 是否同意
4. Fig3(8 panels)与 EDFig8(6 panels)**不分拆**,仅内排布精简——是否同意;有无必须删除的 panel(给出即执行)
5. family:优先尝试 Noto Sans SC 是否同意(需系统装字;无则回退 sans)
