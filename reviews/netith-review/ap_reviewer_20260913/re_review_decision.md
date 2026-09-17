# Re-review 编辑决定（Phase 2B 整合）— NetITH 稿件

- **模式**：academic-paper-reviewer v1.11.1 re-review（验证复审）
- **输入**：三席位验证报告（Methodology/Domain/Perspective，逐条追溯矩阵，2026-09-18）
- **整合**：主席（chairperson）——按技能 re-review 协议做 Phase 2B 整合与决定

---

## 1) 验证裁决总表

| 席位 | 负责条目 | 落实 | 部分落实 | 未落实 |
|---|---|---|---|---|
| Methodology (R1) | A1–A8 | 8 | 0 | 0 |
| Domain (R2) | C1–C9, D4/D5 | 7 | 4 | 0 |
| Perspective (R3) | B1–B10, D1–D3, D6–D9 | 8 | 6 | 2 |

**合计：35 条中 23 条落实、10 条部分落实、2 条未落实。** 无一条停留在"回复信层面"而未改稿件——全部修订均可在修订稿中找到行级证据。

## 2) 两条"未落实"的裁决

| 条目 | 首轮要求 | re-review 发现 | 本轮处置（2026-09-18 执行） |
|---|---|---|---|
| **D1** 封面信改投 Bioinformatics | Cover letter 相应调整 | `Cover_Letter.tex` 是旧版编译产物（Genome Biology 指向、旧标题、50-draw null、seven-descriptor 口径） | **已修复**：从 `docs/COVER_LETTER.md`（此前已重写的 Bioinformatics 版）重编译 Cover_Letter.tex/pdf（2 页 0 缺字），三处陈旧全部消除 |
| **B1** SI 内页标题 | 删除/弱化 "partly transferable" | SI 内页标题（L241）沿用旧标题 | **已修复**：同步为新标题 |

**裁决**：两条"未落实"均为**产物同步滞后**而非内容拒绝——修订内容早已存在（docs/COVER_LETTER.md 与主稿标题），只是编译产物未跟随。修复后两条均转"落实"。

## 3) 残留问题处置（13 条）

三席位报告的残留/新引入问题已全部执行：

| # | 来源 | 问题 | 处置 |
|---|---|---|---|
| 1 | R1-N1 | Fig.1d 图例 50 rewired/z=3.45 | 图注改 1,000 rewired/empirical p=0.001/z=3.35；**图内标签同步重出**（fig01 面板 D "1,000 rewired networks"） |
| 2 | R1-N2 | z/p 两套值并置 | L110 显式区分"原 50-rewire 执行 z=3.45"与"1,000-rewire 执行 z=3.35" |
| 3 | R1-N3 | null 均值三口径（0.127/0.140/0.130） | SI-N20 的 0.130 改为 0.127±0.031（1,000 rewires） |
| 4 | R1-N4 | 574-edge vs 613-edge | SI-N20 改为 613-edge |
| 5 | R1-N5 | MAD 264 vs 272 | Fig3G 图例标注 "(census, 800-gene)" |
| 6 | R1-A1残留 | "von Neumann" 多处未对冲 | 主稿 L28/L88/L190 + SI 首部加全局声明句（"von Neumann entropy 指 clipped spectral entropy，SI-N18"） |
| 7 | R2-N1 | SI-N15 交叉引用错标 ×5 | 摘要/L77×2/L110/L126 单细胞指针全部改 SI-N11 |
| 8 | R2-N2 | "construction labels in SI-N18" 悬空 | 改指 Online Methods（Supplementary Table 27） |
| 9 | R2-N3 | Biermann/Alvarez-Breckenridge 命名混并 | 改为 "Alvarez-Breckenridge et al.（治疗状态按馆藏策展 [29]）" 去编号；Biermann [57] 自参考文献表移除，Pozniak→[57]、Xue→[58]（SI 引用同步） |
| 10 | R2-N5 | 32 vs 33 癌种 | 图 3h 图例标注"32=expression-level evaluable set"；SI-N15 补"旧 0.007 已被匹配定义 0.126 取代" |
| 11 | R2-N6 | TCGA 矩阵两名称 | L124 统一为 "EB++AdjustPANCAN matrix" |
| 12 | R3-N6 | Fig2C 图注 "construction artifact" | 改 "construction change" |
| 13 | R3-N7 | SI-N3 vs SI-D1 增殖定性矛盾 | SI-N3 对齐 SI-D1/主稿（AUC 崩溃+PRISM null 为更强证据） |

**未闭合（如实保留，标注为已知限制）**：
- Li et al. Nat Med 2019（GSE123139）无编号条目——身份未核验，遵守"不添未核验引用"铁律，保留 name-year 形式待后续核实；
- ε 分布仅 GDSC（TCGA/GSE25066 未算）；
- E2/表达置换 null 仍 100 抽（已披露，非标题级）。

## 4) 新编辑决定

**决定：Minor Revision（收尾性小修后可直接投稿 Bioinformatics，无需再审）。**

- 首轮 Major Revision 的 36 条路线图**实质性落实**（23 落实 + 10 部分 + 2 产物滞后已修），三席的 Major 级发现（A1 熵合法性、B2 有效维度、B6 转化矛盾、B7 so-what、C1 SI 矛盾）全部闭合；
- 本轮 13 条残留均为机械性文档一致性修复，已全部执行并验证；
- 保留的 3 条未闭合项是作者已声明的诚实限制，不构成方法学缺陷。

**验证证据**：三文档重编译（主稿 23 页/SI 38 页/封面信 2 页，0 缺字）、Fig1D 重出（1,000 rewired）、verify_consistency 23/23、verify_r_figures 19/19。

*本决定由主席基于三席位验证报告整合，未引入报告之外的批评。*
