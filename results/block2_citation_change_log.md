# Block-2 图注改动 + 正文补引位置记录(2026-09;commit 6cfb80d / f2ae579)

## 1. 正文新增图形引用(全部为语义锚点插入,句子数值未动)

| 图形 | 插入位置(节/句) | 形式 |
|---|---|---|
| Extended Data Fig. 3 | §Basic properties · "Proliferation controls attenuate but do not abolish the drug-sensitivity association" | (Extended Data Fig. 3; SI-N3) |
| Extended Data Fig. 5 | §Basic properties · "Phospho-NetITH correlates moderately … (ρ=0.52) but does not improve drug-sensitivity prediction" | (Extended Data Fig. 5; SI-N1) |
| Extended Data Fig. 1 | §Within-system chemotherapy validation · 段末 "…directional analyses under strong assumptions are in SI-N2" | (SI-N2; Extended Data Fig. 1) |
| Extended Data Fig. 8 | 同上段 · TCGA 治疗分层句 "(treated HR=0.845 … interaction p=0.54)" | (…; Extended Data Fig. 8; SI-N6) |
| Extended Data Fig. 2 | §Genomic independence bullet · "(largest FERMT2 d=−0.64; Fig. 3b)" 之后 | per-gene NetITH–CRISPR correlation volcano in Extended Data Fig. 2 |
| Extended Data Fig. 10B | Discussion/校准段 · DCA 句 "(…; Supplementary Table 20; SI-N5)" | (…; Extended Data Fig. 10B; Supplementary Table 20; SI-N5) |
| Supplementary Fig. 1b | Spatial 段 · Xenium "tumour-intrinsic gradient is inverted (core→margin ρ=−0.091)" | inverted (Supplementary Fig. 1b; core→margin …) |
| Supplementary Fig. 1c | Spatial 段 · "the ovarian negative control and CRC/LUAD coverage failure" | the ovarian negative control (Supplementary Fig. 1c) and … |
| Supplementary Fig. 3 | §Definition · "…absolute values scale with TF-set size (SI-M1)" | (Supplementary Fig. 3; SI-M1) |
| Supplementary Fig. 4 | §Construct Controls · "sign-null … → unsigned (|w|) 0.174 → signed 0.232, i.e." | signed 0.232 (Supplementary Fig. 4), i.e. |

## 2. 图注改动(全部迁就实绘内容,数值取自同一缓存数据)

- **EDFig1**: 删幽灵 "(B) Edge confidence distribution";(A) 改为点明 9 节点含 NetITH/增殖/药敏表型变量;边数 15(CSV 实证 15 行)。
- **EDFig2**: 整条重写为相关火山(17,931 基因;ρ −0.35…+0.28;Bonferroni 2.8×10⁻⁶,21 基因显著)。
- **EDFig4**: B 改 top 中介文本面板(PAX5 82.2%;45 TF 可估路径);C 数字改缓存(mean ρ=−0.311,283/286 负);D 改 11/190 显著(5.8%);A 保留。
- **EDFig5**: B "Top 20 drugs" → "Top 12 drugs …(best: Sepantronium bromide, |ρ| 0.001→0.016, +1,474%)"。
- **Fig3B/C 图注**: 删 "one point per gene"(直方图措辞);Fig3H 图注补量纲(实绘 0.28 vs 0.007/32 型表达层;注明匹配定义 0.126/中位 0.173/33 型为正文所用)。
- **Fig2 正文段序**: IMvigor(2d)段与 GSE25066(2c)段互换 → 引用序 a,b,c,d。
- **Fig3 bullet**: "Topology contribution, not single-gene reconstruction.(Fig. 3f,g)" → "Topology contribution and benchmark standing.(Fig. 3f)…(Fig. 3g) benchmark…276/286"。
- **SI 清单**: "Supplementary Figures S1–S3" → "S1–S4"(MANUSCRIPT L298 与 SI 目录两处)。
- **SI-N2**: 14 → 15 directed edges(两处);"All 14 edges reflect TF-TF regulatory relationships" → "All 15 directed edges carry non-zero directional confidence…"。
- **ED 首次出现序**: 插入后为 ED3, ED5, ED6, ED1, ED9, ED8, ED2, ED4, ED10, ED7 非递增 → 正文已加 HTML editorial 标记(编辑阶段重排)。

## 3. 未擅自改的科学取舍(留待用户)

1. **Fig3H 面板口径**: 面板仍绘"表达层模块保持"对比(GDSC 0.28 vs TCGA 每癌中位 0.007/32 型);主文 L64 已将 ~40 倍坍缩表述为 definition-mismatch 并给出匹配定义估计(0.126 泛癌;中位 0.173/33 型)。选项 a) 保持现面板+图注说明(现态);b) 用匹配定义数据重画 H(需数据存在 + 批准)。
2. **EDFig4B 面板 CI 标签**: 面板文字 "82.2% mediated" 旁印 "CI95 [10.2%, 22.5%]",CI 列实为间接效应尺度(0.10–0.23),同标 % 会误导 → 建议改为 "bootstrap CI95 on indirect effect [0.10, 0.23]"(标注级修正)。
3. **SI-N16 L157 表述**: 模块保持节仍以 "~40-fold collapse (0.28 → median 0.007/32 型)" 为主句,与主文 L64 的匹配定义修正(0.126)并存 → 是否补一句限定说明由用户裁决。
4. **EDFig1/SI-N2 节点口径**: DirectLiNGAM 图含 NetITH/增殖/药敏 3 个表型节点(非 239 基因节点);图注已如实点出,SI 措辞已改;如需在 SI 说明表型变量纳入原因可再补。
