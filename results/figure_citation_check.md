# NetITH 文稿图形引用核对报告

- **核对对象**: `results/MANUSCRIPT_DRAFT.md`（351 行，正文 + 图注）
- **图形脚本**: `code/R/figures/*.R`（19 个脚本，其中 1 个为非图形脚本）
- **实际图形文件**: `results/figures/r/`（18 张合成图 + panels/）
- **补充图注来源**: `results/submission/Supplementary_Information.md`（SI 自包含文件，含 S1–S4 图注与 SI 注记）
- **核对方式**: 只读核对，仅写出本报告

---

## 结论摘要

1. **18 张实际图全部存在**，与题述 panel 结构一致；`results/figures/r/*.png` 共 18 张（另有 `panels/` 逐 panel 导出）。
2. **正文引用的所有图号/panel 均真实存在**，未发现引用不存在的图/panel（无 EDFig11、无 Fig2E、无 Fig5/6 之类）。
3. **5 张 Extended Data 图（EDFig1/2/3/5/8）在正文中从未被引用**，只在 SI 注记里被引用；**FigS3、FigS4 在正文中从未被引用**。
4. **FigS4 是"孤儿图"**：正文 SI 清单写"Supplementary Figures S1–S3"（第 298 行），漏列 S4；SI 文件本身却含 S4。
5. **4 处图注与脚本 Purpose/实际绘图内容不一致**（EDFig1 幽灵 panel B；EDFig2 统计量错配；EDFig3 bootstrap vs Sobel；EDFig5 top-20 vs top-12），另有 2 处轻微（EDFig4 面板 B 内容；Fig3 3g 主题）。
6. **`figS_zclip_sensitivity.R` 不产生图形**：输出到 `results/control/zclip_sensitivity.{json,median_rho.csv}`（均存在），无 `results/figures/r/` 图形输出；正文正确未把它算作 FigS，而是作为 SI-N14(d) 注记引用。脚本名与所在目录（`code/R/figures/`）具有误导性。

---

## 表 1：每张实际图 × 文稿引用 × 图注 × 问题标记

图注列"有"指图注存在于 MANUSCRIPT_DRAFT.md；"(SI)" 指图注只在 SI 文件。

| # | 实际图（NAME） | 实际 panel | 正文引用 | 引用位置（行/节） | 图注 | 问题标记 |
|---|---|---|---|---|---|---|
| 1 | Fig1_netith_definition_distribution | A–D (4) | ✓ Fig. 1；Fig. 1d | L35 §A-定义；L41 §Construct Controls | 有 (L242) | ✓ |
| 2 | Fig2_drug_response_clinical | A–D (4) | ✓ Fig. 2a/2b/2c/2d | L45/L49/L53/L51 §Context-Dependent | 有 (L248) | ✗ 引用顺序 a,b,**d,c**（d 先于 c） |
| 3 | Fig3_robustness_construct_validity | A–H (8) | ✓ Fig. 3a–3h | L58/59/60/64 §Limited Reconstructability | 有 (L254) | ✗ 3f,g 归"topology"，但 G 为"benchmark vs 5 ITH" |
| 4 | Fig4_ner_hypothesis_generation | A–D (4) | ✓ Fig. 4 | L67 §Hypothesis Generation | 有 (L264) | ✓ |
| 5 | EDFig1_causal_graph | A (1) | ✗ 正文未引 | —（仅 L274 图注；SI-N2 引用） | 有 (L274) | ✗✗ 图注描述 (A)+(B)，实际只有 A；SI 写"14"边 vs 实际 15 边 |
| 6 | EDFig2_crispr_volcano | A (1) | ✗ 正文未引 | —（仅 L276 图注；SI-N7/N17 引用） | 有 (L276) | ✗✗ 图注写"differential dependency/MW/BH/d=−0.64"，脚本实绘"相关火山/Bonferroni/ρ"，N 17,931 vs 18,435 |
| 7 | EDFig3_proliferation_mediation | A–C (3) | ✗ 正文未引 | —（仅 L278 图注；SI-N3 引用） | 有 (L278) | ✗✗ 图注"bootstrap/median 14.8%"，脚本面板 B 实为"Sobel p 值瀑布"，A 为"mean" |
| 8 | EDFig4_perturb_seq | A–D (4) | ✓ Extended Data Fig. 4 | L68 §Hypothesis Generation | 有 (L280) | ✗ 图注 B"TF 中介链(57×50)"，脚本 B 仅"单个 top 中介文本面板" |
| 9 | EDFig5_phospho_netith | A–C (3) | ✗ 正文未引 | —（仅 L282 图注；SI-N1 引用） | 有 (L282) | ✗ 图注 B"Top 20 drugs"，脚本实绘"top 12" |
| 10 | EDFig6_teschendorff_benchmark | A–D (4) | ✓ Extended Data Fig. 6 | L41 §Construct Controls；L109 §Discussion | 有 (L284) | ✓ |
| 11 | EDFig7_emt_stemness_dtp | A–D (4) | ✓ Extended Data Fig. 7 | L83 §Discussion | 有 (L286) | ✓ |
| 12 | EDFig8_treatment_stratified | A–F (6) | ✗ 正文未引 | —（仅 L288 图注；SI-N6 引用） | 有 (L288) | ✓（仅未在正文引用） |
| 13 | EDFig9_neoadjuvant_pcr | A–C (3) | ✓ Extended Data Fig. 9 | L53 §Context-Dependent；L144 §Methods | 有 (L290) | ✓ |
| 14 | EDFig10_calibration_dca_nomogram | A–C (3) | ✓ Fig. 10A、10C | L73 §Hypothesis Generation/校准 | 有 (L292) | ✗ 面板 B(DCA)未显式引用（文字提到但无"10B"） |
| 15 | FigS1_spatial_transcriptomics | A–C (3) | ✓ Supplementary Fig. 1a | L79 §Single-Cell & Spatial | (SI, L227) | ✓（仅引 1a，B/C 未显式引用） |
| 16 | FigS2_sample_flow | A–E (5) | ✓ Supplementary Fig. 2 | L118 §Methods/Data Sources | (SI, L231) | ✓ |
| 17 | FigS3_tf_subset_50pct | A–C (3) | ✗ 正文未引（内容经 SI-M1 引用） | L35 §Definition（SI-M1） | (SI, L239) | ✗ 正文未作"Supplementary Fig. 3"引用 |
| 18 | FigS4_signed_vs_unsigned | A–C (3) | ✗ 正文未引 | —（仅 SI 文件 L244–247） | (SI, L247) | ✗✗ 正文 SI 清单" S1–S3 "漏列 S4；正文零引用 |

> 备注：FigS1–S4 的图注不在 MANUSCRIPT_DRAFT.md 内，正文第 298 行声明"Supplementary Figures S1–S3 (embedded with full legends)"，实际图注位于 `results/submission/Supplementary_Information.md`。

---

## 表 2：文稿引用的每个图/panel → 实际是否存在 → 判定

| 文稿引用 | 形式 | 实际对应 | 判定 |
|---|---|---|---|
| Fig. 1 | 整图 | Fig1 (A–D) | ✓ 存在 |
| Fig. 1d | panel | Fig1 面板 D | ✓ 存在 |
| Fig. 2a | panel | Fig2 面板 A | ✓ 存在 |
| Fig. 2b | panel | Fig2 面板 B | ✓ 存在 |
| Fig. 2c | panel | Fig2 面板 C | ✓ 存在 |
| Fig. 2d | panel | Fig2 面板 D | ✓ 存在 |
| Fig. 3a / 3b / 3c / 3d | panel | Fig3 面板 A/B/C/D | ✓ 存在 |
| Fig. 3e | panel | Fig3 面板 E | ✓ 存在 |
| Fig. 3f,g | panel | Fig3 面板 F/G | ✓ 存在 |
| Fig. 3h | panel | Fig3 面板 H | ✓ 存在 |
| Fig. 4 | 整图 | Fig4 (A–D) | ✓ 存在 |
| Extended Data Fig. 4 | 整图 | EDFig4 (A–D) | ✓ 存在 |
| Extended Data Fig. 6 | 整图 | EDFig6 (A–D) | ✓ 存在 |
| Extended Data Fig. 7 | 整图 | EDFig7 (A–D) | ✓ 存在 |
| Extended Data Fig. 9 | 整图 | EDFig9 (A–C) | ✓ 存在 |
| Extended Data Fig. 10A | panel | EDFig10 面板 A | ✓ 存在 |
| Extended Data Fig. 10C | panel | EDFig10 面板 C | ✓ 存在 |
| Supplementary Fig. 1a | panel | FigS1 面板 A | ✓ 存在 |
| Supplementary Fig. 2 | 整图 | FigS2 (A–E) | ✓ 存在 |

**结论**：正文引用的全部 19 条图/panel 引用均对应到真实存在的图/panel；**无引用不存在之图**。

---

## 问题清单（只标记，不改稿）

### A. 图注与脚本/实际图内容不一致（最重要）

1. **EDFig1 幽灵 panel B**：图注（L274）写 "(A) 因果图 … (B) Edge confidence distribution"，但 `figED1_causal_graph.R` 仅生成 1 个面板（`save_panels(list(pA))`），`results/figures/r/panels/` 无 `EDFig1_causal_graph_panelB`。→ 图注引用了不存在的面板 B。
   - 附带：图注写 "15 directed edges"；SI-N2（SI 文件 L23）写 "14 directed causal edges"；`ext_d1_causal_discovery.csv` 实际 15 行数据 = **15 边**，故 SI 的 "14" 为错值（图注 15 正确）。

2. **EDFig2 图注统计量错配**：图注（L276）描述 "differential dependency（Mann-Whitney U, BH FDR, Cohen's d, FERMT2 d=−0.64 / PTK2 d=−0.54, 18,435 genes）"——这是 Fig3B 用的 `depmap_differential_dependency.csv`（18,435 行）内容。但 `figED2_crispr_volcano.R` 实绘 **CRISPR–NetITH 相关火山**（`ext_d1_crispr_netith_correlations.csv`，17,931 基因；x=ρ、Bonferroni 阈值、标签 "Bonferroni"）。→ 图注描述的是另一套分析（差速依赖），与脚本实际绘图（相关火山）不符。

3. **EDFig3 方法标签错配**：图注标题 "Proliferation mediation (**bootstrap**)"，面板 (A) "bootstrap median 14.8%"，面板 (B) "Per-drug **bootstrap** indirect-effect estimates"；但脚本面板 B 实为 **Sobel 中介 p 值瀑布**（`-log10(Sobel p)`），面板 A 用 **mean** 而非 median。→ bootstrap vs Sobel、median vs mean 不一致（SI-N3 正文其实已同时说明 Sobel+bootstrap，图注措辞未与脚本面板对应）。

4. **EDFig5 药物数错配**：图注 (B) "**Top 20** drugs with largest |ρ| change"；脚本面板 B 实绘 **top 12** 药物（`top12 <- dcomp[order(-improvement)][1:12]`，标题 "Top drugs: |ρ| improvement"）。→ 20 vs 12。

5. **EDFig4 面板 B 内容降级**（轻微）：图注 (B) "TF mediation chain: no single TF mediates >58% … (median 0.18; n=57 TFs × 50 drugs)" 描述一条 57×50 中介链；脚本面板 B 仅为单个"top TF mediator"文本面板（`ext_d5_tf_perturb_mediation.csv` 中 `prop_mediated` 最大者）。→ 图注与面板实际承载的信息量不一致。

6. **Fig3 3f,g 主题错配**（轻微）：正文 L60 以 "Topology contribution, not single-gene reconstruction" 引 "Fig. 3f,g"；面板 F（GRN ablation）符合，但面板 G 实为 "Benchmark vs. 5 ITH metrics (286 drugs)"，非"topology contribution beyond null"。→ 3g 归属主题欠准。

### B. 正文未引用 / 漏引

7. **5 张 Extended Data 图在正文零引用**：EDFig1、EDFig2、EDFig3、EDFig5、EDFig8 仅在图注区出现，正文从无 "Extended Data Fig. 1/2/3/5/8" 字样；它们仅在 SI 注记（SI-N1/N2/N3/N6/N7/N17）被引用。→ 按 Nature 体例，Extended Data 图应在正文逐一引用，5/10 缺失正文引用。

8. **FigS3、FigS4 正文零引用**：FigS3 的内容在正文 L35 以 "(SI-M1)" 而非 "Supplementary Fig. 3" 引用；FigS4 在正文（含第 298 行 SI 清单）完全无引用。

9. **FigS4 被 SI 清单漏列**：正文 L298 写 "Supplementary Figures **S1–S3** (embedded with full legends)"，但 SI 文件实际含 S1–S4（`Supplementary_Information.md` L227–247），且 `results/figures/r/` 确有 `FigS4_signed_vs_unsigned.{pdf,png}`。→ "S1–S3" 应为 "S1–S4"。（同文件 SI 目录 L215 亦写 "S1–S3"，与该文件正文含 S4 自相矛盾。）

10. **EDFig10 面板 B 未显式引用**（轻微）：正文 L73 提及决策曲线分析，但只引 "Extended Data Fig. 10A / 10C"，未引 "10B"。FigS1 同理只引 "1a"、未引 1b/1c。

### C. 多引 / 引用不存在

11. **无**。未发现引用不存在的图/panel（无 EDFig11、Fig2E、Fig5/6 等），也无把不存在的图当作 FigS 的情况。

### D. 图注缺失

12. **无硬缺失**：18 张图均有图注（主图/ED 图注在 MANUSCRIPT_DRAFT.md，S1–S4 图注在 SI 文件）。仅 EDFig1 图注多描述了不存在的面板 B（见问题 1）。

### E. 引用顺序（期刊习惯）

13. **主图顺序正确**：Fig 1(L35)→2(L45)→3(L58)→4(L67)，panel 内 Fig3 为 a→h 递增。✓

14. **图内 panel 顺序小瑕疵**：Fig2 引用顺序为 2a(L45)→2b(L49)→**2d(L51)→2c(L53)**，d 先于 c，未按 a,b,c,d 字母序。

15. **Extended Data 首次出现顺序非递增**：正文首次出现顺序为 EDFig6(L41)→EDFig9(L53)→EDFig4(L68)→EDFig10(L73)→EDFig7(L83)，即 6,9,4,10,7，非 1→10 递增（且 1/2/3/5/8 未在正文出现）。

### F. `figS_zclip_sensitivity.R` 专项结论

16. **该脚本不产生图形**：头部注释 Outputs 为 `results/control/zclip_sensitivity.json` + `zclip_sensitivity_median_rho.csv`；无 `NAME` 变量、无 `save_fig`，不写 `results/figures/r/`。→ 输出文件**均存在**于 `results/control/`（已核实）。

17. **文稿未把它算作 FigS**：正文零 "FigS_zclip" 引用；z-clip 敏感性以 **SI-N14(d)** 注记形式出现于 SI 文件（L151），并明确标注脚本路径与输出 CSV/JSON。→ 命名一致性问题仅在于脚本名为 `figS_zclip_sensitivity.R` 且位于 `code/R/figures/`，与"不产图"的事实相悖（具误导性，但未造成引用错配）。

18. **"18 张实际图"计数正确**：`results/figures/r/` 无 `FigS_zclip_*`，共 18 张合成图；zclip 不是第 19 张图。

---

## 附：实际图 panel 结构确认（脚本 NAME 对照题述，全部一致）

| NAME | 脚本 panel | 题述 panel | 一致 |
|---|---|---|---|
| Fig1_netith_definition_distribution | A–D | A–D(4) | ✓ |
| Fig2_drug_response_clinical | A–D | A–D(4) | ✓ |
| Fig3_robustness_construct_validity | A–H | A–H(8) | ✓ |
| Fig4_ner_hypothesis_generation | A–D | A–D(4) | ✓ |
| EDFig1_causal_graph | 仅 A | A(1) | ✓（图注却写 A+B，见问题 1） |
| EDFig2_crispr_volcano | 仅 A | A(1) | ✓ |
| EDFig3_proliferation_mediation | A–C | A–C(3) | ✓ |
| EDFig4_perturb_seq | A–D | A–D(4) | ✓ |
| EDFig5_phospho_netith | A–C | A–C(3) | ✓ |
| EDFig6_teschendorff_benchmark | A–D | A–D(4) | ✓ |
| EDFig7_emt_stemness_dtp | A–D | A–D(4) | ✓ |
| EDFig8_treatment_stratified | A–F | A–F(6) | ✓ |
| EDFig9_neoadjuvant_pcr | A–C | A–C(3) | ✓ |
| EDFig10_calibration_dca_nomogram | A–C | A–C(3) | ✓ |
| FigS1_spatial_transcriptomics | A–C | A–C(3) | ✓ |
| FigS2_sample_flow | A–E(5 列) | A–E(5) | ✓ |
| FigS3_tf_subset_50pct | A–C | A–C(3) | ✓ |
| FigS4_signed_vs_unsigned | A–C | A–C(3) | ✓ |
| figS_zclip_sensitivity.R | 无图形输出 | （非图形） | 不适用 |
