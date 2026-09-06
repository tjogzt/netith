# Block-3 全图数字格式统一审计(2026-09)

**范围**: code/R/figures/fig*.R 18 个图脚本全部 sprintf 调用(机器扫描,区分图内文本与 console cat);规则见 docs/FORMAT_AND_CITATION_PLAN.md §三.1-4(ρ/r/d/HR/OR 2 位为默认但以文稿图注同统计量位数为准;百分比 1 位;p≥0.001 小数、p<0.001 科学计数;误差线含义须在图注声明)。

## 已执行修改(数值不变,仅显示格式;6 脚本 + 2 图注)

| 文件/行 | 原 | 新 | 理由 |
|---|---|---|---|
| fig01_definition.R (C 注释) | Mann-Whitney p=%.1e (p=0.41→"4.1e-01") | p≥0.001 → %.2f ("p=0.41") | p 规则;与图注 p=0.41 一致 |
| fig02_drug_response.R (A 注释) | 硬编码 "(RE p=0.12, n=26)" | "(RE p=%.3f…)" meta$re_p=0.121 | 硬编码 2 位 vs 全图/图注 3 位(p=0.121);改从数据取值 |
| fig03_robustness.R (D 文本面板) | "62 concordant significant genes\nof 3,106 tested"(两行大字) | "62/3,106 concordant significant genes"(单行) | §三.6 文字密度 |
| figED7_emt_stemness.R (A/B 标题) | ρ=%.3f, p=%.1e(pA=0.37→"3.7e-01";ρ 0.030 尾零) | ρ=%.2f; p 按阈值:≥0.001 → %.2f,<0.001 → %.1e | p 规则;与图注 ρ=0.03/p=0.37、ρ=−0.14/p=2×10⁻⁴³ 一致 |
| figED8_chemo_subset.R (F 文本面板) | "Interaction p = %.4f" (0.5400) | "%.2f" (0.54) | 4 位多余;与图注/正文 p=0.54 一致 |
| figED10_calibration.R (A 柱标签) | %.3f (raw→"2.790" 尾零) | w≥1 → %.2f ("2.79"),否则 %.3f ("0.002") | 与图注 2.79 / 0.002 一致 |
| MANUSCRIPT EDFig8 图注 (A) | Adjusted NetITH HR by treatment stratum (All/Treated/Untreated). | …(All/Treated/Untreated; bars: 95% CIs). | 误差线含义声明 |
| SI 图注 FigS1 (B) | …per-cell NetITH with medians; Mann-Whitney p=2×10⁻⁹⁵. | …medians (error bars: median ± 3 SE; n=15,000 per group); Mann-Whitney… | 误差线含义声明(脚本 ±3×SE) |

## 无需修改(记录裁决,避免与图注数值失配)

- **ρ/r 多位小数**: 正文/图注同统计量即 3 位(如 ρ=0.232、ρ=+0.152、R²=0.126、ρ=−0.017)处,图内保持 3 位,不强行 2 位(§三.1"特殊按量纲");图内与图注同为 2 位处(ρ=0.52 ED5A、ρ=0.03 ED7A 等)已按 2 位。
- **百分比**: 全库图内百分比已 %.1f(ED9/ED3/ED4/Fig2 tertile 等);Fig2B "%.0f%% positive direction" 为精确 100%(286/286),ED5B 改善 % 为 >100 大数(整 %),保留并注明。
- **p<0.001 科学计数**: 各图一致(如 p=2.0e-43、p=1.2e-05、p=8.6×10⁻¹⁹ 上标 helper),无需改。
- **其余误差线**: Fig1D(SD,图注已声明)、Fig2A(95% CI,已声明)、EDFig9A(OR 括号 CI 已声明)——已齐。
- **EDFig4B 面板 "CI95 [10.2%, 22.5%]"**: CI 列实为间接效应尺度(0.10–0.23)而同标 %,属标注级问题,已在 results/block2_citation_change_log.md §3-2 交用户定夺,不擅自改。

## 结论
块 3 审计完成:warranted 修改 6 脚本 + 2 图注;其余为"与图注一致/规则内例外",记录在案;受影响图重渲染后 verify 应 18/18。
