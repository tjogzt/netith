---
figure: FigS17
caption_id: FigS17_caption
status: change proposed
word_count: 141
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

TCGA pan-cancer survival under the original 29-cancer per-unit specification (sensitivity analysis).

# body

Per-cancer Cox hazard ratios and 95% CIs for continuous per-unit NetITH coding with the ≥10-event inclusion threshold (29 cancer types; 10,350 samples; 3,232 events; one point per cancer type; log-scaled x axis, ticks 0.01–100). Error bars: 95% CIs; dark points: p < 0.05; grey points: p ≥ 0.05 (two-sided Wald); diamond: DerSimonian–Laird random-effects estimate (RE HR = 1.158 [0.917–1.462], p = 0.217; I² = 26.0%); fixed-effects HR = 1.149 [0.950–1.391], p = 0.152. This is the original specification, not the primary per-SD analysis; the primary 20-cancer per-SD forest is Fig. 2A (RE HR = 1.029 [0.987–1.072], p = 0.171). Source: `code/R/figures/figS17_tcga_original_forest.R`; `results/tcga/tcga_survival_results_fixed.csv`; `results/tcga/multicancer_meta_analysis_fixed.csv`.

# changes relative to current SI caption

1. Notation standardization: `RE HR=1.158 … I²=26.0%` → `RE HR = 1.158 … I² = 26.0%`; `fixed-effects HR=1.149 … p = 0.152` → `fixed-effects HR = 1.149 … p = 0.152`; primary `RE HR=1.029 … p = 0.171` → `RE HR = 1.029 … p = 0.171`.
2. `Bars: 95% CIs` → `Error bars: 95% CIs` (matches the capped interval marks drawn in the artwork).
3. Added `log-scaled x axis, ticks 0.01–100` to describe the widened axis (all 29 per-cancer 95% CIs are now fully drawn; previously 6 CIs were truncated at the 0.05–50 limits: UVM lower 0.0051; KICH upper 54.8; CHOL 119; ACC 171; PRAD 405; UCS 73.2).

# artwork changes made in the source script (for reference)

- x axis range widened from 0.05–50 to 0.004–600 with breaks/labels 0.01, 0.1, 1, 10, 100, so every per-cancer 95% CI and its end cap is visible inside the panel (no clipping).
- Reference line at HR = 1: `geom_vline()` (drew the full panel height and crossed the subtitle and the meta-analysis annotation) replaced by a fixed-length dashed segment spanning only the 29 cancer rows (y 0.5–29.5). Added `geom_blank()` to retain the discrete y scale.
- Meta annotation: `annotate("text")` → `annotate("label")` with white fill, no border; text standardized to `RE HR = 1.158 [0.917–1.462], p = 0.217; FE HR = 1.149; I² = 26.0%` (en dash, spaced operators, Unicode superscript); positioned at x = 400 (right-aligned under the plot, clear of all rows/ticks).
