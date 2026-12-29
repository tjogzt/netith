---
figure: FigS12
caption_id: FigS12_caption
status: change proposed
source_script: code/R/figures/figS12_teschendorff.R
word_count: 124
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

Teschendorff signaling entropy benchmark.

# body

(A) Signaling entropy vs. NetITH (n=507 GDSC cell lines; Spearman ρ = 0.193, p = 1.2 × 10⁻⁵); weakly correlated, distinct construct. (B) Distribution comparison of NetITH vs. signaling entropy on the same matched 507 cell lines (one value per cell line; no error bars), shown as 50-bin density histograms; each histogram is scaled to its own density, so the two distributions are not on a common frequency scale. (Directional consistency, 286/286 drugs ρ≥0, is reported in the text and shown in main Fig. 2B.) Signaling entropy computed on the 800 most variable GDSC genes with a correlation-derived adjacency matrix (|Pearson r| thresholded at the 97th percentile of |r|, the top 3%; correlation-weighted; SI-M3).

# changes relative to current SI caption

1. `Spearman ρ=0.193` → `Spearman ρ = 0.193` (mirrors the regenerated artwork title `ρ = 0.193, p = 1.2 × 10⁻⁵`).
2. `(B) … on the same matched 507 cell lines; each curve is normalized to its own density, …` → `(B) … on the same matched 507 cell lines (one value per cell line; no error bars), shown as 50-bin density histograms; each histogram is scaled to its own density, …`. Panel B draws `geom_histogram(bins = 50)`, not curves, and the caption now states the error-bar convention (clears the `check_legend_completeness()` dispersion warning).
3. All numbers, the 286/286 cross-reference and the SI-M3 method sentence unchanged. 111 → 124 words.

# artwork changes made in the source script (for reference)

- Panel A title `A  SR vs NetITH` → `A  Signaling entropy vs NetITH`; y axis `Signaling Entropy (correlation PPI)` → `Signaling entropy (correlation PPI)`; panel B legend `SR (correlation)` → `Signaling entropy (correlation)`. The abbreviation `SR` was never defined in the caption.
- Panel A title second line `ρ=0.193, p = 1.2 × 10⁻⁵` → `ρ = 0.193, p = 1.2 × 10⁻⁵` (spacing).
- Panel B title `Distribution Comparison` → `Distribution comparison`; x label `Entropy Value` → `Entropy value` (sentence case, consistent with the other panels).
- Known cosmetic leftover, not changed: the superscript `⁻⁵` is set in Helvetica-Bold because macOS Arial has no U+207B/U+2075 glyphs. Fig. 1 and Fig. S13 have the same fallback; fixing it needs a project-wide plotmath switch.
