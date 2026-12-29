---
figure: FigS11
caption_id: FigS11_caption
status: change proposed
source_script: code/R/figures/figS11_phospho_netith.R
word_count: 140
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

Phospho-NetITH (signaling-layer extension).

# body

(A) Phospho-NetITH vs. expression NetITH (n=911 cell lines; Spearman ρ = 0.52); points are cell lines and the ochre line is the ordinary least-squares fit with its 95% CI band (fit equation y = 0.47x + 2.01, linear R² = 0.23). (B) Top 6 drugs with positive relative improvement in |ρ| between the phospho- and expression-layer correlations (6/286 drugs; improvement relative to max(|ρ_expression|, 0.001)), displayed in descending order of phospho-layer |ρ| (best improvement: *Sepantronium bromide*, |ρ| 0.0009→0.0156, +1,474% relative, Δ|ρ|=+0.0147); grey bars show expression-layer |ρ| and ochre bars phospho-layer |ρ|. (C) Pathway-level phosphosite coverage (kinases per pathway), sorted by kinase count with the count shown at each bar end. Phospho-NetITH adds no pharmacologically actionable signal beyond the transcriptomic layer (6/286 drugs improved).

# changes relative to current SI caption

1. `Spearman ρ=0.52` → `Spearman ρ = 0.52`; `(fit equation y=0.47x+2.01, linear R²=0.23)` → `(fit equation y = 0.47x + 2.01, linear R² = 0.23)`. Mirrors the regenerated panel-A annotation (`ρ = 0.52`, `n=911`, `OLS: y = 0.47x + 2.01`, `R² = 0.23`).
2. `the ordinary least-squares fit with 95% confidence band` → `the ordinary least-squares fit with its 95% CI band`. Supplies the dispersion cue that `check_legend_completeness()` looks for (previously warned "No dispersion / center-and-spread cue detected") and matches the shaded 95% band in the artwork.
3. Number of panels, all numbers, p values and sources unchanged. 139 → 140 words.

# artwork changes made in the source script (for reference)

- Panel C title `C  Pathway kinase coverage` → `C  Pathway kinase counts`: on the 174 mm canvas the old title ended 3.3 pt from the right page edge (the right column is only ~125 pt wide); the new title ends 14.3 pt from the edge. The right margin of the whole figure (now set by the panel B legend) goes from 3.3 pt to 5.4 pt.
- Panel A annotation: `ρ=0.52` → `ρ = 0.52`, `y=0.47x` → `y = 0.47x`, `R²=0.23` → `R² = 0.23` (`n=911` left as the project `n=` convention).
- Panel B: the two series were both `width = 0.5` at the same position, and because |ρ_phospho| > |ρ_original| for all six drugs (that is how they were selected), the grey `Expression |ρ|` bars were completely hidden under the ochre bars (no grey pixel anywhere in the panel). The ochre bars are now `width = 0.26` inside the `width = 0.5` grey bars (grey alpha 0.40 → 0.75, ochre 0.60 → 0.85) so both series the caption describes are visible; data, ordering, % labels and colours unchanged.
