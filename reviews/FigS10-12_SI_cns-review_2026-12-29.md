# Figures S10–S12 — CNS figure review (2026-12-29)

Scope: assigned SI figures only (`FigS10`, `FigS11`, `FigS12`); brief: `reviews/PARALLEL_SI_REVIEW_BRIEF.md`.
Reviewed against the `cns-figure-skill` v2.5 rubric (`audit_pdf_print`, `check_legend_completeness`), the SI captions in `results/submission/Supplementary_Information.md` (lines 538, 542, 546), and the three source scripts. All three scripts re-run unchanged first to confirm they reproduce the submitted artwork and that the console statistics match the captions (S10: 17,201 perturbations / Bonferroni 2.91e-06 / 4,186 sig / PAX5 82.2% / 283 of 286 negative, mean ρ −0.311 / 11 of 190 pairs; S11: n=911, ρ=0.5210, top-6 improvements, 10 pathway counts; S12: ρ=0.1931, p=1.19e-05, n=507).

## Verdicts

| Figure | Before | After | Main finding |
|---|---|---|---|
| S10 | REVISE | PASS | Panel A gene labels collided with the |d|=0.5 threshold lines / leader segments (68 `line_through_text` hits); caption never named the y axis; caption 282 words (>280) and no sample-size cue. |
| S11 | REVISE | PASS | Panel C title ran to 3.3 pt from the right page edge; the panel B `Expression |ρ|` series was completely hidden under the `Phospho |ρ|` bars; annotation spacing. |
| S12 | PASS (minor) | PASS | Undefined `SR` abbreviation in the artwork; caption described the 50-bin histograms as "curves"; otherwise clean. |

## FigS10 (`code/R/figures/figS10_perturb_seq.R`)

1. **Panel A labels struck by lines.** The six smallest-FDR genes sit in the top-left corner. Geometry check: the `|d|=0.5` dashed line at x=99 pt ran through the *IKZF1* and *TAGAP* label boxes, and ggrepel leader segments ran through *PTK2B* and *SLAMF1*. Changed `geom_text_repel(..., bg.colour = "white", bg.r = 0.10)` → `geom_label_repel(..., fill = "white", label.size = 0, linewidth = 0, label.padding = unit(0.10, "lines"), box.padding = 0.40, point.padding = 0.30)` (same convention as the accepted Fig. 3) and moved the `geom_vline`/`geom_hline` layers ahead of the label layer so the threshold lines sit **behind** the white boxes. Verified: 0 ochre (threshold-line) pixels inside any of the six label text bboxes (was 385 px inside *CD84*); `line_through_text` 68 → 2 (leader segments that terminate behind an opaque box). Labels, genes, colours unchanged.
2. **Panel B zero-line touch.** Right-hand % labels anchored at `x = pmax(ci95_high, 0)`; the `38%` label (COL6A3, CI<0) previously began on the vertical zero line (label left edge 321.3 pt vs line 321.4 pt). All twelve % labels now form one clean column.
3. **Panel C notation.** `mean ρ=-0.311` → `mean ρ=−0.311` (Unicode minus, now identical to the caption).
4. No data or statistics changed; row counts, ordering, colours unchanged.

Audit after: `ok=True`, 173.92 × 169.69 mm, `type3_count=0`, `text_collisions=[]`, `line_through_text=['IKZF1','CD84']` (2), fonts Arial only, thinnest stroke 0.427 pt (axis lines).
Caption: `reviews/parallel_caption_updates/FigS10_caption.md` — 280 words, no cns warnings (was 282 words + "no sample-size cue"). Substantive caption fix: the caption named only the x axis; the artwork's y axis is −log10(FDR), now stated.

## FigS11 (`code/R/figures/figS11_phospho_netith.R`)

1. **Panel C title clipped to the page edge.** `C  Pathway kinase coverage` ended at x=489.7 pt on a 493 pt canvas (3.3 pt right margin) because the right-hand column is only ~125 pt wide. Shortened to `C  Pathway kinase counts` (ends at 478.7 pt; figure right margin 3.3 → 5.4 pt, now set by the panel B legend, not the title).
2. **Panel B: hidden series.** Both bar layers were `width = 0.5` at the same position and, by construction (`improvement > 0`), |ρ_phospho| > |ρ_original| for all six drugs, so the grey `Expression |ρ|` bars were 100% occluded — the caption's "grey bars show expression-layer |ρ|" had no visible counterpart. Ochre bars now `width = 0.26` inside the `width = 0.5` grey bars (grey alpha 0.40 → 0.75, ochre 0.60 → 0.85). Grey now has 6,636 px of solid colour in the panel; both series legible. Data, ordering, % labels, colours unchanged.
3. **Panel A annotation spacing.** `ρ=0.52` → `ρ = 0.52`, `y=0.47x` → `y = 0.47x`, `R²=0.23` → `R² = 0.23` (`n=911` kept in the project `n=` form).

Audit after: `ok=True`, 173.92 × 99.84 mm, `type3_count=0`, collisions none, warnings none, fonts Arial only.
Caption: `reviews/parallel_caption_updates/FigS11_caption.md` — 140 words, no cns warnings (was "no dispersion cue"). Edits: statistics spacing, `95% confidence band` → `95% CI band`, all numbers unchanged. Colour word "ochre" for the gold phospho bars left as-is (the rest of the SI uses "ochre" loosely) with a note in the caption file.

## FigS12 (`code/R/figures/figS12_teschendorff.R`)

1. **Undefined abbreviation.** Panel A title `A  SR vs NetITH` → `A  Signaling entropy vs NetITH`; y axis `Signaling Entropy (correlation PPI)` → `Signaling entropy (correlation PPI)`; panel B legend `SR (correlation)` → `Signaling entropy (correlation)` (`SR` never appears in the caption; it is used as shorthand only in the SI body text).
2. **Notation / casing.** `ρ=0.193` → `ρ = 0.193`; panel B title `Distribution Comparison` → `Distribution comparison`; x label `Entropy Value` → `Entropy value`.
3. Panel A/B geometry unchanged (panels are aligned: both panels y 54.5–145.2 pt). No data change.

Audit after: `ok=True`, 173.92 × 63.85 mm, `type3_count=0`, collisions none, warnings none. Known leftover: the superscript `⁻⁵` is set in Helvetica-Bold (accepted Fig. 1 and Fig. S13 have the same fallback); fixing it needs a project-wide plotmath switch, so not changed here.
Caption: `reviews/parallel_caption_updates/FigS12_caption.md` — 124 words, no cns warnings (was "no dispersion cue"). Edits: `each curve … normalized` → `50-bin density histograms … each histogram is scaled to its own density` (the artwork draws `geom_histogram(bins = 50)`), plus `(one value per cell line; no error bars)`.

## Files changed

- `code/R/figures/figS10_perturb_seq.R`
- `code/R/figures/figS11_phospho_netith.R`
- `code/R/figures/figS12_teschendorff.R`
- `results/submission/figures/FigS10_perturb_seq.{pdf,png}`
- `results/submission/figures/FigS11_phospho_netith.{pdf,png}`
- `results/submission/figures/FigS12_teschendorff_benchmark.{pdf,png}`
- `results/figures/r/FigS10_*`, `FigS11_*`, `FigS12_*` (+ regenerated `results/figures/r/panels/` exports)
- `reviews/parallel_caption_updates/FigS10_caption.md`, `FigS11_caption.md`, `FigS12_caption.md`
- `reviews/parallel_work_s10_12/` (audit helper scripts only)
- This note.

No shared files (manuscript, SI captions, atlas JSON/build, manifest, git state) were modified; scratch `TRY_*` outputs in `results/figures/r/` were removed after use.

## Unresolved / notes for parent

- Caption changes are proposals only; they must be applied to `results/submission/Supplementary_Information.md` and the Atlas rebuilt by the parent. Figures 1–3, S16–S18 and the other SI figures are being edited concurrently by other workers.
- `FigS10` still shows `-log10(FDR)` with an ASCII hyphen (like every sibling, e.g. `FigS8` `-log10(p)`); left for project-wide consistency. The caption uses `−log10(FDR)` with U+2212, as in the rest of the SI.
- `FigS10` panel A carries 4,186/17,201 Bonferroni-significant genes (24.3%) in the script console but neither artwork nor caption states the count — optional caption addition, not applied.
- `FigS11` panel B: the `Sepantronium bromide` grey (expression) bar is invisible because |ρ| = 0.0009 is effectively zero on a 0–0.2 axis; the caption's "|ρ| 0.0009→0.0156, +1,474%" explains it.
- `FigS11` caption calls the phospho bars "ochre"; the fill is the 柠金 gold slot (#D8B84C). Only change to "gold" if the palette vocabulary is normalised across the SI.
