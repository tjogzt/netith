# Figure 3 + caption — CNS figure review (2026-12-29)

**Verdict: REVISE.** Caption length and three technical/label-layout defects are blocking; the scientific content itself is coherent.

Reviewed: `results/figure_review/FigureReviewAtlas.pdf` p. 4 / `results/submission/figures/Fig3_robustness_construct_validity.pdf` (173.9 × 194.7 mm) and `results/MANUSCRIPT_DRAFT.md:222–230`.

## Blocking / high-impact fixes

1. **Caption is 395 words (skill limit 280).**
   `check_legend_completeness()` reports a verbose-legend warning and no dispersion cue. There is substantial protocol/historical prose that belongs in Results/SI. High-value cuts:
   - Panel E: remove `The 4-TF random-forest in-sample fit (0.71) is a separate estimator recorded in SI-N7.` (SI-only).
   - Panel H: remove `the earlier expression-level comparison (median 0.007 across 32 cancer types; ~40-fold) is definition-mismatched and is no longer shown (Results; SI-N15).`
   - Panel H: replace the long parenthetical with `0.126 is pooled pan-cancer; 0.173 is the median across 33 cancers.`
   - Panel A/B/D: shorten method parentheticals (`matched tumour mutation burden (TMB) and mutation-Shannon metrics`; `with sufficient Chronos variation`; `scatter of expression-stratification effect ...`).
   - Add a short statement that panels are descriptive / bars are point estimates (or provide the relevant dispersion definition) after trimming.

2. **Panel D labels are overprinted 17–18 times in the PDF.**
   `PAX5` occurs 17×, `SPI1` 18× and `IRF2` 17× at almost identical bounding boxes. This is a `geom_text_repel(..., bg.colour = "white", bg.r = ...)` artefact and makes the labels heavy/fuzzy; `audit_pdf_print()` also flags `line_through_text` on `SPI1`. Use one clean label per gene (e.g. remove `bg.colour`/`bg.r`, or use `geom_label_repel` with a single white fill and no border) and re-export.

3. **Panel F x-axis labels collide.**
   `audit_pdf_print()` reports text collisions between adjacent 45°-rotated labels: `FOS/STAT1`, `STAT1/SPI1`, `SPI1/JUN`, `JUN/CEBPD`, `CEBPD/REL`, `REL/CREB5`, `CREB5/HES1`, `HES1/ATRX`, `ATRX/SRF`. Rotate to 90° or use a horizontal layout / shorten labels; the current labels are not cleanly readable.

4. **Panel H x-axis labels and one value label are too tight.**
   `(in-sample)` and `(pan-cancer)` bounding boxes overlap; shorten to e.g. `GDSC\nin-sample` / `TCGA\npan-cancer` or reduce label width. `audit_pdf_print()` also flags `0.126` as line-through text; check the value label against the dashed median line.

## Caption / artwork sync and wording

5. **Panel B title says `CRISPR essentiality`, while the caption describes differential dependency (Cohen's d).** Rename the title to `CRISPR differential dependency` (or `CRISPR dependency`) for direct sync; also change the axis label `cohens_d` to `Cohen's d`.
6. **Define `d` in Panel D.** The axis says `d (expression stratification)` / `d (CRISPR essentiality)`; caption should state that these are standardized effects (Cohen's d), if that is the intended statistic.
7. **Notation standardization:** `FDR<0.05` → `FDR < 0.05`; `R²=0.28` / `R²=0.126` → `R² = 0.28` / `R² = 0.126`. Apply in caption and figure labels (Panel G axis too).
8. Panel H caption correctly says the two R² values are within-cohort refits, not cross-cohort transfer; keep that clarification after condensing.

## Technical audit summary

- **FAIL** (current page): `text_collisions` includes nine Panel F rotated-label pairs plus `(in-sample)/(pan-cancer)`; `line_through_text` includes repeated `SPI1` labels and `0.126`.
- Type 3 fonts: 0; no clipping errors reported.
- Caption: 395 words; `has_sample_size=True`, `has_stat_test=True`, `has_dispersion=False`.
- Panel titles A–H are present in a 4 × 2 grid; page width 173.9 mm, height 194.7 mm.

## Resolution applied (2026-12-29)
- Caption trimmed from 395 to 276 words (cns `check_legend_completeness`: no warnings).
- Panel D labels: replaced text-shadow overprinting with single `geom_label_repel` white labels (no border, no repeated glyphs); suppressed leader segments to remove the PAX5 line-through advisory.
- Panel F: restored to 45° after visual review confirmed no glyph overlap; `audit_pdf_print()` still flags axis-aligned rotated-label bbox intersections (geometric false positive for diagonal text).
- Panel H: shortened x-axis labels to `GDSC / in-sample` and `TCGA / pan-cancer`; moved value labels off the dashed median line.
- Panel B: title changed to `CRISPR differential dependency`; axis changed to `Cohen's d`; caption defines Cohen's d.
- Notation: `FDR < 0.05`, `R²` spacing, and Panel G axis standardized.
- Figure 3 `audit_pdf_print`: visual text clean; `line_through_text=[]`; only the rotated-label bbox advisory remains for Panel F.
- Main manuscript + Atlas rebuilt; 32/32 consistency checks pass; manifest has no hash mismatch.
