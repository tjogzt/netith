# Figures S1–S3 — CNS figure review (2026-12-29)

Scope: assigned SI figures only (`FigS1`, `FigS2`, `FigS3`); brief: `reviews/PARALLEL_SI_REVIEW_BRIEF.md`.
Reviewed against `cns-figure-skill` v2.5 rubric (`audit_pdf_print`, `check_legend_completeness`), the SI captions in `results/submission/Supplementary_Information.md`, and the source scripts.

## Verdicts

| Figure | Before | After | Main finding |
|---|---|---|---|
| S1 | REVISE | PASS | Panel C annotation overlapped data points; truncated-baseline bar chart in Panel B; notation spacing (`ρ=…`) and `tumor` spelling. |
| S2 | PASS (minor) | PASS | No artwork defect; legend lacked a statistical-test/descriptive cue (check_legend warning). |
| S3 | PASS | PASS | Clean artwork; only notation spacing (`ρ>0`, `ρ=…`); fixed non-deterministic jitter (ignored `seed=` argument). |

## FigS1 (`code/R/figures/figS1_spatial.R`)

Fixed:
1. **Panel C annotation collided with scatter points** (`p = 0.28 (nominal; descriptive)` crossed the lower x≈0.2–0.45 point tail). Shortened to `ρ = −0.017 / p = 0.28 (nominal)`; it now sits entirely in the empty lower-right zone (data occupy x ≤ 0.43 below y ≈ 6). Verified by PDF span geometry (bbox x 409.8–479.6 pt inside plot area) and visual check.
2. **Panel B was a bar chart with a truncated baseline** (bars began at ~2.15 for values 2.452 vs 2.411, exaggerating a 0.041 difference; skill rule: bar baselines at zero). Converted to a point-and-whisker plot (median ± SD) with the same colours (GDSC gold vs neutral grey) and axis range 2.15–2.87; numbers unchanged.
3. **Notation**: `ρ=+0.152` → `ρ = +0.152`; `ρ=-0.017` → `ρ = −0.017` (true Unicode minus); `tumor` → `tumour` in panel B labels/annotation/title to match the caption and Fig. 1; Panel B title `30,000-cell sample: 15k+15k` → `30,000-cell random sample` (matches caption).
4. No data or statistics changed: A 3,377 spots, ρ = +0.152, p = 8.6 × 10⁻¹⁹; B 15,000 vs 15,000, medians 2.4520 / 2.4113, p = 2.07 × 10⁻⁹⁵; C n = 4,205, ρ = −0.017, p = 0.285.

Audit after: `ok=True`, width 173.92 mm, height 61.38 mm, `type3_count=0`, `text_collisions=[]`, `line_through_text=[]`, warnings none.
Caption: `reviews/parallel_caption_updates/FigS1_caption.md` — 246 words, no cns warnings.

## FigS2 (`code/R/figures/figS2_sample_flow.R`)

No artwork change (all seven texts per column fit boxes; no border crossings; PDF audit and visual check clean; the five-column stage rows align intentionally). Caption only: added `no statistical tests are shown` (clears the one cns warning) and the two missing raw-stage counts that the artwork shows: `GDSC: 1,018 lines profiled` (verified: `GDSC2_molecularProfiles.rds` `rna` has 1,018 samples) and `355,941 raw cells (167 samples, 223 patients, 9 cancer types)`. All other counts re-verified against the cached CSVs by the script's `stopifnot`s.
Audit: `ok=True`, 173.92 × 94.9 mm, `type3_count=0`, collisions none, warnings none.
Caption: `reviews/parallel_caption_updates/FigS2_caption.md` — 196 words, no cns warnings.

## FigS3 (`code/R/figures/figS3_tf_subset.R`)

1. **Notation**: Panel B x label `drugs with ρ>0 (of 286)` → `drugs with ρ > 0 (of 286)`.
2. **Reproducibility / audit warning**: `geom_jitter(..., seed = 49)` is not a `geom_jitter` argument in ggplot2 4.0 (warning "Ignoring unknown parameters: `seed`") and `stroke = 0` produced 0.0075 pt hairline strokes flagged by `audit_pdf_print`. Switched to `position_jitter(..., seed = 49)` and dropped `stroke = 0`; jitter is now deterministic and the audit warning is gone.
3. Numbers re-checked against `tf_subset_50pct_summary.json` / `tf_subset_50pct_per_subset.csv`: 50 subsets, median ρ 0.168 (IQR 0.114–0.199), n_pos median 283 (range 162–286), rho_with_full median 0.69 (range 0.37–0.83), edges 171–469. No change to data or labels otherwise.

Audit after: `ok=True`, 173.92 × 71.97 mm, `type3_count=0`, collisions none, warnings none.
Caption: `reviews/parallel_caption_updates/FigS3_caption.md` — 199 words, no cns warnings (spacing: `ρ = 0.235`, `ρ = 0.69`, `ρ > 0`).

## Files changed

- `code/R/figures/figS1_spatial.R`
- `code/R/figures/figS3_tf_subset.R`
- `results/submission/figures/FigS1_spatial_transcriptomics.{pdf,png}`
- `results/submission/figures/FigS3_tf_subset_50pct.{pdf,png}`
- `results/figures/r/FigS1_*`, `results/figures/r/FigS3_*` (+ regenerated `results/figures/r/panels/` exports)
- `reviews/parallel_caption_updates/FigS1_caption.md`, `FigS2_caption.md`, `FigS3_caption.md`
- This note.

No shared files (manuscript, SI captions, atlas JSON/build, manifest, git) were modified. `FigS2` artwork files were not touched.

## Unresolved / notes for parent

- Caption changes are only proposals; they must be applied to `results/submission/Supplementary_Information.md` and the Atlas rebuilt by the parent.
- `FigS1` panel B now shows points instead of bars; the proposed caption says so. If the parent prefers to keep the original bars, revert `code/R/figures/figS1_spatial.R` Panel B and use `bar height = median` wording instead.
- `FigS1` caption still says "tumour vs stromal-only median difference …" — verified against SI text; not displayed in artwork.
- `FigS2` retains ~25% bottom whitespace under the two 3-stage columns (GSE25066, IMvigor210); this is intentional because the first three stage rows align semantically across all five columns.
