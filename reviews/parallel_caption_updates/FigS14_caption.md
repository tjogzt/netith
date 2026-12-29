---
figure: FigS14
caption_id: FigS14_caption
status: change proposed
source_script: code/R/figures/figS14_chemo_subset.R
word_count: 137
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

TCGA treatment-stratified survival.

# body

(A) Adjusted NetITH HR by treatment stratum (All/Treated/Untreated; points: HR; error bars: 95% CI; n=5,836 with complete age/sex/stage adjustment). (B) Kaplan–Meier 3-year survival by NetITH median × treatment stratum (Trt-Low 69.8%, Trt-High 77.9%, Unt-Low 67.8%, Unt-High 72.2%; error bars: 95% CI; all 8,655 patients with OS data). (C) Per-cancer HR in treated vs. untreated strata (12 cancers with both strata; log scale; each row joins the two HRs). (D) NetITH distribution by treatment group (Treated vs Untreated/Unknown). (E) Treated-patient NetITH HR by cancer (12 cancers; log2 scale; HR clipped to [0.125, 8]; ochre bars p < 0.05, grey bars p ≥ 0.05). Treated HR = 0.845 (p = 0.081), untreated HR = 1.002, interaction p = 0.54; inconclusive.

# changes relative to current SI caption

1. `Treated HR=0.845 (p = 0.081), untreated HR=1.002` → `Treated HR = 0.845 (p = 0.081), untreated HR = 1.002`.
2. (A) `bars: 95% CIs` → `points: HR; error bars: 95% CI` — Panel A is a forest plot (point + error bar), not bars, and this states the error-bar convention explicitly (clears the `check_legend_completeness()` dispersion warning).
3. (B) `95% CIs shown` → `error bars: 95% CI` (same convention wording).
4. (C) now describes the redesigned panel: `Per-cancer HR in treated vs. untreated strata (12 cancers with both strata; log scale; each row joins the two HRs).`
5. (E) colour word left as `ochre` to match the rest of the SI (the fill is `COL_GDSC` #D8B84C, the gold slot that the main Fig. 2 legend calls gold; S10/S11 captions use ochre for the same slot).
6. All numbers (69.8/77.9/67.8/72.2%, n=5,836, 8,655, HR = 0.845, p = 0.081, HR = 1.002, interaction p = 0.54) are unchanged. 123 → 137 words.

# artwork changes made in the source script (for reference)

- Panel C redrawn as a paired log-scale dot plot (one row per cancer; treated = filled gold `COL_GDSC`, untreated = open dark `COL_NETITH`, joined by a grey segment; dashed HR = 1 line; `scale_x_log10` ticks 0.25–8; cancers ordered by treated/untreated HR ratio).
  - The old scatter had `coord_cartesian(xlim = c(0.2, 2.0))`, so the KICH treated estimate (HR 6.658) was clipped out of view and its `ggrepel` label floated with no point.
  - Eight of the twelve `ggrepel` labels were crossed by the identity / HR = 1 reference lines (`audit_pdf_print` `line_through_text` = 9, including one clipped-above false positive from the panel's diagonal).
  - HNSC and PAAD points nearly coincide (HR 1.335/1.597 and 1.336/1.581).
- Panel B: percentage labels set `vjust = 0` so they clear the error-bar caps; title `NetITH x Treatment` → `NetITH × Treatment`.
- Panel A: `HR=%.3f` → `HR = %.3f`.
- Panels A, B, D, E data and all printed values unchanged.
