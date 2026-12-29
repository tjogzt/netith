---
figure: FigS15
caption_id: FigS15_caption
status: change proposed
source_script: code/R/figures/figS15_calibration.R
word_count: 108
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

Cross-platform calibration and clinical-decision analyses.

# body

(A) Wasserstein distance before (2.79) vs. after quantile normalization (0.002; KS p = 1.0 after normalization); n=1,013 GDSC + 11,069 TCGA samples. (B) Decision curve analysis: Δ net benefit vs. treat-all at τ = 0.20 by cancer type (n per cancer labelled); positive in BRCA/CRC/KIRC (ochre), negative in BLCA/HNSC/LUAD (grey), and LIHC ≈0.000 (grey; near-zero by the sign rule). (C) Nomogram discrimination: univariate (n=3,175) vs. multivariable complete-case (n=2,092) C-index across 7 cancer types; NetITH not independently prognostic after clinical adjustment (all MV p = 0.192–0.874).

# changes relative to current SI caption

1. `τ=0.20` → `τ = 0.20` (matches the regenerated Panel B title).
2. `labeled` → `labelled` (the rest of the SI uses British spelling, 6×).
3. Colour word left as `ochre` to match the rest of the SI (the fill is `COL_GDSC` #D8B84C; the main Fig. 2 legend calls this slot gold; S10/S11 captions use ochre for the same slot).
4. All numbers unchanged. 108 words; `check_legend_completeness()` clean.

# artwork changes made in the source script (for reference)

- Panel B title `B  DCA: delta net benefit vs treat-all (tau=0.20)` → `B  DCA: Δ net benefit vs treat-all (τ = 0.20)`; x axis `Delta net benefit (NetITH model vs. treat-all)` → `Δ net benefit (NetITH model vs. treat-all)` (matches the caption's Δ/τ notation).
- Script header fixed: `figS16_calibration.R — Supplementary Figure 16` → `figS15_calibration.R — Supplementary Figure 15` (file already produced `FigS15_calibration_dca_nomogram`).
- Panels A and C, all data and all printed values unchanged.
