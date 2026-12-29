# FigS6 — proposed caption update (CNS figure review)

- **id**: FigS6
- **title**: Four-test descriptor census (checklist calibration)
- **body**: (A) Median Spearman ρ of each descriptor with GDSC ln(IC50) (filled) and AUC (open) across n=286 GDSC compounds (NetITH included as reference). (B) Median ρ by per-drug ln(IC50) dynamic-range tertile (per-drug IQR of LN_IC50, rank-based equal thirds). (C) Test 1: real versus rewired/shuffled nulls; coloured points are the observed medians, grey points the null means, and error bars the min–max range of draws; SR and DNE use 50 draws, TF-activity uses the stabilized 500-draw null (50-draw streams gave empirical p = 0.333 and 0.020; 500-draw empirical p = 0.114). Panel C shows SR, DNE and TF-activity only; NetITH's amplitude-matched null is shown separately in Fig. S4D. (D) Test 4: GSE25066 neoadjuvant pCR odds ratios per SD (log scale) for the six descriptors with available estimates; the TF-activity aggregate was not computed for GSE25066 and is not shown (NetITH OR is from the manuscript cached fixed 239-gene network). All displayed descriptor values were computed on the shared 800-gene correlation scaffold (SI-M3); NetITH uses the fixed 239-gene CollecTRI construction throughout. See SI-N20 and `results/control/census/`.
- **cns word count**: 189 (limit 280; previous caption 174)
- **cns flags**: has_sample_size=True; has_dispersion=True; has_stat_test=True
- **cns warnings**: none (previous caption raised "No explicit sample-size cue detected")

## Changes vs current SI caption
1. `across 286 compounds (NetITH included as reference)` → `across n=286 GDSC compounds (NetITH included as reference)` — explicit sample-size cue (the previous caption triggered the cns `has_sample_size` warning).
2. Panel C sentence: `…nulls; SR and DNE use 50 draws…; error bars are min–max of draws.` → `…nulls; coloured points are the observed medians, grey points the null means, and error bars the min–max range of draws; SR and DNE use 50 draws…` — defines the grey null-mean marker and the range bar that the artwork draws (Fig. S6C).
3. Nothing else changed; numbers unchanged (medians, draw counts, p values, ORs, n=306 GSE25066 and `SI-N20`/`census/` sources all re-checked against `results/control/census/*.json`).

## Artwork change made in the source script (for reference)
- Panel D x-axis: dropped the crowded `2.5` break from `scale_x_log10(..., breaks = c(0.5, 0.75, 1, 1.5, 2, 2.5))`; the `2.00`/`2.50` tick labels were overprinted as `2.002.50`. No data change.

## Title/body as it would appear in Supplementary_Information.md

**Supplementary Figure 6: Four-test descriptor census (checklist calibration).** (A) Median Spearman ρ of each descriptor with GDSC ln(IC50) (filled) and AUC (open) across n=286 GDSC compounds (NetITH included as reference). (B) Median ρ by per-drug ln(IC50) dynamic-range tertile (per-drug IQR of LN_IC50, rank-based equal thirds). (C) Test 1: real versus rewired/shuffled nulls; coloured points are the observed medians, grey points the null means, and error bars the min–max range of draws; SR and DNE use 50 draws, TF-activity uses the stabilized 500-draw null (50-draw streams gave empirical p = 0.333 and 0.020; 500-draw empirical p = 0.114). Panel C shows SR, DNE and TF-activity only; NetITH's amplitude-matched null is shown separately in Fig. S4D. (D) Test 4: GSE25066 neoadjuvant pCR odds ratios per SD (log scale) for the six descriptors with available estimates; the TF-activity aggregate was not computed for GSE25066 and is not shown (NetITH OR is from the manuscript cached fixed 239-gene network). All displayed descriptor values were computed on the shared 800-gene correlation scaffold (SI-M3); NetITH uses the fixed 239-gene CollecTRI construction throughout. See SI-N20 and `results/control/census/`.
