---
figure: FigS16
caption_id: FigS16_caption
status: change proposed
word_count: 276
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

Guide-pseudobulk cross-validation of direct AP-1 CRISPRi (official Replogle K562 bulk file).

# body

(A) NetITH effect of AP-1-family guides versus the 585 non-targeting controls in the official figshare pseudobulk (`K562_gwps_normalized_bulk_01.h5ad`, figshare 20029387): control-centered ΔNetITH in bits. Per-target error bars reflect control sampling only (1–2 guides per target; guide-level uncertainty omitted; read single-guide rows against the shaded band, ±1 SD of the 10,663 other-gene guides). Extreme guides point in opposite directions (*JUN* −0.23, *FOSL1* +0.23, *ATF3* +0.27 bits), and the pooled 10-guide AP-1 effect is +0.021 bits (bootstrap 95% CI −0.070 to +0.112; Mann–Whitney p = 0.81); null, consistent with the single-cell analysis (d = +0.01, p = 0.55). (B) Knockdown efficiency per guide from `fold_expr` (100% × (1 − fold)): *FOS_P1* 100%, *ATF3_P1P2* 94%, *JUNB_P1P2* 89%, *JUN_P1P2* 77%, *FOSL1_P1P2* 73%; *FOS_P2* (−42%) and *FOSB_P2* (−38%) show expression above control, confirming an active library. (C) Genome-wide calibration: bulk-level NetITH (54/239 focused genes, 104 CollecTRI edges) versus knockdown efficiency across all 10,435 gene guides (hexbin; x axis log₁₀(fold_expr + 10⁻⁴)); 1,385 guides with fold_expr = 0 are omitted from the plot but retained in correlations. Spearman r = −0.003 (p = 0.80); within the effective-knockdown subset (fold < 0.5, n = 8,783), r = 0.001 (p = 0.89). Within this 54-gene subnet, NetITH shows no relation to knockdown efficiency. Open ochre circles mark the 10 AP-1-family guides (labelled near each gene's mean guide position). Source: `scripts/P01_supplement/fig_S16_gwps_bulk_crossval.py`; `results/P01_supplement/k562_gwps_bulk_netith_rawbits.csv`; `results/P01_supplement/k562_gwps_bulk_kd_calibration.json`. The `d` column in `k562_gwps_bulk_netith_crossval.csv`/`k562_gwps_bulk_netith_crossval_summary.json` is Cohen's d (undefined for n = 1), not the plotted Δbits.

# changes relative to current SI caption

1. Trimmed 321 → 276 words (limit 280): shortened the provenance parenthetical (`figshare 20029387 file 35773217`, Zenodo mirror record) and method detail; all n, statistics and source files retained.
2. Guide names aligned to the artwork: `*FOS-P1*`, `*FOS-P2*`, `*FOSB-P2*`, `*JUN*` → `*FOS_P1*`, `*FOS_P2*`, `*FOSB_P2*`, `*JUN_P1P2*` (plus the other pooled-guide IDs) as drawn in Panel B.
3. Notation: `log10(fold_expr + 1e-4)` → `log₁₀(fold_expr + 10⁻⁴)`; `d=+0.01` → `d = +0.01`; `fold_expr=0` → `fold_expr = 0`; `fold<0.5` → `fold < 0.5`; `r=−0.003` → `r = −0.003`; `r=0.001` → `r = 0.001`.
4. Added the artwork-sync sentence `Open ochre circles mark the 10 AP-1-family guides (labelled near each gene's mean guide position).` (previously undocumented in the caption).
5. Corrected `negative values` wording of Panel B to `show expression above control` (matches `fold_expr > 1` definition).

# artwork changes made in the source script (for reference)

- Panel A x-axis sublabel: `grey band` → `shaded band` (the band fill is pale sage, not grey; matches the caption wording).
- Panel B: x-axis limit extended from (-80, 120) to (-80, 140), clearing the `100%` value label from the page edge (right edge now 477.6 pt vs page 493.2 pt); negative bar labels use the Unicode minus (−42%, −38%).
- Panel C: hexbin polygons drawn with `linewidths=0` (no hexagon edge strokes, removing 8 false `line_through_text` PDF-geometry hits); the eight AP-1 gene labels now use fixed point offsets (adjustText removed) and are verified to overlap neither each other nor the 10 ochre guide circles.
- Panel C: x-axis label `log10(fold_expr + 1e-4)` → mathtext `log₁₀(fold_expr + 10⁻⁴)` (Arial-metric mathtext); annotation `r=-0.003, … n=10,435` / `fold<0.5 …` → `r = −0.003, p = 0.80, n = 10,435` / `fold < 0.5, …`.
