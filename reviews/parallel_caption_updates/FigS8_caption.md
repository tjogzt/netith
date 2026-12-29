# FigS8 caption proposal

**title**: CRISPR–NetITH correlation landscape (DepMap 26Q1 Chronos).

**body**: Volcano of per-gene Spearman correlations between NetITH and CRISPR gene effect (Chronos) in the GDSC–DepMap matched cohort (605 matched lines overall; one point per gene, no error bars); per-gene correlations used n = 300–572 lines (median n = 572; 17,094/17,931 genes had n = 572). The plot shows 17,931 genes with per-gene Spearman estimates (18,435 genes tested in the differential-dependency analysis of Fig. 3b; SI-N17); 21 genes exceed the Bonferroni threshold (p < 2.8 × 10⁻⁶ = 0.05/17,931; dashed line); ρ ranged from −0.351 to +0.281 (maximum |ρ| = 0.351). Points below the Bonferroni line are grey (not significant); points above it are coloured by the sign of ρ (ochre, ρ > 0; deep green, ρ < 0), and the eight genes with the smallest P values are labelled (Bonferroni-significant points are shown larger). Even the strongest single-gene dependencies leave NetITH largely unexplained (|ρ| ≤ 0.351), consistent with the network-level nature of the score (Fig. 3b).

**Full caption (as it would appear in the SI):**

**Supplementary Fig. 8: CRISPR–NetITH correlation landscape (DepMap 26Q1 Chronos).** Volcano of per-gene Spearman correlations between NetITH and CRISPR gene effect (Chronos) in the GDSC–DepMap matched cohort (605 matched lines overall; one point per gene, no error bars); per-gene correlations used n = 300–572 lines (median n = 572; 17,094/17,931 genes had n = 572). The plot shows 17,931 genes with per-gene Spearman estimates (18,435 genes tested in the differential-dependency analysis of Fig. 3b; SI-N17); 21 genes exceed the Bonferroni threshold (p < 2.8 × 10⁻⁶ = 0.05/17,931; dashed line); ρ ranged from −0.351 to +0.281 (maximum |ρ| = 0.351). Points below the Bonferroni line are grey (not significant); points above it are coloured by the sign of ρ (ochre, ρ > 0; deep green, ρ < 0), and the eight genes with the smallest P values are labelled (Bonferroni-significant points are shown larger). Even the strongest single-gene dependencies leave NetITH largely unexplained (|ρ| ≤ 0.351), consistent with the network-level nature of the score (Fig. 3b).

## cns check (`check_legend_completeness`)
- word_count: 172
- flags: has_sample_size=True, has_dispersion=True, has_stat_test=True, warnings=[]

## Changes vs current caption
- Spaced statistical operators: `n = 300–572`, `median n = 572`, `|ρ| = 0.351`, `|ρ| ≤ 0.351`, `ρ > 0`, `ρ < 0`.
- Added `one point per gene, no error bars` in the opening sentence (dispersion/honesty cue; matches artwork).
- Kept `p < 2.8 × 10⁻⁶ = 0.05/17,931`; the artwork annotation now reads `Bonferroni p < 2.8 × 10⁻⁶` (was `Bonferroni 2.8e-06`), so caption and figure now agree.
- No numbers changed; 17,931 genes / 21 significant / ρ range match the script output.
