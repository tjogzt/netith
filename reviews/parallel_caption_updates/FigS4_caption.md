# FigS4 — caption review (CNS figure review): NO CHANGE PROPOSED

- **id**: FigS4
- **title**: Spectral comparison of the signed vs. unsigned constructions
- **body**: (A) Normalised Laplacian eigenvalue spectra (λᵢ/tr(L)) for three representative GDSC cell lines at the 10th/50th/90th NetITH percentiles; the signed construction (solid) and the unsigned |w| construction (dashed) share the same topology and weight magnitudes, differing only in edge signs. (B) Information-gain decomposition of the 286-drug median Spearman ρ (NetITH vs. ln(IC50)): sign-null (signs randomised, 1,000 draws, 999 valid; mean of null medians) 0.006 → unsigned 0.174 → signed 0.232; the curated sign pattern contributes ≈25% (signed − unsigned = 0.058 of 0.232), coherent signing (all-positive versus random signs) accounts for ≈72% (0.168 of 0.232), and random signs retain ≈3%; the increments describe nested constructions and are not additive channels, because the entropy is nonlinear in the weights (SI-N14e). (C) NetITH distributions across 1,013 GDSC cell lines for both constructions (medians 5.699 vs. 5.692; Spearman ρ=0.813 between constructions). (D) Channel decomposition of the 286-drug median ρ: amplitude-only (focused-gene MAD) 0.274; full NetITH 0.232; wiring+sign-only (amplitude-equalized construction, per-sample rank-equalized node magnitudes) 0.158; degree-preserving rewired null on the equalized construction 0.102 ± 0.029 (100 draws; empirical p = 0.02; error bar only on the rewired-null bar, SD across 100 rewires). The equalized construction is near-orthogonal to the amplitude channel (Spearman ρ=−0.098 vs per-sample MAD).
- **cns word count**: 234 (limit 280)
- **cns flags**: has_sample_size=True; has_dispersion=True; has_stat_test=True
- **cns warnings**: none

## Changes vs current SI caption
None. The caption already matches the artwork panel by panel (A signed solid / unsigned |w| dashed and lambda_i/tr(L); B
0.006 -> 0.174 -> 0.232 and the nested-contrast note; C 1,013 cell lines, medians 5.699 vs 5.692, rho = 0.813;
D 0.274 / 0.232 / 0.158 / 0.102 +/- 0.029 with the SD error bar on the rewired-null bar only), uses the project
palette names, and passes `check_legend_completeness()` with no warnings (234 words).

Artwork-only notation sync (source script, no caption edit needed): panel A y-axis now uses the Greek lambda
(`λ/tr(L)`) as in this caption's `λᵢ/tr(L)`; panel B annotation now uses the true minus sign
(`signed − unsigned`, previously a hyphen) and `≈25%` (previously `~25%`) as in the caption; panel D value labels
moved above the error-bar cap.

## Title/body as it would appear in Supplementary_Information.md

**Supplementary Figure 4: Spectral comparison of the signed vs. unsigned constructions.** (A) Normalised Laplacian eigenvalue spectra (λᵢ/tr(L)) for three representative GDSC cell lines at the 10th/50th/90th NetITH percentiles; the signed construction (solid) and the unsigned |w| construction (dashed) share the same topology and weight magnitudes, differing only in edge signs. (B) Information-gain decomposition of the 286-drug median Spearman ρ (NetITH vs. ln(IC50)): sign-null (signs randomised, 1,000 draws, 999 valid; mean of null medians) 0.006 → unsigned 0.174 → signed 0.232; the curated sign pattern contributes ≈25% (signed − unsigned = 0.058 of 0.232), coherent signing (all-positive versus random signs) accounts for ≈72% (0.168 of 0.232), and random signs retain ≈3%; the increments describe nested constructions and are not additive channels, because the entropy is nonlinear in the weights (SI-N14e). (C) NetITH distributions across 1,013 GDSC cell lines for both constructions (medians 5.699 vs. 5.692; Spearman ρ=0.813 between constructions). (D) Channel decomposition of the 286-drug median ρ: amplitude-only (focused-gene MAD) 0.274; full NetITH 0.232; wiring+sign-only (amplitude-equalized construction, per-sample rank-equalized node magnitudes) 0.158; degree-preserving rewired null on the equalized construction 0.102 ± 0.029 (100 draws; empirical p = 0.02; error bar only on the rewired-null bar, SD across 100 rewires). The equalized construction is near-orthogonal to the amplitude channel (Spearman ρ=−0.098 vs per-sample MAD).
