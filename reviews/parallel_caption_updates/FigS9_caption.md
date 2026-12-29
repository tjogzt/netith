# FigS9 caption proposal

**title**: Proliferation mediation (bootstrap).

**body**: (A) Per-drug-class median mediated proportion (GDSC pathway annotation; 24 classes shown, including Other/Unclassified) across n = 286 GDSC drugs (one observation per drug). Bars are medians of drug-level bootstrap medians, and the dashed line marks the overall bootstrap median 14.8% (IQR 11.9–18.9%); a single-mediator, cross-sectional, observational estimate. (B) Per-drug bootstrap median mediated proportion (%); green bars denote drugs with indirect-effect percentile CI excluding zero (274/286) and grey bars those with CI including zero (12/286). (C) NetITH–IC50 Spearman ρ before (raw, dark green) and after proliferation adjustment (partial correlation, ochre; 286 drugs): mean ρ 0.219 vs. 0.197; positive 286/286 vs. 285/286. Proliferation partially attenuates but does not explain the drug association.

**Full caption (as it would appear in the SI):**

**Supplementary Fig. 9: Proliferation mediation (bootstrap).** (A) Per-drug-class median mediated proportion (GDSC pathway annotation; 24 classes shown, including Other/Unclassified) across n = 286 GDSC drugs (one observation per drug). Bars are medians of drug-level bootstrap medians, and the dashed line marks the overall bootstrap median 14.8% (IQR 11.9–18.9%); a single-mediator, cross-sectional, observational estimate. (B) Per-drug bootstrap median mediated proportion (%); green bars denote drugs with indirect-effect percentile CI excluding zero (274/286) and grey bars those with CI including zero (12/286). (C) NetITH–IC50 Spearman ρ before (raw, dark green) and after proliferation adjustment (partial correlation, ochre; 286 drugs): mean ρ 0.219 vs. 0.197; positive 286/286 vs. 285/286. Proliferation partially attenuates but does not explain the drug association.

## cns check (`check_legend_completeness`)
- word_count: 126
- flags: has_sample_size=True, has_dispersion=True, has_stat_test=True, warnings=[]

## Changes vs current caption
- Added `per-drug-class` and `Bars are medians of drug-level bootstrap medians` to (A) so the panel is described unambiguously.
- Added `n = 286 GDSC drugs (one observation per drug)` (explicit sample-size cue; cns checker previously warned).
- Moved the `274/286` indirect-effect CI statement from (A) to (B), where it is actually annotated; (A) now has no CI-exclusion claim.
- Legend order in (C) is now `raw` then `proliferation-adjusted`, matching the caption; artwork annotation now reads `positive: raw 286/286, adjusted 285/286`.
- Added colour keys (`raw, dark green`; `proliferation-adjusted, ochre`) matching the rendered legend.
- `24 classes shown` verified from the data (24 unique GDSC pathways).
