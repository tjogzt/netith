# FigS5 — proposed caption update (CNS figure review)

- **id**: FigS5
- **title**: Cross-cohort forest plot of the single-cell outcome signal
- **body**: (A) Cohen's d (95% CI) for the discovery compendium (favourable vs. unfavourable outcome, 113 patients; pooled-SD definition) and the replication/localisation cohorts GSE115978 (post-ICI-resistant vs. untreated), GSE120575 (immune cells, responders vs. non-responders), GSE123139 (immunotherapy-treated vs. naive) and GSE72056 (tumour vs. immune cells; analytic 95% CI, in-script computation); row colour denotes cohort class (discovery, replication, localisation, OS-replication). (B) Overall-survival hazard ratios (95% CI) for GSE120575 (32 patients, 9 events) and the Xue 2022[S37] hepatocellular-carcinoma cohort (26 patients, 22 events). No cohort reproduced the outcome association at nominal significance; the discovery estimate is not multiplicity-controlled (conservative Bonferroni over the five related constructions: p = 0.086). Source: `results/scrnaseq_validation/*.json`; `code/R/figures/figS5_sc_cohort_forest.R`.
- **cns word count**: 125 (limit 280; previous caption 116)
- **cns flags**: has_sample_size=True; has_dispersion=True; has_stat_test=True
- **cns warnings**: none

## Changes vs current SI caption
1. `No cohort reproduced the compendium association at nominal significance` → `No cohort reproduced the outcome association at nominal significance`. The old wording contradicted the visible GSE72056 row (d = 0.57, p < 0.001), which is a tumour-vs-immune localisation contrast, not an outcome replication; SI-N11 already says "no cohort reproduced the outcome association".
2. Added `; row colour denotes cohort class (discovery, replication, localisation, OS-replication)` so the colour encoding (`CLASS_COL`, legend suppressed by `legend.position = "none"`) is defined in the legend text.
3. Nothing else changed; numbers, p values and sources unchanged (all checked against `results/scrnaseq_validation/*.json`: d/CI/p and patient counts for the five cohorts, HR/CI/p and 32-patient/9-event, 26-patient/22-event for the two OS cohorts).

## Title/body as it would appear in Supplementary_Information.md

**Supplementary Figure 5: Cross-cohort forest plot of the single-cell outcome signal.** (A) Cohen's d (95% CI) for the discovery compendium (favourable vs. unfavourable outcome, 113 patients; pooled-SD definition) and the replication/localisation cohorts GSE115978 (post-ICI-resistant vs. untreated), GSE120575 (immune cells, responders vs. non-responders), GSE123139 (immunotherapy-treated vs. naive) and GSE72056 (tumour vs. immune cells; analytic 95% CI, in-script computation); row colour denotes cohort class (discovery, replication, localisation, OS-replication). (B) Overall-survival hazard ratios (95% CI) for GSE120575 (32 patients, 9 events) and the Xue 2022[S37] hepatocellular-carcinoma cohort (26 patients, 22 events). No cohort reproduced the outcome association at nominal significance; the discovery estimate is not multiplicity-controlled (conservative Bonferroni over the five related constructions: p = 0.086). Source: `results/scrnaseq_validation/*.json`; `code/R/figures/figS5_sc_cohort_forest.R`.
