# Table audit

**Date:** 2026-12-29

## Counts

- **Main manuscript:** 2 tables (Tables 1–2); former Tables 3–4 moved to merged SI Table 32.
- **Supplementary Information:** 32 numbered tables (S1–S32), all present in the SI list and numbered continuously.
  - S1–S2: large NetITH value matrices deposited as Supplementary Data.
  - S3–S26: data tables referenced by filename.
  - S27: NetITH construction variants, rendered inline in the SI.
  - S28–S30: construct baselines, readout/panel robustness, TCGA per-SD meta-analysis; S31: consolidated TCGA survival meta-analysis specifications; S32: merged provenance and construction-decision table.
- Supplementary tables occupy 49 files under `results/submission/tables/` because several tables have companion summary JSON/CSV files.

## Main-text assessment

| Table | Content | Assessment |
|---|---|---|
| 1 | Boundary matrix across GDSC, PRISM, CTRPv2, TCGA and clinical cohorts | Appropriate as the main synthesis table. PRISM cell updated to show both the current 1,448-compound carried-over result and the earlier 1,482-compound analysis. |
| 2 | Four-test checklist: estimand, design, decision rule, result | Central to the paper's audit-list claim; appropriate. |
| 3 (moved) | Provenance of main analyses | Merged into SI Table 32; pointer retained in main text. |
| 4 (moved) | Construction decisions and timing | Merged into SI Table 32; pointer retained in main text. |

Patterns states that there is no strict limit on the number of figures, tables or references for a research article; first submission is a compiled PDF including main figures and tables. Two main tables are used; the provenance and construction-decision details are in SI Table 32.

## Supplementary assessment

- The earlier **S28 gap has been removed**: former S29–S31 were renumbered to S28–S30, and all main-text and SI references were updated.
- **S27 formatting defect fixed:** the `NetITH_E` row had missing cells (`(|)` placeholders); it now has all eight columns populated with em dashes.
- **S27 indexing fixed:** S27 is now included in the SI table list and identified as the single inline table.
- No duplicate table numbers or missing table numbers remain.
- Content remains appropriate: the SI keeps large matrices as deposited data and uses numbered small tables for sensitivity, controls, and cohort-specific results.
