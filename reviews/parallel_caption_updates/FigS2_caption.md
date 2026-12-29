# FigS2 — proposed caption update (CNS figure review)

- **id**: FigS2
- **title**: Sample-flow diagrams
- **body**: Per-dataset stage counts from raw profiling to reported analysis sets (GDSC, TCGA, GSE25066, IMvigor210, single-cell compendium); count labels give the number retained at each stage and do not replace the Methods definitions; no statistical tests are shown. TCGA: 10,535 TOIL tumour profiles; 11,069 NetITH samples = 9,706 primary tumours + 737 normal + 626 other (raw sample-type counts; includes 9 duplicate-aliquot records, with 9,702 primary tumours after duplicate collapse); survival analysis uses 10,350 tumour samples with OS; the fixed-network meta-analysis has 29 cancer types and 3,232 events (the primary per-SD 20-cancer sensitivity is in Table 1/SI-N27). GDSC: 1,018 lines profiled; 1,013 lines with NetITH; 286 drugs; per-drug n=191–911 (median 840); 969 lines have any IC50. GSE25066: 306 of 508 profiled patients had pCR annotation. IMvigor210: 298 of 348 had response annotation; 205 complete cases enter the multivariable model (Table 21). Single-cell compendium: 355,941 raw cells (167 samples, 223 patients, 9 cancer types); 113 patients, 24,943 post-QC cells (24,887 cells in the patient-level NetITH_E table); 31,777 reported cells including GSE131907 (6,834 cells, 58 patients), not a patient-level analysis denominator.
- **cns word count**: 196 (limit 280)
- **cns flags**: has_sample_size=True; has_dispersion=True; has_stat_test=False
- **cns warnings**: none

## Changes vs current SI caption
1. Added `no statistical tests are shown` so the legend passes `check_legend_completeness()` (a flow diagram has no inferential test).
2. Added `GDSC: 1,018 lines profiled` (matches the first artwork box; verified against `GDSC2_molecularProfiles.rds` `rna` = 1,018 samples).
3. Added `355,941 raw cells (167 samples, 223 patients, 9 cancer types)` to the single-cell sentence (matches the `Raw` box and SI line 44).
4. No artwork change; figure and caption were already consistent.

## Title/body as it would appear in Supplementary_Information.md
**Supplementary Figure 2: Sample-flow diagrams.**
Per-dataset stage counts from raw profiling to reported analysis sets (GDSC, TCGA, GSE25066, IMvigor210, single-cell compendium); count labels give the number retained at each stage and do not replace the Methods definitions; no statistical tests are shown. TCGA: 10,535 TOIL tumour profiles; 11,069 NetITH samples = 9,706 primary tumours + 737 normal + 626 other (raw sample-type counts; includes 9 duplicate-aliquot records, with 9,702 primary tumours after duplicate collapse); survival analysis uses 10,350 tumour samples with OS; the fixed-network meta-analysis has 29 cancer types and 3,232 events (the primary per-SD 20-cancer sensitivity is in Table 1/SI-N27). GDSC: 1,018 lines profiled; 1,013 lines with NetITH; 286 drugs; per-drug n=191–911 (median 840); 969 lines have any IC50. GSE25066: 306 of 508 profiled patients had pCR annotation. IMvigor210: 298 of 348 had response annotation; 205 complete cases enter the multivariable model (Table 21). Single-cell compendium: 355,941 raw cells (167 samples, 223 patients, 9 cancer types); 113 patients, 24,943 post-QC cells (24,887 cells in the patient-level NetITH_E table); 31,777 reported cells including GSE131907 (6,834 cells, 58 patients), not a patient-level analysis denominator.
