# Revision spec (lead-authored, 2026-11-30)

All numbers below were computed by the lead from real data with `code/R/19_readout_panels.R`, `20_random_subnetwork_control.R`, `21_tcga_continuous_meta.R`, `22_doubling_time_adjustment.R`. Outputs: `results/readout_panels/`, `results/control/random_subnetwork/`, `results/meta_analysis/continuous/`, `results/control/doubling_time/`. Use these numbers verbatim. Do not re-run the scripts, do not recompute, do not round differently.

## 0. New title (decided after two BioHex rounds; `reviews/biohex_title_20261130/final-report.md`)
NetITH: a transcription-factor network entropy with lineage-dependent, readout- and panel-variable drug associations, and a provisional four-test audit list

## 1. `results/MANUSCRIPT_DRAFT.md` — replacements (English text is final wording)

1.1 Line 1 title → §0.

1.2 Abstract, Results: replace the clause
"its drug association (median ρ=0.232; 276 FDR<0.05) is readout-specific and largely lineage-driven (lineage-adjusted median partial ρ=0.052; 5/286 FDR<0.05), adds little incremental prediction (ΔR²=0.0019)"
with
"its drug association (GDSC ln(IC50) median ρ=0.232; 276/286 FDR<0.05) recurs in an independent panel (CTRPv2: ln(IC50) median ρ=0.19; area-based AAC 0.13 in the resistance direction) but lies largely between lineages (lineage-adjusted median partial ρ≤0.06 for every panel and readout, with at most 5 drugs at FDR<0.05), is not seen for GDSC AUC or in PRISM, is unchanged by adjustment for measured doubling time, adds little incremental prediction (ΔR²=0.0019)".
Also in the abstract replace "TCGA survival is directionally protective but inconclusive (HR=0.83, p=0.12)" with "TCGA survival is inconclusive (HR=0.95 per SD, p=0.12)".

1.3 "Multi-cancer survival meta-analysis (TCGA)" paragraph: insert as the new first sentences, and prefix the existing first sentence with "Under the original high-versus-low specification, ":
"With NetITH scaled per SD within cancer type, unpenalised Cox models and REML random-effects pooling with the Hartung–Knapp adjustment (20 cancer types with ≥50 events; one tumour sample per patient; 7,822 patients, 2,742 events), the pooled estimate was HR=0.953 [0.896–1.013] (p=0.118; I²=56.5%; prediction interval 0.77–1.18); 13/20 cancer types were directionally protective and the proportional-hazards test failed in two (BLCA, BRCA) (SI-N27; Supplementary Table 31). Top-versus-bottom tertile coding of the same data gave HR=0.923 [0.810–1.052] (p=0.215; I²=37.7%)."

1.4 "NetITH vs. TMB" paragraph: append
"These continuous models carry a ridge penalty (penalizer=0.1), which shrinks per-cancer estimates toward zero and lowers apparent between-cancer heterogeneity; the unpenalised per-SD analysis above gives I²=56.5% for NetITH, so the I²=0% figure should not be read as evidence of homogeneity."
In the same paragraph delete the phrase "consistent with NetITH's signal residing in treatment-response contexts".

1.5 "Drug sensitivity (GDSC)" paragraph: replace everything from "The association is readout- and assay-specific:" to the end of the paragraph with:
"The raw association is not uniform across readouts and panels. We carried the same GDSC-derived NetITH values to other response data by cell-line identity — readout-robustness checks, not tests of the network in an independent system (SI-N25; Supplementary Table 30). Within GDSC the AUC readout gives median ρ=0.022 (160/286 positive), with significant drugs in both directions. In the PRISM Repurposing screen [51] (log2 AUC) the median ρ is 0.002 with 0/1,482 compounds at FDR<0.05, reproduced here from the input matrix. In CTRPv2 [55], however, the association recurs for both readouts on 573 matched lines: ln(IC50) median ρ=0.194 (474/497 positive; 357 FDR<0.05) and the area-based AAC median ρ=0.133 in the resistance direction (322/544 FDR<0.05). The same lineage adjustment reduces all four to median partial ρ between −0.015 and 0.061 with at most 4 drugs at FDR<0.05 (GDSC ln(IC50) 0.051; GDSC AUC −0.015; CTRPv2 ln(IC50) 0.061; CTRPv2 AAC 0.043), so the feature shared by every panel is lineage dependence. Proliferation rate does not account for the association: measured doubling time (399 lines) is uncorrelated with NetITH (ρ=0.045, p=0.37), and partialling it out leaves the ln(IC50) association unchanged (median ρ 0.185→0.181). Why GDSC AUC and CTRPv2 AAC disagree is unresolved; cross-screen inconsistency of this kind is documented for large pharmacogenomic studies [54]. On the 97 compounds shared between GDSC and PRISM, the paired median ρ is 0.236 (GDSC ln(IC50)), 0.058 (GDSC AUC) and 0.031 (PRISM) (SI-N19)."

1.6 Discussion, paragraph starting "The central observation is context dependence:":
- replace that opening clause with "The central observation is that the association depends on lineage, on readout and panel, and on construction, rather than on a transferable biological context:"
- replace "— together suggesting the GDSC resistance association is cell-line- and assay-specific" with "; in CTRPv2 the association recurs but, as in GDSC, lies largely between lineages (SI-N25)"
- replace the sentence "Mechanistically, high-NetITH tumours may preserve differentiation while enabling adaptation; proliferation mediates only a minority of the drug association (SI-D1), although the ln(IC50) readout itself is partly confounded by proliferation rate [18]." with "Proliferation does not account for the drug association: an expression metagene mediates a minority of it (SI-D1) and measured doubling time is uncorrelated with NetITH (SI-N25)."

1.7 Discussion, paragraph starting "Relative to existing heterogeneity metrics":
- replace "and is homogeneous across cancers where TMB is not (I²=0% versus 70.2%), although its pooled association is null rather than reproducibly protective" with "and its pooled survival association is null (per-SD HR=0.953, p=0.118; I²=56.5%)"
- replace the sentence "The network prior changes what the score *means*: interpretability, not accuracy, is its contribution (Construct Controls)." with "The curated topology adds a statistical increment over degree-preserving rewiring (0.232 versus a null mean of 0.140), but the score does not exceed same-gene-set dispersion, either on the focused set (0.232 versus 0.274) or on random size-matched CollecTRI sub-networks, where NetITH exceeds the same-set MAD in 13% of 500 draws (SI-N26)."

1.8 Discussion sentence containing "we did not analyse the CTRP pharmacogenomic panel [55] because its curated response profiles were not accessible under this project's data arrangements, and the independent PRISM screen showed no NetITH associatio…": replace that whole clause (from "we did not analyse" up to the end of the PRISM statement in that sentence) with "the CTRPv2 [55] and PRISM [51] panels are analysed in SI-N25". Show me the resulting sentence in your report.

1.9 Table 1: in the GDSC row replace "absent for AUC (readout-specific)" with "AUC median ρ=0.022". Add a row after PRISM:
"| Cell lines (CTRPv2) | resistance for ln(IC50) and AAC; largely lineage-driven | median ρ=0.194 and 0.133; lineage-adjusted 0.061 and 0.043 (1 drug FDR<0.05 each) |"
Replace the sentence after the table "…and the GDSC-to-PRISM null is the clearest example of assay specificity." ending with "…and the PRISM null alongside the CTRPv2 recurrence shows that the raw association varies by panel."

1.10 Limitations: replace the whole "Fourth, …" sentence group (up to but not including "Further limitations are in SI-D2.") with:
"Fourth, the raw drug association varies by readout and panel for reasons we could not resolve: it is present for ln(IC50) in GDSC and for both ln(IC50) and AAC in CTRPv2, but not for GDSC AUC or PRISM, and measured doubling time does not explain it (SI-N25). Growth-rate-inhibition metrics were not computed because they require raw dose–response curves and assay durations that are not in the GDSC2 summary table. In every response panel NetITH was carried over by cell-line identity, so these are readout-robustness checks rather than tests of the construction in an independent system. Fifth, the association is sensitive to the gene set: the focused set was fixed on single-cell data before the GDSC analysis (Online Methods), yet across 500 random size-matched CollecTRI sub-networks the median drug ρ ranged from −0.055 to 0.311 (median 0.131), with the focused set at the 96th percentile (empirical p=0.042; SI-N26)."
Change "Four limitations merit emphasis" to "Five limitations merit emphasis".

1.11 Audit list paragraph, Test 4: replace
"NetITH: GDSC-trained 4-TF coefficients give ρ=−0.06 in GSE25066 (no transfer), and the GDSC→PRISM panel is null (median ρ=0.002; 0/1,482 FDR<0.05); readout-sensitivity checks (AUC ρ=0.02) and refits in new cohorts"
with
"NetITH: GDSC-trained 4-TF coefficients give ρ=−0.06 in GSE25066 (no transfer), and the fixed construction recomputed in two neoadjuvant cohorts shows no association (pooled OR=0.96 [0.77–1.18], p=0.67; SI-N22); response panels scored with carried-over GDSC NetITH values (GDSC AUC, PRISM, CTRPv2; SI-N25) and refits in new cohorts".
In the same paragraph replace "recomputed on 932 cell lines (SI-N23) it fails Test 1 (0.173 vs null 0.142; p=0.12) and Test 3 (depth ρ=0.187), passes Test 2 versus same-gene MAD (ρ=−0.234), and Test 4 is not assessable (PRISM unavailable); full census outcomes are in SI-N20" with "full census outcomes are in SI-N20, and an alternative STRING-scaffold recomputation in SI-N23". Replace the paragraph's final words "which is the basis for the context-dependence conclusion" with "which is the basis for the conclusion that its associations do not transfer".

1.12 Online Methods, "NetITH computation": append
"The focused set was fixed before any GDSC analysis, on the multi-cancer single-cell compendium: the 2,000 most variable genes of an 8,000-cell stratified subsample were intersected with CollecTRI, and every gene taking part in a curated edge with both endpoints among those genes was retained (239 genes; SI-M1). It was therefore not selected on drug response, but it was selected on the compendium later used for the patient-level NetITH_E comparison."

1.13 Online Methods, "Data sources": add "CTRPv2 drug response (PharmacoGx PharmacoSet; AAC and IC50; 887 cell lines, 544 compounds) [55]; PRISM Repurposing 19Q4 secondary screen (log2 AUC; 1,482 compounds) [51]; measured cell-line doubling times from the CCLE cell-line annotation table (Doubling.Time.Calculated.hrs);". "Association analyses": change "DerSimonian–Laird random-effects meta-analysis with Hartung–Knapp correction across cancers" to "random-effects meta-analysis across cancers (primary: per-SD coding, unpenalised Cox, REML with Hartung–Knapp adjustment; original specification: DerSimonian–Laird)". Data Availability: add CTRPv2 (PharmacoDB/ORCESTRA PharmacoSet), PRISM 19Q4 (DepMap), CCLE annotation (https://data.broadinstitute.org/ccle/Cell_lines_annotations_20181226.txt). Code Availability / anywhere scripts are enumerated: add code/R/19–22.

1.14 Take-home message: after "…and independent prognostic value for NetITH." add "Its raw drug association recurs in a second panel but lies largely between lineages."

1.15 Supplementary information pointers: N1–N24 → N1–N27; tables S1–S29 → S1–S31.

## 2. `results/submission/Supplementary_Information.md`

2.1 SI-M1: append a paragraph "Focused-set provenance." stating: the set was produced by `scripts/archive/run_collectri_pipeline.py` on the multi-cancer single-cell compendium (stratified subsample of up to 8,000 cells, at least 10 cells per patient, seed 42; 2,000 highly variable genes; CollecTRI edges with both endpoints among those genes; TFs ranked by in-set edge count and added with their targets; the 600-gene budget was not reached, giving 239 genes); the run summary (`results/summary_collectri.json`) records 7,977 cells, 105 patients, 239 genes, 62 TFs and 415 in-set edges in that dataset. The selection used no drug-response or outcome variable. This description is taken from the archived script and its run summary; the selection was not re-run for this revision. Remove or soften the existing SI-M1 phrase claiming the focused set "captures a distinct, high-signal-to-noise regulatory dimension" → "is a distinct construction (ρ=0.205 with the 800-TF set)".

2.2 SI-N19: wherever it says the PRISM raw matrix was not re-obtainable / is a 403 placeholder, add: "The archived per-drug result was subsequently reproduced from the PRISM 19Q4 log2-AUC input matrix (md5 998fb61f79c81ac0558fb99d84841dc7): 486 unambiguously name-matched lines (two GDSC lines, T-T and TT, collapse to the same normalised name and were dropped), median ρ=0.0022, 760/1,482 positive, 0 FDR<0.05; per-drug ρ agrees with the archived table at Spearman 0.9997 (maximum absolute difference 0.0067) (SI-N25)." In the "AUC-readout sensitivity" paragraph change "abolishes them" to "gives a median near zero with significant drugs in both directions (110 positive and 75 negative at FDR<0.05 on 918 name-matched lines; SI-N25)". SI-N3 item about proliferation: no change. SI-N23 Test 4 bullet: replace with "Not assessed in this recomputation; the census (SI-N20) reports the GSE25066 result for the SI-M3 construction."

2.3 New notes after SI-N24 (write as prose consistent with neighbouring notes; numbers verbatim):

**SI-N25 · Readout and panel robustness of the drug association (GDSC, CTRPv2, PRISM; doubling time)** (`code/R/19_readout_panels.R`, `code/R/22_doubling_time_adjustment.R`; `results/readout_panels/`, `results/control/doubling_time/`)
- Design: NetITH is not recomputed; each cell line's GDSC NetITH value is carried to the response panel by normalised cell-line name (GDSC, CTRPv2) or name then DepMap ID (PRISM). Per-drug Spearman, BH-FDR, ≥30 lines per drug. Lineage adjustment: ranks of both variables residualised on lineage dummies (GDSC CANCER_TYPE, 42 levels; CTRPv2 tissue, 23 levels), then Pearson correlation of residuals. Sign reported so that positive = resistance direction (CTRPv2 AAC flipped).
- Table (also Supplementary Table 30):

| Panel / readout | Lines | Drugs | Raw median ρ | Positive | FDR<0.05 | Lineage-adjusted median ρ | Adjusted FDR<0.05 |
|---|---|---|---|---|---|---|---|
| GDSC2 ln(IC50) | 918 | 286 | 0.231 | 100% | 274 | 0.051 | 4 |
| GDSC2 AUC | 918 | 286 | 0.019 | 55% | 185 (110 positive, 75 negative) | −0.015 | 0 |
| CTRPv2 ln(IC50) | 573 | 497 | 0.194 | 95% | 357 (356 positive) | 0.061 | 1 |
| CTRPv2 AAC | 573 | 544 | 0.133 | 87% | 322 (312 resistance direction) | 0.043 | 1 |
| PRISM log2 AUC | 486 | 1,482 | 0.002 | 51% | 0 | not computed | — |

- Note that the GDSC rows use 918 name-matched lines and therefore differ slightly from the primary analysis (median 0.232; 276 FDR<0.05; lineage-adjusted 0.052; 5 FDR<0.05). CTRPv2 IC50 is censored: 64.7% of cell-line × drug pairs have a finite recomputed IC50; published EC50 gives median ρ=0.063 (399/544 positive; 199 FDR<0.05).
- Doubling time: 399 GDSC lines have a measured doubling time in the CCLE annotation table. ρ(NetITH, doubling time)=0.045 (p=0.37). On these lines ln(IC50) median ρ=0.185 (283/286 positive; 248 FDR<0.05) before and 0.181 (283/286; 245) after partialling out doubling time; AUC 0.042 → 0.041. Doubling time itself correlates with ln(IC50) (median ρ=0.133 across drugs). GR metrics were not computed (raw curves and assay durations unavailable).
- Reading: the raw association recurs in CTRPv2 for both readouts and is null on the median for GDSC AUC and PRISM; lineage adjustment removes most of it everywhere; proliferation rate does not explain it. The GDSC-AUC versus CTRPv2-AAC discrepancy is unexplained.

**SI-N26 · Random size-matched sub-network control** (`code/R/20_random_subnetwork_control.R`; `results/control/random_subnetwork/`)
- Design: 500 draws; each samples 64 TFs from CollecTRI TFs measured in GDSC and 175 non-TF genes from their curated targets; identical formula; same cell lines and 286 drugs; same-gene-set MAD computed per draw. Seed 49 + draw index.
- Focused set as recomputed here: 224 genes present, 613 edges, median drug ρ=0.235 (286/286 positive); same-set MAD 0.274.
- Random sub-networks: median drug ρ median 0.131 (2.5–97.5% −0.003 to 0.243; range −0.055 to 0.311); edges 369–931 (median 562.5); all 286 drugs positive in 0.2% of draws. Focused set at the 96th percentile, empirical p=0.042. Same-set MAD across draws: median 0.249 (2.5–97.5% 0.076 to 0.335). NetITH exceeds its same-set MAD in 13.2% of draws; median paired difference −0.125 (focused set −0.039). Edge count is unrelated to the association (Spearman 0.084).
- Reading: the focused set gives a stronger and more uniformly signed association than a typical CollecTRI sub-network of the same size, so headline strength is construction-dependent; on typical gene sets expression dispersion is the stronger correlate.

**SI-N27 · TCGA survival meta-analysis with per-SD coding and unpenalised models** (`code/R/21_tcga_continuous_meta.R`; `results/meta_analysis/continuous/`; Supplementary Table 31)
- Design and results as in §1.3; plus DerSimonian–Laird pooling of the per-SD estimates HR=0.953 [0.899–1.011], p=0.108, I²=57.0%; tertile DL HR=0.923 [0.819–1.041], p=0.192, I²=39.2%. 10,058 patients with one tumour sample and valid OS across 33 types before the ≥50-event filter. The earlier 26-type specification (SI-M4) used a different sample definition and coding; its per-cancer archive holds 20 rows. State that the I²=0% reported for the penalised continuous models is a consequence of the penalty.

2.4 Contents list, table list, code map: add N25–N27, S30, S31, scripts 19–22.

## 3. New supplementary tables (copy, do not edit values)
- `results/submission/tables/Supplementary_Table_30_readout_panels.csv`: build from `results/readout_panels/readout_comparison_summary.json` + `prism_reproduction_summary.json` as the five-row table in 2.3 (same columns).
- `results/submission/tables/Supplementary_Table_31_tcga_per_sd_meta.csv`: copy of `results/meta_analysis/continuous/per_cancer.csv`.
Update `DATA_PACKAGE_MANIFEST.md`, `INVENTORY_OF_SUPPORTING_INFORMATION.md`, `SI_MAPPING_TABLE.md`.

## 4. Other files
- Title string everywhere it is quoted (README, docs/COVER_LETTER.md, docs/PRESUBMISSION_ENQUIRY*.md, results/submission/GITHUB_README.md, REPORTING_SUMMARY.md, INVENTORY…, Cover_Letter sources) → §0.
- Cover letter and presubmission enquiry: wherever they say the drug association is "readout-specific", "absent for AUC", "assay-specific" or attribute it to proliferation confounding, rewrite to: recurs in CTRPv2 (ln(IC50) 0.194; AAC 0.133), null for GDSC AUC and PRISM, largely between lineages (adjusted median ≤0.06), not explained by measured doubling time. Any statement that CTRP or PRISM data were unavailable must go.
- `results/master_results.yaml`: add entries for the new headline numbers with `source:` pointing at the JSON files. `scripts/08_tests/verify_consistency.py`: add checks that the manuscript numbers 0.194, 0.133, 0.953, 56.5, 0.045, 0.131 and 0.042 equal the JSON values at the stated rounding (follow the file's existing check style).
- `README.md`: add the four scripts to the R script list; `code/R/README.md` likewise; add them to `code/R/run_all.R` only if that file already lists analysis scripts individually (otherwise leave it and tell me).
- Stale values: `code/R/figures/figS5_sc_cohort_forest.R:31` — inspect what the 0.687 entry represents. If it is the pooled compendium Cohen's d, replace with 0.62 and CI 0.37–0.86 (lead recomputed from `results/scrnaseq_validation/patient_netith.csv`: pooled-SD d=0.621, n=40 vs 73); if it is something else, leave it and report. `scripts/02_controls/assemble_descriptor_census.py:71` and the generated `results/control/census/descriptor_census.md:7`: change the cached-manuscript text to the 1,000-draw values (null mean 0.140, empirical p=0.002) by editing both the generator string and the generated file identically (do not re-run the generator). In `results/submission/REPRODUCIBILITY_REPORT.md` and `results/RERUN_VERIFICATION_REPORT.md` add one dated note line at the top stating that the single-cell effect size is d=0.62 (CI 0.37–0.86) and supersedes the 0.687/0.69 rows; do not rewrite the historical rows.
- `data/README.md`: document the two new external inputs (`data/external/prism/PRISM_log2AUC.csv`, `data/external/ccle/Cell_lines_annotations_20181226.txt`) with source and md5 (998fb61f79c81ac0558fb99d84841dc7; 4135a80259211b6cbb2a405be8d3fc87) and the CTRPv2 PharmacoSet path on the data disk.

## 5. Build, verify, commit
- Rebuild the submission PDFs/DOCX/TEX for manuscript, SI and cover letter using the procedure recorded in `results/submission/conversion_record.md` (use the most recent recorded commands; append a new dated entry). Regenerate `SHA256_MANIFEST.txt` the way the last commit did. If the build tooling is missing or fails, stop the build step and report the exact error; do not hand-edit build products.
- Run `/opt/anaconda3/bin/python scripts/08_tests/verify_consistency.py` and `/opt/anaconda3/bin/python -m pytest tests/ -q`; save to `/tmp/merge_verify3.txt`. Repeat the SI-pointer self-check from last round.
- Grep the manuscript, SI, cover letter and enquiry for leftovers and report hits (do not judge them yourself beyond obvious ones): `readout-specific`, `assay-specific`, `interpretability`, `I²=0%`, `not accessible`, `unavailable`, `403`, `abolish`, `context-depend`, `context dependence`.
- Commit on `merge-p01-2026-11` (no push), adding only paths you touched plus the lead's new files: `code/R/19_readout_panels.R`, `20_random_subnetwork_control.R`, `21_tcga_continuous_meta.R`, `22_doubling_time_adjustment.R`, `results/readout_panels/`, `results/control/random_subnetwork/`, `results/control/doubling_time/`, `results/meta_analysis/continuous/`, `reviews/biohex_title_20261130/`, `reviews/four_way_review_20261129/revision_spec_20261130.md`. Do not add `data/external/` (gitignored). Message: `Revise claims after CTRPv2, doubling-time, random sub-network and per-SD meta analyses; retitle`, body of two or three sentences, then the two Devin trailer lines used before.
