> **Note (2026-11-30).** The single-cell compendium outcome effect size is **d=0.62 (bootstrap CI 0.37–0.86, n=40 favourable vs 73 unfavourable)**, recomputed from `results/scrnaseq_validation/patient_netith.csv` (pooled-SD d=0.621); it supersedes the d=0.69/0.687 rows quoted below, which used an earlier estimator definition.

# Full-Rerun Verification Report (2026-08-17)

Scope: every analysis script underlying manuscript numbers was re-executed on the current data
(DepMap 26Q1; all reruns with identical pipeline code except where noted). Backup of pre-rerun
results: `results_backup_rerun_20260817/`.

## Verified reproducible (identical or within rounding to manuscript)

| Result | Manuscript | Rerun | Status |
|---|---|---|---|
| GDSC NetITH median / range | 5.70 / 5.05–6.73 | 5.699 / same | ✓ |
| Drug associations (286 drugs) | ρ=0.232; 286/286 pos; 276 FDR (BH) | identical | ✓ |
| TCGA NetITH | n=11,069, median 2.96 | 2.962 | ✓ |
| Survival meta (TCGA) | RE 0.827 [0.651–1.051] p=0.121, I²=60.0%; FE 0.852; HK 0.645–1.062; LOO 0.79–0.89 | identical | ✓ |
| TMB orthogonality / I² | ρ=0.026; 0% vs 70.2% | ✓ | ✓ |
| Virtual perturbation | 17,201 genes; max Δ=0.23 (PTK2B) | 0.233 | ✓ |
| Co-expression formulation | ρ=0.34; d=0.69/0.22 | 0.343; 0.687/0.224 | ✓ |
| Compendium outcome | 113 patients; d=0.69 p=0.017 | d=0.687 p=0.0173 | ✓ |
| Cross-platform calibration | Wasserstein 0.002; KS p=1.0 | identical | ✓ |
| DCA (7 cancers) | ±values | identical | ✓ |
| GSE25066 neoadjuvant | OR=1.27 [0.93–1.74] p=0.13 | 1.271 | ✓ |
| TCGA treated/untreated | HR 0.845/1.002; int p=0.54 | 0.845/1.002; 0.536 | ✓ |
| DrugComb degree permutation | 11 matched; 6/11; 1/11; p=0.75 | identical | ✓ |
| DrugComb cell-line | p=0.97 | p=0.973 | ✓ |
| Visium radial | ρ=+0.152 p=8.6e-19 | identical | ✓ |
| Xenium single-cell | p=2e-95; ρ=−0.091; tumor 2.422±0.198 | p=2.07e-95; −0.0909 (p=7.2e-29); 2.422±0.198 (full rerun) | ✓ |
| Methylation entropy | ρ=−0.108 | −0.108 | ✓ |
| Genomic ITH (n=681) | 3 comparisons | identical | ✓ |
| Sobel mediation | median 6.7% | 0.0668 | ✓ |
| Phospho-NetITH | ρ=0.52 | 0.521 | ✓ |
| 4-TF nested CV | OOF R²=0.04 | 0.041 | ✓ |
| GSE25066 4-TF transfer | ρ=−0.06 p=0.32 | −0.057 p=0.318 | ✓ |
| PH assumption | 1/23 violated (BLCA) | identical | ✓ |
| NER-2 combinations | 6,175; top JUN+FOS+STAT1+ZBTB20 | identical | ✓ |

## Corrected after rerun (prior manuscript numbers had no reproducible source)

| Result | Old (orphan) | New (rerun) |
|---|---|---|
| CRISPR differential dependency | 3,456 tested / 14 FDR / NCKAP1L d=−1.56 | **18,435 tested / 109 FDR / FERMT2 d=−0.64, PTK2 −0.54** (NCKAP1L n.s.) |
| GRN ablation | no TF >0.4% besides JUN | FOS −0.90%, STAT1 −0.90%, SPI1 −0.88% (all <1%; JUN +0.74% unchanged) |
| Diffusion pseudotime (GSE131907) | ρ=+0.237 p=5e-13; mBrain 0.422; tLung 0.411 | **ρ=−0.015 p=0.66; mixed per-origin signs** |
| IMvigor210 | OR=0.91 [0.68–1.22] p=0.52; HR=1.13 [0.98–1.31] p=0.089 | **OR=0.88 [0.39–1.16] p=0.36; HR=1.18 [1.00–1.39] p=0.051; MV OR=0.91 [0.63–1.32] p=0.62** | ⚠ superseded (review-batch-A): univariable OR=0.875 [0.659–1.162] p=0.356 (n=298); OS HR=1.138 [1.008–1.283] p=0.036 (n=348) recomputed from `imvigor210_netith_results.csv` |
| Teschendorff STRING entropy | ρ=0.067 p=0.13 (orthogonal) | **ρ=0.193 p=1.2e-5 (weakly correlated)** |
| GRN rewiring | 413 edges; 94% conserved; 5 group-specific | **656 edges; 0 sign reversals; 10 group-specific (98.5% conserved)** |
| EMT/stemness/DTP | −0.042 / −0.039 / Fisher 0.74 | **+0.03 (p=0.37) / −0.14 (p=2e-43) / Fisher 0.96** |
| JUN-only R² (GDSC→TCGA) | 0.474→0.009 | **0.28→0.007** (tfcomb/rerun) → fixed-network recomputation **0.28→0.126** (SI-N15; main text Fig. 3h) |
| 4-TF in-sample R² | 0.74 (LASSO) / RF 0.89 | **0.05 LASSO / 0.71 RF** (nested-CV OOF 0.04 unchanged) |
| 800-TF vs focused ρ | 0.181 | **0.205** |
| AP-1 module variance (TCGA) | 52.5% | **~50%** (module R² / full-model R² median 0.496) |
| NER-1 combination d | Bortezomib+Tretinoin 1.29; Temozolomide 0.58 | **1.69; Temozolomide 0.85 (single-drug); 2.0×** |
| Drug effect sizes | oxaliplatin 0.57; CPI-637 0.52 | **0.63; 0.54** |
| Xenium sample size (legend) | n=48,538 | **30,000-cell sample (15k+15k) clarified** |
| Compedium samples | 167 patients | **167 samples from 223 patients** (earlier fix, confirmed) |

## Not rerun (reasons)

- Xenium recompute: first attempt crashed mid-run (transient environment issue under concurrent
  load; no script defect); rerun completed successfully — all statistics identical to the manuscript
  (p=2.07e-95; ρ=−0.0909, p=7.2e-29; tumor 2.422±0.198 vs non-tumor 2.364±0.235; output
  `results/depmap/spatial_xenium_netith.csv`).
- Top-1,000-gene Lasso in-sample R²: recomputed (LassoCV, 30 alphas, cv=3, ~1 s) — in-sample R²=0.34,
  3-fold CV 0.21; manuscript value 0.10 corrected accordingly (also corrected in SI: 4-TF in-sample
  Lasso 0.05, RF 0.71; the former 0.739/0.894 values were not reproducible under any tested configuration).
- run_largescale_netith.py (800-TF matrix): archived output used (ρ=0.205 verified on archive).

## Artifacts

- Scripts: scripts/02_controls/run_depmap_26q1_differential.py (initial audit: scripts/archive/run_depmap_26q1_audit.py),
  scripts/run_mediation_bootstrap.py, scripts/run_tf_activity_baseline.py, scripts/run_nomogram_bootstrap.py,
  scripts/run_p1_robustness.py, scripts/run_control_*.py
- Tables replaced with rerun outputs: S4 (CRISPR differential), S14 (Teschendorff), S15 (EMT),
  S7 (rewiring), S21 (IMvigor; description), S25 (co-expression description)
- Full audit trail: this file + REVISION_CHECKLIST D-40 + .paper/usage.md

## Round-4 gatekeeper analyses (2026-09-09; branch gatekeeper-2026-09)

New analyses added after the round-4 four-team review; each ran end-to-end in the
same locked environment and its key numbers were verified against its own outputs
and re-checked against the manuscript/SI text after integration.

- **PRISM three-factor attribution** (`code/R/22_prism_root_cause.R`; seed 49; inputs:
  archived `prism_validation_drugs.csv`, `GDSC2_IC50_all.csv`,
  `netith_r_cell_lines.csv`). Reproduces the GDSC reference (median ρ=0.2318 for
  ln(IC50); 0.0222 for AUC) and the archived PRISM summary (0.0022, 0/1,482 FDR);
  paired shared-drug comparison (97 drugs) and the 487-line subsample null (100 draws)
  as reported in SI-N19.
- **Amplitude-matched null (E2)** (`code/R/21_amplitude_equalized_null.R`; seed 49;
  100 configuration-model rewirings, RNG advancing across draws). Full construction
  reproduces the manuscript reference (0.2318, 286/286); equalized construction
  0.1576 (285/286); rewired null 0.1021±0.0290 — as reported in Construct Controls
  and SI-N14(e).
- **Single-cell cross-cohort forest (Supplementary Fig. 5)**
  (`code/R/figures/figS5_sc_cohort_forest.R`): every effect size and CI is read from
  the replication JSONs (single source), with the discovery values from the number
  truth table (SC_D=0.687); the GSE72056 analytic CI is computed in-script from
  n and d (reproducible).
- Seeding fix: `code/R/07_signed_permutation_null.R` previously reset the RNG inside
  the permutation loop (degenerate null, sd=0 if re-run); the seed now precedes the
  loop. The published signed-permutation numbers were produced by a correctly seeded
  run and are unchanged (`signed_permutation_null.json` verified non-degenerate:
  null mean 0.0157, sd 0.0545).
- Verification after integration: verify_consistency 23/23 PASS; three documents
  recompiled (MANUSCRIPT_DRAFT 21 pp / SI 23 pp / Cover_Letter 3 pp, 0 missing
  characters); figure checker 19/19 PASS (FigS4 re-rendered with panel D;
  FigS5 new).
