# R1 — Methodology / Biostatistics Report

**Manuscript:** *NetITH: transcription-factor network entropy with lineage-, readout- and panel-dependent drug associations and a provisional four-test audit list* (Patterns, Research article)
**Reviewer seat:** R1, methodology/biostatistics (high-dimensional pharmacogenomics, multiple testing, survival, causal/mediation inference)
**Date:** 2026-12-29
**Artifacts read:** MANUSCRIPT_DRAFT.pdf (26 pp), Supplementary_Information.pdf (61 pp), FigureReviewAtlas.pdf; plus source `results/meta_analysis/continuous/{summary.json,per_cancer.csv,subgroup_per_sd.json}`, `results/gdsc/gdsc_drug_netith_correlations.csv`, `code/R/21_tcga_continuous_meta.R`, `results/submission/REPRODUCIBILITY_REPORT.md`.
**Scope note:** I did not evaluate journal fit or literature coverage. All quantitative statements below were re-derived where the archive allowed it; where I could not re-derive, I say so.

---

## 1. Recommendation

**Major Revision.**

The manuscript is, on its own terms, the most carefully bounded pharmacogenomic negative result I have reviewed: the outcome-chosen construction is disclosed in the abstract, the sensitivity family is pre-specified and reported, the null models are run, and the failed audit-list pilot calibration (sensitivity 0.5, ROC 0.4) is printed rather than buried. Nothing here reads as p-hacking dressed as a discovery.

The revision is required because the *primary inferential specification* of the clinical arm is not stable across the submitted artifacts, the selection-adjusted inference covers only one of at least four post hoc selection axes, and one positive clinical result rests on a feature set drawn from the same cohort used to test it. These are fixable by rewriting and by adding two or three analyses, not by new data. See §7 for what would change the decision.

There is one **CRITICAL** item (C1): the manuscript and its SI make mutually exclusive statements about which survival analysis is primary, and the SI asserts a main-text primary result that does not exist in the main text and contradicts it in sign and heterogeneity.

---

## 2. Summary of design and analysis

A single sample-level descriptor (NetITH = von Neumann/spectral entropy of a 239-gene, CollecTRI-derived signed Laplacian, edge weights w·|z_TF|·|z_target| with within-cohort z-scores clipped at ±3) is characterised, not validated, across four evidence streams:

1. **Pharmacogenomics (GDSC2).** Per-drug Spearman ρ of NetITH vs ln(IC50) over 286 drugs in 1,013 cell lines (per-drug n = 191–911, median 840); BH-FDR; lineage partial correlation on cancer-type dummies; degree-preserving and signed-permutation nulls; scalar (MAD) baseline; a six-candidate construction-selection menu resolved by 200 repeated 50/50 splits with a label-permutation null.
2. **Clinical.** TCGA pan-cancer OS: per-cancer unpenalised Cox with per-SD within-cancer scaling, k = 20 cancers (≥50 events), 7,822 patients / 2,742 events, REML + Hartung–Knapp; GSE25066 and GSE20194 neoadjuvant pCR (fixed network, logistic per SD); IMvigor210 response/OS.
3. **Cross-platform replication.** CTRPv2 (ln IC50, AAC, GR_AOC) and PRISM (carried-over scores and CCLE-expression re-estimation); CCLE NP24.
4. **Construct/reconstructability.** DepMap CRISPR dependency, expression-stratification perturbation, JUN edge-contribution R², 4-TF/top-1,000 LASSO with nested CV, GRN ablation, single-cell and spatial descriptive extensions, and a provisional four-test audit list calibrated on an 11-member control panel.

The analysis is correctly framed as association, not prediction or causation; mediation is labelled cross-sectional/observational.

---

## 3. Strengths (methodological)

- **Construction provenance is stated as a first-class limitation**, not hidden: the primary construction (non-normalised Laplacian, z-clip ±3) is declared outcome-chosen in the Summary (p. 1–2), Definition (p. 3), Table 3 (p. 18–19) and Table 4 (p. 19–20). This is rare and should be preserved through revision.
- **The split-sample selection analysis (SI-N28) is the right design** for the question it answers, with a permutation null passed through an identical choose-then-evaluate procedure; held-out selected 0.258 vs primary 0.231, optimism −0.004.
- **Null models are appropriate and honestly reported.** Degree-preserving rewiring (mean ρ 0.127, SD 0.031), signed permutation (0.006), nested sign constructions, amplitude-equalised (0.158 vs rewired 0.102). Critically, the authors report that **null networks themselves average 281/286 positive and reach 286/286 in 8% of 1,000 draws** (p. 5), which correctly degrades the directional-consistency statistic.
- **The survival analysis is no longer presented as a biomarker claim.** Unpenalised Cox, REML+HK, prediction interval, PH checks, leave-one-out range, and an explicit note that ridge-penalised I²=0 is not evidence of homogeneity (p. 6–7) are all present.
- **FDR bookkeeping is correct.** I re-derived BH from the archived `p_spearman` column: 276/286 at q<0.05, zero mismatches against the stored `fdr`. Median ρ = 0.2317, 286/286 positive, per-drug n median 840 — all confirmed from `results/gdsc/gdsc_drug_netith_correlations.csv`.
- **Lineage attenuation is reported rather than buried**: median partial ρ = 0.052, 5/286 (p. 8), and the Discussion's three-condition transferability criterion (§"Criteria for a transferable association") explicitly returns "none met".
- **Multiplicity is acknowledged where it bites**: single-cell construction-specific signal gets Bonferroni p = 0.086; IMvigor210 OS p = 0.036 is explicitly unflagged as multiplicity-controlled.
- **Reproducibility infrastructure is above the field norm**: Python/R implementations agree to ρ = 0.999999, seeds given, environment.yml, checksum manifest, Zenodo snapshot, per-figure source data.

---

## 4. Issues

### CRITICAL

**C1. The primary survival estimand is not stable across the submission, and the SI states a non-existent "main text primary".**
- *Location.* SI-N22, SI p. 29 ("The primary 26-cancer tertile meta-analysis of the main text (RE HR=0.827, I2=60.0%) is unchanged"); cf. main text p. 6 (HR = 1.029 [0.987–1.072], I² = 0.0%), Table 1 p. 15 ("fixed per-unit RE HR = 1.16, p = 0.22 (29 types)"), Fig. 2a p. 7; `code/R/21_tcga_continuous_meta.R`, header: "Created: 2026-11-30 … Primary-analysis candidate".
- *Evidence.* Four archived specifications of the same clinical arm give four different answers: (i) 26-cancer tertile, penalised: **RE HR 0.827 [0.651–1.051], I² = 60%** (also recorded as "Verified reproducible" in `results/submission/REPRODUCIBILITY_REPORT.md`); (ii) 29-cancer per-unit: 1.158 [0.917–1.462], I² = 26%; (iii) 20-cancer per-SD: 1.029 [0.987–1.072], I² = 0%; (iv) 20-cancer tertile: 1.055 [0.960–1.159]. (i) crosses from protective to hazard, and from substantial heterogeneity to none — a qualitative, not a rounding, difference. The per-SD script was created on 2026-11-30 as a "Primary-analysis candidate" (i.e. after the per-unit/tertile results existed), and no statement in the paper discloses that the "primary" specification was chosen at that point. SI p. 9 further reports PH violations in "2 of 20 (BLCA, BRCA)" while the archive (`summary.json`, `per_cancer.csv`) gives 1 (GBM, p = 0.035), and SI p. 29 reports the per-SD subgroup moderator test as F(4,15) = 2.93, p = 0.056 with hematologic HR 0.74, whereas `subgroup_per_sd.json` and the main text (p. 6) give F = 1.68, p = 0.207, hematologic 0.81.
- *Why it matters.* A reader cannot determine which analysis generated Table 1's survival row, the abstract's "pooled null", or the I² = 0% homogeneity claim. If the 26-cancer tertile result were the pre-specified primary, the paper's statement "no consistent survival direction … (pooled null)" would be a post hoc reframing of an *unstable, materially protective-leaning* estimate (p = 0.121, HR 0.83), not a null. This is a correctness-of-reporting failure independent of statistical validity.
- *Proposed fix.* (a) Add one table listing **every** archived TCGA meta-analysis with its n, k, coding, estimator, HR, CI, p, I², and date created, labelled by timing relative to the per-unit result. (b) State plainly in Limitations that the per-SD specification was constructed after the per-unit and tertile analyses and that this is a fourth, outcome-visible design choice, not a pre-specification. (c) Correct the three stale SI numbers (26-cancer "main text primary"; PH 2/20 with the wrong cancers; subgroup F = 2.93 / p = 0.056 / hematologic 0.74). (d) Report the 26-cancer result in the main text, not only in SI.

### MAJOR

**M1. Selection-adjusted inference covers 1 of at least 4 selection axes, and the disclosed selection rule is inconsistent with the construction actually adopted.**
- *Location.* SI-N28 (SI p. 34); Definition p. 3; Table 4 p. 19; Limitations p. 16 (gene-set percentile).
- *Evidence.* SI-N28 states: "no split selected the primary ±3 construction … the selection procedure chose the unclipped signed construction in 99% of splits"; full-data medians are unclipped 0.259, ±4 0.247, **±3 0.232**, unsigned 0.174, normalised −0.124. If the rule was "adopt the construction after inspecting the drug association", the adopted construction should have been the unclipped or ±4 variant, not ±3. The stated decision rule therefore cannot be the rule that was followed, and the true criterion is undocumented. Separately, the three other axes the paper elsewhere acknowledges as post hoc — gene set (focused set at the 96th percentile of 500 size-matched CollecTRI sub-networks, median 0.131, empirical p = 0.042; p. 16), readout (ln IC50 vs AUC: 0.232 vs 0.022; p. 8), and panel — are all excluded from the "selection-adjusted p = 0.002". Because a random size-matched sub-network gives a median ρ of 0.131 (about 57% of the headline 0.232), the gene-set axis is not a minor one.
- *Why it matters.* The abstract's "survives split-sample selection across z-clip, sign-handling and normalization variants (selection-adjusted p = 0.002)" is literally true but reads as a global robustness certificate for the drug association. It is a certificate for one narrow axis; on the largest remaining axis the focused set sits at the 96th percentile of a null that nearly halves the effect.
- *Fix.* Either (i) extend the split-sample procedure to a combined menu (z-clip × normalisation × sub-network draws) and report the selection-adjusted p for the combined family, or (ii) remove "selection-adjusted p = 0.002" from the Summary and state in one sentence which axes it does and does not cover, and reconcile Table 4's decision rule with the SI-N28 ranking (or explain why ±3 was adopted over a higher-ρ candidate).

**M2. Circularity of the only positive clinical finding: the feature set was selected on the same compendium used to test the outcome association.**
- *Location.* Experimental procedures p. 22 ("it was selected on the compendium later used for the patient-level NetITH_E comparison"); Results p. 11 (d = 0.62, p = 0.017; bootstrap CI 0.37–0.87); SI-M1 (SI p. 2–3: 7,977 cells, 105 patients of the same 113-patient compendium; 2,000 HVGs; 239 genes).
- *Evidence.* The 239-gene focused set is defined by the 2,000 most variable genes of a stratified subsample of the same multi-cancer single-cell compendium, then the 113-patient NetITH_E outcome contrast (d = 0.62, p = 0.017) is run on all 24,943 cells of that compendium. Variance-based selection is not label-based, so the bias is not classical selection on the outcome, but the genes are thereby tuned to the *variance structure of the outcome cohort*, and the patient-level score is a function of those genes.
- *Why it matters.* This is the only nominally significant clinical result in the paper and is presented (p. 11, Discussion p. 13) as a "nominal, construction-specific separation … reported as an effect-size observation". Disclosed in one clause, the direction of the resulting bias is not discussed and no correction is attempted. With 113 patients and a Bonferroni p of 0.086 across five constructions already, any inflation matters.
- *Fix.* Recompute the focused set on an independent reference (e.g. leave-one-cancer-out or a non-overlapping single-cell dataset) and rerun the NetITH_E contrast; or pool the two single-cell compendia with the gene set built on one and the outcome tested on the other. Report both, and add one sentence stating the expected direction of the inflation (upward).

**M3. "Not reducible to a single gene or small panel" is tested only against expression features; against activity features a single TF reaches R² = 0.28 and all-TF activity 0.52.**
- *Location.* Results p. 9 ("no model reached faithful reconstruction (r > 0.95)"; JUN activity 0.27; all-TF activity linear 0.52); p. 9–10 (JUN-only R² = 0.28, Pearson r = −0.53); Fig. 3E, 3H; SI-N7 (SI p. ~14).
- *Evidence.* The negative models (4-TF LASSO 0.05 in-sample / 0.041 nested CV; JUN expression R² = 0.037) use **expression** predictors. The positive models (JUN "activity" 0.27–0.28; all-TF activity 0.52) use features computed from the same edge-weight matrix A = w·|z(TF)|·|z(target)| as NetITH itself, so they are algebraically components/linear combinations of the same quantity and their R² is partly mechanical. The paper draws a "network context, not abundance" conclusion (p. 9) from this asymmetry without noting the null model's circularity.
- *Why it matters.* The headline construct claim — "no single gene or small panel reconstructs it" (Summary; Highlights; Results p. 9) — is only established against expression. A reader could equally conclude from the same numbers that ~52% of NetITH is recoverable from a linear combination of TF activities on the same prior, and 28% from one TF, which supports the authors' *other* statement (p. 9) that the distinctive contribution is the boundary characterization, not irreducibility. The claim should be scoped to "expression-based reconstruction".
- *Fix.* Rename the claim to "no single gene or small expression panel reconstructs it faithfully", and state explicitly that the JUN/all-TF activity R² values are within-construction decompositions, not independent predictors (with the trivial-extreme example: a model using all TF activities plus an intercept must approach the exact sum). Report the out-of-fold, not in-sample, version of the all-TF activity R².

**M4. "Directional uniformity" (286/286) is used as a differentiator although the authors' own null reaches 286/286 in 8% of draws.**
- *Location.* Construct Controls p. 5 ("The null networks themselves average 281/286 (98.3%) directionally positive and 8% reach 286/286"); Discussion p. 13 ("its differentiator was directional uniformity and construct-level tests"); Table 2 Test 2 ("higher directional consistency (286/286 vs 270/286)"); Fig. 2b caption ("All drug-level correlations are positive (100% directional consistency)").
- *Evidence.* If 8% of degree-preserving rewirings also give 286/286, the one-sided empirical p for directional uniformity is ≈0.08 — not significant, and it is the same statistic being used as evidence of a distinguishing property. Against MAD the contrast is 286 vs 270 out of 286 correlated drugs (median |ρ| between drugs 0.43; ~19 effective tests), i.e. a difference of 16 counts on a statistic with no independent sampling unit.
- *Why it matters.* Test 2 is declared "diagnostic (no validated gate)" but the Discussion and Table 2 nevertheless use directional uniformity to claim a differentiator. That is the one place where the calibration slips.
- *Fix.* Drop "directional uniformity" from the differentiator list, or report its null-referenced p (≈0.08) alongside it. If it is retained, treat it as a null-referenced statistic with the same rewiring distribution, not as a standalone quality of the descriptor.

**M5. Statistical significance of the drug association is not the inferential problem; the absence of CIs for the headline effect sizes is.**
- *Location.* Summary p. 1–2 (median ρ = 0.23; 0.19); p. 3 (median ρ = +0.232); p. 8 (median partial ρ = 0.052, IQR 0.030–0.080); p. 16 (ΔR² = 0.0019, median 0.0011).
- *Evidence.* No confidence interval is attached to any headline association estimate. Per-drug ρ has n ≈ 840 (95% CI ≈ ±0.065 around 0.23), but the drugs are strongly inter-correlated (median |ρ| = 0.43, ≈19 effective tests), so the *across-drug median* carries far more uncertainty than a naïve bootstrap over 286 drugs would suggest. The same applies to median partial ρ = 0.052 and to ΔR² = 0.0019.
- *Why it matters.* The paper's central epistemic move is "the association is real but small and lineage-driven". "Small" is a claim about an estimate, and the reader is given no interval — only a p-value and an FDR count. With 19 effective tests, "276/286 at FDR<0.05" is closer to one repeated finding than 276 findings, and the 286/286 sign count is not 286 independent confirmations (the authors say so for the null, but the FDR count is still presented per-drug).
- *Fix.* Report a clustered/effective-n-aware 95% CI for the median ρ (e.g. Fisher-z with a bootstrap resampling cell lines, or a mixed-model estimate of the mean per-drug correlation), for median partial ρ, and for ΔR². State that the FDR count is a drug-class-level statement, not 276 independent discoveries.

**M6. The "proliferation does not account for the association" sentence contradicts the GR_AOC result and the Discussion.**
- *Location.* Results p. 8 ("Proliferation rate does not account for the association: measured doubling time (399 lines) is uncorrelated with NetITH (ρ = 0.045, p = 0.37), and partialling it out leaves the ln(IC50) association unchanged (median ρ 0.185→0.181)"); vs p. 8 ("GR_AOC … median ρ = +0.063 … attenuated") and Discussion p. 13 ("consistent with the ln(IC50) readout itself carrying a proliferation component").
- *Evidence.* The growth-rate-corrected readout — the field's canonical remedy for this confounder (Hafner 2016, their ref. 20) — reduces median ρ from 0.194 to 0.063 (CTRPv2) and halves the effective signal; the doubling-time analysis that "rules out" proliferation uses 399/1,013 lines (39% coverage), on which ρ = 0.045 has a 95% CI of roughly ±0.098, so it cannot exclude the ~0.06-level correlation that a GR-corrected readout implies.
- *Why it matters.* These are two mutually exclusive readings of the strongest known confounder in this literature, both stated in the same paper. The Highlights ("attenuated by growth-rate correction") are correct; the Results sentence is not.
- *Fix.* Replace with "measured doubling time is not associated with NetITH in the 399 lines with annotation (ρ = 0.045, 95% CI −0.05 to 0.14), which cannot exclude a small proliferation component; the GR_AOC readout, which does correct for it, attenuates the association to ρ = 0.063." Then reconcile the Discussion.

**M7. Test 4's null is reported as a failed transfer with no equivalence margin, and the whole transfer verdict rests on one 306-patient cohort.**
- *Location.* Results p. 9 (OR = 0.855, p = 0.29; "~80% power to detect OR ≥ 1.5"); Table 1 p. 15; Table 2 Test 4; p. 16 ("Test 4 … no transfer (diagnostic)"); audit-list calibration SI-N21.
- *Evidence.* The discovery effect is ΔR² = 0.0019 for ln(IC50) beyond lineage and expression; an OR per SD of the size implied by that effect is ~1.03–1.05, which GSE25066 (n = 306, 18.6% pCR) is powerless to detect (they state power only for OR ≥ 1.5). The same GSE25066 is also the sole external system used for the descriptor census and for the 11-member audit-list pilot (sensitivity 0.5, ROC AUC 0.4; the original 7-member panel gave 1.0/1.0).
- *Why it matters.* "No transfer" is asserted from a non-significant test that is underpowered for anything like the observed effect, on one cohort, with a paired second neoadjuvant cohort (GSE20194) used only for NetITH. This is a null-by-absence-of-power, which the paper partly concedes for the pCR comparison but not for the audit-list verdict "NetITH … fails the external-system transfer test".
- *Fix.* Frame Test 4's NetITH result as "not detectable at n = 306 (upper 95% CI on the OR excludes ≥1.4 but not a 1.05 effect)" rather than "failed", or define a minimum clinically/biologically relevant effect and state that the test is powered only for that. Add GSE20194 to the Test 4 verdict explicitly, and note that the audit-list calibration currently rests on 4 positives in one cohort (exact-binomial 95% lower bound on sensitivity 0.10 — their number).

### MINOR

**m1. Edge/TF-count arithmetic is not reconcilable across SI sections.** SI p. 2 records "239 genes, 62 TFs and 415 in-set edges"; SI p. 3 records "64 TF-role and 175 target-role genes; 658 edges within the focused set, 613 after restriction to genes expressed in GDSC" (64+175 = 239; 62+175 = 237). Main text p. 9–10 uses 235/239 genes, 641 edges in TCGA. 415 vs 658 vs 613 cannot all describe "the fixed 239-gene CollecTRI set" under one counting convention. Fix: one sentence giving directed-edge count (415), after symmetrisation, and after expression filtering, with the number that is the same in every dataset.

**m2. n = 11,069 TCGA "samples" includes 630 non-primary/non-normal samples and 9 duplicated ".1" rows; all descriptive p-values treat them as independent.** Fig. 1B caption and p. 3–5. This is acceptable for distribution plots and correctly handled in the survival arm (one tumour per patient, 10,058 eligible), but the 0/170 COSMIC and TMB ρ = 0.026 statements inherit non-independent samples. Fix: state the deduplicated n and restrict descriptive inference to unique primary tumours.

**m3. Single-study subgroup reported as a subgroup effect.** Results p. 6 lists "hematologic 0.81 [0.66–0.99]" alongside k = 5–7 subgroups without saying k = 1 (LAML). Fix: mark k = 1, or omit from the subgroup display; the moderator test across 5 subgroups with one containing a single study is uninformative.

**m4. Heterogeneity excluded by an exclusion rule.** The primary survival arm keeps cancers with ≥50 events (20 of 33 types; 7,822 of 10,058 eligible patients), a data-dependent inclusion rule. Fix: report the all-33 per-SD pooled estimate alongside.

**m5. "No independent test set was constructed" for the predictiveness claims (p. 23) is fine, but then the out-of-fold R² should be the only number quoted for top-1,000 LASSO in the Results** (p. 9 quotes 0.21 3-fold CV and Fig. 3E 0.34 in-sample); the main text currently mixes protocols across estimators. SI-N7 already explains this well — move that paragraph to the main text or simplify.

**m6. Inter-item consistency of readout denominators.** CTRPv2 denominators differ across sentences (497 vs 544 vs 537 drugs; 573 vs 360 lines). Fix: a one-line table of n lines and n drugs per readout/platform.

---

## 5. Statistical / reporting checklist

| Item | Status | Note |
|---|---|---|
| **Sample overlap** | **Partially adequate** | GDSC→CTRPv2/PRISM "carried-over" scores are disclosed as readout-robustness, not validation (p. 8, Table 4) — correct. Two unresolved: (a) focused gene set selected on the same single-cell compendium later used for the outcome contrast (M2); (b) 4-TF coefficients, Test 4, descriptor census and audit-list pilot all use GSE25066 as the sole external system (M7). |
| **Multiple testing** | **Adequate for drugs; incomplete elsewhere** | BH over 286 correctly applied (verified). ≈19 effective tests acknowledged. But the family of per-cancer, subgroup, six-descriptor, readout-panel and ablation p-values has no global control; only the single-cell (×5) and IMvigor210 OS cases are flagged. Acceptable given mostly null results, but the two positive-ish subgroups (hematologic k=1; IMvigor OS) need flags. |
| **Effect sizes and CIs** | **Incomplete** | Every headline ρ, ΔR² and partial ρ lacks a CI (M5). Per-drug CIs exist implicitly only via p. Directions and point estimates are otherwise consistently reported. |
| **Missing data** | **Adequate but selectively handled** | Restriction of predictor sets by expression coverage (GDSC 224/239, TCGA 235/239, GSE25066 213/239) is reported; doubling-time subset (399/1,013) and pCR-annotated subset (306/508) drive null claims without coverage-adjusted power except for GSE25066 (they state 80% for OR ≥ 1.5 — credited). |
| **Sensitivity / selection** | **Partly addressed** | Split-sample selection is the right tool but covers 6 variants, omits gene set, readout and panel (M1); the stated decision rule is inconsistent with the variant adopted (M1). |
| **Model assumptions** | **Mostly adequate** | PH tested per cancer and reported (GBM — but SI says BLCA/BRCA, C1). Lineage adjustment by partial correlation on dummies is appropriate for a between-group confounder; the authors correctly note residual within-lineage confounding cannot be excluded. Ridge-penalised Cox is used and correctly demoted to sensitivity. No competing-risks model despite LAML/SARC/UCEC; OS is fine but treatment non-uniformity is acknowledged rather than modelled. |
| **Survival** | **Unstable** | Four specifications, three answers (C1). "One tumour per patient, lowest sample-type code preferred" is cleanly implemented (`substr(sample,14,15)` verified). k=20, REML+HK, PI reported. I² = 0.014% printed as 0.0% (correct at that precision). |
| **Mediation** | **Correctly framed, weakly identified** | SI-N3/N9 label Sobel and per-TF mediation "single-mediator, cross-sectional, observational"; the proliferation CI excludes zero for 274/286 drugs. Fine as descriptive decomposition; should not be read causally and is not. |
| **Reproducibility** | **Strong infrastructure, stale bookkeeping** | Frozen code+data, seeds, dual implementations, checksum manifest. But `REPRODUCIBILITY_REPORT.md` still certifies results (TCGA NetITH median 2.96; survival HR 0.827, I² 60%) that contradict the submitted text, and the SI retains multiple pre-revision numbers (C1, m1). The v5.9 archive would not regenerate the submitted headline tables. |

---

## 6. Claim-by-claim calibration

**Supported by the reported analysis**
- GDSC drug association is positive for essentially all 286 drugs, median ρ ≈ 0.23, 276/286 BH-significant (independently re-derived).
- That association is largely between-lineage (median partial ρ 0.052, 5/286) — supported, with the caveat that the "lineage" covariate is cancer type, and residual confounding is conceded.
- NetITH does **not** beat a same-gene dispersion baseline in raw strength (0.232 vs 0.274) — supported, and honestly stated in the abstract.
- The association is readout- and panel-dependent (AUC 0.022; PRISM 0.002/0.007 at 0/2 of 1,448) — supported; the differing CTRPv2 vs GDSC-AUC behaviour is correctly left unresolved.
- TCGA pooled OS shows no detectable association (HR 1.029 [0.987–1.072]) — supported *for the 20-cancer per-SD specification*, with the caveat of C1.
- Neoadjuvant fixed-network pCR is null in two cohorts (0.86 and 1.07; pooled 0.96) — supported.
- Single-cell/spatial analyses are descriptive and not independent — correctly stated in the text and figure legends.
- The four-test checklist is described as provisional and its pilot calibration is reported with its failures — supported.

**Overclaimed or overstated**
- "survives split-sample selection … (selection-adjusted p = 0.002)" in the Summary — scoped to 6 variants only (M1); the gene-set axis nearly halves the effect (0.131 median for size-matched sub-networks).
- "no single gene or small panel reconstructs it" / "network-level property not reduced to any single molecular determinant" — true only against **expression** features; a single TF-activity component is R² = 0.28 and all-TF activity 0.52 (M3).
- "its differentiator was directional uniformity" (Discussion) and Test 2's "higher directional consistency" — the authors' own null hits 286/286 in 8% of draws (M4).
- "Proliferation rate does not account for the association" (Results p. 8) — contradicted by GR_AOC 0.063 and by the Discussion (M6).
- "fails the external-system transfer test" (p. 16) — the test is powered only for large effects (M7).
- "7/20 protective" and "hematologic 0.81 [0.66–0.99]" — a single-study subgroup is displayed as a subgroup estimate (m3); "7/20" is a sign count on 20 correlated cancer types, not an inference.

**Not testable / not evaluable from the current artifact**
- Whether the audit list has *general* validity: one pilot, 4 positives, one cohort, sensitivity 0.5, specificity 1.0, summed-score ROC 0.4, exact-binomial lower bound 0.10. Cannot be evaluated as a "validated reporting standard" — the manuscript correctly says so, but the contribution claim then rests on a workflow whose discriminative performance the authors themselves show to be at/below chance.
- Whether the audit list's Test 1 (topology null) is discriminative at all: it passes for NetITH, and the null networks themselves reproduce 281/286 of the directional signal. The only statistic separating real from rewired topology is ρ strength (0.232 vs 0.127–0.140), i.e. Test 1 reduces to "is the association larger than in rewired graphs", which is nearly always true for any expression-weighted graph.
- Test 3's threshold |ρ| > 0.3 is asserted without derivation; "pass at pooled level with a stratum exception" (EL depth ρ = −0.422) means the descriptor fails its own rule at the stratum level, so "passes Test 3" is a judgement, not a rule outcome.
- Whether the two panels (CTRPv2, PRISM) should count as Test 4 (the authors exclude them by the cell-line-identity argument; that classification was made after seeing the results and drives the "fail" verdict).
- Any causal claim about the NER predictions or the mediation chains; the paper appropriately disclaims them.

**Predictable weakness of the headline framing.** For a paper whose contribution is a checklist, the checklist has 4 items of which 2 are explicitly "diagnostic (no validated gate)" and 1 passes only at the pooled level with an exception. In practice the checklist returns a verdict on 1 of 4 tests robustly (Test 1), which is the least stringent of the four. This is internal to the design and should be stated in the Abstract, not only in Table 2.

---

## 7. What would change my recommendation

**To Minor Revision** (I would move here if all of the following are done)
1. C1 fixed: one provenance table of all survival specifications with dates and timing labels; the 26-cancer 0.827/I²=60% result reported in the main text; the three stale SI numbers corrected (PH, subgroup F, "main text primary").
2. M1 fixed either by extending the split-sample selection to the gene-set and readout axes, or by removing the unqualified "selection-adjusted p = 0.002" from the Summary and stating the covered axes; plus a reconciliation of Table 4's decision rule with the SI-N28 ranking.
3. M3 and M4 fixed by scoping the reconstruction claim to expression and dropping or null-referencing the directional-uniformity differentiator.
4. M5: CIs for the three headline effect sizes (median ρ, median partial ρ, ΔR²).
5. M6: the Results/proliferation sentence rewritten.

**To Reject** (I would move here if)
- The provenance table shows that the 26-cancer 0.827 estimate was the pre-specified primary and the per-SD 1.029 was constructed afterwards, with the "pooled null" framing introduced only after seeing it; that would convert C1 from a reporting defect into a framing defect that goes to the paper's central empirical claim, and I could not recommend publication without the authors withdrawing the "pooled null" language and reporting the clinical arm as inconclusive-and-unstable.
- The gene-set circularity (M2) cannot be broken — i.e. if the focused set cannot be re-derived outside the outcome compendium and the d = 0.62 result therefore has to be withdrawn — the paper loses its only positive clinical observation. That would not by itself sink a negative-results paper, but it would require the single-cell section to be cut to a methods note.
- The audit list, after the two diagnostic tests are made explicit, turns out to reduce to Test 1 alone (M4/§6), in which case the "four-test audit list" as the stated primary contribution is not supported by the paper's own analysis and the contribution must be re-framed as a one-test-plus-three-diagnostics checklist — a decision for the editor, but it bears on novelty as much as on method.

I would not reject on the grounds that the drug association is lineage-driven or that the audit list is unvalidated: both are stated by the authors, and a transparently bounded negative result with a reproducible pipeline is worth publishing in this journal. The decision turns on whether the submitted artifact can be made internally consistent about its own primary analysis.
