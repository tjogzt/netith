# Reviewer 1 Report

## Overall assessment

A disciplined, self-critical characterization study: the authors report their nulls, superseded analyses, the post hoc Laplacian choice, the clipped spectral mass, and the distinction between a within-cohort refit and a cross-cohort transfer. That reporting culture is a genuine contribution.

The central positive claim is nevertheless conditional in a way the abstract does not convey. The one surviving association (NetITH versus ln(IC50)) exists under a Laplacian normalization selected after observing that association, reverses under the alternative, and is reproduced at 55–60% of its magnitude by degree-preserving random graphs. The headline deliverable — the four-test protocol — is calibrated on two positive members, applies a transfer test that in two of three instances is a refit or construction change, and states pass rules for only two of four tests.

## Intended audience

Computational biologists and bioinformaticians working on network-state, spectral-entropy and regulon-activity descriptors; pharmacogenomic analysts using GDSC, PRISM and TCGA; and methodologists interested in negative results and reporting standards for derived scores.

## Strengths

- Candor: the post hoc Laplacian choice, the clipped-mass disclosure (ε up to 18.26%), the superseded pseudotime, DepMap and *JUN* analyses, and the refit-versus-transfer caveat in Fig. 3H are reported rather than buried.
- Control density well above norm: 1,000-rewire topology null, sign-flip null, amplitude-equalized construction, five purity estimates, depth proxy, 50 TF subsets, z-clip sensitivity and AUC readout.
- The sign-permutation and amplitude-equalized nulls are well designed; the rewired null on the equalized construction shows the authors know what a null should isolate.
- The PRISM three-factor attribution is a model for diagnosing a failed replication.
- Seeds (42, 49, 7), a tagged release, an independent R cross-implementation (ρ=0.999999) and per-figure source-data mapping are specified.

## Major Concerns

### R1-M1. Definition, normalization and scale.
**Location:** "A Regulatory-Network Entropy Score", Definition; SI-N18; SI-N7. **Blocking:** No.
Negative eigenvalues are clipped and the spectrum divided by the unclipped trace (ε up to 18.26%); the Methods concede "a clipped spectral entropy … rather than a von Neumann entropy in the strict density-matrix sense", but the title and abstract do not. The renormalized variant reorders samples (ρ=0.70) and drops median ρ from 0.232 to 0.157. Scale is unexamined: 5.05–6.73 bits (GDSC) versus 1.71–3.63 (TCGA) on near-identical graphs implies ≈52 versus ≈8 effective dimensions (2^5.70 versus 2^2.96). The irreducibility tests inherit this: with SD≈0.22 bits, "Maximum |Δ|=0.23" is ≈1.04 SD and the "|Δ|>0.5" threshold ≈2.25 SD, so a pass is near-guaranteed; "all effects <1%" is ≈0.23 SD; and "independent" of CNV entropy (ρ=0.088) is false for n>500.

### R1-M2. The primary construction was selected on the outcome.
**Location:** Definition, "The non-normalized Laplacian was chosen…"; SI-N18. **Blocking:** Yes.
The normalized Laplacian gives "median ρ = −0.127 with only 4/286 positive"; the chosen one gives +0.232 (286/286), and the text states the choice "was informed by the observed drug-association contrast, a researcher degree of freedom we disclose here". Disclosure does not make it a property of the descriptor rather than of descriptor-plus-choice. The rationale also misreports its evidence: "superior dynamic range (4–7 bits vs near-constant values)" versus SI-N18's "ranges 5.05–6.73 vs 3.80–7.44 bits", where the normalized form is wider, not near-constant; only CV differs (0.039 vs 0.019).

### R1-M3. Cohort-level standardisation and circular calibration.
**Location:** Definition; Results, "Quantile normalization harmonizes…"; SI-N4. **Blocking:** No (decisive for the cross-cohort claims).
Z-scores are cohort moments, so each sample's score depends on all others; TCGA NetITH is computed over 11,069 samples (including 737 normals), used within cancer type for survival, and GSE25066 is analysed on 306 of 508 profiled patients. Quantile normalization forces the marginals to coincide, so "KS p=1.0" and the 99.9% Wasserstein reduction are tautologies. The released n is not the cohort sum: 1,013+11,069=12,082, not "12,687 samples". PRISM/DepMap share 488/605 lines with GDSC, so "independent" replication is assay-independent only.

### R1-M4. The topology null is described two incompatible ways.
**Location:** "Construct Controls"; SI-N14(a); Discussion, Test 1. **Blocking:** No.
Two nulls are described: "preserving the weight distribution while breaking weight–gene associations" versus "identical expression z-scores and the identical formula"; only the second isolates topology. The protocol's "canonical" double-edge swap is not the directed model used for NetITH; "empirical p=0.002" and "empirical p=0.001" are both given for "the 1,000-rewire execution" without identifying the null; p=0.001 is the 1/1001 floor; and "p=5.7×10⁻⁴" cannot be a 50-draw empirical p (floor 1/51≈0.02). The null retains 55–60% of the association (0.127–0.140 versus 0.232) and averages 281/286 positive drugs.

### R1-M5. Inference treats correlated units as independent.
**Location:** "Construct Controls"; "Drug sensitivity (GDSC)"; SI-N3. **Blocking:** No.
"paired Wilcoxon p=1.3×10⁻³¹" treats 286 per-drug correlations that share cell lines and correlate at median |ρ|=0.43 as independent; the same applies to the 97-compound PRISM test and to "Wilcoxon p=1.2×10⁻⁴⁸" for ΔR². These p-values are invalid as stated, "all 286 compounds positive" is one common-factor result counted 286 times, and per-drug n is never reported.

### R1-M6. Test 4 is not a fixed-network transfer test in two of three applications.
**Location:** Discussion, Test 4; Fig. 3H legend. **Blocking:** Yes.
"GSE25066 pCR OR 1.27→0.86 when the network was held fixed" is false for that pair: 1.27 came from a 62-edge top-300-gene construction the Results call "not comparable to the fixed 239-gene network". The *JUN* comparison is two in-sample fits in populations of different size and variance, and the Fig. 3H legend states "Both quantities are within-cohort refits … not a cross-cohort transfer R²" — while the abstract says "*JUN*-only R² attenuates from 0.28 to 0.126". GDSC→PRISM holds the network fixed but changes the readout, which the authors' own attribution says explains the collapse.

### R1-M7. The protocol is not operational and its calibration is underpowered.
**Location:** Discussion, "A four-test reporting protocol" and "Census calibration"; SI-N21. **Blocking:** Yes.
Only Test 1 carries an explicit rule ("empirical p<0.05"); Test 3 requires "orthogonality" without a threshold, and Test 2 ("any increment quantified") and Test 4 ("judged on the recomputed association") have none — yet the abstract grades passes / partially satisfies / fails. The panel has two positives (2/2 gives a 95% lower bound near 0.16) and three random 20-gene negatives. The Test 2 discriminator "286/286 versus 270/286" lies inside the null band (mean 281/286; 8% of nulls reach 286/286).

### R1-M8. Confounding is tested on the wrong scale; single-cell inference is pseudoreplicated.
**Location:** "Construct Controls" (third control); SI-N14(c); SI-N3; "Single-Cell and Spatial Resolution". **Blocking:** No.
Purity is correlated across all TCGA samples pooled (n=8,396) while NetITH varies by cancer type; pooling attenuates within-cancer correlations, so "|ρ|≤0.093" does not establish orthogonality. The depth proxy is ρ=−0.114 pooled but "EL, ρ = −0.422". A four-gene proliferation metagene leaves the FDR count exactly unchanged (276/286 before and after), yet the Discussion calls the ln(IC50) association "substantially proliferation-confounded". In single cells, "p=2.07×10⁻⁹⁵" is 30,000 cells from one section and "p=2.65×10⁻⁴⁷" is cells within 19 patients; the d=0.57 tumour-versus-immune contrast is most exposed to detected-gene count, and compendium outcomes are harmonised across 7–9 studies with no study random effect.

### R1-M9. Causal-adjacent analyses and language.
**Location:** SI-N2; SI-N9; "Limited Reconstructability", "No single TF carries the drug association". **Blocking:** No.
The IV analysis reports "IV estimates on average 49% larger than OLS" on relevance alone while conceding "the exclusion restriction is unlikely to hold strictly"; that number has no causal interpretation. The orientation rule is not LiNGAM and has no null distribution, and the full algorithm "reversed the orientation of 9 of the 15 edges". The Results call expression-tertile stratification "perturbation effects", while SI-N7 says "stratification, not perturbation"; NER-3/4 then describe drugs that "benefit from NetITH reduction".

### R1-M10. Reproducibility and provenance gaps.
**Location:** Abstract, Availability; "Data Availability"; "Code Availability"; Definition. **Blocking:** No for the science, but the paper's own standard is not met.
No DOI exists: the abstract says "data on Zenodo (DOI in Data Provenance)", Data Availability says "will be deposited … at submission", and the SI says "Zenodo DOI placeholder"; code release is conditional. "Pre-specified" is contradicted by documented post hoc decisions (Laplacian, GSE25066 and single-cell constructions, DepMap relabelling). The 239-gene selection rule and list, "CNV/methylation entropy" definitions, per-cell z-scoring reference and per-drug n are absent.

## Minor Comments

- **R1-m1.** "Neither metric was independently prognostic … (TMB in BLCA, SKCM, KIRC only)" — the parenthetical contradicts the clause.
- **R1-m2.** The census MAD-800 FDR count is 277 in Results but 272 in Fig. 3G.
- **R1-m3.** Perturbation–drug coherence is ρ=−0.236 (285/286) in SI-N9 but −0.311 (283/286) in Fig. S10C; the screen reports 46, 57 and 60 TFs.
- **R1-m4.** NER-2 cites "LASSO … R²=0.739", nearest the random-forest R² (0.71); the LASSO is 0.05 in-sample, 0.04 out-of-fold (SI-N7).
- **R1-m5.** Compendium: "9 cancer types" in Data Sources but "7-cancer" in Results and SI-N11; 26, 33 and 32 cancer-type counts appear elsewhere.
- **R1-m6.** "TMB … ρ=0.026 … replicating the GDSC finding (ρ=−0.017)": opposite signs are not replication.
- **R1-m7.** With I²=60% only one model should be primary; Egger's p=0.898 across cancer types is not a publication-bias test.
- **R1-m8.** The abstract's 31,777 single cells counts all 6,834 GSE131907 cells, but only 900 entered any reported single-cell analysis.
- **R1-m9.** Production: two "Supplementary Figure 4" legends (one without a matching image), a "Former Supplementary Fig. 15" note inside the current Fig. 15 block, "[Name], [Affiliation], [Email]" placeholders, an HTML editorial comment at MS line 42, SI-N21 under "SI Discussion".
- **R1-m10.** DrugComb concordance (6/11 versus an 18.1% "global rate") lacks a CI; with 11 pairs the exact interval is roughly 0.23–0.83, so drop the "3.0-fold".
- **R1-m11.** DCA and nomogram C-indices use in-sample risk scores; only the nomogram has a .632 correction, so DCA differences (+0.153 in BRCA) are optimistic.
- **R1-m12.** Supplementary Table 27 is cited for equation (1) but contains construction variants; no numbered equation appears in the supplied text.

## Technical failings roll-up

- **Construction.** Laplacian chosen after seeing the outcome and reversing sign under the alternative; up to 18% unnormalised spectral mass; cohort-moment dependence and a sixfold difference in effective spectral dimension.
- **Null and inference.** Two incompatible descriptions of the rewiring null; permutation p at the 1/1001 floor offered as strong evidence; a 50-draw p below resolution; paired tests over 286 correlated drugs; I² used as a metric property after being called a coding artefact.
- **Transfer logic.** Refits (0.28→0.126) and a construction change (OR 1.27→0.86) scored as fixed-network transfer; an assay-readout change scored as system transfer.
- **Protocol.** Two positives, random negatives, no pass rules for two of four tests, and a discriminator inside the null band.
- **Confounding.** Purity pooled across cancer types; a depth correlation of −0.42 in one cancer called "no meaningful confounding"; a proliferation proxy whose adjustment changes nothing.
- **Reproducibility.** No DOI; conditional code release; missing gene list, per-drug n and covariate definitions.

## Five-axis assessment

- **Originality: 3/5.** Spectral entropy on a curated signed prior is a modest variant of existing scores; the negative-results characterization and the protocol are new, but the protocol is under-validated.
- **Scientific importance: 2/5.** Fails its own transfer test, adds ΔR²=0.0019, and is not prognostic; the protocol could matter if operational.
- **Interdisciplinary readership: 3/5.** Relevant to network biology, pharmacogenomics and methods readers; the single-cell and spatial extensions are not robust.
- **Technical soundness: 2/5.** Construction tuned on outcome, conflated transfer test, dependent-unit inference, conditional reproducibility.
- **Readability for nonspecialists: 3/5.** Clear prose and commendable negative framing, but five construction variants and layered "superseded" analyses obscure the line.

## Recommendation posture

Major revision, as an internal posture only and explicitly not an editorial decision. Salvageable: the reporting is honest and the controls are in place; what is missing is discipline in construction and inference. Four conditions would change it: (i) pre-specify one construction and report both normalizations as co-primary, removing construction-free language; (ii) redefine Test 4 as frozen-parameter application, separate readout robustness from system transfer, and drop the 1.27→0.86 pair; (iii) give every test an explicit pass rule and enlarge the positive calibration arm; (iv) re-run purity and depth within cancer type, replace dependent-unit tests with drug-level inference, add confidence intervals, and deposit code, DOI and the gene list.
