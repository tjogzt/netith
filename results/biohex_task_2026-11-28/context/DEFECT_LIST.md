# Pre-trim defect list (from the simulated peer-review forensic audit, 2026-11-27)

Each item was confirmed against the pre-trim manuscript and is expected to be FIXED in the current version. The auditors should verify each in the current MS/SI and flag any that remain or were reintroduced.

| ID | Defect (pre-trim) | Expected fix location |
|---|---|---|
| A1 | Results Definition said Fig. 1 established a "tumour-versus-normal positive control ... discriminating", while the Fig. 1C legend reports p=0.41 and "does not separate the two sample types" | current Results text now calls it a sample-type sensitivity check; Fig. 1C legend unchanged |
| A2 | Laplacian rationale: "superior dynamic range (4-7 bits vs near-constant)" contradicted SI-N18's laplacian_comparison.json (CV 0.039 vs 0.019; ranges 5.05-6.73 vs 3.80-7.44 bits) | current Definition paragraph rewritten; both normalizations co-primary |
| A3 | "choice was informed by observed contrast" vs SI-N18 "not a tuning decision but a precondition" | SI-N18 sentence rewritten; Definition discloses the post-hoc choice |
| A4 | Sign decomposition labelled "topology/expression structure 72%" although the 0.168 step is a sign-coherence manipulation; SI-N14e says channels are not additive | current Results and SI-N14e and Fig. S4 legend relabelled as nested constructions with non-additivity caveat |
| A5 | Test 4 used GSE25066 OR 1.27->0.86 (a construction change the Results call "not comparable") and JUN 0.28->0.126 (within-cohort refits) as transfer results | Test 4 redefined as external-system transfer; those two moved to sensitivity/definition-consistency analyses; frozen 4-TF coefficient transfer rho=-0.06 is the Test-4 example |
| A6 | Two null designs and p-values (0.127/p=0.001; 0.140/p=0.002; 50-rewire z-based p=5.7e-4) presented without resolution guidance | Test 1 now names the canonical design and reports all three with the normal-approximation caveat |
| A7 | "calibrated values for 12,687 samples" vs 1,013+11,069=12,082 | corrected to 12,082 with composition |
| A8 | Perturbation-drug coherence: SI-N9 said 285/286, mean -0.236 vs Fig. S10C -0.311, 283/286 | corrected to 283/286, mean -0.311 in SI-N9 and main text (98.9%) |
| A9 | Census MAD-800 277 FDR vs Fig. 3G legend 272/286 | Fig. 3G legend now says benchmark definition=272; Results clarifies census 800-gene MAD=277 |
| A10 | NER-2 "4-TF LASSO R2=0.739" vs SI-N7 LASSO 0.05 / RF 0.71 / nested-CV 0.04 | corrected in both places to 0.05 / 0.71 / 0.04 |
| A11 | Compendium "9 cancer types" (Data Sources) vs "7-cancer compendium" (Results/SI-N11) | Data Sources now states 9 types in the collection, 7 with outcome annotation (24,943 cells, 113 patients) |
| A12 | "TMB rho=0.026, replicating the GDSC finding (rho=-0.017)" - opposite signs called replication | rewritten as both effectively null |
| A13 | "Neither metric was independently prognostic ... (TMB in BLCA, SKCM, KIRC only)" self-contradictory | parenthetical rewritten as "TMB retained independent prognostic value only in ..." |
| A14 | Main "Four limitations" vs SI-D2 "three limitations" | SI-D2 now says four and lists the fourth |
| A15 | Full-set median rho 0.232 vs 0.235 (SI-M1 / Fig. S3A) | labelled as subset-pipeline recomputation (0.235) vs primary analysis (0.232) |
| A16 | Equation (1) cited but no numbered equation | explicit Equation 1 added to Online Methods; citation updated |
| A17 | Stale production defects: HTML editorial comment citing S16 (figures are S1-S15); "Former Supplementary Fig. 15" note; SI author placeholders "[Name], [Affiliation], [Email]"; S4 image followed by cross-cohort text before its legend | comment and note removed; placeholders filled with authors/affiliations/ORCID; cross-cohort text moved into SI-N11 |
| A18 | Abstract "31,777 single cells" aggregated 6,834 + 24,943; "11,069 tumour and matched-normal" included ~630 metastases/other | abstract now says "31,777 single cells from two single-cell collections" and "11,069 TCGA samples (9,702 tumours, 737 matched normals)" |
| A19 | GDSC data labelled "RNA-seq" in Data Sources although the deposited matrix is Affymetrix CEL (microarray) | corrected to "Affymetrix microarray, GDSC2 CEL files" |
| A20 | "Table 2" boundary matrix without Table 1 | boundary matrix is now Table 1; the four-test rules table is Table 2 |
| A21 | No DOI; code "archived with a DOI via Zenodo" claim; data DOI placeholder | availability statements rewritten honestly (GitHub tag + reviewer archive; Zenodo DOI to be inserted at formatting stage); dataset list with accessions added |

One partial item from the audit that should NOT be "fixed" (do not flag as defect): "reporting standard" appears once in the Cover Letter only as an explicit negation ("not a validated reporting standard"), which is the intended demoted positioning.
