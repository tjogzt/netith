# Peer-Review Package — NetITH manuscript (target: Bioinformatics, OUP)

Date: 2026-11-27 · Internal simulated peer review, not an editorial decision

## 1. Review setup

### 1.1 Input scope (frozen, checksummed)
| File | Role | Words | SHA-256 prefix |
|---|---|---|---|
| `MS_snapshot.md` | Main text: title, abstract, Introduction, Results, Discussion, Online Methods, declarations, figure legends, references | ~11.4k | 0c234071 |
| `SI_snapshot.md` | Supplementary Information: SI-Methods, SI-Notes N1–N21, SI-Discussion D1–D3, figure legends S1–S15, table inventory | ~13k | 541f5790 |
| `CL_snapshot.md` | Cover letter (dated 2026-11-27) | ~740 | 742a26a7 |

Checksums for the snapshots and for each frozen reviewer report are in `INPUT_SHA256.txt` and `REPORTS_SHA256.txt`. Reviewer reports: `R1_report.md`, `R2_report.md`, `R3_report.md`.

### 1.2 Assessment boundary
- Content, argument, statistics as stated, and readability were assessed from the frozen Markdown snapshots. Analyses were **not** re-run, code was not executed, and figures were **not** visible: figures are assessed through their legends and through the separate geometric QA already documented for this project.
- External literature was not searched (no browser use by the reviewers); where novelty or priority depends on the broader literature, this is stated as an evaluation limit rather than a finding.
- Journal rules were taken from the OUP Bioinformatics author-guidelines pages as retrieved from Wayback snapshots dated 2025-08-12/2025-08-18 and 2025-04-16; the live pages were blocked by Cloudflare at review time. Limits not present in the retrieved snapshots (e.g., abstract word limit, reference style) are marked "not retrievable".
- The rendered figures (19 composites) passed the project's geometric verifier (8 pt minimum, 300 dpi, permitted widths); this does not substitute for a visual review of figure content.

### 1.3 Independence
The three reviewer reports were generated in three **isolated agent contexts** that could not see each other's output and were each frozen (checksummed) before synthesis. Mutual blindness is therefore expected by construction; Reviewer 3 could not see figures, and Reviewer 2 had no external literature. This package is the editor-side synthesis written after freezing.

### 1.4 Shared claim summary (what the manuscript claims)
1. NetITH — a clipped spectral entropy of a cohort-normalised, sample-specific Laplacian on a 239-node CollecTRI TF–target graph — is mathematically well defined and construct-valid (topology null, scalar baseline, confounding, orthogonality).
2. It has one context-dependent association (higher NetITH ↔ higher ln(IC50) in GDSC) that is readout-specific, does not replicate in PRISM, and matches a simple dispersion baseline in strength.
3. Clinical associations are context-dependent and largely inconclusive; determinants do not transfer under a fixed network.
4. The transferable contribution is a four-test reporting protocol, calibrated on a six-descriptor census and a seven-member gold-standard panel with sensitivity/specificity 1.0.
5. All analyses are pre-specified, seeds/versions are documented, and data/code are available.

### 1.5 Missing materials (affect the review)
Manuscript figures as images; the numbered equation (1) referenced in the text; code repository and reviewer archive; per-drug n and per-cell gene-detection matrices; the 239-gene list; the Zenodo DOI; the live journal pages. Statements below that depend on these are framed as such.

---

## 2. Reviewer 1 — technical soundness (full report: `R1_report.md`, 1,998 words)

**Overall assessment.** A disciplined, self-critical characterization study; the candour (post hoc construction choice, clipped mass, superseded analyses, refit-vs-transfer caveat) is a genuine contribution. The central association is nonetheless conditional in a way the abstract does not convey (construction selected after seeing the association, reversal under the alternative), and the four-test protocol is calibrated on two positives with pass rules for only two of four tests.

**Intended audience.** Computational biologists/bioinformaticians working on network-state, spectral-entropy and regulon descriptors; pharmacogenomic analysts using GDSC/PRISM/TCGA; methodologists interested in negative results and reporting standards.

**Strengths.** Reporting candour; control density (1,000-rewire null, sign-flip null, amplitude-equalised construction, five purity estimates, depth proxy, 50 TF subsets, z-clip and AUC sensitivity); well-designed null decompositions; exemplary PRISM three-factor attribution; seeds, tagged release, R cross-implementation (ρ=0.999999), per-figure source-data mapping.

**Major Concerns**
- **R1-M1 Definition, normalisation and scale** (non-blocking). Title/abstract say "von Neumann entropy" while Methods concede a clipped spectral entropy (ε up to 18.26%; renormalised variant reorders samples, ρ=0.70, and lowers median drug ρ 0.232→0.157); GDSC↔TCGA span implies ≈52 vs ≈8 effective dimensions, unexamined; irreducibility thresholds inherit the scale.
- **R1-M2 Construction selected on the outcome** (**Blocking**). Normalised Laplacian gives median ρ=−0.127, 4/286 positive; chosen form gives +0.232, 286/286; the choice is disclosed as outcome-informed, but SI-N18 calls it "not a tuning decision but a precondition". The stated rationale also contradicts SI-N18's own dynamic-range numbers (normalised range is wider).
- **R1-M3 Cohort standardisation and circular calibration.** Z-scores are cohort moments; quantile normalisation makes KS p=1.0 and the 99.9% Wasserstein reduction near-tautological; "12,687 samples" ≠ 1,013+11,069=12,082; PRISM/DepMap share lines with GDSC.
- **R1-M4 Topology-null ambiguity.** Two null designs and two p-values coexist (0.127/p=0.001 directed configuration model; 0.140/p=0.002 double-edge-swap; "50-rewire" z-based p=5.7×10⁻⁴ below the 1/51 resolution), with no guidance which is canonical.
- **R1-M5 Dependent-unit inference.** Paired Wilcoxon p=1.3×10⁻³¹ over 286 drugs correlated at median |ρ|=0.43; same issue for 97-compound PRISM test and ΔR² Wilcoxon; "all 286 positive" is one common-factor result counted 286 times; per-drug n absent.
- **R1-M6 Test 4 conflates three operations** (**Blocking**). GSE25066 OR 1.27→0.86 is a construction change the Results call "not comparable"; JUN 0.28→0.126 are two within-cohort refits (Fig. 3H legend says so); GDSC→PRISM is a readout change; none is a frozen-parameter transfer.
- **R1-M7 Protocol not operational; calibration underpowered** (**Blocking**). Only Test 1 has an explicit rule; Tests 2–4 have no pass thresholds; positives = 2; Test-2 discriminator (286/286 vs 270/286) lies inside the null band (mean 281/286; 8% of nulls reach 286/286); summed-test ROC AUC 0.4.
- **R1-M8 Confounding tested on the wrong scale; single-cell pseudoreplication.** Purity pooled across cancer types (n=8,396) while NetITH varies by type; depth proxy −0.114 pooled but −0.422 in EL; proliferation metagene leaves the FDR count unchanged yet the text calls the association "substantially proliferation-confounded"; p=2.07×10⁻⁹⁵ from 30,000 cells of one section.
- **R1-M9 Causal-adjacent language.** IV estimates reported on relevance alone despite conceded exclusion-restriction violation; the orientation rule is not LiNGAM and has no null; expression-tertile "perturbation" is called stratification in SI-N7.
- **R1-M10 Reproducibility and provenance.** No DOI (placeholder); code release conditional; "pre-specified" contradicted by documented post hoc decisions; 239-gene list, CNV/methylation definitions, per-cell z-reference and per-drug n missing.

**Minor comments (R1).** 12 items: TMB "neither metric prognostic" parenthetical self-contradiction; census MAD-800 277 vs Fig. 3G 272; perturbation–drug −0.236/285 vs −0.311/283; NER-2 "LASSO R²=0.739" vs 0.05/0.71; compendium 9 vs 7 cancer types; TMB opposite-sign "replication"; I²=60% vs primary model; Egger misuse; 31,777 cells vs 900 analysed; production defects (duplicate Fig. S4 legend, "Former Supplementary Fig. 15" note, placeholder author fields, editorial HTML comment citing S16); DrugComb 6/11 without CI; in-sample DCA/nomogram; Table 27 mis-cited for "equation (1)".

**Five-axis assessment (1–5).** Originality 3 · Scientific importance 2 · Interdisciplinary readership 3 · Technical soundness 2 · Readability for nonspecialists 3.

**Recommendation posture.** Major revision (internal). Salvageable via: pre-specify one construction and report both normalisations; redefine Test 4 as frozen-parameter application; give every test an explicit rule and enlarge the positive arm; re-run confounding within cancer type with dependent-unit-aware inference; deposit code/DOI/gene list.

---

## 3. Reviewer 2 — originality and scientific importance (full report: `R2_report.md`, 1,798 words)

**Overall assessment.** An unusually candid, technically extensive audit of one descriptor, but not the two-contribution Methods paper the cover letter claims: the descriptor is a documented assembly that loses to cheap scalar baselines, and the protocol is not operational. Read as a rigorous, honestly bounded characterization plus a proposed checklist; useful, smaller and differently shaped than the title and cover letter imply.

**Intended audience.** Network/systems biologists using spectral or entropy scores; cancer pharmacogenomics groups; methodologists evaluating network-derived biomarkers; narrower than "any network-state descriptor".

**Strengths.** Negative results at full size (PRISM 0/1,482, AUC collapse, DrugComb null, GSE25066 null all in the abstract/main text); unusually thorough construct-control suite (directed/double-edge-swap nulls, sign-permutation, amplitude-equalised, expression-permutation, z-clip, Laplacian-form sensitivity, five purity estimates); the census's central observation that in-system strength fails to discriminate while cross-system transfer does; pre-specification and multiplicity discipline; two-language cross-check and SHA-256 audit with documented self-corrections.

**Major Concerns**
- **R2-M1 Compositional novelty; head-to-head uses a substitute implementation.** All ingredients are cited; increments are signed weights and clipping; no property/invariance is derived. The closest-prior comparison uses a correlation-scaffold substitute for Teschendorff signaling entropy, so "NetITH 0.217 vs SR 0.158" does not benchmark the published score. (Evaluation limit: literature priority not verifiable from supplied material.)
- **R2-M2 Protocol not operational** (**Blocking**). Three of four tests lack decision rules; no ablation of the four-test set; summed tests give ROC AUC 0.4.
- **R2-M3 Calibration cannot support a class-level "reporting standard"** (**Blocking**). Two positives / five negatives in one cohort; exact-binomial 95% lower bounds ≈0.16 and ≈0.48, so "1.0/1.0" is consistent with a much weaker test; the seven "gold-standard" members are mean-z gene signatures, not network-state descriptors; one pharmacogenomic/breast-pCR arena.
- **R2-M4 Selection on outcomes, and the protocol is blind to it.** Laplacian form chosen on the drug association (−0.127/4-of-286 vs +0.232/286-of-286); later "retained as the interpretable, purity-robust member rather than the strongest correlator" switches criterion after losing; the protocol has no construction-level test.
- **R2-M5 Sign-channel decomposition is internally contradictory.** "Sign carries most of the signal" vs "signed direction contributes ≈25%"; between random-sign (0.006) and unsigned |w| (0.174) topology and |w| are unchanged, so the 0.168 step is coherent signing, not "topology/expression"; SI-N14e says channels are not additive while the text gives additive percentages. This needs recomputation, not rewording — and signedness is the descriptor's one novel element.

**Minor comments (R2).** Abstract's baseline claim names neither comparator nor notes that census MAD (0.381) and Shannon (0.357) exceed NetITH (0.232); "partially satisfies Test 2" is unfalsifiable without a threshold; "von Neumann entropy" vs clipped entropy; cell counts (31,777 vs 6,834 vs 900/24,943); NER adds scope without validated output; availability conditional, no DOI.

**Five-axis assessment.** Originality 2 · Scientific importance 3 · Interdisciplinary readership 3 · Technical soundness 3 · Readability for nonspecialists 2.

**Recommendation posture.** Major revision gated on R2-M2/M3: operationalise the protocol (decision rules, ablation, construction-sensitivity test) and recalibrate on a class-appropriate panel, or demote "reporting standard" to "proposed checklist, preliminarily calibrated"; the negative characterisation itself is publishable.

---

## 4. Reviewer 3 — interdisciplinary readership and readability (full report: `R3_report.md`, 1,599 words)

**Overall assessment.** Candid, but not yet working as a descriptor *characterization* for the journal's broad readership: the problems are definitional and navigational, not honesty. NetITH is never operationalised; the opening claim of a "discriminating" score contradicts the Fig. 1C legend (p=0.41); the reusable protocol has no decision rules in the main text and its Test-4 examples contradict its definition; one name covers divergent statistics. Only M1 blocks.

**Intended audience.** Bioinformatics readers across computational biology, biostatistics, engineering and genomics; the text assumes graph-spectral theory, LiNGAM and the CollecTRI/decoupleR ecosystem without calibrating.

**Strengths.** Candour; the boundary table (Table 2) is the clearest entry point; the SI is self-contained; protocol self-testing and disclosure practices are strong.

**Major Concerns**
- **R3-M1 Defined mathematically, never operationally** (**Blocking**). No sentence translates high/low NetITH into TF–target engagement; "effective dimensionality" undefined; the >2-bit GDSC↔TCGA shift is treated only as a calibration nuisance.
- **R3-M2 Opening claim contradicts the Fig. 1C legend.** "Tumour-versus-normal positive control … establishing that the score is computable, discriminating, and topology-sensitive" versus "median 2.95 vs 2.96; p=0.41 … does not separate the two sample types".
- **R3-M3 Four-test protocol not reusable as written.** Tests 2–3 criteria missing from main text (thresholds only in SI-N21); two competing Test-1 nulls with resolutions 1/51 vs 1/1001; Test-4 examples are a readout change (AUC) and a construction change (OR 1.27→0.86), not independent-system transfers; multiplicity unit unspecified (276 vs ≈19); "gate" vs "criterion" language inconsistent.
- **R3-M4 "NetITH" denotes several statistics; headline counts aggregate them.** Five constructions (NetITH_bulk/coexpr/cell/E, Phospho) plus an unlisted NetITH_239; spatial "spot-level NetITH" is the co-expression variant; the single-cell positive result is carried by NetITH_E alone (near-orthogonal to vN variants, ρ=−0.05); the abstract's 31,777 cells aggregate two datasets and ≥2 statistics; node counts 239/224/235/213 make "fixed network" mean fixed definition only.

**Minor comments (R3).** Unglossed jargon; two unexplained cell counts in one clause; terminology drift (scores/descriptor); abstract imprecision (11,069 "tumour and matched-normal"; "fails" vs "informational test"); legend gaps (Fig. 3G says five comparators but reports two; Fig. 2B "one cell line per point" for a bar panel; error-bar conventions differ between main legends and SI); SI/navigation defects (one image carries two legends; stale comment citing nonexistent S16; Table 27 outside inventory; Table 28 duplicates Table 21; "(Table 2)" without Table 1; SI-D2 "three limitations" vs main "Four"); broken pointers (NER "SI-N10; Supplementary Fig. 10" — NER is Fig. 4A; H/log₂n pointer; equation (1) absent); MAD baselines unlabelled (277 vs 272 vs 264/261); cover letter omits that sensitivity/specificity 1.0 rests on a two-member positive arm and lists 4 main figures alongside an uncaptioned table.

**Five-axis assessment.** Originality moderate · Scientific importance modest–moderate · Interdisciplinary readership weak · Technical soundness appears careful · Nonspecialist readability weak.

**Recommendation posture.** Major revision before assessment by the general readership; every concern is repairable in text, but M1, M3 and M4 are load-bearing and M2 is a claim–data contradiction to correct.


---

## 5. Cross-review synthesis

### 5.1 Consensus strengths (raised independently by ≥2 reviewers)
- **Candour about negative results** (R1, R2, R3): PRISM null, AUC collapse, DrugComb null, GSE25066 null and the disclosed post hoc Laplacian choice are all visible rather than buried.
- **Unusually dense construct controls and null models** (R1, R2): the amplitude-equalised construction and the sign-permutation null are singled out as well designed.
- **Reproducibility infrastructure and self-correction discipline** (R1, R2): seeds, tagged release, two-language cross-check (ρ=0.999999), SHA-256 audit, documented superseded values.
- **A self-contained, navigable SI** (R1, R3) and an honest boundary table (R3; R2 alludes to the census's discriminating observation).

### 5.2 Consensus blocking concerns (≥2 independent reports, each independently blocking or load-bearing)
- **S-B1 The four-test protocol is not operational and its calibration cannot support a class-level standard** (R1-M7; R2-M2, R2-M3; R3-M3 — three independent reports). Only Test 1 has a decision rule; calibration has two positives in one cohort built from mean-z gene signatures rather than network-state descriptors; "sensitivity and specificity 1.0" has wide exact-binomial lower bounds; the summed-test ROC AUC is 0.4. This is the load-bearing claim of the paper and the cover letter.
- **S-B2 Construction was selected on the outcome, and the protocol cannot detect construction flexibility** (R1-M2 blocking; R2-M4; R3-M1/M4 related). The normalised Laplacian yields ρ=−0.127 with 4/286 positive, the chosen form +0.232 with 286/286; the choice is disclosed as outcome-informed while SI-N18 calls it "not a tuning decision but a precondition".
- **S-B3 Test 4 conflation: refits, construction changes and readout changes are scored as fixed-network transfer** (R1-M6 blocking; R3-M3; R2 notes the superseded-value range). The GSE25066 OR pair is explicitly "not comparable"; the JUN pair is two in-sample refits; AUC is a readout change.
- **S-B4 The descriptor is never operationalised and one name spans several statistics** (R3-M1 blocking; R2-m3; R1-M1). The abstract/title say von Neumann entropy; Methods call it a clipped spectral entropy; five (plus NetITH_239) constructions are used; the >2-bit cohort shift is unexplained.

### 5.3 Other consensus major concerns
- **S-M5 Sign-channel decomposition is internally inconsistent** (R2-M5; R1-M4/R1-M2 partially overlapping). The 0.168 step between random-sign and unsigned |w| cannot be "topology/expression structure"; SI-N14e says channels are non-additive while the text uses additive percentages. This must be recomputed, not reworded.
- **S-M6 Topology-null ambiguity** (R1-M4; R3-M3b): two designs (directed configuration model; double-edge swap) and two p-values (0.001; 0.002) with different resolutions; the "50-rewire" z-based p=5.7×10⁻⁴ is below any empirical resolution.
- **S-M7 Inference over dependent units** (R1-M5; R3-M3d related): paired tests over 286 correlated drugs, single-cell pseudoreplication, multiplicity unit unstated.
- **S-M8 Reproducibility gaps** (R1-M10; R2-m6): no DOI, conditional code release, missing gene list/per-drug n/covariate definitions.
- **S-M9 Claim–data contradictions in the opening and in figure legends** (R3-M2; R2-m1/m2; R1-m2; R3-m8): "positive control/discriminating" vs Fig. 1C p=0.41; "partially satisfies" without a threshold; MAD-800 277 vs 272; 4-TF model R² labelling; perturbation–drug −0.236/285 vs −0.311/283.

### 5.4 Where reviewer emphases differ
- R1 is the harshest on technical soundness (2/5) and on construction/inference discipline; R2 anchors the same complaints in originality and importance (originality 2/5) and is the only reviewer to demand that the "reporting standard" language be removed or recalibrated; R3 accepts technical care ("appears careful") but rates readability and interdisciplinary accessibility lowest.
- R2 would accept salvage via demotion of the protocol claim (checklist, preliminarily calibrated) even without a new large calibration; R1 and R3 require operational rules plus recalibration/operationalisation before the deliverable works. The practical route is to do both: demote the claim now and increase calibration later.
- R3's blocking item (operationalisation) is a subset of R1/R2's protocol concern; none of the three blocking items requires new experiments, only re-analysis/re-writing and deposit.

### 5.5 Forensic consistency findings (independent editorial pass; not fed back to reviewers)

Each item below was re-checked against the frozen snapshots. "Confirmed" means the quoted statements coexist in the supplied text; "partial" means the reviewers' inference outruns the text; "unverified" means source data or images would be needed.

**A. Confirmed claim–data or internal contradictions**
1. **A1** "Tumour-versus-normal positive control … establishing … discriminating" vs "median 2.95 vs 2.96; p=0.41 … does not separate the two sample types" (Results Definition vs Fig. 1C legend). *Confirmed.*
2. **A2** Laplacian-choice rationale: "superior dynamic range (4–7 bits vs near-constant values)" and "normalized … near-constant" vs SI-N18 "higher cross-sample discriminative power (CV 0.039 vs 0.019; ranges 5.05–6.73 vs 3.80–7.44 bits)". The two statements describe the same objects oppositely. *Confirmed.*
3. **A3** "chosen … informed by the observed drug-association contrast, a researcher degree of freedom we disclose" vs SI-N18 "not a tuning decision but a precondition for the reported associations". *Confirmed.*
4. **A4** Sign decomposition label: "topology/expression structure ≈72% (0.168/0.232)" while the 0.168 step is between random signs (0.006) and unsigned |w| (0.174), a sign-coherence manipulation; SI-N14e adds "channels are not additive (the entropy mixes them nonlinearly)". *Confirmed (label/arithmetic framing).*
5. **A5** Test 4 examples: "GSE25066 pCR OR 1.27→0.86 when the network was held fixed" while Results call that pair "not comparable"; "GDSC→TCGA JUN-only R² 0.28→0.126 under the fixed network" while the Fig. 3H legend states both are within-cohort refits. *Confirmed.*
6. **A6** Null-model ambiguity: Results "directed configuration-model null … mean 0.127 … empirical p=0.001"; protocol "canonical … undirected double-edge swap … mean 0.140 … empirical p=0.002"; "original 50-rewire … z=3.45, p=5.7×10⁻⁴" (z-based p presented beside empirical p's without labelling). *Confirmed (ambiguity; the "two incompatible descriptions" subtype of R1-M4 is only partially supported — both phrases co-occur describing one construction).*
7. **A7** "calibrated values for 12,687 samples" vs 1,013 GDSC + 11,069 TCGA = 12,082; no composition or provenance for the extra 605. *Confirmed unexplained.*
8. **A8** Perturbation–drug coherence: SI-N9 "285/286 negative, mean ρ=−0.236" vs Fig. S10C legend "mean ρ=−0.311; 283/286 drugs negative". *Confirmed (two values for one statistic).*
9. **A9** Census MAD-800: "MAD-800: 277 FDR calls" (Results) vs "expression MAD (census, 800-gene)=272/286" (Fig. 3G legend). *Confirmed.*
10. **A10** NER-2 "LASSO coefficients from the GDSC 4-TF model (… R²=0.739)" vs SI-N7 "in-sample Lasso R²=0.05, random-forest 0.71; nested-CV OOF 0.041". *Confirmed (value or label wrong/unexplained).*
11. **A11** Compendium cancer types: Data Sources "9 cancer types" (including iCCA, HCC) vs Results/SI-N11 "7-cancer compendium" listing seven. *Confirmed.*
12. **A12** "TMB … ρ=0.026, replicating the GDSC finding (ρ=−0.017)" — opposite signs are not replication. *Confirmed (wording).*
13. **A13** "Neither metric was independently prognostic … (TMB in BLCA, SKCM, KIRC only)" (parenthetical names cancers where TMB was prognostic). *Confirmed.*
14. **A14** Limitation count: main text "Four limitations merit emphasis" vs SI-D2 "the main text lists the three limitations". *Confirmed.*
15. **A15** Full-set median ρ: 0.232 (Results and SI-N14) vs "0.235 for the full set" (SI-M1; Fig. S3A dashed line "full-set median ρ=0.235"). *Confirmed.*
16. **A16** Equation (1) is cited twice but no numbered equation exists in the Markdown snapshot or in either LaTeX build (no `equation` environment). *Confirmed production defect.*
17. **A17** Stale citations: an HTML editorial comment in the manuscript lists "S16", which does not exist (figures are S1–S15); a "Former Supplementary Fig. 15" note sits inside the current Fig. S15 block; the SI header contains "[Name], [Affiliation], [Email]" placeholders; the S4 image is followed by cross-cohort text (SI-N11 material) before its own legend. *Confirmed production defects.*
18. **A18** The Abstract's "31,777 single cells" aggregates GSE131907 (6,834 after QC; 900 used in the pseudotime analysis) and the compendium (24,943); the abstract's "11,069 tumour and matched-normal samples" includes ~630 metastases/other per the Data Provenance section. *Confirmed presentation issues.*
19. **A19** GDSC data are labelled "Gene expression (RNA-seq, …)" but the deposited/used matrix is derived from Affymetrix CEL files (ArrayExpress P-MTAB-44941 per `cell_annot.csv`; `rna_expr.csv` columns are `*.cel`). *Confirmed provenance label error (editorial audit; not raised by any reviewer).*
20. **A20** "Table 2" is referenced and exists as an uncaptioned boundary table; there is no Table 1. *Confirmed.*
21. **A21** No DOI: abstract says "data on Zenodo (DOI in Data Provenance)"; Data Availability says "will be deposited … at submission"; the SI says "Zenodo DOI placeholder"; the Code Availability mentions a Zenodo DOI that does not exist and a conditional private archive. *Confirmed.*

**B. Partially supported or outrunning the text**
- R1-M4's "two incompatible descriptions of one null": the two quoted clauses actually describe the same construction; what is ambiguous is the coexistence of two *designs* and p-resolutions (A6).
- R1-M8's "purity pooled" and "proliferation confounded" are sound methodological criticisms but their magnitude requires re-analysis; the manuscript discloses the EL depth correlation (−0.422), which weakens the blanket "no meaningful confounding" sentence.
- R3-m6's "Table 28 duplicates Table 21" cannot be confirmed: Table 21 does not appear in the SI inventory of the snapshot; the duplication claim should be re-checked against the SI Table inventory and the `tables/` directory before acting.
- Reviewer-2's exact-binomial bounds and Reviewer-1's "2/5" style judgements are reviewer estimates, not manuscript facts.

**C. Not verifiable from the supplied material**
- Whether signed, sample-weighted Laplacian entropies of regulatory graphs are already published (R2-M1); whether the 239-gene list or per-drug n are in the repository; whether figure content shows the claimed patterns (figures not visible to reviewers); whether "12,687" is defensible with a documented composition; whether the reported p-values remain invalid after drug-level modeling (requires re-analysis).

### 5.6 Journal compliance pass (retrieved OUP Bioinformatics guidelines)

The retrieved archived guidelines (2025-08-12/18 instructions and author-guidelines; 2025-04-16 general instructions) state, among others: a **format-free initial submission** is permitted; **Original Papers are limited to ~7 journal pages, about 5,000 words excluding figures**, and manuscripts exceeding the limit by more than 20% "may be returned without review"; article categories are Original Paper, Application Note (~2,600 words), Review, Letters, Conference Papers; papers using **machine learning must contain a dedicated subsection** describing training-data composition, cross-validation sets and an independent test set, and must report performance on the independent test set; a **data-availability statement** and **Force-11-style data citations with accession/DOI in the reference list** are required; **software must be archived at a stable repository (e.g., Zenodo) with the URL in the availability section of the abstract**; **AI/LLM use must be disclosed in the cover letter and in Methods or Acknowledgements**; ORCID is required for the submitting author; Supporting Information must be supplied as a single file.

| ID | Requirement | Status in package | Note |
|---|---|---|---|
| C1 | Original-Paper length ≈5,000 words excl. figures; >20% over may be desk-rejected | **FAIL** | Measured main text: Introduction 270 + Results 3,603 + Discussion 2,200 + Online Methods 2,995 = **9,068 words** (abstract 204; legends 820; references 58). Even excluding Methods, 6,073 words ≈ **+21%**; including Methods ≈ **+81%** |
| C2 | Valid article category | **FAIL** | Cover letter declares "Submission type: Methods", not a category of this journal; the manuscript should be submitted as an Original Paper (or repositioned) |
| C3 | Dedicated ML subsection (training data, CV, independent test set, independent-test performance) | **FAIL** | Methods describe LASSO/RF/nested CV in-line, but there is no dedicated subsection and no independent test set for the ML-derived claims |
| C4 | Data availability statement | PASS | Present in Declarations |
| C5 | Data citations in reference list with accession/DOI ([dataset]) | **FAIL** | 0/58 references carry an accession or DOI; datasets are described in Data Sources/Data Provenance only |
| C6 | Software archived at a stable repository with URL in abstract availability | **FAIL** | GitHub URL present; code Zenodo DOI promised but absent; data DOI is a placeholder |
| C7 | AI/LLM disclosure in cover letter + Methods/Acknowledgements; acceptable uses | PASS | Cover letter has "Generative AI" paragraph; Acknowledgements have a disclosing sentence (language editing, code drafting, consistency checking), matching the policy's acceptable-use list |
| C8 | ORCID for submitting author | PASS | Corresponding-author ORCID on title page |
| C9 | Supporting Information as a single final-form file | PASS | Single SI file (Markdown/PDF) with embedded figures |
| C10 | Format-free initial submission acceptable | PASS (initial) | Formatting (reference style, line numbers) can follow acceptance; the journal-style build already carries line numbers |
| C11 | Abstract structure | PASS in style | Motivation / Results / Availability and implementation / Contact / Supplementary information — matches the journal's structured-abstract convention; **length limit not retrievable** (204 words; historical archived guidance recommends 150, so verify in the submission system) |
| C12 | Cover letter accurate about display items | **FAIL (minor)** | Says "Main: 4 figures" while the main text includes an uncaptioned boundary table (no Table 1) |

### 5.7 Minor revision checklist (aggregated, deduplicated)
**Text/claims.** Fix Fig. 1 "positive control/discriminating"; fix Laplacian-rationale contradiction (A2/A3); relabel the sign decomposition or recompute it; state the multiplicity unit; name the scalar-baseline comparator in the abstract; define all construction labels at first use and add a construction/readout summary table; correct MAD-800 (277 vs 272), perturbation–drug (−0.236/285 vs −0.311/283), 4-TF R² (0.739 vs 0.05/0.71), compendium cancer count (9 vs 7), full-set median ρ (0.232 vs 0.235), TMB "replication" sign, "neither metric prognostic" parenthetical, limitation count (four vs three), "12,687" composition (or correct the number), 31,777-cell framing, and the RNA-seq vs microarray label for GDSC.
**Protocol.** Add a table with estimand, null/design, statistic, threshold, multiplicity unit, gate vs diagnostic; give Tests 2–4 explicit thresholds; mark AUC/GSE25066 items as sensitivity analyses; align "canonical" null across Results, SI-N14 and SI-N20.
**Production.** Remove the HTML editorial comment; remove/relabel the "Former Supplementary Fig. 15" note; fix duplicate/offset Fig. S4 image–legend pairing; add Table 1 or renumber; give Table 2 a caption; fix Table 27/equation (1) citation (or add the numbered equation); fix the "Former Supplementary Fig. 15"/S16 pointers; fill SI author placeholders; verify Table 28 vs Table 21 duplication; fix the NER pointer (Fig. 4A); align SI-D2 limitation count; check Table 27 in/out of inventory.
**Availability.** Deposit data and code, insert DOIs, remove placeholder text; make release unconditional at acceptance; deposit the 239-gene list, per-drug n, CNV/methylation entropy definitions and per-cell z-reference.
**Analysis/reporting.** Recompute the sign decomposition; consider drug-level inference (mixed model or effective-n) for the Wilcoxon claims; add per-drug n; report CIs for the DrugComb 6/11 concordance; move DCA/nomogram optimism caveats next to the numbers.

### 5.8 Significance readout
The manuscript's **negative characterization** is its most credible and most transferable contribution and is publishable after repair. The **descriptor itself** is a modest variant that loses to cheap scalar baselines on association strength and fails its own transfer test. The **reported standard** is currently a hypothesis, not a validated deliverable: it is conceptually useful, and the census's observation that in-system strength fails to discriminate while cross-system transfer does is novel and worth reporting, but its calibration (two positives, one cohort, gene-signature proxies) cannot support a class-level "reporting standard" claim.

### 5.9 Most important issues (priority order)
1. **Reconcile/recompute the sign-channel decomposition** (S-M5/A4): the headline 25%/72%/3% decomposition is mislabelled, and the descriptor's only novel element is signedness — this is the one issue where a re-analysis, not a rewrite, is required.
2. **Make the protocol honest and operational** (S-B1): demote "reporting standard" to "proposed, preliminarily calibrated checklist" unless decision rules, an ablation and a class-appropriate calibration are added; state exactly which of the four tests has a gate.
3. **Fix the construction-selection logic** (S-B2): report both normalisations as co-primary, or pre-specify one and remove outcome-tuned language; never describe SI-N18's "precondition" and the Results' "informed by the observed contrast" simultaneously.
4. **Repair Test 4** (S-B3): rename/redesign as frozen-parameter application; move refits, readout changes and construction changes to sensitivity analyses.
5. **Resolve the claim–data contradictions** (A1, A5, A8–A15, A17): the paper's credibility rests on being exactly right about its own numbers.
6. **Compliance before submission** (C1–C6, C12): length is the gating item.

---

## 6. Risk / unsupported claims

- **"Pre-specified"** is not supported for the Laplacian form, the GSE25066 and single-cell constructions, or the DepMap relabelling; the manuscript documents the post hoc decisions, and the protocol has no construction-level test. *Risk: reviewer/editor perceives post hoc construction as pre-specified.*
- **"Reporting standard" / "sensitivity and specificity 1.0"** is not supported as a class-level claim: two positives, five gene-signature negatives, one cohort, no intervals. *Risk: the central deliverable claim is judged unsupported and the paper's positioning collapses.*
- **"Test 4, fixed-network transfer"** is not what the examples do: one is a construction change the paper itself calls not comparable, one is a refit pair, one is a readout change. *Risk: transfer failure conclusion is conflated and may not survive scrutiny.*
- **"Signals carry most of the association" / "25%" decomposition** cannot both be attributed as written; the additive percentages conflict with SI-N14e's non-additivity statement. *Risk: headline control analysis is arithmetically mislabelled.*
- **"11,069 tumour and matched-normal samples"** and **"31,777 single cells"** overstate the homogeneity of the analysed material (metastases/other samples; 900 cells in the pseudotime analysis). *Risk: reviewer attacks the abstract's precision.*
- **"GDSC RNA-seq"** is unsupported by the deposited matrix, which is Affymetrix microarray-derived. *Risk: data-provenance error if NOT corrected; easy to fix.*
- **"Independent replication"** (PRISM/DepMap share 488/605 GDSC lines; quantile normalisation forces marginals to match) is assay-independent at best. *Risk: overstatement of independence.*
- **"Neither metric was independently prognostic"** is contradicted by its own parenthetical (TMB prognostic in three cancers). *Risk: careless reading error.*
- **Novelty priority over the closest prior descriptor** cannot be established from the supplied material and the head-to-head uses a substitute scaffold; the cover letter's claim of a descriptor-class contribution needs editorial care.

---

## 7. Package inventory
- `REVIEW_PACKAGE.md` (this file)
- `R1_report.md`, `R2_report.md`, `R3_report.md` (frozen, checksummed in `REPORTS_SHA256.txt`)
- `MS_snapshot.md`, `SI_snapshot.md`, `CL_snapshot.md` (frozen inputs; `INPUT_SHA256.txt`)
- `oup_guidelines_raw.html` / `oup_via_jina.txt` (retrieval attempts); guideline facts are quoted in §5.6 with snapshot dates
- `REPORTS_SHA256.txt`, `INPUT_SHA256.txt`
