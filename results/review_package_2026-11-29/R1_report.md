# Reviewer 1 Report

## Overall assessment

This is an unusually candid manuscript: it characterizes NetITH rather than advocating it, reports negative and bounded results at full size, and proposes a four-test evaluation checklist with estimand/design/decision/status in Table 2. The SI is extensive, the limitations are honest, and the reproducibility infrastructure (public tagged repository, an independent R implementation agreeing to ρ=0.999999, seeds, checksums) is above average.

My concerns are technical. The central empirical anchor — the GDSC drug association — is computed under a construction selected by looking at that same association. Cross-system claims mix non-comparable constructions, call partly overlapping datasets "independent" replication, and the checklist's only calibration panel does not implement the test it is claimed to calibrate. Disclosure of some choices is to the authors' credit, but disclosure is not inferential correction. One concern is blocking: until construction selection is made transparent to inference, the manuscript cannot establish even its modest positive claim ("passes topology-null and confounding tests"). The manuscript needs major revision because several conclusions are not yet supported as reported, not because they are wrong.

## Intended audience

Method developers and computational biologists working on network/spectral descriptors; cancer systems-biology and pharmacogenomics groups; readers interested in evaluation standards for omics-derived scores. Clinicians will follow the framing but need the construction-variant table to reconcile numbers across systems.

## Strengths

1. **Honest boundary reporting.** PRISM null (0/1,482 FDR<0.05), AUC-readout collapse, DrugComb non-enrichment (p=0.75), GSE25066 null, failed coefficient transfer (ρ=−0.06) and the unreplicated single-cell result are all reported.
2. **Broad control suite.** Configuration-model and double-edge-swap nulls, sign permutation, activation-only construction (median ρ=0.170), two-Laplacian comparison, random TF subsets, z-clip sensitivity and purity/depth controls exceed most descriptor papers.
3. **Transparency** about post hoc choices and superseded analyses; SI-D2's limitation set is exemplary.
4. **Reproducibility.** Tagged code, independent R reimplementation, seeds, checksums and per-figure commands.
5. **Useful framing.** Table 2 is the right structure for an evaluation standard, and Tests 2–4 are correctly labelled diagnostics.

## Major Concerns

### R1-M1. The primary construction was selected on the same drug associations used as evidence, so the reported null p-values and directional uniformity are not selection-adjusted. **Blocking: Yes.**

The authors disclose that the "non-normalized form was adopted as the primary construction after observing that contrast — a researcher degree of freedom disclosed here" (MS, "A Regulatory-Network Entropy Score"); SI-N18 repeats "after observing the drug-association contrast." The z-clip sensitivity is monotone in a free parameter (median ρ 0.185 at ±2, 0.232 at ±3, 0.247 at ±4, 0.259 without clipping; SI-N14d), the rule for the 239 "present and variably expressed" genes is unstated, and the high-variance alternative gives ρ=−0.127 with 4/286 positive.

The headline statistics — median ρ=0.232, 276/286 FDR<0.05, and the 286/286 directional uniformity used in Test 2 — are therefore computed on a construction chosen because it produced the association. The rewiring/permutation nulls and BH FDR condition on that construction; no selection-adjusted null is reported, and the claim "curated signs … are required" rests on these conditional contrasts. The "well-defined" claim has a related gap: for the clipped signed Laplacian Tr(**L**) is the signed sum of edge weights, yet "trace<10⁻¹⁰ assigned NetITH=0" is reported without frequency or Tr(**L**) distribution, although ε>0 in 19.7% of GDSC samples (max 18.26%) and renormalizing reorders samples (ρ=0.70) and lowers median association to 0.157 (SI-N18). Question (i) is not yet established.

**Needed:** pre-specify the construction independently of outcome, or run selection-aware nulls that re-choose the construction in each draw; report Tr(**L**)/degenerate frequencies and the gene-inclusion rule; confirm on drugs or cell lines not used for construction choice.

### R1-M2. The single-cell "positive" result is not NetITH, and the pre-specification claim is internally contradicted. **Blocking: No.**

The outcome signal is credited to "the Shannon-entropy formulation NetITH_E alone, whereas von-Neumann-entropy variants … are null" (MS, "Single-Cell and Spatial Resolution"), while the Discussion states "single cells show better outcome with higher NetITH." SI-N11 defines NetITH_E as the Shannon entropy of the within-patient per-cell entropy distribution on a 266-gene network, near-orthogonal to the vN variants (ρ=−0.05); attributing the outcome association to NetITH is unsupported, and the sentence should be rewritten as a secondary dispersion statistic. The same paragraph also claims "one pre-specified test on the primary construction" while reporting that "five related constructions examined on the same comparison" give Bonferroni p=0.086. The statistics are incommensurate: d≈0.62 with 95% CI 0.37–0.87 implies SE≈0.13 and p≈10⁻⁶, not 0.017, and β≈−0.99 has no defined model or units. The seven-study pool uses curator-harmonized outcomes without study-level adjustment.

### R1-M3. Two "independent" replication/localisation cohorts are constituent datasets of the discovery compendium. **Blocking: No.**

SI-M4 lists Tirosh [32] and Jerby-Arnon [33] among the constituent studies of the CELLxGENE discovery compendium. SI-N11 then probes the result in "two independent cohorts," including GSE72056 (Tirosh), and calls GSE115978 (Jerby-Arnon) a "replication" cohort; both are subsets of the discovery compendium. The claim that "no independent cohort reproduced" the compendium observation (MS, "Single-Cell and Spatial Resolution"; SI-D2) is therefore partly circular, and the tumour-versus-immune localisation uses data inside the discovery set. Exclude constituents from replication and state the overlap.

### R1-M4. The checklist's calibration panel does not exercise Test 4 as defined, and the comparative census uses unequal null budgets. **Blocking: No (the checklist is framed as provisional, but its empirical support is not established).**

Test 4 is "fitted parameters or a fixed construction are applied to an independent system" (MS, "A four-test evaluation checklist (proposed)"; Table 2). The seven-member calibration (SI-N21) instead scores gene-mean signatures within GSE25066 against literature-expected directions; no parameters are fitted in one system and frozen for another, and both transfer-positive members are canonical breast-cancer biology (proliferation, ER) in one neoadjuvant breast cohort. "Sensitivity 1.0, specificity 1.0" (SI-N21; also the cover letter) therefore does not calibrate Test 4's discrimination — the SI's own exact-binomial lower bounds are 0.16 and 0.48. The six-descriptor census is also asymmetric: NetITH has 1,000 rewires (p=0.002) versus 50 for signaling entropy and differential network entropy (minimum p≈0.02; SI-N20), so "NetITH has the most consistent topology-null signal" is partly a design artefact. Test 3 is marked "Pass" although its rule is "no abs(ρ)>0.3" and the disclosed EL per-cancer depth correlation is −0.422; the status should be conditional.

### R1-M5. The principal confounder adjustment for the drug association is reported only as a directional count, and the headline FDR count is unadjusted. **Blocking: No.**

The abstract states "264/286 after lineage adjustment; 276 FDR<0.05," but the FDR is the raw analysis; SI-N3 reports only that "(ii) Lineage-adjusted partial correlations: 264/286 drugs remained ρ>0 after adjustment (raw: 286/286)," with no adjusted median ρ, CI or FDR. Lineage is the dominant confounder across 1,013 lines spanning ≥25 tissues, and sign retention is weak evidence. The 286 correlations are highly dependent (≈19 effective tests), so FDR should be framed at drug-class level. Fig. 2B's legend ("n=1,013 cell lines" for the underlying correlation) conflicts with SI-M4 ("per-drug correlations used all available cell lines (n reported per drug)"). An adjusted effect size and a hierarchical/mixed model are needed.

### R1-M6. The null-model suite has mislabelled estimands and one tautological control. **Blocking: No.**

The "amplitude-equalized" construction replaces |z| with rank(|z|)/n, described as "removing all cross-node amplitude information" (SI-N14e); ranks preserve cross-node ordering, so it is scale-free, not amplitude-free, and the two-thirds wiring attribution rests on a 100-draw null with empirical p=0.02 (0.158 vs 0.102±0.029). The expression-permutation control (SI-N14c) reports shuffled z-scores giving ρ≈0 versus published NetITH; this is close to tautological — permuting gene labels destroys the TF–target/gene matching that defines the score — and says nothing about the drug association. The "topology null" permutes signed weights onto rewired topologies (MS, "Construct Controls"), i.e., a joint topology-plus-sign-assignment null; Test 1's estimand should say so. The canonical design's null range (max 0.237) exceeds the observed 0.232, so the pass is one draw in 1,000 deep and "robustly" (SI-N20) is overstated. Symmetrizing A←A+Aᵀ additionally discards regulatory direction. The signed-permutation and activation-only analyses should be retained.

## Minor Comments

**R1-m1 (IMvigor outcome conflation).** MS, "Immunotherapy (IMvigor210)" pairs univariable OS HR=1.14 (p=0.036) with "null in multivariable analysis," but SI-M4's multivariable model is logistic on response, not OS; Table 1's "null after adjustment" refers to another outcome. Report adjusted OS or reword.

**R1-m2 (TCGA mislabelled "untreated course").** Table 1 labels the TCGA OS meta-analysis "Tumours, untreated course," yet SI-N6 classifies 4,472 patients as treated. Relabel.

**R1-m3 (pseudoreplication).** GSE72056 d=0.57 with p=2.7×10⁻⁴⁷ (1,257 vs 3,388 cells, 19 patients) and Xenium p=2.07×10⁻⁹⁵ treat cells as independent; Methods call such values descriptive, but the main text quotes them inferentially. Use patient-level/mixed-model tests or drop the p-values.

**R1-m4 (MAD taxonomy and directional-uniformity contradiction).** Fig. 3G says NetITH and "expression MAD (benchmark definition)" are "both 100% directional," while Results/SI-N20 present NetITH's differentiator as "286/286 versus 274–275/286" (focused-gene MAD 270/286); counts 264/272/277 appear for undefined MAD variants. Add a variant table and reconcile, since directional uniformity supports Test 2.

**R1-m5 (causal-language slippage).** SI-D2 says the ablation "demonstrates that causal TF-NetITH relationships can differ from observational associations," while SI-N7 correctly says it is "not a causal manipulation." The instrumental-variable result ("49% larger than OLS") carries an admitted exclusion-restriction violation and no estimand/CI, and LiNGAM reverses 9/15 orientations under full DirectLiNGAM. Align the language or remove the IV estimate.

**R1-m6 (availability gaps).** Data/Code Availability say matrices "will be deposited" and the repository "will additionally be archived"; the SI Code Ocean link is "to be provided"; the PRISM raw matrix was "not re-obtainable (… returns 403)"; "GDSC GR values are not public" is asserted without a queried release. Deposit archived inputs, fix the DOI before revision, and list seeds for every stochastic step.

**R1-m7 (irrelevant correlation-threshold sensitivity).** SI-M1 and the Online Methods describe |ρ| thresholds of 0/0.1/0.2/0.3 on the adjacency matrix, but the primary construction uses fixed CollecTRI signs and no correlation threshold. Clarify or remove.

**R1-m8 (leakage in a negative-control CV).** The top-1,000-gene Lasso "CV 0.21" appears to select the 1,000 variable genes on the full matrix before cross-validation; wrap selection inside folds or label it in-sample.

## Technical failings roll-up

- **Absent selection-aware inference:** outcome-chosen construction inflates p-values, FDR and 286/286 uniformity (R1-M1, blocking).
- **Construct proliferation/misattribution** across single-cell, spatial and bulk systems (R1-M2).
- **Replication non-independence** and unadjusted cross-study outcome pooling (R1-M3).
- **Checklist calibration** does not test Test 4, uses unequal null budgets, and has a rule/status contradiction in Test 3 (R1-M4, R1-m4).
- **No lineage-adjusted effect size or FDR** for the central association (R1-M5).
- **Null-model mislabelling** and one tautological permutation control (R1-M6).
- **Causal-language slippage** (R1-m5) and availability gaps (R1-m6).

## Five-axis assessment

- **Originality: 3/5.** Spectral entropy of regulatory graphs is established; the checklist is a useful consolidation, not a new method.
- **Scientific importance: 3/5.** Bounded negatives and a portable protocol have value, but no validated descriptor or validated acceptance standard is delivered.
- **Interdisciplinary readership: 3/5.** The framing and Table 2 travel well; construct proliferation and numeric density limit reuse.
- **Technical soundness: 2/5.** Extensive controls are undermined by outcome-dependent construction selection, non-independent replication and calibration overreach.
- **Readability for nonspecialists: 4/5.** Clear and candid; MAD/variant terminology is the main obstacle.

## Recommendation posture

Internal posture (not an editorial decision; no acceptance probability implied): major revision. The bounded, transparent framing is worth preserving and several conclusions may survive as conditional or exploratory. R1-M1 is blocking; R1-M2 to R1-M6 are tractable by re-analysis or rewriting. The revision should pre-specify the construction and rerun the primary analyses, or report selection-adjusted inference throughout; it should then correct the single-cell attribution/replication claims and restate the checklist as an untested proposal rather than a calibrated instrument.
