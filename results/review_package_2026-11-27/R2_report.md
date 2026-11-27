# Reviewer 2 Report

## Overall assessment

This is an unusually candid, technically extensive audit of one network-state descriptor. The candour is real: the PRISM null, the AUC collapse, the DrugComb null and the fixed-network neoadjuvant null are in the abstract, not the appendix.

As the Methods paper the cover letter describes — "characterization of a network-state score and an evaluation protocol for the descriptor class are contributions in their own right" — it does not succeed, for two independent reasons. The descriptor is a documented assembly of published components, and the paper's own census shows cheap scalar baselines match or exceed it on every association metric reported. The protocol offered as the transferable contribution is not operational (three of four tests have no decision rule), and its calibration is seven gene-expression signatures on one cohort. I read the paper as a rigorous, honestly bounded characterization plus a proposed checklist: useful, but smaller and differently shaped than the title and cover letter imply.

My remit is originality and importance; I have not re-derived the statistics.

## Intended audience

Network and systems biologists using spectral or entropy scores on regulatory graphs; cancer pharmacogenomics groups working with GDSC, TCGA and DepMap; and methodologists evaluating network-derived biomarkers. The descriptor-specific content narrows the practical readership to cancer computational biology, narrower than the paper's framing ("any network-state descriptor") suggests.

## Strengths

1. **Negative results at full size, not buried.** The abstract states NetITH "is a characterized regulatory-graph score, not an intratumoural-heterogeneity biomarker"; PRISM (0/1,482 FDR<0.05), the ln(IC50) specificity, the DrugComb null and the GSE25066 null (OR=0.86) are all in the main text.
2. **An unusually thorough construct-control suite:** directed and double-edge-swap degree-preserving nulls, sign-permutation, amplitude-equalized, expression-permutation, z-clip and Laplacian-form sensitivity, five purity estimates (max |ρ|=0.093). The amplitude-equalized null (SI-N14e) is a genuinely nice isolation of the wiring channel.
3. **The census's central observation is useful:** in-system association strength does not discriminate descriptors (scalars 0.357–0.384 versus 0.232) whereas cross-system transfer does.
4. **Pre-specification and multiplicity discipline:** three pre-specified questions, an honest Bonferroni p=0.086, a power statement for the neoadjuvant null, labelled pseudoreplication, and a spatial block-permutation that correctly kills the Visium gradient.
5. **Reproducibility and self-correction:** two-language cross-check (ρ=0.999999), SHA-256 version audit, pinned environment; earlier erroneous values documented and corrected (SI-N17, SI-N11, SI-N15).

## Major Concerns

### R2-M1 — Descriptor novelty is compositional, and the head-to-head with the closest prior score uses a substitute implementation
**Pointer:** "a clipped spectral entropy (von Neumann entropy analogue) [13] of the non-normalized Laplacian [14] [15] of a CollecTRI-informed [12], sample-specific TF–target weighted graph" (§A Regulatory-Network Entropy Score). **Blocking:** No.

Every ingredient is cited to prior work; the increments are signed edge weights and spectrum clipping. No property or invariance is derived, so the "characterization" is the empirical behaviour of a documented assembly. That is legitimate, but originality must then be carried by the protocol.

The comparison that would establish added value over the closest prior descriptor does not use it. SI-M3 reports that a STRING PPI-scaffold signaling entropy "did not yield a usable gene universe" and substitutes "a correlation-derived adjacency matrix" over the 800 most variable GDSC genes. "NetITH's median ρ (0.217) exceeds SR's (0.158)" therefore contrasts two scores on a scaffold neither was designed for; 0.158 cannot be attributed to Teschendorff's published score (refs 4–8).

*Evaluation limit:* I cannot determine from the supplied material whether signed, sample-weighted Laplacian entropies of regulatory graphs are already published. That limits my assessment, not a finding against the paper.

### R2-M2 — The four-test protocol is not operational
**Pointer:** "each test with a pre-specified criterion" (§A four-test reporting protocol). **Blocking:** Yes.

Only Test 1 has a decision rule (empirical p<0.05). Test 2 requires an increment to be "quantified" with no threshold; Test 3 requires orthogonality with no stated cutoff (the parenthetical |ρ|≤0.093 implies one but does not define it); Test 4 requires transferability be "judged on the recomputed association" with no rule for judging. A standard must let an independent analyst reach the same verdict; three of four cannot produce one. No ablation shows four is the right number, that the tests are non-redundant (1/4 both concern topology; 2/3 both confounding), or what each adds. Summed tests gave ROC AUC 0.4 — which argues against the aggregation, not for the set.

### R2-M3 — The calibration cannot support a class-level "reporting standard"
**Pointer:** cover letter — "calibrated on a six-descriptor census and a seven-member gold-standard panel … sensitivity and specificity 1.0"; SI-N21 — "a first, seven-member pass with a two-member positive arm." **Blocking:** Yes.

(i) *Size*: two positives, five negatives, one cohort (GSE25066, n=306, single indication); exact binomial 95% lower bounds are ≈0.16 and ≈0.48, so "1.0/1.0" is consistent with a much weaker test; no intervals are given. (ii) *Construct mismatch*: the seven "gold-standard" members are mean-z gene signatures (proliferation, ER, melanocyte, hepatocyte, three random 20-gene sets), not network-state descriptors — the class the protocol claims to govern. Labels come from literature-established transfer, so a test that recovers them shows face validity, not discriminative power. (iii) *Arena*: one pharmacogenomic/breast-pCR setting; SI-N20 concedes other arenas and multi-indication transfer are untested. A class-level standard cannot rest on seven non-class-members in one cohort — as the SI itself concedes even where the cover letter does not.

### R2-M4 — Construction and retention criteria were chosen on outcomes, and the protocol is blind to that
**Pointer:** "This choice was informed by the observed drug-association contrast, a researcher degree of freedom we disclose here" (§A) versus "not a tuning decision but a precondition for the reported associations" (SI-N18). **Blocking:** No.

The non-normalized Laplacian gives median ρ=+0.232 (286/286 drugs positive); the normalized form gives −0.127 (4/286). Selecting the former because of the latter is selection on the outcome; disclosure is candid but does not neutralise it, and "precondition" inverts the logic. The pattern recurs: after losing the raw-strength comparison, NetITH is "retained as the interpretable, purity-robust member … rather than the strongest correlator" — a criterion switched after losing, with no competitor judged on interpretability. Critically, the protocol has no construction-level test: Test 1's null is computed within the chosen construction and cannot detect the flexibility that produced the headline association (Laplacian form, z-clip, signed/unsigned, node set, trace normalisation).

### R2-M5 — The sign-channel decomposition is internally contradictory
**Pointer:** "the sign of each curated interaction, not merely the topology, carries most of the association signal" versus "the signed direction contributes ≈25% of the association strength" (§Construct Controls; Fig. S4B). **Blocking:** No.

Between sign-null (random signs) 0.006 and unsigned |w| 0.174, topology and |w| are identical; only sign coherence changes. The 0.168 step therefore cannot be "topology/expression structure" — it is the contribution of coherent signing. Read correctly, they give random signs ≈3%, coherent sign assignment ≈75%, curated direction ≈25% on top: consistent with "carries most", inconsistent with the "≈25%" reading of the same paragraph. Separately, SI-N14e says "channels are not additive (the entropy mixes them nonlinearly)" while the main text and Fig. S4B present an additive decomposition. Since signedness is the one element absent from the cited priors, this panel evidences the descriptor's novelty.

## Minor Comments

- **R2-m1** — Abstract: "matches an expression-dispersion baseline (ΔR² 0.0019)". True only against the focused-gene MAD (0.274); the census MAD (0.381) and Shannon entropy (0.357) exceed NetITH (0.232). Name the comparator or say "weaker than" (§ABSTRACT).
- **R2-m2** — Abstract: "only partially satisfies a scalar-baseline test". Test 2 has no threshold, so "partially" is unfalsifiable; with a mean increment of 0.0019 the honest verdict is "fails" (§ABSTRACT).
- **R2-m3** — Nomenclature: the abstract says "von Neumann entropy", but SI-N18 concedes the object is "not a von Neumann entropy in the strict density-matrix sense" (ε>0 in 19.7% of GDSC samples, max 18.26%). Given the paper's own demand for unambiguous definition, use "clipped spectral entropy" (§ABSTRACT; SI-N18).
- **R2-m4** — Cell counts do not reconcile: abstract 31,777 single cells; Online Methods 6,834 retained for GSE131907; Results/SI-N11 analyse 900 for pseudotime and 24,943 for the compendium. State which cells support which claim (§ABSTRACT; Online Methods, Data Sources).
- **R2-m5** — NER (Fig. 4; 154 pairs; 6,175 TF combinations) yields no validated output (DrugComb p=0.75/0.97) and is labelled hypothesis-generating; it adds scope without a contribution. Consider the SI (§A Hypothesis Generation).
- **R2-m6** — Availability is conditional: the abstract promises "data on Zenodo (DOI in Data Provenance)" but no DOI appears; data "will be deposited on Zenodo with a DOI at submission"; code availability says "if the repository cannot yet be made public, the private archive satisfies this requirement". For a Methods paper, public deposit must be unconditional at acceptance (§Availability).

## Technical failings roll-up (technically grounded)

- **R2-M5** is an arithmetic/labelling defect in a headline panel (Construct Controls, Fig. S4B); it must be recomputed, not reworded.
- **Superseded-value range:** four headline quantities change sign or magnitude across constructions (pseudotime ρ +0.237→−0.015; GSE25066 OR 1.27→0.86; *JUN* R² 0.007→0.126→0.028; H shifts by median 0.11 bits under renormalisation). Each is explained, but no table shows primary and sensitivity values side by side.
- **Artifact trail:** SI-N17 records an earlier reported value that "had no corresponding analysis artifact"; with this many superseded values, the trail should be public at review, not only in a private archive (R2-m6).

## Five-axis assessment

Reviewer judgments on a 1–5 scale, not editorial scores.

- **Originality — 2/5.** The descriptor is a cited assembly with no derived property; the protocol packages standard practices; the one non-obvious result — in-system strength does not discriminate while transfer does — is real but small and thinly calibrated.
- **Scientific importance — 3/5.** The negative characterization is useful and well documented; the descriptor itself is not important, since it loses to cheap baselines; the protocol would be important if operational.
- **Interdisciplinary readership — 3/5.** Touches network biology, cancer pharmacogenomics and biostatistics, but the core is one score in one disease area; the protocol is the only cross-field component.
- **Technical soundness — 3/5.** Extensive and exceptionally self-audited; offset by the construction-selection circularity (R2-M4), the sign-decomposition contradiction (R2-M5) and the criterion-free tests (R2-M2).
- **Readability for nonspecialists — 2/5.** Dense, caveat-saturated, 28 supplementary tables, nested self-corrections; the take-home is hard to extract. A boxed protocol table and one primary-versus-sensitivity range table would help.

## Recommendation posture

Internal posture, not an editorial decision: **major revision, gated on R2-M2 and R2-M3.** The negative characterization is publishable and the study is exemplary in several respects, but the stated contribution — a reporting standard for a descriptor class — is not established by the evidence as presented. Two non-exclusive routes: (a) operationalise the protocol (explicit decision rules, an ablation, a construction-sensitivity test) and recalibrate on a larger, class-appropriate panel; or (b) demote it to "proposed checklist, preliminarily calibrated on seven gene signatures in one cohort" and retitle accordingly. I would not support the "reporting standard" claim in its current form.
