# Peer Review Report — Peer Reviewer 3 (Perspective)

## Manuscript Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Review Date**: 2026-09-10 · **Review Round**: Round 1 (pre-submission, formal 5-seat panel)

## Reviewer Information
- **Reviewer Role**: Peer Reviewer 3 (Perspective)
- **Reviewer Identity**: Clinical-bioinformatics / biomarker-qualification researcher bridging computational descriptors and clinical deployment; focused on pre-specification, panel feasibility, and actionable translational paths.
- **Review Focus**: clinical deployability and surrogates; the four-test protocol as a translational pre-qualification standard; concrete next-step designs.

## Overall Assessment

### Recommendation
- [x] **Minor Revision**

### Confidence Score: 3
(Partially within my area of expertise — the clinical-translation dimension is mine; the spectral mathematics is outside it.)

### Summary Assessment
From a translational standpoint this paper does something the field needs and rarely gets: it disqualifies its own score as a clinical biomarker ("not a biomarker"), quantifies why (ΔR²=0.003, no independent prognosis, panel infeasibility at ≥5,000 genes, DCA utility in only 3/7 cancers), and still leaves the reader with a reusable artifact — a four-test protocol that any group introducing a network-state score could adopt as pre-qualification. The purity-cleanest finding is the single most translational result: a descriptor that survives bulk-tumour stromal contamination is the property clinical transcriptomics actually needs. The weaknesses are all about concreteness of the forward path: the future-work list (uniform-treatment cohorts, panel-compatible surrogates, prospective endpoints) is right but skeletal, and the reference-cohort normalization — a real deployment blocker — is discussed as a limitation without an operational answer. None of this blocks publication; it affects how much clinical groups will pick the protocol up.

## Strengths

### S1: Self-disqualification is the most useful translational output
Stating that NetITH requires ≥5,000 genes, adds ΔR²=0.003 beyond lineage/expression, and has no independent prognostic value prevents exactly the misuse this descriptor would otherwise attract.
**Evidence Anchor**: `text: Results "Predictive insufficiency" — "≥5,000 genes are required for stable estimation, so clinical panels cannot support NetITH (SI-N8)"` + `text: Abstract — "NetITH is therefore a characterized network-state descriptor, not a biomarker"`

### S2: A pre-qualification standard translators can adopt
The four-test protocol maps directly onto biomarker-qualification thinking (construct validity, scalar baseline, confounding, transfer) and comes with a worked calibration example — unusually actionable for a methods paper.
**Evidence Anchor**: `text: Discussion "A four-test reporting protocol" — four tests each "with a pre-specified criterion"`

### S3: Honest reporting of clinical analyses
DCA net benefit in 3/7 cancers, nomogram C-indices without independent prognostic value, IMvigor210 multivariable null — reported without spin.
**Evidence Anchor**: `text: Results "Quantile normalization harmonizes ..." — "Decision-curve analysis showed net benefit over treat-all in BRCA, CRC, and KIRC but not BLCA, HNSC, or LUAD ... a research tool, not a clinical assay"`

## Weaknesses

### W1: The forward path is skeletal
**Problem**: Future priorities ("within-system clinical-trial validation, panel-compatible surrogate development, and experimental perturbation tests") name directions without design: no example trial context, no surrogate strategy beyond "edge-optimized capture", no pre-specified endpoint statement. A translational reader wanting to act cannot start from this paper.
**Evidence Anchor**: `text: Discussion — "Future priorities are within-system clinical-trial validation, panel-compatible surrogate development, and experimental perturbation tests (SI-D3)"` + `absence: SI-D3 — expected one concrete design per direction (cohort, endpoint, feasibility bound); checked SI-D3`
**Why it matters**: The protocol's uptake by clinical groups depends on a worked example of the next step, not just a list.
**Suggestion**: One sentence per direction with a named design (e.g., "a uniform-treatment neoadjuvant cohort with pre-specified pCR endpoint and pre-registered analysis plan", "capture design targeting the 239-gene set's hub TFs", "CRISPRa JUN/FOS in 2–3 cell lines").
**Severity**: Minor
**Confidence**: 4 — core expertise: translational design

### W2: Reference-cohort normalization as a deployment blocker is under-operationalized
**Problem**: NetITH requires z-scoring within a reference cohort, making per-sample scoring of a new patient dependent on cohort composition — the paper acknowledges calibration but does not state a deployable solution (frozen reference panels? fixed normalization constants?).
**Evidence Anchor**: `text: Results "Definition" — "NetITH is therefore a reference-cohort-normalized score, not an absolute biological quantity, and cross-cohort comparison requires calibration"` + `absence: Discussion/SI — expected a frozen-reference-panel or fixed-constants proposal; checked Discussion, SI-N4, SI-D2`
**Why it matters**: Single-sample scoring is the prerequisite for any clinical or even retrospective multi-site use.
**Suggestion**: Propose frozen reference quantiles from GDSC/TCGA as the default scoring rule, with sensitivity check; this is a wording-level addition given the data exist.
**Severity**: Minor
**Confidence**: 4 — core expertise

### W3: Multiplicity lesson should be stated as a design requirement
**Problem**: The single-cell finding required a Bonferroni ×5 correction (p=0.017 → 0.086) — the panel's most instructive pre-specification lesson — yet the protocol does not encode a multiplicity rule.
**Evidence Anchor**: `text: Results "Single-Cell and Spatial Resolution" — "a conservative Bonferroni correction for the five related constructions examined on the same comparison gives p=0.086"`
**Why it matters**: The protocol would be more complete with one clause: "pre-specify the primary construction and the multiplicity correction before examining associations."
**Suggestion**: Add the clause to the protocol definition.
**Severity**: Minor
**Confidence**: 4

## Detailed Comments
- **Introduction**: The gap statement is clear; the "not a biomarker" positioning is set early and honored throughout.
- **Results**: Clinical analyses (nomogram, DCA, IMvigor210) are appropriately modest.
- **Discussion**: Honest; forward path as noted (W1).
- **Conclusion/Take-home**: Correctly scoped.

## Questions for Authors
1. Would the authors recommend a frozen reference panel (e.g., GDSC expression quantiles) as the operational scoring rule for external samples, and how sensitive is NetITH to the choice of reference cohort?
2. Which single prospective design would the authors pre-register first if resources allowed — and what pre-specified primary endpoint would it use given the multiplicity lesson of the single-cell analysis?

## Minor Issues
- SI-D3 could name one concrete design per future direction.
- Protocol definition could carry the multiplicity clause (W3).

## Criterion-Bound Judgements
Calibration status: `NOT_CALIBRATED`

| Dimension | Criterion source | Judgement | Evidence anchor(s) | Rationale | Uncertainty / scope limit | Decision bearing? |
|---|---|---|---|---|---|---|
| Originality | quality_rubrics | EXCEEDS | protocol as pre-qualification | Reusable translational artifact | — | Yes |
| Methodological Rigor | quality_rubrics | EXCEEDS | pre-specification practice | — | — | Yes |
| Evidence Sufficiency | quality_rubrics | MEETS | clinical analyses negative but complete | Forward path under-designed (W1/W2) | — | No |
| Argument Coherence | quality_rubrics | MEETS | — | — | — | No |
| Writing Quality | quality_rubrics | MEETS | — | — | — | No |
| Literature Integration | quality_rubrics | MEETS | — | — | — | No |
| Significance & Impact | quality_rubrics | EXCEEDS | self-disqualification + purity robustness | Direct translational value | — | Yes |
