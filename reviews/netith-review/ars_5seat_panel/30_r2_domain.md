# Peer Review Report — Peer Reviewer 2 (Domain)

## Manuscript Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Review Date**: 2026-09-10 · **Review Round**: Round 1 (pre-submission, formal 5-seat panel)

## Reviewer Information
- **Reviewer Role**: Peer Reviewer 2 (Domain)
- **Reviewer Identity**: Cancer-systems-biology researcher on tumour heterogeneity and treatment-response determinants; published on entropy measures of tumour state and bulk/single-cell integration.
- **Review Focus**: biological anchoring; cohort biology; purity-confounding interpretation; construct lineage across resolutions; whether competing results are engaged biologically.

## Overall Assessment

### Recommendation
- [x] **Minor Revision**

### Confidence Score: 4
(Mostly within my area of expertise; the statistical fine print sits with Reviewer 1.)

### Summary Assessment
The paper maps a regulatory-graph entropy descriptor across the full biological gradient — cell lines, bulk tumours, single cells, spatial sections — and reports context-dependent associations with unusual candour: resistance in GDSC, nothing in PRISM, protective trend (n.s.) in TCGA, nothing under the fixed network in GSE25066, resistance-consistent in IMvigor210. Biologically, the most valuable results are (i) the purity-cleanest finding — NetITH is essentially orthogonal to five tumour-purity estimates (max |ρ|=0.093) while the cheap expression-dispersion baselines are strongly purity-driven (0.19–0.62) — which matters enormously for any clinical bulk-tumour application; and (ii) the JUN/AP-1 attenuation under a fixed definition (R² 0.28→0.126), a genuine and well-executed cell-line-vs-tumour comparison. The weakness that most needs repair is the treatment of the census's Shannon result: expression Shannon entropy is the only panel member transferring to GSE25066 pCR (OR 1.67, p=0.007) while NetITH does not, and the manuscript currently engages this statistically (as a defence of NetITH's Test-1/Test-3 standing) but not biologically. The reader needs one paragraph on what Shannon-of-expression likely captures in a breast neoadjuvant cohort (proliferation? immune infiltration? bulk heterogeneity?) and why the regulatory-graph quantity deliberately does not capture it.

## Strengths

### S1: Purity robustness is a genuine domain advantage, quantified
Orthogonality to five published purity estimates while every scalar baseline is strongly purity-correlated is a rare, practically meaningful claim — bulk-tumour descriptors usually inherit stromal contamination silently.
**Evidence Anchor**: `text: Results "Construct Controls" — "NetITH is orthogonal to five published purity estimates (|ρ|≤0.093)"` + `table: SI-N20 Test 3 — "versus signaling entropy 0.26, Shannon 0.19, DNE 0.47, MAD 0.50, and CytoTRACE proxy 0.62"`

### S2: The fixed-network GSE25066 retraction is exemplary domain practice
Recomputing under the fixed 239-gene construction, reversing the earlier OR 1.27 → 0.86, and publishing the construction artefact as a finding (rather than silently switching) sets a standard for cross-cohort descriptor papers.
**Evidence Anchor**: `text: Results "Within-system chemotherapy validation (GSE25066)" — "the association direction reversed to OR=0.86 per SD [0.64–1.14] (p=0.29) ... The earlier opposite-direction trend is therefore a construction artefact"`

### S3: Cell-line → tumour JUN attenuation under matched definitions
R² 0.28 → 0.126 with conserved direction, explicitly correcting an earlier definition-mismatched comparison, gives a quantitative read on how much of the in-vitro regulatory program survives in situ.
**Evidence Anchor**: `text: Results "Cell-line drivers do not transfer to tumours" — "JUN-only R² was 0.126 pan-cancer (median 0.173 across 33 cancer types) — a ~2-fold attenuation with conserved direction rather than the ~40-fold collapse reported under the earlier definition-mismatched comparison"`

## Weaknesses

### W1: The census's strongest clinical hit is not engaged biologically
**Problem**: Shannon entropy is the only panel member transferring to GSE25066 pCR (OR 1.67 [1.15–2.42], p=0.007); the Discussion uses this result as a defence of NetITH (purity + null-test standing) but never asks what Shannon captures biologically in this breast cohort or why the graph-entropy quantity intentionally does not. The signal-source decomposition ("topology-borne vs static intensity") is asserted, not evidenced.
**Evidence Anchor**: `text: Discussion Limitations — "Why retain a network descriptor when cheaper ones correlate more strongly and one of them transfers better? Because the cheap baselines are also the most confounded"` + `absence: Discussion — expected a biological interpretation of Shannon-vs-NetITH divergence in GSE25066 (proliferation/immune/heterogeneity axes); checked Discussion, SI-D1, SI-D2`
**Why it matters**: Domain referees will read the census table and ask "so why is Shannon winning where it matters clinically?"; a statistical defence without a biological account looks evasive.
**Suggestion**: One paragraph: candidate axes (MKI67-family proliferation signature correlation of Shannon in GSE25066; purity/stromal components; bulk entropy vs pCR), computed from data already in hand where feasible, otherwise clearly labeled as hypothesis.
**Severity**: Major
**Confidence**: 4 — core expertise: cohort biology

### W2: Single-cell construct lineage understated
**Problem**: The single-cell headline (d=0.69, p=0.017) uses NetITH_E — the Shannon-histogram formulation — not the von-Neumann entropy that defines the bulk descriptor; the manuscript discloses this in the section, but the Results header and abstract treat the single-cell result as "NetITH" evidence without the construct qualifier at the point of first reading.
**Evidence Anchor**: `text: Abstract — "31,777 single cells"` + `text: Results "Single-Cell and Spatial Resolution" — "carried by the Shannon-entropy formulation NetITH_E alone, whereas von-Neumann-entropy variants ... are null"`
**Why it matters**: The descriptor's single-cell support rests on a different construct; domain readers must not conflate them.
**Suggestion**: Add "(Shannon-entropy formulation NetITH_E; SI-N15)" to the abstract's single-cell clause or to the section's first sentence.
**Severity**: Minor
**Confidence**: 4 — core expertise

### W3: Transfer test is breast-only; the generalizability claim should be scoped
**Problem**: GSE25066 is breast cancer; the "Test 4 transfer" conclusion is stated generally while the cohort is single-indication.
**Evidence Anchor**: `text: SI-N20 Test 4 — "On GSE25066 neoadjuvant pCR, only expression Shannon entropy transfers ... The transfer test therefore does not favour NetITH on this cohort"`
**Why it matters**: Minor; the manuscript does say "on this cohort". One additional clause ("single-indication cohort; multi-indication transfer testing is future work") would pre-empt the question.
**Suggestion**: Scope clause as above.
**Severity**: Minor
**Confidence**: 4

## Detailed Comments
- **Introduction**: The three-contrast positioning (object/scaffold/level) is accurate and current; the field's conflation of ITH constructs is correctly named.
- **Results**: Biological anchoring (EMT ρ=0.03, stemness ρ=−0.14, DTP Fisher p=0.96) appropriately negative; the "effective dimensionality rather than plasticity pathway" conclusion follows.
- **Discussion**: Waddington metaphor paragraph (SI-D1) is appropriately hedged; the proliferation mediation (14.8%) is honestly small.
- **References**: Adequate domain coverage (Teschendorff lineage, West, Braunstein lineage via [13–15]).

## Questions for Authors
1. In GSE25066, what are the Spearman correlations of expression Shannon entropy with proliferation signatures and with immune/stromal content? If computable from the deposited data, these would ground the "why Shannon transfers" paragraph recommended in W1.
2. Is the purity-robustness advantage expected to persist at single-cell resolution, where purity is not a covariate — and does the NetITH_E formulation retain the property?

## Minor Issues
- Abstract single-cell clause: add NetITH_E qualifier (W2).
- "on this cohort" → "on this single-indication (breast) cohort" (W3).

## Criterion-Bound Judgements
Calibration status: `NOT_CALIBRATED`

| Dimension | Criterion source | Judgement | Evidence anchor(s) | Rationale | Uncertainty / scope limit | Decision bearing? |
|---|---|---|---|---|---|---|
| Originality | quality_rubrics | EXCEEDS | purity-cleanest + fixed-network retraction | New, practically meaningful differentiators | — | Yes |
| Methodological Rigor | quality_rubrics | EXCEEDS | fixed-construction discipline | — | — | Yes |
| Evidence Sufficiency | quality_rubrics | MEETS | W1 Shannon biology open | Biological account of census divergence missing | Computable from data in hand | Yes |
| Argument Coherence | quality_rubrics | MEETS | W2 construct lineage | — | — | No |
| Writing Quality | quality_rubrics | MEETS | — | — | — | No |
| Literature Integration | quality_rubrics | MEETS | — | — | — | No |
| Significance & Impact | quality_rubrics | EXCEEDS | purity robustness for bulk-tumour use | — | — | Yes |
