# Peer Review Report — Journal-Fit Reviewer (EIC)

## Manuscript Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Review Date**: 2026-09-10 · **Review Round**: Round 1 (pre-submission, formal 5-seat panel)

## Reviewer Information
- **Reviewer Role**: Journal-Fit Reviewer
- **Reviewer Identity**: Associate-Editor-level reader at a Q1 computational-biology methods journal; 15+ years handling network-method and pharmacogenomics manuscripts.
- **Review Focus**: novelty boundary, benchmark credibility, venue fit, honest-negative framing, metadata consistency.

## Overall Assessment

### Recommendation
- [x] **Minor Revision**

### Confidence Score: 4
(Mostly within my area of expertise; high confidence. The mathematical null-model details sit with Reviewer 1.)

### Summary Assessment
The paper defines NetITH, a von-Neumann-entropy descriptor of a sample-specific CollecTRI TF–target graph Laplacian, evaluates it across GDSC (1,013 lines, 286 drugs), TCGA (11,069 samples), single-cell and spatial cohorts, and — its most consequential contribution — distills and then calibrates a four-test reporting protocol for network-state descriptors against a six-descriptor census (SI-N20, Fig. S6). The quality of honest-negative reporting is exceptional: the PRISM null, the AUC-readout collapse, the GSE25066 construction artefact, the failed transfer tests, and the census's finding that NetITH is out-associated by scalar baselines are all disclosed as evidence rather than buried. For a methods venue this is close to ideal material: a mathematically clean descriptor whose main export is a transferable evaluation standard. The blocking concerns are framing-level, not analytic: one Results claim ("most FDR-significant drug associations") now sits in tension with the paper's own census (MAD-800, 277 FDR calls), and the phrase "discriminative power has been calibrated" overstates what a single 7-descriptor panel establishes. Both are repairable by wording. Metadata items (supplementary-figure count in the cover letter) need synchronization.

## Strengths

### S1: A calibrated evaluation standard is the real contribution
The four-test protocol with pre-specified criteria, applied uniformly to a seven-descriptor panel with all numbers traceable to deposited outputs, gives the methods community something it currently lacks — a reporting standard for network-state scores. This is exactly the kind of contribution a Q1 methods journal's readership cites and reuses.
**Evidence Anchor**: `text: Discussion "A four-test reporting protocol" paragraph — "applying all four tests uniformly to a six-descriptor panel ... shows that association strength alone does not separate descriptors ... whereas the construct-level tests do"`

### S2: Negative results presented as features
The PRISM three-factor attribution, the GSE25066 construction-artefact retraction, and the census's "NetITH is not the strongest descriptor" finding are each integrated into the argument rather than relegated to limitations.
**Evidence Anchor**: `text: Results "Drug sensitivity (GDSC)" — "it did not replicate in the independent PRISM Repurposing screen ... A three-factor attribution of the PRISM null (SI-N19) locates most of the cross-screen collapse in the readout"`

### S3: Venue-fit framing is already largely right
Abstract closes on the protocol ("We distill a four-test reporting protocol"), the title names the descriptor without overclaiming, and the take-home message states both the descriptor's boundaries and the general lesson.
**Evidence Anchor**: `text: Abstract — "NetITH is therefore a characterized network-state descriptor, not a biomarker. We distill a four-test reporting protocol for such descriptors."`

## Weaknesses

### W1: Benchmark standing claim in tension with the paper's own census
**Problem**: Results (Fig. 3g bullet) states NetITH "shows the most FDR-significant drug associations (276/286) with complete directional consistency" against five ITH metrics (Supplementary Table 13), while the census in SI-N20 reports the MAD-800 baseline reaching 277 FDR calls. Read side by side, the paper appears to claim a superiority it elsewhere concedes. The claim is internally true for the Table 13 panel, but it is now unqualified in the main text.
**Evidence Anchor**: `text: Results "Topology contribution and benchmark standing" — "Benchmarked against five established ITH metrics on the same 286 drugs, NetITH shows the most FDR-significant drug associations (276/286) with complete directional consistency."` + `table: SI-N20 Test 2 paragraph — MAD 0.381, 277 FDR<0.05`
**Why it matters**: A sharp reviewer will find both sentences; the contradiction weakens confidence in the paper's central benchmark claims.
**Suggestion**: Qualify in place: "within the Table 13 benchmark panel" + one clause pointing to the census's differentiator statement (directional uniformity 286/286 and the construct-level tests, not raw FDR counts).
**Severity**: Major
**Confidence**: 4 — core expertise: benchmark-claim adjudication

### W2: The protocol — the paper's main export — is buried in one Discussion paragraph
**Problem**: The four-test protocol and its calibration (SI-N20, Fig. S6) are the strongest transferable asset, yet they occupy a single dense Discussion paragraph; the Results section does not present the census as a result.
**Evidence Anchor**: `text: Discussion — the single "A four-test reporting protocol" paragraph contains the test definitions, the NetITH outcomes, and the census summary`
**Why it matters**: Methods-venue readers skim Results for the reusable artifact; a headline-level census presentation would raise the paper's citation value.
**Suggestion**: Consider a short Results subsection ("Calibration of the four-test protocol", Fig. S6 + SI-N20) with the Discussion paragraph reduced to interpretation. Optional — not blocking.
**Severity**: Minor
**Confidence**: 3 — adjacent field: editorial practice

### W3: Display-item metadata out of sync
**Problem**: The cover letter's manuscript-information block lists "Supplementary: 5 figures", but the package now carries six (Fig. S6 added in the latest revision round); SI_MAPPING_TABLE still claims 24 verified SI items against 26.
**Evidence Anchor**: `text: Cover Letter "Manuscript Information" — "Supplementary: 5 figures, 26 tables"` + `text: SI_MAPPING_TABLE.md — "all 24 items SI-M1–SI-M2, SI-N1–SI-N19 ... have ≥1 citation"`
**Why it matters**: Metadata inconsistencies are caught at the editorial office and delay processing.
**Suggestion**: Update to 6 figures and 26 items; regenerate checksums.
**Severity**: Minor
**Confidence**: 5 — core expertise: submission-package review

## Coverage Receipt
Both lists are populated; not required.

## Detailed Comments
- **Title & Abstract**: Title accurate and appropriately scoped. Abstract's "readout-specific (absent for AUC)" is now known to be panel-universal — consider one word to avoid implying NetITH specificity; otherwise the abstract is a model of restraint.
- **Introduction**: Gap argument (curated signed TF–target prior vs generic PPI scaffolds) is persuasive; the three-question pre-specification is a strength.
- **Results**: Well-organized by pre-specified questions; Fig. 3g wording (W1) is the one unqualified claim.
- **Discussion**: Honest and dense; the protocol paragraph needs splitting for readability (see Reviewer 3/Writing notes) but this is style.
- **References**: 36 entries, real DOIs verified in earlier audit rounds; no new citations in the latest round.

## Questions for Authors
1. The census shows 1 of 7 descriptors passing Test 1. Do the authors view that as evidence of the protocol's stringency, or of a ceiling on what curated-graph descriptors add over expression statistics — and how does the Discussion support the chosen reading?
2. Given the abstract's "readout-specific" wording predates the census's universality finding, should the abstract be updated to "a readout property shared by expression-based descriptors"?

## Minor Issues
- Cover letter "5 figures" → 6 (metadata).
- SI_MAPPING_TABLE "24 items" → 26 (metadata).
- Four-test Discussion paragraph: consider splitting (style).

## Criterion-Bound Judgements
Calibration status: `NOT_CALIBRATED`

| Dimension | Criterion source | Judgement | Evidence anchor(s) | Rationale | Uncertainty / scope limit | Decision bearing? |
|---|---|---|---|---|---|---|
| Originality | quality_rubrics | EXCEEDS | SI-N20 census | Calibrated reporting protocol is a novel export | Rubric applied without calibrated profile | Yes |
| Methodological Rigor | quality_rubrics | EXCEEDS | null hierarchy; PRISM attribution | Multi-null, multi-cohort discipline | R1 owns the math | Yes |
| Evidence Sufficiency | quality_rubrics | MEETS | census tables; 1/51 resolution | Panel n=7 limits calibration strength | Single-panel calibration | Yes |
| Argument Coherence | quality_rubrics | MEETS | W1 tension | One claim needs qualification | — | Yes |
| Writing Quality | quality_rubrics | MEETS | dense four-test paragraph | Style-level | — | No |
| Literature Integration | quality_rubrics | MEETS | intro contrasts 3 dimensions | Adequate; nothing new cited | — | No |
| Significance & Impact | quality_rubrics | EXCEEDS | protocol as reporting standard | Reusable by the field | — | Yes |
