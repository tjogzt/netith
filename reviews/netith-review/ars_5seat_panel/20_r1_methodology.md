# Peer Review Report — Peer Reviewer 1 (Methodology)

## Manuscript Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Review Date**: 2026-09-10 · **Review Round**: Round 1 (pre-submission, formal 5-seat panel)

## Reviewer Information
- **Reviewer Role**: Peer Reviewer 1 (Methodology)
- **Reviewer Identity**: Network-methods developer specializing in spectral graph theory and pharmacogenomics benchmarking; publishes null-model standards for GRN scores.
- **Review Focus**: null-design internal validity and cross-descriptor comparability; implementation correctness claims; census design choices.

## Overall Assessment

### Recommendation
- [x] **Minor Revision**

### Confidence Score: 5
(Completely within my area of expertise.)

### Summary Assessment
The paper computes a signed, sample-weighted Laplacian von-Neumann entropy on a curated 239-gene CollecTRI prior, validates it against a hierarchy of nulls (degree-preserving rewire, signed permutation, amplitude-matched with its own rewire), and then applies a four-test protocol to a seven-descriptor census. The methodological execution is unusually disciplined: reference-cohort normalization is declared, the Laplacian choice is justified empirically (CV 0.019 vs 0.039; drug ρ −0.13 vs +0.23), the SR implementation reproduces its cached benchmark to 1e-12, and the GSE25066 construction artefact is caught and retracted under a fixed network. The most important methodology-level weaknesses concern the census's cross-row comparability: each descriptor faces a null of its own design family, so "only NetITH passes Test 1" is a claim about seven different tests, not one test run seven times; and the panel's one-pass-in-seven outcome means the protocol's discriminative calibration is currently one-sided (it rejects; it has not yet shown it accepts known-good descriptors). Both are repairable by wording and a standardized null definition, not by re-analysis.

## Strengths

### S1: Null hierarchy decomposes the signal into attribution layers
Sign-null → unsigned → signed (0.016 → 0.174 → 0.232) plus the amplitude-matched construction's own rewire null (0.158 vs 0.102) constitutes one of the cleaner information-gain decompositions I have seen in descriptor papers; each layer answers a distinct question (topology / sign / amplitude).
**Evidence Anchor**: `text: Results "Construct Controls" — "sign-null (signs randomised) median ρ=0.016 → unsigned (|w|) 0.174 → signed 0.232"`

### S2: Implementation validation by reproduction, not assertion
The census SR is validated against the manuscript's cached benchmark values to max |Δ| = 1e-12 on 507 shared lines, and the follow-up A rewired-null run (real 0.232 vs null mean 0.141, range 0.055–0.193, emp p=1/51) independently corroborates the directed configuration-model null (0.130).
**Evidence Anchor**: `text: SI-M3 — "reproduces the cached benchmark values to max |Δ| = 1×10⁻¹² across all 507 shared lines"` + `dataset: results/control/census/null_netith_census_rewire.json — real 0.232, null mean 0.1409, range [0.055, 0.193]`

### S3: Reference-cohort normalization disclosed up front
The z-scoring within reference cohort + clipping + calibration discussion removes the most common hidden normalization choice in cross-platform entropy papers.
**Evidence Anchor**: `text: Results "Definition" — "z-scored across samples within the reference cohort — GDSC or TCGA — clipped to [−3, 3] ... NetITH is therefore a reference-cohort-normalized score"`

## Weaknesses

### W1: Test 1 is seven different tests, presented as one
**Problem**: NetITH's Test-1 pass uses nulls built from its own design family (directed configuration model; undirected double-edge swap in follow-up A), signaling entropy/DNE use the census rewire design, the TF-activity aggregate uses a regulon-membership shuffle, and the amplitude-matched analysis has its own nested null. The sentence "NetITH is the only panel member passing its topology null" therefore compares pass/fail outcomes across heterogeneous null strengths. The manuscript does disclose the designs, but the protocol specification itself does not define a canonical null.
**Evidence Anchor**: `text: Discussion four-test paragraph — "real 0.232 versus a 50-draw rewired null ... under the same double-edge-swap design applied to all network descriptors"` + `text: SI-N20 — "The design family of each null differs per descriptor (rewired / regulon-shuffle / amplitude-matched)"` (paraphrase; see SI-N20 Test 1 paragraph)
**Why it matters**: A methods-journal referee will ask exactly this; a canonical Test-1 null definition (e.g., "degree-preserving double-edge swap with shuffled weights, 50 draws, emp p<0.05" for topology-bearing descriptors; regulon-shuffle for activity aggregates) would make the protocol prescriptive rather than descriptive.
**Suggestion**: Add one sentence to the protocol definition specifying the canonical Test-1 null per descriptor class, and relabel the heterogeneous-null caveat as an explicit protocol limitation.
**Severity**: Major
**Confidence**: 5 — core expertise: null-model design

### W2: Calibration is one-sided
**Problem**: With 7 descriptors and 1 Test-1 pass, the protocol's "discriminative power" is evidenced only in the reject direction. A calibrated discriminator should also be shown to accept descriptors that should pass (or reject ones known to be noise). The current wording claims more than the design demonstrates.
**Evidence Anchor**: `text: Discussion — "The protocol's discriminative power across descriptors has now been calibrated"`
**Why it matters**: The calibration claim is the paper's most citable sentence; overstating it invites the strongest review objection.
**Suggestion**: "the protocol's discriminative power is demonstrated on this panel in the rejection direction (6/7 fail Test 1); acceptance-direction calibration requires gold-standard descriptors and is future work."
**Severity**: Major
**Confidence**: 5 — core expertise: benchmark design

### W3: Two activity baselines with different definitions coexist
**Problem**: SI-N16's TF-activity baselines (decoupleR wm/ulm/mlm; median ρ −0.11 to −0.19) and the census's "TF-activity aggregate" (per-sample variance of CollecTRI-regulon activity; −0.238) are different quantities sharing a name; the Introduction cites −0.10 while SI-N16 reports −0.11 to −0.19.
**Evidence Anchor**: `text: Introduction — "activity aggregates point in the opposite direction for drug response (median ρ=−0.10 vs +0.23; SI-N16)"` vs `text: SI-N16 — "median Spearman ρ of activity-variance with ln(IC50) is −0.11 to −0.19 (9–11/286 positive) for all estimators"`
**Why it matters**: Number-level inconsistency plus construct conflation; easy for a referee to flag as sloppiness.
**Suggestion**: Unify the cited value and rename the census row ("TF-activity variance aggregate") in SI-N20.
**Severity**: Minor
**Confidence**: 4 — core expertise

### W4: Census rewire helper had a sparse-graph edge leak; canonical function should be named
**Problem**: The census's `rewire_weighted` helper was empirically found to lose edges on sparse graphs (573→549–561 in synthetic tests) and was replaced by a verified `rewire_preserving` with an edge-count invariant for the NetITH follow-up run. The SI-N20 text names the design but not which implementation produced which numbers.
**Evidence Anchor**: `dataset: scripts/02_controls/run_control_netith_census_rewire_null.py — rewire_preserving docstring documents the leak` + `absence: SI-N20 — expected a statement of which rewire implementation generated each null; checked SI-N20 Test 1 paragraph`
**Why it matters**: Reproducibility claims must map numbers to code paths exactly; the SR/DNE nulls from the buggy helper should be re-verified or the caveat documented.
**Suggestion**: Either re-run SR/DNE nulls with the verified function or add a one-line implementation note in SI-N20; recommend re-run (cheap) for consistency.
**Severity**: Minor
**Confidence**: 4 — core expertise: implementation audit

## Detailed Comments
- **Methodology/Design**: see W1–W4. Otherwise the design is sound: per-sample entropy, trace normalization, signed clipping are all defensible and documented.
- **Results**: Construct Controls is the paper's methodological spine and reads well; the head-to-head (0.217 vs 0.158 on 507 shared lines) is correctly distinguished from the full-panel median.
- **Discussion**: protocol paragraph as noted.
- **References**: adequate; the Laplacian-normalization comparison (SI-N18) pre-empts a classic objection.

## Questions for Authors
1. Is the 574-edge focused topology mixed well enough by 4,000–8,000 double-edge swap attempts that the 50 rewired draws are approximately independent? (What is the null-null overlap?)
2. Why is the census scaffold the 800-gene correlation network rather than the 239-gene focused set — and would Test-1 outcomes for SR/DNE change under a 239-gene scaffold?
3. For the SR/DNE nulls computed with the original rewire helper: do the results change under the verified edge-count-preserving implementation?

## Minor Issues
- Fig. 3g "most FDR-significant" claim needs the Table-13 panel qualifier (overlaps EIC W1).
- SI-N20: name the rewire implementation per null row.
- Introduction −0.10 vs SI-N16 −0.11 to −0.19 (see W3).

## Criterion-Bound Judgements
Calibration status: `NOT_CALIBRATED`

| Dimension | Criterion source | Judgement | Evidence anchor(s) | Rationale | Uncertainty / scope limit | Decision bearing? |
|---|---|---|---|---|---|---|
| Originality | quality_rubrics | EXCEEDS | SI-N20; null hierarchy | Attribution-layer decomposition is a methodological advance | — | Yes |
| Methodological Rigor | quality_rubrics | EXCEEDS | 1e-12 reproduction; verified rewire | Implementation validated, not asserted | W4 documents a residual | Yes |
| Evidence Sufficiency | quality_rubrics | PARTLY_MEETS | one-sided calibration | Rejection direction evidenced; acceptance direction open | W2 | Yes |
| Argument Coherence | quality_rubrics | MEETS | W1/W3 | Claim-level qualifiers needed | — | Yes |
| Writing Quality | quality_rubrics | MEETS | dense protocol paragraph | — | — | No |
| Literature Integration | quality_rubrics | MEETS | intro contrasts | — | — | No |
| Significance & Impact | quality_rubrics | EXCEEDS | protocol export | Reusable standard | — | Yes |
