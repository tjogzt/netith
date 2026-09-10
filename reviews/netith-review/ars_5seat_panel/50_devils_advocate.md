# Devil's Advocate Report (Fixed Fifth Seat)

## Manuscript Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Review Date**: 2026-09-10 · **Review Round**: Round 1 (pre-submission, formal 5-seat panel)

## Strongest Counter-Argument

The paper's center of gravity has migrated mid-stream: it enters as a new descriptor ("NetITH quantifies...") and exits as a reporting protocol ("the general lesson is the four-test protocol"). The migration is not incidental — it is forced by the evidence the paper itself reports. NetITH is out-associated by every scalar baseline in its own census (Shannon 0.357, MAD 0.381, CytoTRACE 0.384 vs NetITH 0.232); it fails Test 4 (no pCR transfer, while Shannon transfers with p=0.007); its single-cell association does not survive multiplicity correction (p=0.017 → Bonferroni p=0.086) or replication; and the protocol's own calibration shows 6 of 7 descriptors failing Test 1. A hostile reading — which the paper will face — is that this is an elaborate, well-executed demonstration that curated regulatory-graph entropy adds nothing over expression statistics for drug response, and that the "protocol" is the salvage narrative. Even the salvage is strained: a test that nearly everyone fails is either too stringent to be a reporting standard or reveals a field-wide null. The paper's one clean, non-salvageable win is purity robustness (max |ρ|=0.093) — a real property, but a property of the construction's normalization, not obviously of network information. The authors must pre-empt this reading explicitly: state what evidence would have falsified the protocol's value, and show the protocol's acceptance direction works.

## Issue List

### [CRITICAL] DA-1: "Discriminative power has now been calibrated" overclaims a one-sided demonstration
The Discussion asserts calibration of discriminative power on the strength of 7 descriptors of which 6 fail Test 1. Discrimination requires showing the test separates good from bad; showing it rejects (nearly) everything is a demonstration of stringency or of a null field, not of discriminative calibration.
**Evidence Anchor**: `text: Discussion — "The protocol's discriminative power across descriptors has now been calibrated"` + `table: SI-N20 — 1/7 panel members pass Test 1`
**Why it matters**: This sentence will be quoted by whoever cites the protocol; if it overclaims, the protocol's adoption is poisoned at the source.
**Required fix**: Reword to "the protocol's stringency is demonstrated on this panel (6/7 fail Test 1); acceptance-direction calibration against gold-standard descriptors is future work."

### [MAJOR] DA-2: "Only NetITH passes" rests on heterogeneous null strengths
NetITH's pass is judged against nulls from its own design family, refined across three prior rounds (config model, census rewire, amplitude-matched); the panel descriptors each faced a single null of their own type. The comparison is pass/fail across seven different tests.
**Evidence Anchor**: `text: SI-N20 Test 1 — NetITH null range 0.055–0.193 (census design) vs SR null range −0.193 to 0.290 (same family)` — the pass/fail outcome is shared but the null provenance differs per row
**Why it matters**: A referee will ask whether any panel descriptor given NetITH's three-null treatment could also pass; the paper cannot answer from the reported data.
**Required fix**: State the canonical Test-1 null in the protocol definition, and add a sentence acknowledging that single-null rows have higher pass thresholds than NetITH's multi-null record.

### [MAJOR] DA-3: The strongest competing result lives deep in the SI while the abstract leads with the weakest-in-class strength claim
The abstract's drug-association sentence ("286 GDSC compounds, 276 FDR<0.05") is true but unqualified, while Shannon's GSE25066 win — the census's single most consequential clinical number — appears only in Discussion/Limitations and SI-N20. The information hierarchy is defensible (Shannon is not the paper's subject) but a hostile reader will call it burying the lede.
**Evidence Anchor**: `text: Abstract — "It tracks higher ln(IC50) for all 286 GDSC compounds (276 with FDR<0.05)"` vs `text: Discussion Limitations — "expression Shannon entropy (median drug ρ=0.357; the only panel member transferring to GSE25066 pCR, OR=1.67, p=0.007)"`
**Why it matters**: Disclosure in Limitations is disclosure, but the asymmetry of placement invites the cherry-picking accusation.
**Required fix**: One clause in the Results (drug-sensitivity or census-calibration sentence) acknowledging the panel's scalar-baseline standing, so the abstract's unqualified claim is balanced within the Results section itself.

### [MINOR] DA-4: The SR benchmark section reads differently after the census
ED Fig. 6 presents signaling entropy as the comparison construct; the census later shows SR's drug association is topology-independent (emp p≈1.0). A reader re-tracing the paper will find the earlier benchmark's implication (SR as a meaningful network comparator) quietly revised by the later result.
**Evidence Anchor**: `text: Extended Data Fig. 6 legend — "(C) Directional drug-association consistency: NetITH 286/286 drugs ρ≥0 vs. signaling entropy"` + `text: SI-N20 Test 1 — "its association is carried by the per-sample expression weights, not by the specific correlation topology"`
**Required fix**: One cross-reference clause in the ED Fig. 6 legend ("see SI-N20 for the topology-null result").

## Ignored Alternative Explanations/Paths
- The GDSC 286/286 directionality could be driven by a shared latent variable (growth rate) affecting both ln(IC50) and per-sample expression dispersion — the paper partially addresses proliferation (mediation 14.8%, MAD partial) but not a full latent-variable decomposition.
- The purity-robustness win could arise from z-score clipping (bounded inputs) rather than network structure — the amplitude-matched null addresses a related channel but a pure "scalar-with-clipping" baseline is not reported.
- The 574-edge focused topology might be too sparse for entropy to reflect anything beyond hub-node statistics; a hub-randomized (not just degree-preserving) null is absent.

## Missing Stakeholder Perspectives
- Clinical trial statisticians: the paper evaluates associations but not the prospective decision rules a trial would need (thresholds, pre-registration, endpoint definitions) — partly R3's territory, flagged for the record.
- Software/tooling users: NetITH as a reusable tool (package, API, container) is not discussed; adoption of the protocol depends on implementation ergonomics, which the paper leaves open.

## Observations (Non-Defects)
- The amplitude-matched construction is a genuine methodological innovation.
- The honesty culture (retracting the GSE25066 artefact, publishing the census's unfavourable numbers) is real and materially raises the paper's credibility.
- The verification discipline (1e-12 reproduction; edge-count-invariant rewire) is beyond typical field practice.
