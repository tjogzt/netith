# Editorial Decision — NetITH (formal 5-seat panel, pre-submission Round 1)

## Manuscript Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Decision Date**: 2026-09-10 · **Review Round**: Round 1 (pre-submission)
- **Target venue (author-confirmed)**: Bioinformatics (Oxford UP)

## Review Panel Provenance

- **Typed artifact**: none (no machine provenance artifact generated; honest disclosure below)
- **Binary independence claim**: Not computed. Persona/role diversity proves only role separation; this panel is NOT independent.

| Seat | Role ID | Actor type | Context ID | Peer outputs visible | Model family | Provider | Human reviewer ID |
|---|---|---|---|---|---|---|---|
| EIC | eic | main-agent persona | session-shared | no | deepseek-v4-pro | deepseek | single-human |
| R1 | methodology | main-agent persona | session-shared | no | deepseek-v4-pro | deepseek | single-human |
| R2 | domain | main-agent persona | session-shared | no | deepseek-v4-pro | deepseek | single-human |
| R3 | perspective | main-agent persona | session-shared | no | deepseek-v4-pro | deepseek | single-human |
| DA | devils_advocate | main-agent persona | session-shared | no | deepseek-v4-pro | deepseek | single-human |

| Provenance axis | Status |
|---|---|
| Role-separated | true (reports written sequentially per persona spec) |
| Within-panel invocation-context separation | false (same conversation; prior project audits visible to all seats) |
| Blind to peer outputs | false |
| Model-family distinct | false |
| Provider distinct | false |
| Human-reviewer distinct | false |

- **Correlated-error disclosure**: All five seats share one model family, one provider, one human, and one conversation context. Consensus counts therefore measure agreement among correlated perspectives, NOT independent corroboration. Severity and decision weight are assessed on the strength of the evidence anchors, not on seat agreement.

## Decision

### Minor Revision

## Blocking Issues

| Transport ref | Blocking issue | Source reviewer(s) | Evidence anchor | Resolving roadmap item |
|---|---|---|---|---|
| B1 | Fig. 3g "most FDR-significant (276/286)" is unqualified while the paper's own census reports MAD-800 at 277 FDR calls | EIC W1, R1 minor-1, DA-3 | `text: Results "Topology contribution and benchmark standing"` + `table: SI-N20 Test 2` | R1 |
| B2 | "Discriminative power has now been calibrated" overstates a one-sided (rejection-direction-only) demonstration on n=7 descriptors | R1 W2, DA-1 | `text: Discussion "has now been calibrated"` | R2 |

## Reviewer Summary

| Reviewer | Role | Recommendation | Confidence |
|---|---|---|---|
| Journal-Fit Reviewer | Methods-journal editorial perspective | Minor Revision | 4 |
| Reviewer 1 | Network-methods / null-model specialist | Minor Revision | 5 |
| Reviewer 2 | Cancer systems biology | Minor Revision | 4 |
| Reviewer 3 | Clinical-translational / biomarker qualification | Minor Revision | 3 |
| Devil's Advocate | Fixed adversarial seat | N/A — findings only | N/A — per-finding only |

## Consensus Analysis

### Points of Agreement (Consensus)
**[CONSENSUS-4]** (all four scoring reviewers):
1. The negative-results discipline (PRISM attribution, GSE25066 retraction, census self-under-cutting) is exceptional and materially raises credibility. (EIC S2; R1 S1; R2 S2; R3 S3)
2. Purity robustness (max |ρ|=0.093 vs 0.19–0.62) is a genuine, practically significant differentiator. (EIC §Criterion; R1 S3; R2 S1; R3 S2)
3. The four-test protocol is the paper's most transferable contribution. (EIC S1; R1 criterion; R2 criterion; R3 S2)

**[CONSENSUS-3]** (EIC, R2, R3; R1 silent):
4. The census's Shannon-GSE25066 result must be engaged beyond a statistical defence. (EIC Q1; R2 W1; R3 via W1 forward-path logic; R1 did not reach this dimension)

### Points of Disagreement
**Disagreement 1: What the 1/7 Test-1 pass rate means**
- **R1 view**: a methodology gap — the protocol lacks a canonical Test-1 null definition; with one, the pass/fail comparison becomes meaningful (Major).
- **DA view**: a framing hazard — "calibration" claims discrimination that a one-sided result does not support (Critical).
- **Disagreement type**: Severity disagreement (same evidence, different decision impact)
- **Editor's Resolution**: Both views adopted as distinct obligations — canonical-null definition as a should_fix specification item (S1); calibration wording as a must_fix claim correction (R2). DA's critical label is upheld on the claim level; the wording fix resolves it.
- **Resolution Rationale**: R1's and DA's diagnoses are compatible: the design gap (R1) is what makes the claim (DA) unsupportable. Fixing the claim does not fix the design; both items survive.

**Disagreement 2: Placement of the census in the paper**
- **EIC/R3 view**: census deserves Results-level presentation (protocol is the export) — Minor, optional.
- **R2/DA view**: leave in Discussion/SI but balance the Results claims (DA-3) — the asymmetry of placement is the problem, not the depth.
- **Disagreement type**: Perspective difference
- **Editor's Resolution**: DA-3's balancing clause is mandatory (absorbed into R1's fix); elevation to a Results subsection remains optional (S5). No conflict: balancing first, elevation at the authors' discretion.

## Decision Rationale

All four scoring seats independently returned Minor Revision, and the Devil's Advocate's single CRITICAL finding (DA-1) is a wording-level overclaim with a determinate fix — validated in the sense that the quoted sentence exceeds what SI-N20 demonstrates, and resolvable without new analysis. The two blocking issues (B1, B2) are claim-evidence alignment items; every numerical result they touch is already correct and deposited. No seat found an analytic or statistical defect requiring re-analysis: R1's strongest item (W1, canonical null definition) is a specification improvement, and its W4 (rewire implementation note) recommends a cheap re-run at the authors' discretion. The decision is Minor rather than Accept because the two blockers sit in the paper's most citable sentences — the protocol calibration claim and the benchmark-standing claim — where unqualified wording would poison adoption of the paper's main export. Reject and Major were both considered and rejected: the core evidence base is sound, reproducible, and honest; the defects are framing, not substance.

## Required Revisions (Must Fix)

| Transport ref | Revision Item | Severity | Evidence Anchor | Source Reviewer | Obligation class |
|---|---|---|---|---|---|
| R1 | Qualify the Fig. 3g benchmark claim in place ("within the Table 13 benchmark panel") and add one balancing clause in the census-calibration sentence acknowledging scalar-baseline standing (MAD-800 277 FDR; Shannon GSE25066 OR 1.67 p=0.007) | major | `text: Results "Topology contribution and benchmark standing"` | EIC/DA | must_fix |
| R2 | Replace "has now been calibrated" with a rejection-direction-scoped formulation ("stringency demonstrated on this panel; acceptance-direction calibration against gold-standard descriptors is future work") | major | `text: Discussion four-test paragraph` | DA/R1 | must_fix |
| R3 | Synchronize submission metadata: cover letter supplementary figures 5→6; SI_MAPPING_TABLE 24→26 items | minor | `text: Cover Letter "Manuscript Information"` | EIC | must_fix |

### Required Item Details
**R1: Benchmark-claim alignment**
- **Problem**: unqualified "most FDR-significant" claim now sits in tension with the paper's own census.
- **Source**: EIC W1; DA-3; R1 minor-1.
- **Requirement**: qualify in place + balancing clause; numbers already correct, no re-analysis.
- **Acceptance criteria**: no unqualified superiority claim remains that SI-N20 contradicts; grep-check both sentences.

**R2: Calibration-claim scoping**
- **Problem**: "calibrated" implies two-sided discriminative validation.
- **Source**: DA-1 (CRITICAL, validated); R1 W2.
- **Requirement**: reword as specified.
- **Acceptance criteria**: the phrase "has now been calibrated" no longer appears; replacement states the rejection-direction scope.

**R3: Metadata synchronization**
- **Problem**: display-item counts stale after Fig. S6 addition.
- **Source**: EIC W3.
- **Requirement**: update counts; regenerate checksums.
- **Acceptance criteria**: cover letter states 6 supplementary figures; mapping table states 26 items; SHA256 manifest regenerated.

## Suggested Revisions (Should Fix)

| Transport ref | Revision Item | Severity | Source Reviewer | Obligation class |
|---|---|---|---|---|
| S1 | Define the canonical Test-1 null per descriptor class in the protocol specification (topology-bearing: degree-preserving double-edge swap + weight shuffle, 50 draws, emp p<0.05; activity aggregates: regulon shuffle) and state that single-null rows carry higher pass thresholds than NetITH's multi-null record | major | R1 W1, DA-2 | should_fix |
| S2 | Engage the Shannon-GSE25066 result biologically (proliferation/immune/stromal axes computed from data in hand) — one Discussion paragraph | major | R2 W1 | should_fix |
| S3 | Add the NetITH_E construct qualifier to the abstract's single-cell clause | minor | R2 W2 | should_fix |
| S4 | Unify activity numbers (intro −0.10 vs SI-N16 −0.11 to −0.19) and rename the census row ("TF-activity variance aggregate") | minor | R1 W3 | should_fix |
| S5 | Optionally elevate the census to a Results subsection; at minimum split the four-test Discussion paragraph | minor | EIC W2 | consider |
| S6 | Add effective-tests (~19) sentence beside FDR claims | minor | R1 (prior audit R1-1) | should_fix |
| S7 | GSE25066 power statement (quantified) | minor | R2 (prior audit R2-1) | should_fix |
| S8 | Remove SI-M3's meta-narration sentence ("earlier manuscript description has been corrected") | minor | prior audit WC-3 | should_fix |
| S9 | Name the rewire implementation per null row in SI-N20; recommend re-running SR/DNE nulls with the verified edge-count-preserving function | minor | R1 W4 | consider |
| S10 | One concrete design per future direction in SI-D3 + frozen-reference-panel proposal + multiplicity clause in the protocol | minor | R3 W1–W3 | consider |

## Revision Roadmap (immutable source order)

- [ ] R1 — obligation `must_fix`: benchmark-claim alignment (Fig. 3g qualifier + balancing clause)
- [ ] R2 — obligation `must_fix`: calibration-claim scoping (reword)
- [ ] R3 — obligation `must_fix`: metadata synchronization (cover letter, mapping table, checksums)
- [ ] S1 — obligation `should_fix`: canonical Test-1 null definition in protocol
- [ ] S2 — obligation `should_fix`: Shannon biology paragraph
- [ ] S3 — obligation `should_fix`: NetITH_E qualifier in abstract
- [ ] S4 — obligation `should_fix`: activity number/name unification
- [ ] S5 — obligation `consider`: census placement / paragraph split
- [ ] S6 — obligation `should_fix`: effective-tests sentence
- [ ] S7 — obligation `should_fix`: GSE25066 power statement
- [ ] S8 — obligation `should_fix`: SI-M3 meta-sentence removal
- [ ] S9 — obligation `consider`: rewire implementation note / re-run
- [ ] S10 — obligation `consider`: concrete future-work designs

## Closing

We invite you to submit a revised version of your manuscript, addressing the points raised by the reviewers. The two blocking issues (R1, R2) are wording-level corrections to the paper's most citable sentences; the supporting evidence is already correct and deposited. We look forward to receiving your revision.

## Appendix: Full Reviewer Reports
- 10_eic_report.md · 20_r1_methodology.md · 30_r2_domain.md · 40_r3_perspective.md · 50_devils_advocate.md
