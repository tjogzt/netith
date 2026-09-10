# Field Analysis Report (Phase 0)

## Paper Basic Information
- **Title**: NetITH: a spectral-entropy descriptor of transcription-factor networks with context-dependent, partly transferable clinical associations
- **Abstract length**: 143 words
- **Full text length**: ~3,500 words main text (excl. Online Methods / references / legends)
- **Number of references**: 36 (main + SI-only, verified in earlier rounds)
- **Target binding**: Author-confirmed target = **Bioinformatics (Oxford UP)** first choice; upgrade to Briefings in Bioinformatics pending author risk-consultation (reviews/four-way-team/round5_journal_verdict.md). EIC seat configured for Bioinformatics (OUP) methods-venue perspective; the BiB upgrade question is out of panel scope.

## Field Analysis

| Dimension | Analysis Result |
|-----------|----------------|
| Primary Discipline | Computational biology / bioinformatics (methods) |
| Secondary Disciplines | Cancer systems biology; pharmacogenomics; clinical biomarker evaluation |
| Research Paradigm | Quantitative Research |
| Methodology Type | Statistical modeling + benchmarking (network spectral analysis, null-model testing, meta-analysis, cross-cohort replication) |
| Target Journal Tier | Q1 methods venue (Bioinformatics: 2025 JIF 5.5 / 5-yr 7.5, Q1 7/67 Math & Comp Biol) |
| Paper Maturity | Pre-submission (complete structure, formatted legends/SI, reproducibility package assembled) |

## Recommended Target Journals (Top 3)
1. Bioinformatics (OUP) — descriptor + benchmark + reporting-protocol framing matches its methods readership; subscription path.
2. Briefings in Bioinformatics (OUP) — if the four-test protocol is foregrounded as the transferable contribution (benchmark-survey genre).
3. NAR Genomics and Bioinformatics (OUP) — reproducibility-heavy venue with "Methods and Benchmark Surveys" article type; lower IF (3.0).

## Reviewer Configuration Cards

### Reviewer Configuration Card #1
**Role**: EIC
**Display role**: Journal-Fit Reviewer
**Identity Description**: Associate-Editor-level reader at a Q1 computational-biology methods journal; 15+ years handling network-method and pharmacogenomics manuscripts; screens for novelty boundary, benchmark credibility, and honest negative results.
**Review Focus**:
  1. Does the four-test protocol + calibrated descriptor panel constitute a publication-worthy methods contribution independent of NetITH's own associations?
  2. Is the venue fit (methods readership) served by the abstract/title framing?
  3. Are metadata claims (display items, word counts) internally consistent?
**Will particularly care about**: whether the "calibrated protocol" claim is supportable by the SI-N20 census evidence, and whether negative results are framed as features rather than damage control.
**Possible blind spots**: may under-weight clinical-domain relevance; compensated by R3.

### Reviewer Configuration Card #2
**Role**: Peer Reviewer 1
**Display role**: Peer Reviewer 1 (Methodology)
**Identity Description**: Network-methods developer specializing in spectral graph theory and pharmacogenomics benchmarking; publishes null-model standards for gene-regulatory network scores; extremely attentive to null-design comparability and implementation validation.
**Review Focus**:
  1. Internal validity of the null hierarchy (rewire / sign / amplitude-matched / regulon-shuffle) and cross-descriptor comparability.
  2. Implementation correctness claims (SR cached-value reproduction 1e-12; rewire functions).
  3. Census design choices: scaffold tier (800 vs 239 genes), activity-aggregate definition vs SI-N16 decoupleR estimators.
**Will particularly care about**: whether Test 1's "only NetITH passes" rests on each descriptor facing a null of the same strength.
**Possible blind spots**: clinical interpretation; compensated by R2/R3.

### Reviewer Configuration Card #3
**Role**: Peer Reviewer 2
**Display role**: Peer Reviewer 2 (Domain)
**Identity Description**: Cancer-systems-biology researcher working on tumour heterogeneity and treatment-response determinants; published on entropy measures of tumour state and bulk/single-cell integration; reads for biological interpretability and cohort biology.
**Review Focus**:
  1. Biological anchoring claims (EMT/stemness/DTP, AP-1 module, differentiation axis).
  2. Cohort biology: GSE25066 (breast-only) transfer test, purity confounding interpretation, single-cell construct lineage (NetITH vs NetITH_E).
  3. Whether the Shannon-vs-NetITH GSE25066 result is engaged biologically rather than only statistically.
**Will particularly care about**: whether the paper's "effective dimensionality" interpretation is supported, and whether the census's Shannon finding changes the biological story.
**Possible blind spots**: may forgive statistical stringency details; compensated by R1.

### Reviewer Configuration Card #4
**Role**: Peer Reviewer 3
**Display role**: Peer Reviewer 3 (Perspective)
**Identity Description**: Clinical-bioinformatics / biomarker-qualification researcher bridging computational descriptors and clinical deployment; focused on pre-specification, panel feasibility, and actionable translational paths.
**Review Focus**:
  1. Clinical deployability claims (≥5,000 genes; panel infeasibility) and surrogate strategies.
  2. The four-test protocol as a pre-qualification standard for translational groups.
  3. Concrete next-step designs (uniform-treatment cohorts, pre-specified endpoints).
**Will particularly care about**: whether "not a biomarker" honesty is matched by concrete, actionable next steps rather than generic future-work statements.
**Possible blind spots**: may not scrutinize null-model mathematics; compensated by R1.

## Review Strategy Recommendations
- The paper's center of gravity has shifted from descriptor to protocol — all seats should evaluate both claims separately.
- The census (SI-N20) is the paper's most consequential new evidence and its most double-edged: R1 should stress-test its design; DA should stress-test its framing.
- Prior machine audit findings (cover-letter figure count 5→6, SI mapping table 24→26) are metadata items for the EIC seat, not panel re-derivation.
