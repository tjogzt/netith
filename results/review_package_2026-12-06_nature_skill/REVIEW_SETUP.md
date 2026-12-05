# Review setup

**Review type**: reviewer-style assessment using the nature-reviewer skill, requested by the
corresponding author. This is not an editorial decision and says nothing settled about actual fit to
*Nature*.

**Review date**: 2026-12-06
**Source state**: commit 1a94789 plus an uncommitted AP-1 bulk cross-validation addendum present in the working tree; reviewers read the working-tree files.
**Target venue context supplied**: the manuscript is positioned for *Patterns* (Cell Press). The
review applies Nature-style criteria as requested.

## Input scope

Full manuscript, full Supplementary Information and cover letter:

- `results/MANUSCRIPT_DRAFT.md`
- `results/submission/Supplementary_Information.md`
- `docs/COVER_LETTER.md`

## Assessment boundary

The reviewers received text only. They could not inspect figure image files, source data, code
repositories, raw datasets, or external literature. They were instructed not to re-run analyses, not
to verify references externally, and not to invent experiments, citations, figure panels or line
numbers. Statements about figures therefore rely on figure legends and rendered table descriptions.
Conclusions that depend on code, raw data or external references are marked as not assessable where
relevant.

## Shared manuscript claim summary

The manuscript introduces NetITH, a clipped spectral entropy of a sample-specific signed Laplacian
built on a 239-gene CollecTRI transcription-factor-to-target prior. It reports a characterization
across GDSC, TCGA, neoadjuvant, immunotherapy, single-cell, spatial and additional pharmacogenomic
panels. The central reported findings are that the GDSC drug association is positive, largely between
lineages, readout-dependent, panel-dependent, not stronger than a same-gene expression-dispersion
baseline, attenuated by growth-rate correction, and construction-dependent. Clinical associations
are weak and construction-dependent. Independent PRISM re-estimation is null. A provisional four-test
audit list is proposed. The authors frame the work as a bounded characterization plus a provisional
audit list rather than a validated biomarker.

## Visible evidence base

The manuscript includes Results sections covering the score definition and construct controls, drug
sensitivity across GDSC, CTRPv2, PRISM and CCLE NP24, clinical associations, single-cell and spatial
analyses, NER hypothesis generation and the audit list. The Supplementary Information includes
methods SI-M1 to SI-M4, notes SI-N0 to SI-N28, discussion SI-D1 to SI-D3, figure legends and table
descriptions. The cover letter states the positioning and claimed contribution.

## Missing materials affecting confidence

- Figure image files and panel-level visual encodings.
- Source data files and code repository, including the pinned environment and checksums.
- Raw pharmacogenomic, TCGA, single-cell and spatial inputs.
- External literature needed to verify prior-work positioning independently.

## Reviewer emphasis briefs (defined before review, identical packet for all)

- **Reviewer 1**: claim-evidence and technical validity of the main quantitative chain. Weighted
  toward technical soundness, statistical rigor, reproducibility and claim moderation.
- **Reviewer 2**: originality, prior-work positioning and conceptual significance. Weighted toward
  originality, scientific importance and claim moderation.
- **Reviewer 3**: interdisciplinary readership and broad scientific significance. Weighted toward
  interdisciplinary readership, scientific importance, readability and data-resource quality.

## Isolation and freeze record

Three separate subagent contexts were used. Each received only the immutable packet, the source
files, the common report skeleton and its own emphasis brief. No reviewer received another report,
a shared concern ledger, or synthesis notes. Each report was returned independently and then saved
verbatim before any comparison:

- `R1_report.md` (Reviewer 1, saved from independent context)
- `R2_report.md` (Reviewer 2, saved from independent context)
- `R3_report.md` (Reviewer 3, saved from independent context)

The synthesis in `CROSS_REVIEW_SYNTHESIS.md` was generated only after all three reports were frozen.
