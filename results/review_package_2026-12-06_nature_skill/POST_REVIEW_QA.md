# Post-review QA

## Context isolation

- Three separate subagent contexts were created, one per reviewer, with distinct names
  `nr3-r1`, `nr3-r2` and `nr3-r3`.
- Each received the same immutable packet (`/tmp/nature_review_packet_2026-12-06.md`), the same
  three source files and the same report skeleton. The only variation was the declared emphasis
  brief.
- Each report was returned independently. No reviewer received another report, a shared ledger, a
  synthesis draft, or any hint about the other reviewers' concerns.
- The three reports were saved verbatim in separate files before any comparison. The synthesis was
  written only after all three files were frozen.

## Report freeze and preservation

| Report | Reviewer | Saved file | Size |
|---|---|---|---|
| Reviewer 1 | claim-evidence and technical validity | `R1_report.md` | 45 KB |
| Reviewer 2 | originality and prior-work positioning | `R2_report.md` | 39 KB |
| Reviewer 3 | interdisciplinary readership and significance | `R3_report.md` | 40 KB |

The reports were not edited after comparison. Duplication and disagreement were retained as
evidence of independent review.

## Severity and blocking calibration

- Reviewer 1: 10 Major Concerns, 3 of them blocking (R1-M1, R1-M7, R1-M8), and 13 Minor Comments.
- Reviewer 2: 7 Major Concerns, 1 of them blocking (R2-M3), and 13 Minor Comments.
- Reviewer 3: 6 Major Concerns, none blocking, and 11 Minor Comments.
- Minor Comments are not marked blocking in any report.
- The synthesis treats CB1 (external-system transfer and cross-cohort construction comparability)
  as the only consensus blocking concern. It records R1's blocking audit-list calibration as a
  non-consensus blocking judgment and explains the disagreement explicitly.
- The reports disagree about whether the bounded descriptive case remains viable without the broad
  transfer framing. The synthesis preserves this disagreement rather than averaging it away.

## Evidence anchoring and spot checks

- Every Major Concern and Minor Comment in the three reports carries a claim pointer and an
  evidence pointer to a manuscript section, figure, table or short quotation. References to figure
  images rely on legends and rendered table descriptions and are bounded accordingly.
- The synthesis was asked to ground itself in the frozen reports plus the supplied source files.
  Several reviewer-flagged internal inconsistencies were spot-checked in the current files and
  confirmed present, including the take-home message's "seven expression signatures" against the
  eleven-member panel, "five z-clip/sign constructions" against six candidates, the PRISM 403
  placeholder in SI-N16 against the re-obtained PRISM matrix in SI-N19, the Code Ocean placeholder
  link, the "reviewer-requested" and "post-review supplement analyses" labels in the SI, and the
  prospective Zenodo and code-release statements.
- Other flagged numeric variants may reflect different subsets, contexts or pipeline versions and
  are labelled in the risk table as reporting-integrity risks rather than as proven contradictions.
- The reviewers were instructed not to invent locations, experiments, citations, datasets or
  figure panels. No such inventions are intended in the synthesis.

## Coverage

- All three reports explicitly assess originality, scientific importance, interdisciplinary
  readership, technical soundness and readability for nonspecialists.
- The twelve-axis technical taxonomy was used as an internal coverage checklist rather than as an
  output quota. Not every axis is applicable or assessable, and the reports say so where relevant.
- No concern quota was imposed. Reviewer 3 legitimately reports no blocking concern for the bounded
  descriptive claims, and Reviewer 2 legitimately reports only one blocking concern.

## Non-invention and boundaries

- Figure image files, raw data, source data, code and external literature were not supplied.
  Assessment of those elements is marked not assessable.
- No reviewer was asked to draft a rebuttal or an editorial decision letter.
- The package does not assert a final decision or a settled fit to *Nature*.

## Style

- The reports follow the required skeleton and use stable concern IDs.
- Where a report retains dash punctuation in ordinary prose, it was left unedited to preserve the
  frozen report. The synthesis follows the packet style rules.
