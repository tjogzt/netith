# Remaining Nature-style review items, decision memo

Date 2026-12-05. This memo records what has been executed, what cannot be executed with the
available local materials, and the decisions that remain. It is written for the authors, not for
the reviewers.

## Completed since the review

| Review item | Status | Evidence |
|---|---|---|
| P1 glossary, NetITH label provenance, figure-legend abbreviations | Done | Experimental procedures Glossary; legend lead line and glosses |
| P1 focused-set node/edge accounting | Done | SI-M4 focused-set table; main Definition pointer |
| P1 common cross-validated reconstructability metric | Done | `results/control/reconstructability_common_cv.json`; SI-N7 table; Results bullet rewritten to distinguish faithful reconstruction from modest predictive signal |
| P1 NER coefficient provenance | Done | SI-N10 and SI-N7 now state the 60-TF TF-activity LASSO model, coefficient file, 20-TF search and C(20,2)+C(20,3)+C(20,4)=6,175 combinations |
| P1 nominal clinical results labelled exploratory | Done | IMvigor210 OS in Results; GSE20194 ER-positive already labelled nominal in SI-N22 |
| P2 normalization inside selection-aware analysis | Done | Six-candidate split-sample analysis, selection-adjusted p=0.002; SI-N28 |
| P2 independent-expression/independent-response panel | Done, with caveat | CCLE NP24 panel: median rho=0.065 for log10(IC50) and -0.061 for ActArea (resistance direction), 17/24 and 5/24 positive; small 2009 panel, direction-consistency only; SI-N25 |
| P2 matched-graph functional comparator | Done, with caveat | Random-walk entropy on the same weighted graph: median rho=-0.092 (11/286 positive), opposite sign to NetITH; same-graph functional, not an external algorithm reimplementation; SI-N20F |

## Completed after the decision memo was first drafted

**Re-estimation against PRISM (completed).** The PRISM 19Q4 secondary-screen replicate-collapsed
logfold-change matrix and treatment metadata were re-obtained from the Broad cell-health repository
via Git LFS (LFS object a358beb9..., 91,620,551 bytes, SHA-256 verified) after the figshare mirror
returned 403. NetITH was recomputed from CCLE RNA-seq under the frozen 239-gene construction and
correlated with the PRISM response (1,448 compounds). Results: median rho=0.007, 784/1,448 positive,
2/1,448 at FDR<0.05; carried-over GDSC scores on the same matrix gave median rho=-0.017, 0/1,448 at
FDR<0.05; CCLE-recomputed NetITH correlated with GDSC NetITH at rho=0.43 on 633 lines. The
independent re-estimation confirms the PRISM null and removes the earlier carry-over limitation.
Files: `scripts/02_controls/run_prism_independent_reevaluation.py`,
`results/control/prism_independent_reevaluation.json`,
`prism_independent_reevaluation_drugs.csv`; integrated in Results, SI-N19 and the cover letter.

**Audit-list calibration expansion.** The current calibration has two positive and five negative
members. Expanding it requires new literature-established signatures with known transfer
directions and a suitable evaluation cohort. **Options:**
- A (recommended for *Patterns*): keep the list explicitly provisional and present it as a
  byproduct of the case study, as now; remove any remaining "transferable contribution" framing.
- B: add one or two further positive members (for example an immune or hypoxia signature with a
  literature-established direction in the same cohort) and report the calibration as exploratory.
- C: build a matched-scaffold benchmark against at least one external network-entropy
  implementation. This requires re-implementing that score on identical nodes, edges and weights
  and cannot be done from the packet alone.

**Adoption premise.** The Bigger-picture sentence has been softened from "often adopted" to
"often proposed", and the manuscript now states that documented adoption cases are not assembled.
**Options:**
- A (recommended): keep the softened wording and cite the method-proposal literature already in
  the Introduction; restrict the cautionary claim to proposed scores.
- B: perform a literature search for documented adoption or clinical use and add citations. This
  is a new evidence-gathering task, not a text edit.
- C: remove the broad premise entirely and restrict the stated audience to descriptor developers
  and negative-results methodologists.

**Venue positioning.** The package is formatted for *Patterns* and the cover letter argues that
fit. The three reviewers judged the *Patterns* fit more plausible than a Nature-style fit.
**Options:**
- A (recommended): keep *Patterns*, present the work as a bounded case study plus a provisional
  audit list byproduct, and answer the Nature-style concerns through the SI rather than by
  expanding the main claims.
- B: target a broader venue. This requires the independent-system result to be strengthened
  (PRISM re-estimation or a second expression/response panel), the audit list to be calibrated or
  repositioned, and the adoption premise to be documented.

**Exact external prior-score reimplementation.** The new matched-graph comparator addresses the
functional-specificity part of R2-M1, but it is a same-graph random-walk entropy, not a
reimplementation of a named external score. A full matched implementation remains open.

## Recommended next actions

1. Keep the current *Patterns* framing and the provisional audit-list positioning (option A in
   both blocks above).
2. Re-download the PRISM matrix if the work is to claim an independent re-estimation; otherwise
   keep the archived PRISM summary and the CCLE NP24 caveat.
3. Do not expand the audit-list calibration unless the venue decision changes; if it does, budget
   a separate analysis cycle.
4. Keep the softened adoption premise unless a dedicated literature search is commissioned.
