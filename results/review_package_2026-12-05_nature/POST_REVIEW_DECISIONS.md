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


## Completed in the "handle all remaining items" pass (2026-12-06)

**Audit-list calibration expansion (completed, with an honest negative result).** The control panel
was expanded from seven to eleven members: two added literature-positive signatures (immune-
cytolytic, HER2-amplicon) and two added transfer-negative lineage signatures (adipocyte,
keratinocyte). New script `scripts/02_controls/run_acceptance_calibration_expanded.py`; outputs
`results/control/acceptance_calibration_expanded/summary.json`. Test 4 sensitivity fell to 0.5 and
specificity stayed 1.0 (four positives, seven negatives; exact-binomial 95% lower bounds 0.10 and
0.65): the two original positives replicate, but the immune-cytolytic (OR 1.30, p=0.073) and
HER2-amplicon (OR 0.91, p=0.52) signatures do not transfer in GSE25066. Test-2 specificity among
the seven negatives was 0.57. Test 3 (purity) was not re-expanded because the per-sample purity
matrix is unavailable. The manuscript and SI-N21 now report the expanded panel with its failed
positives; the list remains explicitly provisional. This is the appropriate treatment: an
expanded calibration that is honestly weaker is more defensible than a two-positive calibration
presented as near-perfect.

**Matched node/edge prior-score comparison (completed).** The Teschendorff signaling-entropy rate
was reimplemented exactly as in the archived benchmark on the same 224-gene, 613-edge CollecTRI
set (`scripts/02_controls/run_matched_sr_teschendorff.py`;
`results/control/matched_sr_teschendorff.json`). It gives median drug rho=0.222 with 286/286
positive, versus +0.232 for NetITH, with construct Spearman 0.24. The positive association is
therefore shared with a signaling-entropy functional on the same scaffold and is not unique to the
spectral-entropy construction; the paper's distinctive content is the boundary characterization
and audit list. This is reported in the Results (Construct Controls) and SI-N20G. Caveat: the
comparator shares nodes and edges but uses SR's own expression weighting, so it is not a
bit-identical replication of a published SR pipeline.

**Adoption-premise search (completed with a decision).** A bounded web search for documented cases
of network-state/entropy scores being adopted as biomarkers before characterization did not produce
a citable example that could be added without expanding and renumbering the reference list. The
premise was therefore kept in softened form ("often proposed", with an explicit statement that
documented adoption cases are not assembled). Option A from the earlier memo is adopted. If a
future version targets a broader venue, a dedicated literature search would be needed.

**Venue positioning (decision made).** The package stays positioned for *Patterns* as a
data-science and reproducibility case study. Checks: the Summary is 142 words (Patterns limit 150);
the Bigger Picture, Highlights and Data Science Maturity declaration are present; *Patterns*
initial submissions do not require those front-matter elements, so the package is compliant either
way. A Nature-style target would require the independent-system and calibration evidence now in
hand but would still need a substantially stronger positive result; the current paper is best
positioned as a bounded negative case study plus provisional audit list.

## Remaining open item

**Bit-identical external prior-score replication.** The matched SR comparator shares nodes and
edges but not the published pipeline's expression weighting or scaffold. A full replication would
require the original SR implementation and its PPI scaffold; this remains open and is not necessary
for the current *Patterns* positioning.

## External signaling-entropy pipeline replication completed (2026-12-06)

The previously open item (bit-identical external prior-score replication) was addressed by running
the published SCENT pipeline itself on the GDSC panel rather than a reimplementation. SCENT v1.2
(GitHub `aet21/SCENT`, pinned commit 149687320240c34d5b4818e1d598730b1634e854, GPL-3, not
redistributed) was checked out; its `DoIntegPPI.R` and `CompSRana.R` were sourced and its HPRD PPI
`net13Jun12.m` loaded (8,434 genes). GDSC expression was mapped to Entrez IDs (17,201 genes mapped,
7,864 overlapping the PPI; the maximal connected subnetwork retained 7,744 genes and 1,013 cell
lines) and passed through the published functions.

Result: SR range 0.9029-0.9170 (CV 0.0022), median drug rho=-0.263 with 13/286 positive and 268/286
FDR<0.05; SR vs NetITH Spearman -0.19. The published external pipeline therefore detects a strong
drug association of opposite sign on its own PPI scaffold, whereas the Teschendorff formula on the
same CollecTRI scaffold gives +0.222. The sign and strength depend on the network scaffold, and the
positive NetITH association is scaffold-dependent rather than unique to the spectral-entropy
construction. Reported in Results (Construct Controls), SI-N20H and the cover letter; scripts and
outputs under `scripts/02_controls/scent_external/` and `results/control/scent_*`.

Caveat: this is the published pipeline on its own HPRD scaffold, not a matched-graph replication; a
bit-identical same-graph implementation of an external pipeline would require that pipeline's own
network and preprocessing, which are different by construction. The open item is therefore closed
to the extent it is scientifically meaningful for this paper.
