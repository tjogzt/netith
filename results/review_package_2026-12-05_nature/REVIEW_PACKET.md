# Immutable review packet

Prepared 2026-12-05. This packet is the only shared input for the three simulated Nature-style
reviewers. The three reviewers receive the same packet and the same common criteria, plus one
emphasis brief each, supplied separately in their task prompts. No reviewer may see another
reviewer's report, ledger, emphasis brief, or this packet's synthesis.

## Input scope

- Main manuscript: `MS_SNAPSHOT.md` (markdown source of the current manuscript, 10,304 words)
- Supplementary information: `SI_SNAPSHOT.md` (markdown source, 18,821 words; Supplementary
  Methods SI-M1 to SI-M4, Supplementary Notes SI-N1 to SI-N28, Supplementary Discussion SI-D1 to
  SI-D3, figure legends, table inventory, code map, contents)
- Cover letter: `CL_SNAPSHOT.md` (1,082 words)
- Frozen checksums: `INPUT_SHA256.txt` (SHA-256 of the three snapshots above)

Verify the checksums before starting. Do not read any other file in this directory or in the
repository. The review must be grounded only in these three files.

## Target and framing

- The cover letter addresses *Patterns* (Cell Press) as a research article. The manuscript is
  therefore formatted and positioned for a data-science and reproducibility audience.
- The user has commissioned a review against Nature-style criteria as implemented in this
  skill. Apply those criteria to the scientific case, and treat journal fit as a cautious,
  reviewer-style observation rather than an editorial decision.
- Reviewer recommendations are reviewer-style postures only. Do not write an editorial decision
  letter, do not state acceptance or rejection as a fact, and do not claim to make the editor's
  broad-readership judgment.

## Assessment boundary

- Textual review only. The manuscript's four main figures and the Supplemental Information
  figures are available only through their legends and the SI text; the rendered image files,
  numerical source data behind each panel, Supplementary Tables 1 to 31 (separate data files),
  the code repository and the data archive are not in this packet. Figure-specific and
  table-specific claims are therefore assessable only to the extent that the text and legends
  describe them. Mark such items `not assessable from the supplied material` rather than
  assuming a defect or a strength.
- No independent literature search is performed for this review. Novelty and prior-work
  assessments must rely on the manuscript's own description of prior work and its reference
  list, not on invented external studies or invented distinctions.
- The review covers the main manuscript, the Supplementary Information and the cover letter as
  one submission package. The cover letter is evidence for positioning and claims, not a place
  to find results that the manuscript lacks.
- The manuscript is a bounded, explicitly negative and descriptive characterization rather than
  a mechanism paper. Judge it on the case it actually attempts, while still applying the
  Nature-style importance and broad-interest axes.

## Shared manuscript claim summary (authors' claims, stated without adjudication)

1. NetITH is defined as a clipped spectral entropy (von Neumann analogue) of a sample-specific
   signed Laplacian built on a curated CollecTRI transcription-factor to target graph (239-gene
   focused set), with expression weights from reference-cohort z-scores. Variants are labelled
   NetITH_bulk, NetITH_coexpr, NetITH_cell and NetITH_E.
2. The score is computed and characterized across GDSC cell lines (n=1,013), TCGA pan-cancer
   samples (n=11,069), a CTRPv2 pharmacogenomic panel, PRISM, single-cell collections and
   single-section spatial transcriptomics.
3. The authors report that the drug-response association (higher NetITH with higher ln(IC50))
   recurs in GDSC and CTRPv2, is weak or absent for other readouts (GDSC AUC, PRISM), lies
   largely between cell lineages, is not explained by proliferation or doubling time, does not
   exceed a same-gene expression-dispersion baseline, and is not an artefact of construction
   selection among the tested variants (split-sample selection-adjusted p=0.002 reported).
4. The authors report that lineage-adjusted drug associations are much weaker than raw
   associations (median partial rho about 0.05), and that the association is sensitive to gene
   set, readout and panel.
5. Clinical associations are reported as weak, construction-dependent and inconclusive: TCGA
   survival (random-effects HR=0.83, p=0.12), a neoadjuvant cohort null (OR=0.86, p=0.29), and
   exploratory single-cell and spatial observations.
6. The authors report limited reconstructability: no single TF, gene or small panel reconstructs
   NetITH, and GDSC-trained coefficients do not transfer to the neoadjuvant cohort.
7. The transferable contribution claimed is a provisional four-test audit list for network-state
   scores (topology+sign null, scalar baseline, confounding, external-system transfer), with two
   provisional screening rules and two diagnostic tests, illustrated on NetITH and calibrated
   on a six-descriptor census and a seven-member control panel. The authors state it is
   illustrated, not validated, and not a reporting standard.
8. Reproducibility infrastructure is claimed: versioned code, checksums, reviewer archive,
   public data accessions and data/code availability statements.

## Visible evidence base

- Main text with Summary, Highlights, "The bigger picture", Data science maturity statement,
  Introduction, Results (five subsections), Discussion, Experimental procedures, declarations,
  figure legends, supplemental information pointer and reference list.
- Main tables rendered in the manuscript text (the audit-list table and the lineage/association
  table) and the figure legends for Figures 1 to 4.
- Supplemental Information text including Supplementary Methods, 28 Supplementary Notes,
  Supplementary Discussion, figure legends and table inventory.
- Cover letter describing the submission, claimed contribution, fit to *Patterns*, declarations
  and manuscript metadata.

## Missing materials affecting confidence

- Rendered main and supplementary figure images and the numerical source data for each panel.
- Supplementary Tables 1 to 31 as data files (only the inventory and descriptions are present).
- The code repository and frozen reviewer archive (mentioned but not included).
- Independent prior-art verification beyond the reference list and the authors' descriptions.
- Journal-specific submission metadata beyond the cover letter.

## Common Nature-style criteria (from the skill's local editorial source)

- Nature Articles are expected to report original scientific research whose main results and
  conclusions have not been published or submitted elsewhere.
- Nature Articles are expected to be of outstanding scientific importance.
- Nature Articles are expected to reach a conclusion of interest to an interdisciplinary
  readership.
- Editorial entry criteria used before external review are that results seem novel, arresting
  (illuminating, unexpected or surprising), and that the work has immediate and far-reaching
  implications. This initial judgement is not a reflection on technical validity or field-local
  importance.
- Referees are asked to indicate who would be interested in the new results and why, and any
  technical failings that need to be addressed before the authors' case is established.
- Readability for nonspecialist readers receives special attention. Highly technical work should
  explain the background and the effect of the results on the field clearly enough for readers
  outside the immediate specialty.

## Grounding rules

- Base every substantive judgement on the packet. Do not invent experiments, validations,
  controls, analyses, citations, prior studies, figure panels, table values, line numbers or
  reviewer identities.
- Use the manuscript's own headings, subsection titles, table and figure identifiers, SI note
  IDs (SI-M1 to SI-M4, SI-N1 to SI-N28, SI-D1 to SI-D3), or a faithful paraphrase of a claim as
  the pointer. If an exact location cannot be verified, write `location not provided`.
- If the material cannot settle a question, write `not assessable from the supplied material`
  or `AUTHOR_INPUT_NEEDED` instead of assuming a flaw.
- Distinguish explicitly between what is supported, what is weak, and what is not assessable.
- Separately assess all five source-grounded axes (originality, scientific importance,
  interdisciplinary readership interest, technical soundness, readability for nonspecialists)
  in every report, even when your emphasis brief weights one or two of them more heavily.
- You may load no external skill and no other files. Work only from this packet.

## Report skeleton (use exactly this section order and labels)

1. `Overall assessment`
2. `Who would be interested in the results, and why`
3. `Major strengths`
4. `Major Concerns`
5. `Minor Comments`
6. `Technical failings that need to be addressed before the case is established`
7. `Assessment against Nature-style criteria` (explicitly touch originality, scientific
   importance, interdisciplinary readership, technical soundness, readability for
   nonspecialists)
8. `Recommendation posture`

For every Major Concern use this shape.

```text
R{#}-M{#} [axis]
**Severity** Major
**Blocking** Yes / No
**Claim pointer** ...
**Evidence pointer** ...
**Concern** ...
**Why it matters** ...
**Resolution test** ...
```

For every Minor Comment use this shape.

```text
R{#}-m{#} [axis]
**Severity** Minor
**Affected element** ...
**Evidence pointer** ...
**Issue** ...
**Required correction** ...
```

- Use uppercase M IDs for Major Concerns and lowercase m IDs for Minor Comments. Keep IDs
  stable within your report.
- Use `Blocking Yes` only when the current evidence cannot establish a central conclusion until
  the concern is resolved. Minor Comments are never blocking.
- Do not impose a concern quota. If a tier has no grounded item, write
  `None identified from the supplied material`.
- The `Technical failings that need to be addressed before the case is established` line is a
  short roll-up that cross-references the `Blocking Yes` IDs. Do not duplicate the full prose.
- Keep the tone formal, direct and evidence-based. Severity comes from impact on the manuscript's
  case, not from hostile wording.
- Avoid em dashes, en dashes and colons as routine prose punctuation. Prefer sentence boundaries,
  commas, parentheses or short labelled lines. Keep necessary hyphens in compounds and in stable
  IDs such as R1-M1.
- Write as a reviewer, not as an author. Do not draft a rebuttal, an action plan or an editorial
  decision letter.

## Isolation and output

- You are one of three mutually blind reviewers. Write your complete report only to your assigned
  path (`R1_report.md`, `R2_report.md` or `R3_report.md`, given in your task prompt). Do not read
  or list any other reviewer's file, do not discuss the review with other agents, and do not
  reuse language from another report.
- Return the complete report text as your final message as well, so the frozen file and the
  returned text can be compared.
