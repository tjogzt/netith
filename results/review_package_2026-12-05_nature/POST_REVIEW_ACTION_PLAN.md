# Nature-style review, point-by-point revision plan

Date 2026-12-05. Source review: `REVIEW_PACKAGE.md` (R1 to R3 plus synthesis). This plan maps
each frozen concern to a concrete action, a target file and section, an evidence requirement and a
priority. It does not itself change the scientific claims. Status values are:

- `done now` for consistency, wording or packaging fixes that can be made without new data or a
  scientific choice.
- `needs user decision` for changes that alter the paper's claims, scope or target-journal
  positioning.
- `needs new analysis` for items that require computation or a new dataset before the text can be
  changed.

## P0, consistency and accuracy fixes (done now)

1. **Package counts and SI ordering.**
   - Concern IDs: R1-m6, R2-m1, R3-m3.
   - Action: state 28 Supplementary Notes and 30 rendered Supplementary Tables in the main
     manuscript, SI Contents and cover letter; record that Table 28 is not used; move SI-N21 back
     into the SI-N1 to SI-N28 numerical sequence.
   - Targets: `results/MANUSCRIPT_DRAFT.md` "Supplemental information" paragraph;
     `results/submission/Supplementary_Information.md` Contents, SI Methods block and Notes
     sequence; `docs/COVER_LETTER.md` display-items line.

2. **Cover letter internal consistency and claim precision.**
   - Concern IDs: R1-M1, R2-m2, R2-m3, R3-m4.
   - Action: use one summary length (127 words); cite the primary per-SD survival estimate
     HR=0.953 [0.896 to 1.013], p=0.118 and label the 0.83 estimate as the earlier specification;
     qualify "survives split-sample selection" to the z-clip and sign-handling variants and state
     that the normalization choice lies outside the selection set; describe the CTRPv2 panel as a
     carry-over of GDSC-derived scores.
   - Targets: `docs/COVER_LETTER.md` "What we found", "Why Patterns", closing paragraph and
     Manuscript Information.

3. **Front matter wording aligned with the measured boundaries.**
   - Concern IDs: R1-M1, R1-m1, R2-M5, R3-M3.
   - Action: replace the Highlight claim that neither proliferation nor dispersion explains the
     score with the measured statement (does not exceed the dispersion baseline; attenuated by
     growth-rate correction); add the normalization-dependence clause to the Summary sentence on
     split-sample selection; state that the CTRPv2 panel uses carried-over scores.
   - Targets: `results/MANUSCRIPT_DRAFT.md` Highlights and Summary.

4. **Data science maturity statement scoped correctly.**
   - Concern IDs: R3-m5.
   - Action: separate the cross-domain evaluation claim for the descriptor from the single-arena
     illustration of the audit list.
   - Target: `results/MANUSCRIPT_DRAFT.md` "Data science maturity".

5. **Table 1 and Table 2 precision.**
   - Concern IDs: R2-m6, R3-m1.
   - Action: add the n.s. definition under Table 1; split the Test 1 cell in Table 2 into its
     null-test estimand and its z-clip/sign selection-adjusted estimand, and state which one the
     decision rule refers to.
   - Target: `results/MANUSCRIPT_DRAFT.md` Table 1 and Table 2.

6. **Survival specification consistency.**
   - Concern IDs: R1-M5, R3-m2.
   - Action: update SI-M4 to describe the primary per-SD unpenalised specification (20 cancer
     types, 7,822 patients, HR=0.953, two proportional-hazards violations) and retain the earlier
     26-type specification explicitly as a sensitivity analysis; align the statistical-assumption
     paragraph.
   - Target: `results/submission/Supplementary_Information.md` SI-M4 "Multi-Cancer Meta-Analysis"
     and "Statistical assumptions".

7. **Pre-specification timeline.**
   - Concern IDs: R3-m6.
   - Action: state in SI-N0 which choices were fixed before outcome inspection (the sensitivity
     menu and the analysis protocol) and which were made after observing the drug association
     (the choice of the non-normalized primary construction), cross-referencing the disclosure in
     the Definition and SI-N28.
   - Target: `results/submission/Supplementary_Information.md` SI-N0.

8. **Single-cell package wording.**
   - Concern IDs: R1-m4, R3-M6, R3-m8.
   - Action: replace the "abstract" cross-reference and the "two independent cohorts" wording;
     describe GSE120575 as external to the discovery compendium and GSE72056 as a constituent
     study, consistent with the main text.
   - Target: `results/submission/Supplementary_Information.md` SI-N11.

## P1, wording and navigation fixes that need light judgment (done now where safe, else flagged)

9. **Definitions and glossary.** R3-M2, R1-m7, R2-m7. Add an ITH and CollecTRI definition at first
   use, define construction, readout and panel once, gloss abbreviations in figure legends and
   define n.s. in Table 1. Status: the Table 1 n.s. definition is done now; the full glossary and
   legend rewrite is `needs user decision` because it changes the main text substantially.
10. **Focused-set node and edge table.** R1-m3. Add one reconciliation table of nodes and edges per
    dataset and construction variant. Status: `needs new analysis` (recount from the archived
    matrices) plus a short SI table.
11. **NER coefficient provenance.** R1-m2. Report the TF model and coefficients used for the NER-2
    ranking or restrict the ranking to TFs with defined coefficients. Status: `needs new analysis`
    (trace the archived model file).
12. **Nominal clinical results labelled exploratory.** R1-m5, R3-m4. Add exploratory labels and the
    number of outcomes tested for IMvigor210 OS and GSE20194 ER-positive. Status: `done now` if
    the labels are already in the body; otherwise `needs user decision` on interpretation.
13. **Reconstructability scope.** R1-M4. Report one common cross-validated metric for the single-TF,
    small-panel and expression-panel models on the same splits, and separate input coverage from
    explained variance. Status: `needs new analysis` (recompute metrics on shared splits).
14. **Audit-list calibration.** R1-M3, R2-M2, R3-M4. Either expand the positive arm, pre-specify
    the gates, apply the list to an independent score and a non-pharmacogenomic arena, or
    reposition the list as a byproduct. Status: `needs user decision` (scope and contribution).

## P2, scientific and positioning decisions

15. **Normalization inside the selection-aware analysis.** R1-M1, R2-M4, R3-M5. Rerun the
    split-sample procedure with the normalized Laplacian and the other structure-defining choices
    in the candidate set, or state in the title, Summary and cover letter that the association is
    construction-conditional and absent under the normalized construction. Status: `needs new
    analysis` for the rerun; text conditionalization can be done now (see P0 item 3).
16. **Independent-system evaluation of the drug association.** R1-M1. Evaluate the frozen score
    against a response panel that is independent of GDSC, or withdraw the "recurs" language and
    describe CTRPv2 as a carry-over. Status: `needs new analysis` for the panel; the wording fix is
    in P0 item 3.
17. **Matched-construction originality comparison.** R2-M1. Compare NetITH against at least one
    prior network-state descriptor on identical nodes, edges, weights and outcomes. Status: `needs
    new analysis`.
18. **Adoption-premise evidence.** R3-M1, R2-M3. Cite documented cases of network-state scores
    being adopted without characterization, or restrict the stated audience to descriptor
    developers and negative-results methodologists. Status: `needs user decision` (literature
    position and audience).
19. **Broad-readership framing.** R2-M3, R3-M1, R3-M2. Decide whether the submission targets
    *Patterns* as a data-science and reproducibility case study or a broader venue, and align the
    bigger-picture text, cover letter and claim strength accordingly. Status: `needs user
    decision`.

## Verified in this pass

- The four facts behind the consistency concerns were checked against the working files before
  editing: 27-note and 31-table counts in the main text and cover letter, the three summary word
  counts in the cover letter, the missing Table 28, and the SI-N11 abstract and independence
  wording.

## Execution log (2026-12-05)

The P0 consistency and accuracy fixes listed above were executed in the working files after the
review was frozen. The frozen snapshots and reports were not edited.

- Main manuscript: Highlight 3 replaced with the measured dispersion and growth-rate statement;
  Summary now reports the split-sample selection scope (z-clip and sign variants) and the
  normalization dependence, and labels the CTRPv2 panel as scored with the same GDSC-derived
  values; Data science maturity separates the descriptor evaluation from the single-arena audit
  list; Supplemental information counts corrected to 28 notes and 30 rendered tables; Table 1
  gains the n.s. definition; Table 2 Test 1 separates the null-test and selection-adjusted
  estimands; the transferable-contribution wording in the Summary is moderated to methodological
  contribution.
- Cover letter: one summary length (127 words) in all three places; primary per-SD survival
  estimate HR=0.953 [0.896 to 1.013], p=0.118, with the 26-type specification labelled as the
  earlier specification; split-sample statement qualified to z-clip and sign variants with the
  normalization choice explicitly outside the selection set; CTRPv2 described as scored with the
  same GDSC-derived values; counts corrected to 15 figures, 30 rendered tables and 28 notes; the
  proposed-contribution framing softened.
- Supplementary Information: SI-N21 moved back into the SI-N1 to SI-N28 sequence; SI Contents
  records the 30 rendered tables and the SI-N0 navigation note; SI-N0 now distinguishes the
  pre-specified sensitivity menu from the outcome-dependent choice of the primary construction;
  SI-M4 describes the primary per-SD unpenalised survival specification and retains the earlier
  26-type analysis as a sensitivity analysis; SI-N11 replaces the abstract cross-reference and the
  "two independent cohorts" wording with the compendium-constituent description.
- Rebuilt canonical PDFs after the edits: manuscript 24 pages, SI 51 pages, cover letter 3 pages,
  zero missing glyphs, consistency verifier 32/32, SHA-256 manifest regenerated (175 entries).

Remaining items P1 and P2 are unchanged and require new analysis or a user decision, as listed
above. The full Nature-style review remains in REVIEW_PACKAGE.md; this plan maps the frozen
concerns to the actions and their status.


## Execution log addendum (P1 and P2 normalization, 2026-12-05)

P1 items completed without new data:
- Glossary and abbreviations paragraph added to Experimental procedures, including the NetITH label
  provenance, definitions of construction, readout, panel and arena, and the key abbreviation list.
- Figure legends now define abbreviations at first use, and a lead line points to the glossary.
- Focused-set accounting table added to SI-M4, reconciling nodes and edges for the focused set,
  GDSC, TCGA, GSE25066, GSE20194, the single-cell primary and co-expression constructions, the
  selection dataset and the spatial co-expression variants; the main Definition points to it.

P2 normalization analysis started and completed for the construction-selection question:
- New archived implementation `scripts/02_controls/run_laplacian_normalization.py`; outputs
  `results/control/laplacian_scores.csv` and `laplacian_comparison_v2.json`. The primary
  construction reproduces the published NetITH values exactly (median drug rho=0.232, 286/286
  positive; CV 0.039; range 5.05-6.73 bits). The symmetric normalized Laplacian (degrees from
  absolute incident weights, eigenvalue clipping and renormalization) gives median rho=-0.124 with
  4/286 positive, CV 0.0014 and range 7.68-7.75 bits. The earlier ad hoc normalized summary
  (range 3.80-7.44, CV 0.019, rho=-0.127) is retained for provenance and marked superseded in
  SI-N18 and the main Definition.
- Extended split-sample selection: `scripts/02_controls/run_construction_selection_splits_full_menu.py`
  with six candidates (five previous plus normalized). Outputs
  `results/control/construction_selection_split_full_menu.json` and companion files. The normalized
  candidate is never discovery-best (discovery-half median rho mean -0.121, range -0.177 to
  -0.058). Selected-construction held-out median rho=0.258 (95% range 0.219-0.305), optimism -0.004,
  permutation null mean -0.003 (95% range -0.066 to 0.059), selection-adjusted p=0.002, identical
  to the five-candidate run.
- Text integrated: Results construction-selection paragraph, Summary, Limitations, Table 2 Test 1,
  SI-N28 (six-candidate description and results), SI-N18, SI-M4 and the cover letter now state that
  the normalized construction is inside the selection menu, is never selected, and remains a null
  construction. The association is therefore not an artefact of construction selection across the
  six variants but remains conditional on the construction family, because the normalized variant
  itself gives a null association.
- Rebuilt canonical PDFs: manuscript 26 pages, SI 52 pages, cover letter 3 pages, zero missing
  glyphs, consistency verifier 32/32.

Remaining P1 items that need new analysis or a decision: NER coefficient provenance,
reconstructability common-metric analysis, nominal-result exploratory labelling, full glossary in
figure-specific form if a journal checklist requires it. Remaining P2 items: independent-system
evaluation, audit-list recalibration or matched comparison, adoption-premise positioning and the
target-venue decision.

## Execution log addendum 2 (remaining P1 and P2, 2026-12-05)

- P1 reconstructability common metric: `scripts/02_controls/run_reconstructability_common_cv.py`;
  output `results/control/reconstructability_common_cv.json`. On identical five-fold splits,
  expression-based models explain little out-of-fold variance (JUN alone 0.030, four-TF panel
  0.039, top-200 genes 0.185, top-1,000 genes 0.237) whereas the archived TF-activity models
  explain more (JUN only 0.270, all-TF linear 0.521, 56-TF LASSO 0.525, random forest 0.470).
  SI-N7, the Results predictive-insufficiency bullet and the statistical-assumptions text were
  updated to distinguish faithful reconstruction from modest predictive signal.
- P1 NER provenance: SI-N10 and SI-N7 now describe the 60-TF TF-activity LASSO model
  (`scripts/03_drugs_ner/run_tf_combinatorial.py`; `results/depmap/tf_lasso_coefficients.csv`),
  the 20-TF search and the 6,175 = C(20,2)+C(20,3)+C(20,4) combinations. The earlier "4-TF model"
  attribution was corrected.
- P1 exploratory labels: IMvigor210 overall-survival result labelled nominal and exploratory in
  the Results.
- P2 independent expression/response panel: `scripts/02_controls/run_ccle_independent_panel.py`;
  `results/control/ccle_independent_panel.json`. CCLE RNA-seq (DepMap 18Q2 RPKM) and CCLE NP24
  response panel; 234 genes, 639 edges, 1,076 lines. Higher log10(IC50) and lower ActArea denote
  resistance. Results: median rho=0.065 for log10(IC50) (17/24 positive; 8/24 FDR<0.05) and
  median rho=-0.061 for ActArea (5/24 positive in the resistance direction; 8/24 FDR<0.05);
  CCLE-recomputed NetITH correlates with GDSC NetITH at rho=0.43 on 632 matched lines. Reported in
  Results and SI-N25 as a small, old, direction-consistency panel, not as independent confirmation.
- P2 matched-graph functional comparator: `scripts/02_controls/run_matched_graph_entropy.py`;
  `results/control/matched_graph_entropy.json`. A signaling-entropy-style random-walk entropy on
  the same absolute-weight graph gives median rho=-0.092 (11/286 positive; 180/286 FDR<0.05 in
  the negative direction) versus +0.232 (286/286) for NetITH, with construct Spearman -0.31. This
  is a same-graph functional comparator, not an external algorithm reimplementation. Reported in
  Construct Controls and SI-N20F.
- Adoption premise softened in The bigger picture from "often adopted" to "often proposed", with
  an explicit statement that documented adoption cases are not assembled.
- Remaining decisions and non-executable items are recorded in `POST_REVIEW_DECISIONS.md`:
  PRISM re-estimation (input matrix unavailable), audit-list calibration expansion, adoption
  literature search, venue choice and exact external prior-score reimplementation.

## Execution log addendum 3 (PRISM independent re-estimation, 2026-12-05)

- The PRISM 19Q4 secondary-screen replicate-collapsed logfold-change matrix was re-obtained from the
  Broad cell-health repository through its Git LFS objects (LFS oid a358beb9..., 91,620,551 bytes,
  SHA-256 verified; the figshare mirror returned 403). `scripts/02_controls/run_prism_independent_reevaluation.py`
  recomputes NetITH from CCLE RNA-seq under the frozen 239-gene construction and correlates it with
  1,448 PRISM compounds (554 PRISM rows mapped to CCLE lines). Outputs:
  `results/control/prism_independent_reevaluation.json` and
  `prism_independent_reevaluation_drugs.csv`.
- Results: independent re-estimation median rho=0.007 (784/1,448 positive; 2/1,448 FDR<0.05);
  carried-over GDSC scores on the same matrix median rho=-0.017 (560/1,448 positive; 0/1,448
  FDR<0.05); earlier archived log2AUC analysis median rho=0.002 (0/1,482 FDR<0.05). CCLE-recomputed
  NetITH correlates with GDSC NetITH at rho=0.43 on 633 lines. The independent re-estimation
  confirms the PRISM null and removes the carry-over limitation.
- Integrated in Results (drug-sensitivity paragraph), SI-N19 (new independent re-estimation
  paragraph and revised three-factor attribution preamble) and the cover letter.
- `POST_REVIEW_DECISIONS.md` updated: PRISM moved from "not executable" to completed; remaining
  decisions are audit-list calibration expansion, adoption-premise literature search, venue
  positioning and an exact external prior-score reimplementation.

## Execution log addendum 4 (remaining decisions, 2026-12-06)

- Audit-list calibration expanded: `scripts/02_controls/run_acceptance_calibration_expanded.py`
  and `results/control/acceptance_calibration_expanded/summary.json`. Panel 7 -> 11 members (four
  literature-positive, seven negative). Test 4 sensitivity 0.5, specificity 1.0 (exact-binomial 95%
  lower bounds 0.10 and 0.65); immune-cytolytic (OR 1.30, p=0.073) and HER2-amplicon (OR 0.91,
  p=0.52) did not transfer. Test-2 specificity among negatives 0.57. Test 3 not re-expanded because
  the per-sample purity matrix is unavailable. Manuscript and SI-N21 report the expanded panel and
  its failed positives honestly.
- Matched node/edge prior-score comparison: `scripts/02_controls/run_matched_sr_teschendorff.py`
  and `results/control/matched_sr_teschendorff.json`. Teschendorff signaling-entropy rate on the
  same 224-gene/613-edge CollecTRI set gives median drug rho=0.222 (286/286 positive) versus
  +0.232 for NetITH; construct Spearman 0.24. Reported in Construct Controls and SI-N20G; the
  positive association is shared with a signaling-entropy functional on the same scaffold, so the
  distinctive contribution is the boundary characterization and audit list.
- Adoption premise: bounded web search found no citable documented-adoption example; premise kept
  as "often proposed" with explicit statement that adoption cases are not assembled.
- Venue decision: stay with *Patterns*; Summary is 142 words (limit 150), front matter present, and
  the package is a bounded negative case study plus provisional audit list. A broader venue would
  need a stronger positive result despite the new independent-system and calibration evidence.
- Remaining open item: bit-identical external prior-score replication (the matched SR comparator
  shares nodes and edges but uses SR's own expression weighting). Recorded in
  `POST_REVIEW_DECISIONS.md`.

## Execution log addendum 5 (external SCENT pipeline, 2026-12-06)

- Checked out SCENT v1.2 (pinned commit 149687320240c34d5b4818e1d598730b1634e854, GPL-3; not
  vendored) and ran its published DoIntegPPI + CompSRana pipeline with the HPRD PPI net13Jun12.m on
  the GDSC expression matrix. Scripts: scripts/02_controls/scent_external/run_scent_external_pipeline.R,
  analyze_scent_external.py; outputs: results/control/scent_sr_gdsc.csv, scent_sr_drugs.csv,
  scent_external_pipeline.json.
- Result: 1,013 lines, 7,744-gene maximal connected HPRD subnetwork; SR 0.9029-0.9170 (CV 0.0022);
  median drug rho=-0.263 (13/286 positive; 268/286 FDR<0.05); SR-NetITH Spearman -0.19. The published
  external pipeline gives an opposite-sign, strong association on its own PPI scaffold, whereas the
  Teschendorff formula on the CollecTRI scaffold gives +0.222; the sign depends on the network
  scaffold.
- Integrated in Construct Controls, SI-N20H and the cover letter; decision memo updated (the
  external-pipeline replication item is closed, with the caveat that it is not a matched-graph
  replication).
