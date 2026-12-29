# Editorial Decision — Patterns (Cell Press)

**Manuscript:** *NetITH: transcription-factor network entropy with lineage-, readout- and panel-dependent drug associations and a provisional four-test audit list*
**Article type:** Research Article
**Review date:** 2026-12-29
**Review mode:** full 5-seat panel
**Artifacts reviewed:** MANUSCRIPT_DRAFT.pdf (26 pp), Supplementary_Information.pdf (61 pp), Cover_Letter.pdf (3 pp), FigureReviewAtlas.pdf (22 pp)

## Panel provenance

Five role-separated seats were run in parallel with no peer-output exchange: Journal-Fit/EIC, Methodology (R1), Domain (R2), Perspective (R3), and fixed Devil's Advocate (DA). The EIC seat read the cover letter; the other four did not. The DA additionally read the prior internal citation/table audits and the argument-chain summary. All seats used the same model family; this is **role separation, not independent error processes**. The parent acted as field analyst and editorial synthesizer.

## Decision

# Major Revision

**Escalation clause.** If the revision only adds further caveats and does not either (i) reposition the contribution around the boundary/negative finding with a defensible, appropriately scoped checklist or (ii) validate the checklist on more than one network-state descriptor in more than one arena, the appropriate outcome is **Reject** (or an invitation to resubmit as a *Patterns* Perspective/Primer rather than a Research Article).

## Reviewer summary

| Seat | Role | Recommendation | Confidence |
|---|---|---|---:|
| Journal-Fit Reviewer | Patterns handling editor / data-intensive biomedical research | Major Revision, with escalation to Reject/Perspective | 4/5 |
| Reviewer 1 | Methodology / biostatistics / pharmacogenomics | Major Revision | 4/5 |
| Reviewer 2 | Cancer systems biology / network entropy | Major Revision | 4/5 |
| Reviewer 3 | Translational cancer genomics / clinical AI | Major Revision | 4/5 |
| Devil's Advocate | Fixed adversarial seat | Findings only — headline contribution invalid as currently framed | per finding |

All four scoring seats independently reached **Major Revision**. None recommended Accept. The DA's CRITICAL findings are adjudicated below; they do not require a different decision because the same defects are the blocking items in the Major Revision.

## What the panel agrees is strong

The manuscript is unusually candid and technically ambitious:

- Disclosure of the outcome-chosen non-normalized Laplacian and ±3 z-clip is explicit in the main text, Tables 3–4 and SI-N28.
- The negative and boundary evidence is reported rather than buried: lineage attenuation, readout/panel dependence, PRISM null under two expression sources, weak clinical associations, failed reconstructability, and the 0.4 AUC of the summed audit-list status.
- Construct controls are unusually comprehensive: directed/undirected topology+sign nulls, sign permutation, scalar baselines, purity/depth controls, 500 size-matched sub-networks, and a reimplementation of SCENT/signaling entropy that produces an opposite sign on its own scaffold.
- Reproducibility infrastructure (tagged release, Zenodo DOI, SHA-256 manifest, per-figure commands, Python/R concordance) is above field norm.
- The cover letter is calibrated and volunteers the negative calibration results.

The panel does **not** regard the negative result itself as a weakness. The problem is the claim structure around it.

## Consensus analysis

### Points of agreement (4/4 scoring seats unless noted)

1. **The audit list is the paper's claimed principal contribution, but its evidence base is not sufficient for the current framing.** The only calibration is an eleven-member panel of gene-expression signatures, not network-state descriptors; summed pass/fail status gives ROC AUC 0.4; Test 4 sensitivity is 0.5 with an exact-binomial 95% lower bound of 0.10; Test 2 specificity is 0.57; Test 3 specificity was 0.2 in the original panel. Two of the four tests are explicitly labelled "diagnostic (no validated gate)." The main text still presents an unqualified four-test list as the methodological deliverable.
2. **Test 3 omits lineage, the paper's own dominant confound.** Table 2 defines Test 3 as orthogonality to purity and depth only. Yet Results reports that lineage adjustment reduces the median drug association from ρ=0.232 to partial ρ=0.052 (5/286 FDR<0.05). Applied as written, the checklist would pass a lineage-driven descriptor on its confounding test. The paper's own transferability criteria already include "within-lineage residual association," so the checklist and the paper's logic conflict.
3. **The construction-selection claims are overstated or internally inconsistent.** SI-N28 reports that the selection procedure chose the unclipped signed construction in 99% of splits, ±4 in 1%, and **never the primary ±3 construction**; the normalized construction is null (median ρ=−0.124, 4/286 positive). Yet the Summary says the association "survives split-sample selection across z-clip, sign-handling and normalization variants (selection-adjusted p=0.002)". The p=0.002 is a label-permutation p through the selection procedure, not a global selection-bias correction, and SI-N0's statement that "none of the alternatives changes the main conclusions" is false for the normalized construction.
4. **The central construct claim needs tighter definition.** The implementation clips negative eigenvalues and normalizes by the **unclipped** trace, so the spectrum sums to 1+ε (ε=0 in 80.3% of GDSC samples; among affected samples median 1.97%, max 18.26%). The main text says "trace-normalised" without this caveat. A fully renormalized variant attenuates the association (0.232→0.157); the normalized Laplacian flips its sign. Calling the quantity a strictly well-defined von Neumann entropy is not supported without correction.
5. **The submission contains stale/inconsistent SI statements about the survival analysis.** SI-N22 calls a "26-cancer tertile meta-analysis" the "primary ... meta-analysis of the main text" (RE HR 0.827, I²=60%), but the main text's primary is the 20-cancer per-SD analysis (HR 1.029, I²=0.0%). The archived JSON also gives subgroup moderator F(4,15)=1.68, p=0.207 (main text), while SI-N22 reports F=2.93, p=0.056; SI also reports PH violations in 2/20 cancers while the archive records 1 (GBM). These are correctness-of-reporting defects.
6. **Prior network-entropy drug-response and ITH literature is missing.** The panel verified published prior work including Cheng et al. 2016 *BMC Syst Biol* (network entropy/heterogeneity/drug sensitivity), Kim et al. 2016 *PLoS One* (network-based drug-sensitivity prediction), Park et al. 2016 *Sci Rep* (intratumor heterogeneity by network entropy), Feng et al. 2021 *J Mol Cell Biol* (pan-cancer signaling entropy), and TF-activity frameworks (SCENIC/DoRothEA/VIPER). Their absence weakens the novelty positioning and prevents the paper from making its strongest interpretive move: prior positive network-entropy drug associations may be partly explained by the lineage effect shown here.
7. **The DSML 3 declaration is not aligned with the journal's definition or the paper's own limitation.** Patterns defines DSML 3 as rolled out/validated across multiple domains/problems; the manuscript says the audit list "has not been validated across domains" and "we do not recommend clinical adoption." The correct declaration is more likely DSML 2 (Proof-of-concept), or a carefully justified statement that DSML 3 applies to the descriptor but not the checklist.
8. **The paper needs affirmative, falsifiable claims rather than only hedges.** "Provisional" recurs throughout the front matter and conclusion. The panel asks for one or two concrete normative/falsifiable claims supported by the data, with the limitations attached to them.
9. **Display allocation and reporting need rebalancing.** NER (Fig. 4) receives a main figure although its validation is negative (1/11 strict, p=0.75); the audit list and its calibration (AUC 0.4; sensitivity 0.5; lower bound 0.10) receive no main figure. Tables 3–4 are QA/provenance logs that could be merged or moved to methods/SI. The title markets the NetITH brand while the finding is a boundary/negative result.

### Points of disagreement / editorial arbitration

**D1. Is the audited "26-cancer tertile" a CRITICAL correctness issue or a Major revision issue?**
- R1: CRITICAL — the primary survival estimand is not stable across the submission, and the SI asserts a non-existent main-text primary.
- EIC: not among its top two, but agrees the stale SI must be corrected.
- **Editor's resolution:** **Validated as a blocking correctness issue for the SI**, but the main-text survival result itself remains the 20-cancer per-SD null. It does not invalidate the primary paper result; it invalidates the SI's account of that result. Treat as a required correction (R3) rather than a Reject trigger.

**D2. Should the paper be a Research Article at all, or a Perspective?**
- EIC: if the audit list remains the principal contribution and is not validated, a Perspective/Primer may be the correct genre.
- R2/R3: retain as a Research Article only if the boundary/scaffold finding and the checklist are clearly separated and the checklist is scoped as a proposal.
- **Editor's resolution:** The empirical work is substantial and publishable as a Research Article **if** reframed around the boundary/negative finding and the provisional checklist is explicitly not a validated instrument. A revision that merely adds caveats will not satisfy the panel; the escalation clause applies.

**D3. Are the directional-uniformity and JUN-activity issues separate fatal flaws?**
- R1/R2/DA: yes, they undermine Test 2 and the "network context, not abundance" interpretation.
- EIC: not independently publication-threshold, but they matter to the audit list and construct claim.
- **Editor's resolution:** Treat as Major required revisions (R6), not independent Reject triggers. Remove directional uniformity from the differentiator list unless reported against its null (8% of null networks reach 286/286); rename the JUN edge-contribution quantity and reconcile it with decoupleR JUN activity.

## DA CRITICAL findings — visible adjudication

| DA finding | Editor's verdict | Evidence checked | Resolution |
|---|---|---|---|
| **DA-C1** Audit-list contribution unsupported by its only calibration | **Validated** | SI-N21: 11 gene-expression signatures, not network-state descriptors; AUC 0.4; sensitivity 0.5, LB 0.10; Test 2 specificity 0.57; Test 3 specificity 0.2; Tests 2/4 "no validated gate." | Blocking issue BI-1; see R1. |
| **DA-C2** Summary "survives ... normalization variants" contradicted by data | **Validated as written** | SI-N28: primary ±3 selected 0/200; normalized null ρ=−0.124; 99% unclipped, 1% ±4; p=0.002 is label-permutation. | Blocking issue BI-2; see R2. |
| **DA-C3** "Well-defined/stable" undermined by clipped-trace normalization | **Validated as a definitional/reporting defect** | SI-M4/SI-N18: spectrum sums to 1+ε; ε max 18.26%; renormalized variant 0.232→0.157; normalized variant flips sign. | Main text must disclose; choose/rename construction; see R2. Not an independent Reject trigger because the SI discloses it, but the main-text claim is inaccurate as written. |

## Blocking issues (must resolve)

### BI-1. The four-test audit list is not supported or operationalised as framed
The audit list is presented as the principal contribution, but (i) Test 3 omits lineage, the paper's dominant confound; (ii) Tests 2 and 4 are diagnostic with no validated gate; (iii) the only calibration uses gene-expression signatures rather than network-state descriptors; (iv) summed pass/fail status gives AUC 0.4 and Test 4 sensitivity 0.5 (lower bound 0.10); and (v) the TRIPOD/REMARK/PROBAST comparison and the concession that Tests 2–4 are adapted are quarantined in SI-N29 with no citations. Applied as written, the checklist would certify the very lineage-driven descriptor the paper concludes is not transferable.

### BI-2. Construction-selection and definition claims are overstated
The primary ±3 construction was never selected in 200 honest splits; the normalized construction is null and flips the sign; the Summary's "survives ... normalization variants" and SI-N0's "none of the alternatives changes the main conclusions" are misleading; the selection-adjusted p is a label-permutation p; and the main text does not disclose the unclipped-trace normalization/clipped mass. The paper must either choose a properly specified construction and report the selected variant, or explicitly frame the result as an outcome-chosen case study with the normalized null as a co-primary boundary.

### BI-3. SI survival estimates are internally inconsistent
The SI asserts a 26-cancer tertile "primary main-text" result that does not exist in the main text, and reports subgroup/PH numbers that disagree with the archived JSON and main text. A reader cannot determine which analysis generated the Summary/Table 1 survival row. Correct all stale statements and add a table of every archived TCGA meta-analysis with specification, timing, HR, CI, p and I².

## Required revisions

**R1. Reframe the audit-list contribution and either validate or downgrade it.**
- Move the TRIPOD/REMARK/PROBAST comparison and the "Tests 2–4 adapted" concession into the main text with citations.
- Add lineage/tissue-of-origin adjustment as a required Test 3 item (and readout/panel consistency as separate reporting/test item); reorder the list around the failure modes this study actually found.
- Report the full per-test calibration matrix (sensitivity and specificity for each test, both panels); label Tests 2 and 4 as diagnostics, not gates.
- Either validate the checklist on ≥2 independent network-state descriptors in ≥2 arenas with pre-specified rules, or rename it a "proposed reporting/audit checklist" and remove "for evaluating any network-state descriptor" from the title/front matter.
- Acceptance: no claim of a validated four-test instrument; every calibration number reported; Test 3 includes lineage; main text cites the reporting frameworks.

**R2. Correct the construction-selection and normalization claims.**
- Rewrite Summary, SI-N0 and Table 4 to state: primary ±3 selected 0/200; 99% unclipped / 1% ±4; normalized construction null (ρ=−0.124; 4/286); selection p=0.002 is a label-permutation p through the procedure, not a selection-bias correction.
- Disclose in the main text that clipping occurs before normalization by the unclipped trace (ε distribution; max 18.26%) and that the renormalized variant attenuates to 0.157; either adopt a mathematically proper construction or explicitly define the selected one as a clipped-spectral approximation.
- Reconcile Table 4's adoption rule with SI-N28's ranking (why ±3 was retained if unclipped/±4 score higher).
- Acceptance: front matter and SI-N0 no longer imply robustness to normalization; main-text definition matches code.

**R3. Reconcile the primary survival analysis and all stale SI numbers.**
- Add a table of all archived TCGA meta-analyses (26-cancer tertile, 29-cancer per-unit, 20-cancer per-SD, 20-cancer tertile) with k, n, events, coding, estimator, HR/CI/p/I² and date; state the primary and timing transparently.
- Correct SI's "primary 26-cancer tertile of the main text," PH violation count/cancers, and subgroup F/hematologic HR to match the archived JSON/main text.
- Acceptance: one unambiguous primary estimand; all SI numbers match archive; no phantom main-text result.

**R4. Add the missing prior literature and sharpen novelty.**
- Cite and discuss prior network-entropy–drug-response/ITH work (at minimum Cheng 2016, Kim 2016, Park 2016, Feng 2021) and TF-activity frameworks (SCENIC, DoRothEA, VIPER); explain what is new: construction-level boundary audit, lineage/readout/panel controls, scaffold/sign dependence, and a candidate checklist.
- Acceptance: Introduction/Discussion position the work against this literature; no claim that prior scores were uncharacterized.

**R5. Correct the DSML declaration and cover letter.**
- Change to DSML 2 (Proof-of-concept) unless the authors can justify DSML 3 for the specific object claimed; align the cover letter and main text; state that the audit list is not validated/in use.
- Acceptance: DSML wording and justification match the journal's published definition.

**R6. Scope and clarify the construct/irreducibility claims.**
- Rename "no single gene or small panel reconstructs it" to "no single gene or small expression panel reconstructs it faithfully"; state that TF-activity R² values are within-construction components, not independent predictors; report out-of-fold all-TF activity if feasible.
- Reconcile the JUN edge-contribution index with decoupleR JUN activity (they are different quantities); remove "directional uniformity" as a differentiator unless reported against its null (8% of null networks reach 286/286).
- Add within-lineage/lineage-adjusted versions of the DepMap/CRISPR convergence analyses, or explicitly discuss the B-cell lineage confound; report CIs for headline median ρ/partial ρ/ΔR².
- Recompute the 239-gene focused set on a reference independent of the single-cell compendium used for the NetITH_E outcome contrast (or explicitly state the circularity and its likely upward bias); keep the single-cell association exploratory.
- Acceptance: claims are scoped to what was tested; no lineage-confounded "irreducibility" language; numeric definitions reconciled.

**R7. Rebalance display items and reporting.**
- Consider moving NER to the SI (or mark its failed validation prominently) and giving the audit list/calibration a main figure; merge or move Tables 3–4.
- Reconcile numeric variants: 0.230/0.232/0.235; 276/277 FDR calls; null means 0.127 vs 0.140 with design labels; edge counts 415/658/613; cover-letter word count 8,200 vs checklist 7,787/6,413.
- Acceptance: one primary value per estimand; differences labelled by design/pipeline; cover letter matches checklist.

## Suggested revisions (should fix)

- Retitle around the finding rather than the brand; the current title is at the 145-character ceiling and "NetITH" is not an acronym.
- Replace generic "provisional" repetition with one or two affirmative falsifiable claims (e.g., "a network-state descriptor whose association is not evaluated against a degree-preserving topology+sign null, a same-gene dispersion baseline, and an external system should not be interpreted cross-system").
- Report per-test calibration in a main table, not only SI-N21.
- Correct dataset landing URLs (GDSC 410; PharmacoDB 503) and give exact 10x dataset identifiers.
- Correct the cover letter's word-count paragraph.

## Revision roadmap

- [ ] **R1** Reframe/validate audit list; add lineage; move reporting-framework comparison to main text.
- [ ] **R2** Correct selection/normalization claims and main-text definition.
- [ ] **R3** Reconcile survival estimands and stale SI numbers.
- [ ] **R4** Add prior network-entropy/TF-activity literature and novelty positioning.
- [ ] **R5** Correct DSML and cover letter.
- [ ] **R6** Scope construct/irreducibility claims; reconcile JUN/directional uniformity; add lineage-adjusted analyses and CIs.
- [ ] **R7** Rebalance display items; reconcile numerical variants and cover-letter counts.
- [ ] Suggested: retitle, add affirmative claims, fix URLs, report per-test calibration.

## Closing

The panel found a technically serious, unusually transparent case study with a real negative/boundary result and a strong reproducibility package. The manuscript is not rejected because the empirical work is substantial and the defects are largely in claim calibration, checklist specification and internal reporting. However, the central methodological claim is currently ahead of its evidence. A successful revision should either earn the audit-list claim through broader validation or reposition the paper as a boundary/negative case study with a candidate checklist. If the revision only adds caveats, the escalation clause applies.

## Attached reviewer reports

- `02_EIC_report.md`
- `03_R1_methodology_report.md`
- `04_R2_domain_report.md`
- `05_R3_perspective_report.md`
- `06_DA_report.md`
