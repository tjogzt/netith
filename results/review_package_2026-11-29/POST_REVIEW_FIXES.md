# Post-review fixes applied to the package

Date: 2026-11-29. This file records what was changed after the three reviewer reports and the
editorial forensic audit were frozen. The review package itself remains unedited; this is the
traceability note for the revision.

## Scientific/reporting changes
1. **Lineage-adjusted association (R1-M5).** New reproducible analysis
   `scripts/02_controls/run_lineage_adjusted_gdsc.py` (GDSC2 ln(IC50), 286 drugs; within-cancer-type
   rank residualization, partial Spearman; BH FDR) writes
   `results/gdsc/lineage_adjusted_drug_rho.csv`. Result: raw median rho=0.230 (277/286 FDR<0.05)
   vs lineage-adjusted median partial rho=0.052 (IQR 0.030-0.080), 267/286 positive, 5/286
   FDR<0.05. Updated in the abstract, Results, Table 1, SI-N3 and cover letter.
2. **Construction-selection caveat (R1-M1, R2-M3).** The abstract, Introduction and Limitations now
   state that all headline statistics are conditional on the adopted (outcome-chosen) construction
   and that selection-adjusted inference was not performed.
3. **Checklist de-scoped (R2-M2).** Renamed to a four-test *audit list* illustrated on this score;
   abstract, Introduction, Results, Discussion, title and cover letter now state that it is
   provisional and illustrated on one score, not a validated reporting standard. Added the
   ROC AUC=0.4 result and the note that the seven-member control panel calibrates direction
   detection rather than frozen-parameter transfer. "Gold-standard panel" -> "control panel".
4. **Operational meaning (R3-M1).** Added plain-language operational gloss in the Definition
   (spread-out vs concentrated spectrum; maximum attainable log2 239 ~ 7.9 bits; why GDSC and
   TCGA ranges differ) and a nomenclature sentence for the score variants.
5. **Abstract/Introduction accessibility and citations (R3-M2, F1).** Abstract rewritten with a
   plain question/finding; Introduction rewritten with named prior descriptors and citations.
   All 58 references are now cited (previously 11 were uncited and the Introduction had none).
6. **Single-cell attribution (R1-M2).** The outcome signal is now attributed to NetITH_E (a
   patient-level Shannon entropy, not the von Neumann score); the p-value is labelled as a
   Mann-Whitney p and the bootstrap interval as a d-interval; the "one pre-specified test"
   overclaim is removed.
7. **Replication overlap (R1-M3).** GSE72056 and GSE115978 are now stated to be constituent
   datasets of the discovery compendium; the cross-cohort checks are described as
   within-compendium localisations, and "no independent cohort" became "no external cohort".
8. **Null-model labelling (R1-M6).** Test 1 is labelled a joint topology+sign null; the
   rank-equalized construction is described as scale-free (preserves rank order, not
   amplitude-free); the expression-permutation control is no longer described as a drug-
   association control.
9. **Benchmark/census caveat (R2-M4).** Added a statement that the signalling-entropy benchmark
   uses a correlation-scaffold re-implementation and that census descriptors use a different
   scaffold, so the comparisons are illustrative rather than a matched benchmark.

## Packaging/compliance changes
10. Abstract 242 words; main text (Introduction, Results, Discussion, Methods summary)
    approximately 5,470 words excluding declarations, figure legends and references; the cover
    letter now states this honestly instead of "under 5,000".
11. Supplementary Figs S2 and S10 now have main-text citations; Supplementary Fig. S2 is cited in
    the Methods summary and S10 in the perturbation bullet.
12. SI packaging: Contents now lists Methods before Notes; SI-N21 moved from the SI Discussion into
    SI Methods; the SI self-containment sentence now distinguishes the rendered tables from the
    separate Supplementary Data tables.
13. Removed internal process labels from SI-N14; removed the stale correlation-threshold
    sensitivity sentence; added a caveat that the top-1,000-gene CV is optimistic (selection
    outside folds); added a cell-level p-value caveat and corrected the IMvigor multivariable
    outcome wording and the Table 1 TCGA label; corrected the Fig. 2B per-drug n wording; added
    the "pseudotime subset" clarification and the H/log2n data pointer; corrected the abstract
    "264/286" mixture to the lineage-adjusted partial-rho statement.
14. Title updated everywhere to "...with a four-test audit list for network-state scores".

## Machine verification after the revision
- `verify_consistency.py`: 23/23; canonical PDFs rebuilt: manuscript 21 pp, SI 43 pp, cover letter
  3 pp; zero missing glyphs; justified text; SHA-256 manifest regenerated (170 entries).
- Citation-closure audit: 58/58 references cited; no out-of-range citations.
- Remaining compliance gaps (documented, not fixable at this stage): no [dataset] reference
  entries yet (formatting stage) and the code Zenodo DOI is still pending (user deposit).


## 15. Construction-selection split-sample analysis (2026-12-05)

R1-M1 asked for selection-adjusted inference because the non-normalized construction and z-clip
threshold were chosen after inspecting the drug association. We added a repeated split-sample
analysis (`scripts/02_controls/run_construction_selection_splits.py`; outputs
`results/control/construction_selection_split.json`, `construction_selection_splits.csv`,
`construction_selection_scores.csv`) over five candidate constructions (signed z-clip ±2/±3/±4,
unclipped signed, unsigned ±3; 200 random 50/50 cell-line splits, seed 49) with a label-permutation
null passed through the same selection procedure (100 permutations × 5 splits = 500 null splits).
Selected-construction held-out median drug rho = 0.258 (95% range 0.219-0.305; 99.2% positive on
average), selection optimism -0.004, and selection-adjusted p = 0.002. The result was integrated
into Results ("Construction-selection sensitivity"), the Summary, the Limitations, Experimental
procedures and a new Supplementary Note SI-N28; the normalized-Laplacian choice is explicitly
excluded from the candidate set and remains documented in SI-N18.
