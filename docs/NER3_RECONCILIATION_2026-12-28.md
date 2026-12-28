# NER-3 reconciliation record (2026-12-28)

**Purpose.** Formal reconciliation of the NER-3 drug-sensitization ranking used in
Figure 4C and SI-N10 against its source table.

**Source.** `results/depmap/ner/ner3_drug_sensitization.csv` (286 drugs; slope column
`slope_ic50_per_netith`). Figure script: `code/R/figures/fig04_ner_hypothesis.R`
(selects the first column matching `slope|sens`, then sorts descending and plots the
top 20).

**Reconciled numbers.**

| Check | Source calculation | Manuscript / figure statement |
|---|---|---|
| Top-20 drug coverage | `n_cells` among top 20 by `slope_ic50_per_netith`: 191–909 | top 20 span n=191–909 cell lines |
| Direction | `(slope_ic50_per_netith > 0).sum() = 284` of 286 | 284/286 slopes positive |
| n≥500 sensitivity | 270 drugs with n≥500; top-20 overlap with the unrestricted top-20 = 17/20 | n≥500 retains 17/20 (removes Tozasertib, Elesclomol, CHIR-99021; Gemcitabine first) |

**Notes.** The top five by slope are Tozasertib (3.79), Gemcitabine (3.31), BI-2536
(3.10), Elesclomol (3.09) and AZD5991 (2.91). `percent_ic50_increase` uses
`100 × (mean_high − mean_low) / |mean_low|`; it is not the ranking column. The NER-3
ranking is descriptive and hypothesis-generating, not causal evidence.

**Automated checks.** `scripts/08_tests/verify_consistency.py` asserts the three
numbers above against this CSV on every archive-mode run.
