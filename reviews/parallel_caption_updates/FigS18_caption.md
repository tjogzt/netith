---
figure: FigS18
caption_id: FigS18_caption
status: change proposed
word_count: 250
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

NER as hypothesis generation.

# body

(A) NER five-module workflow schematic (no data plotted): NER-1 (drug landscape) → NER-2 (TF search, 6,175 combinations) → NER-3 (ln(IC50)–NetITH slope ranking; predicted sensitization) → NER-4 (pathway Entropy Reduction Index) → NER-5 (DrugComb corroboration, 11 matched pairs). All outputs are hypotheses for prospective experimental testing.
(B) NER-2: predicted change in NetITH (ΔNetITH) distribution across 6,175 combinations of 20 preselected TFs (all 2- to 4-TF subsets of the 20 TFs with the most negative LASSO coefficients; all 6,175 predicted ΔNetITH values are negative; non-exhaustive). Each combination contributes one observation to the 50-bin histogram; LASSO coefficients are observational, not causal. The empty interval between −0.92 and −0.61 corresponds to JUN-containing (n=1,159) versus JUN-absent (n=5,016) combinations; it reflects the discrete 2–4 TF subsets of the 20 preselected TFs, not an axis break.
(C) NER-3: ln(IC50)–NetITH slope ranking (top 20 of 286 drugs by slope; one bar per drug; x axis is the ln(IC50)–NetITH slope, positive = higher ln(IC50) at higher NetITH, predicting sensitization upon NetITH reduction). Top-20 drugs span n=191–909 cell lines per drug; 284/286 drugs had positive slopes.
NER-5 was not plotted; DrugComb v1.4 concordance of the 11 matched predicted pairs (6/11 permissive, 1/11 strict; degree-matched permutation p = 0.75; 93% of 154 predictions novel to DrugComb) is reported in Supplementary Table 6 and SI-N10. All panels are descriptive; no statistical tests or error bars are shown.

# changes relative to current SI caption

1. Panel A closing sentence aligned to the artwork footnote: `All outputs are hypotheses requiring experimental validation.` → `All outputs are hypotheses for prospective experimental testing.`
2. Panel C heading and axis description: `IC50–NetITH slope` → `ln(IC50)–NetITH slope` (the source column `slope_ic50_per_netith` is a regression of LN_IC50 per unit NetITH; the caption already said `ln(IC50)` in the x-axis sentence).
3. Added `All panels are descriptive; no statistical tests or error bars are shown.` so `check_legend_completeness()` sees a dispersion cue for this descriptive figure (was the only warning: `No dispersion / center-and-spread cue detected`).
4. All numbers re-verified against `results/depmap/ner/ner2_tf_perturbation_search.csv` and `ner3_drug_sensitization.csv`: 6,175 = 190 (2-TF) + 1,140 (3-TF) + 4,845 (4-TF); all ΔNetITH negative (−1.449 to −0.021); JUN-containing n=1,159 (range −1.449 to −0.921) vs JUN-absent n=5,016 (range −0.614 to −0.021); 286 drugs, 284 positive slopes; top-20 n=191–909 and set identical to the top-20 by |slope|.

# artwork changes made in the source script (for reference)

- Panel C x-axis label: `IC50-NetITH slope` → `ln(IC50)–NetITH slope`, and the parenthetical `higher IC50` → `higher ln(IC50)`; no data changed.
- Re-ran `code/R/figures/fig04_ner_hypothesis.R`; copied `results/figures/r/Fig4_ner_hypothesis_generation.{pdf,png}` to `results/submission/figures/FigS18_ner_hypothesis_generation.{pdf,png}`.
