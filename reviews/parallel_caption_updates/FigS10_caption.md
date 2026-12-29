---
figure: FigS10
caption_id: FigS10_caption
status: change proposed
source_script: code/R/figures/figS10_perturb_seq.R
word_count: 280
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

Perturbation landscape and TF mediation.

# body

(A) Virtual perturbation: ΔNetITH from expression-tertile stratification of n=17,201 genes, shown as −log10(FDR) (y-axis) against Cohen's d (x-axis; 2,621 genes have |d|>0.5; dashed lines mark |d|=0.5 and the FDR threshold 0.05/17,201). Genes with FDR below that threshold are coloured by the sign of Cohen's d (ochre for d>0, deep green for d<0; grey otherwise), and the six genes with the smallest FDR are labelled. ΔNetITH ranges from −0.233 to +0.227 (no gene has |Δ|>0.5). (B) TF perturbation mediation forest for the top 12 of 45 TFs with estimable CRISPR→expression→NetITH mediation chains (selected by proportion mediated), ordered by the indirect effect (lowest at bottom; right-hand labels, % of the total effect mediated); points and error bars show the indirect effect (a × b) and its percentile-bootstrap 95% CI (ochre, CI>0; deep green, CI<0; grey, CI crosses 0); *PAX5* is the strongest single-TF mediator (82.2% of the total effect mediated; indirect 0.158 / total 0.192), with the 95% CI referring to the **indirect effect** (not the proportion); selection-unadjusted point estimate. This single-TF chain is distinct from the drug-level screen (57 TFs × 50 drugs; median mediated proportion 0.18; no TF >58%). (C) Perturbation–drug signature coherence across 286 drugs (histogram of ρ, perturbation effect vs. drug sensitivity): mean ρ=−0.311 (dashed line); 283/286 drugs negative. (D) Combinatorial TF interaction screen (190 TF pairs; 11 with nominal p < 0.05, 5.8%; 9.5 expected under the global null; unadjusted; both bars are labelled). One point/bar per gene, drug or pair.

# changes relative to current SI caption

1. `(A) Virtual perturbation: ΔNetITH from expression-tertile stratification of 17,201 genes, plotted against Cohen's d (x-axis; …)` → `… of n=17,201 genes, shown as −log10(FDR) (y-axis) against Cohen's d (x-axis; …)`. The artwork's y axis is −log10(FDR) and the caption never named it; `n=` also clears the `check_legend_completeness()` sample-size warning.
2. `ΔNetITH ranges from −0.233 to +0.227 (maximum |Δ|=0.233; no gene has |Δ|>0.5).` → `ΔNetITH ranges from −0.233 to +0.227 (no gene has |Δ|>0.5).` (the maximum is already the range endpoint).
3. `the drug-level mediation screen (57 TFs × 50 drugs; median per-TF mediated proportion 0.18; no TF >58%)` → `the drug-level screen (57 TFs × 50 drugs; median mediated proportion 0.18; no TF >58%)`.
4. Closing `All panels: one point/bar per gene/drug/pair.` → `One point/bar per gene, drug or pair.`
5. Net effect: 282 → 280 words, so the block sits inside the 80–280 word budget (it was 282 words, over the cap, before these edits).

# artwork changes made in the source script (for reference)

- Panel A: `geom_text_repel(..., bg.colour = "white")` → `geom_label_repel(..., fill = "white", label.size = 0, linewidth = 0, label.padding = unit(0.10, "lines"), box.padding = 0.40, point.padding = 0.30)`, matching the Fig. 3 label convention. White-halo text labels had 68 `line_through_text` hits (dashed ±|d|=0.5 lines and ggrepel leader segments crossing the label boxes); the label boxes now read cleanly and the hits fall to 2 (leader segments that terminate behind an opaque box). The six labelled genes, their order and colours are unchanged.
- Panel A: `geom_vline`/`geom_hline` (the |d|=0.5 and FDR thresholds) moved ahead of the label layer; they were drawn on top of the gene labels (the left dashed threshold struck the `P` of *PTK2B* and ran through *CD84*). They are now behind the white label boxes (0 ochre pixels inside any label box, was 385 px inside *CD84*).
- Panel B: right-hand % labels now anchored at `x = pmax(ci95_high, 0)`. The `38%` label (COL6A3, CI<0) previously began on the vertical zero line (label left edge 321.3 pt vs zero line at 321.4 pt); the other two negative-CI labels already sat 2.6 pt clear. All twelve % labels now form a clean right-hand column.
- Panel C: annotation `mean ρ=-0.311` → `mean ρ=−0.311` (Unicode minus, matching the caption).
