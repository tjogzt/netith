---
figure: FigS13
caption_id: FigS13_caption
status: change proposed
source_script: code/R/figures/figS13_emt_stemness.R
word_count: 231
warnings: []
has_sample_size: true
has_dispersion: true
has_stat_test: true
---

# title

Biological anchoring: EMT, stemness, and drug-tolerant persisters.

# body

(A) EMT score vs. NetITH (GDSC; n=1,013; ρ = 0.03, p = 0.37). (B) mRNAsi stemness vs. NetITH (TCGA; n=9,547; ρ = −0.14, p = 2.0 × 10⁻⁴³). (C) DTP-marker overlap with NetITH-correlated targets (volcano): in the DTP-up set (n=49), 2/49 overlap the top-decile |ρ| set (one-sided Fisher p = 0.96, OR = 0.38; no enrichment); all genes in grey, DTP-up genes in green, and DTP-down markers (n=19; 2/19 overlap the top-decile |ρ| set; Fisher p = 0.58, OR = 1.06) in ochre for comparison. The five most significant DTP-up genes (*KDM5A*, *MET*, *GDF15*, *SUZ12*, *IGFBP3*) and three most significant DTP-down genes (*MYC*, *E2F2*, *RAD51*) are labelled and coloured by category; DTP-up/down marker sets follow Sharma et al.[S40] and Ramirez et al.[S41]; two prespecified markers (*SOX2* and *DHFR*) were absent from the mapped GDSC expression matrix, leaving n=49 DTP-up and n=19 DTP-down. (D) Summary of anchoring correlations (EMT GDSC, mRNAsi, *EREG*/*EXPSS* ρ = −0.16); stars: *** p < 0.001, ** p < 0.01, * p < 0.05, ns p ≥ 0.05. In (A) and (B), each point is one cell line or one TCGA primary tumour and the gold line is the OLS fit, shown without a 95% CI band. NetITH captures regulatory-graph spectral dispersion rather than a plasticity pathway.

# changes relative to current SI caption

1. Operator spacing in the artwork style: `ρ=0.03` → `ρ = 0.03`, `ρ=−0.14` → `ρ = −0.14`, `ρ=−0.16` → `ρ = −0.16`, `OR=0.38` → `OR = 0.38`, `OR=1.06` → `OR = 1.06`.
2. `p = 2 × 10⁻⁴³` → `p = 2.0 × 10⁻⁴³` (matches the regenerated Panel B title).
3. Added: "In (A) and (B), each point is one cell line or one TCGA primary tumour and the gold line is the OLS fit, shown without a 95% CI band." The fitted OLS lines were drawn in both panels but never described; the sentence also states the error-bar convention and clears the `check_legend_completeness()` dispersion warning.
4. All numbers, gene lists, marker-set attributions and the closing claim are unchanged. 201 → 231 words.

# artwork changes made in the source script (for reference)

- Panel D title second line `(*** p < 0.001; ** p < 0.01; * p < 0.05; ns p ≥ 0.05)` removed: at 9 pt it ran past the right page edge (`audit_pdf_print` error `Text clipped by page edge`). The stars remain defined in the caption. A neutral descriptor line `EMT, mRNAsi, EREG` replaces it so Panel D keeps the same two-line title block as Panels A–C.
- Panel D legend removed (`guide = "none"`): it duplicated the x-axis labels, its order (EMT, mRNAsi, EREG) did not match the bar order (EMT, EREG, mRNAsi), and its swatches were nearly touching.
- Spacing `ρ=`, `OR=` → `ρ = `, `OR = `; per-panel `n=` annotations now `n=1,013` / `n=9,547` (matches the caption's thousands separators).
- Panel D y-scale expanded (`expansion(mult = c(0.14, 0.10))`) so the `ρ = -0.164 (***)` label sits clear of the panel edge.
- Known cosmetic leftover, not changed: superscripts `⁻⁴³` fall back to Helvetica-Bold because macOS Arial has no U+207B/U+2074 glyphs (same as Fig. 1 and Fig. S12; fixing needs a project-wide plotmath switch).
