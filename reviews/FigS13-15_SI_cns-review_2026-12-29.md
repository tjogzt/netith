# Figures S13–S15 — CNS figure review (2026-12-29)

Scope: assigned SI figures only (`FigS13`, `FigS14`, `FigS15`); brief: `reviews/PARALLEL_SI_REVIEW_BRIEF.md`.
Reviewed against the `cns-figure-skill` v2.5 rubric (`audit_pdf_print`, `check_legend_completeness`), the SI captions in `results/submission/Supplementary_Information.md` (lines 548–558) and the three source scripts. All three scripts re-run; the console statistics match the submitted figures and the cached CSVs exactly (S13: EMT ρ=0.0281, n=1,013; mRNAsi ρ=−0.1407, p=1.99e−43, n=9,547; Fisher p=0.9634, OR=0.382, overlap 2/49, DTP-down 2/19; S14: All HR 0.914 n=5,836, Treated 0.845 p=0.081, Untreated 1.002, interaction p=0.536, 12 cancers, 4 KM groups; S15: Wasserstein 2.794→0.0018, KS p=1.0, 7 DCA cancers, uv n=3,175 / mv n=2,092).

## Verdicts

| Figure | Before | After | Main finding |
|---|---|---|---|
| S13 | REVISE (audit fail) | PASS | Panel D title second line overran the right page edge (`Text clipped by page edge`); legend order did not match the bar order and its swatches nearly touched; `ρ=`/`OR=` spacing; `n=` without thousands separators. |
| S14 | REVISE (advisory + data visibility) | PASS | Panel C: KICH treated HR (6.66) fell outside `xlim=c(0.2, 2.0)` so its label floated with no point, and 8/12 `ggrepel` labels were struck by the identity / HR = 1 reference lines (9 `line_through_text` hits). `HR=` spacing; `x` for `×`; % labels grazing error-bar caps. |
| S15 | PASS (minor) | PASS | `tau=0.20` / `Delta net benefit` written out instead of the caption's τ / Δ; script header named the wrong figure (S16). |

## FigS13 (`code/R/figures/figS13_emt_stemness.R`)

1. **Panel D title clipped by the page edge.** The significance key line `(*** p < 0.001; ** p < 0.01; * p < 0.05; ns p ≥ 0.05)` ended at x = 494.8 pt on a 493 pt canvas; `audit_pdf_print` returned `ok=False` with the clipping error. Removed that line (the stars are defined in the caption) and replaced it with a neutral descriptor `EMT, mRNAsi, EREG` so Panel D keeps the same two-line title block as A–C.
2. **Panel D legend order mismatch.** Legend read `EMT (GDSC) · mRNAsi (TCGA) · EREG (TCGA)` while the bars are `EMT · EREG · mRNAsi`, and the three swatch/label pairs were almost touching. Removed the legend (`guide = "none"`) — the x-axis labels already identify each bar.
3. **Panel D bottom margin.** `scale_y_continuous(expand = expansion(mult = c(0.14, 0.10)))` so the `ρ = -0.164 (***)` label sits clear of the panel edge.
4. **Notation.** `ρ=%.2f` → `ρ = %.2f` (A, B), `ρ=%.3f` → `ρ = %.3f` (D), `OR=%.2f` → `OR = %.2f` (C); `n=%d` → `n=1,013` / `n=9,547` (matches the caption; `format(..., big.mark=",")`).
5. No data, statistics, ordering or colours changed.

Audit after: `ok=True`, 173.92 × 134.76 mm, `type3_count=0`, `text_collisions=[]`, `line_through_text=[]`, warnings none; text 8.5/9.0 pt only.
Caption: `reviews/parallel_caption_updates/FigS13_caption.md` — 231 words (was 201), no cns warnings (was "no dispersion cue"). Edits: operator spacing, `p = 2.0 × 10⁻⁴³` aligned to the artwork, plus a sentence describing the previously undocumented OLS lines and the per-point sampling ("each point is one cell line or one TCGA primary tumour … shown without a 95% CI band").

## FigS14 (`code/R/figures/figS14_chemo_subset.R`)

1. **Panel C missing point.** The scatter used `coord_cartesian(xlim = c(0.2, 2.0), ylim = c(0.2, 2.0))`; KICH's treated HR is 6.658, so the KICH point was clipped while its `ggrepel` label remained (floating label, 10 of 12 points visible). HNSC/PAAD points also nearly coincide (1.335/1.597 vs 1.336/1.581).
2. **Panel C labels struck by reference lines.** The vertical dotted line at HR = 1 passed through the `BLCA`, `ESCA`, `HNSC`, `KIRP`, `LUAD` label boxes and the identity line through `PAAD`, `READ`; `audit_pdf_print` returned 9 `line_through_text` hits (the ninth, `E  NetITH HR in`, is the clipped extension of the diagonal and a geometric false positive).
   **Fix:** redrew Panel C as a paired log-scale dot plot — one row per cancer (ordered by treated/untreated HR ratio), treated = filled gold (`COL_GDSC`), untreated = open dark (`COL_NETITH`), joined by a grey segment, dashed line at HR = 1, `scale_x_log10` ticks 0.25–8. All 12 pairs now visible, no labels in the data area. Data and values unchanged (`chemo_per_cancer_results.csv` HRs).
3. **Panel A notation.** `HR=%.3f` → `HR = %.3f` (three labels).
4. **Panel B label clearance.** Percentage labels set `vjust = 0` so they clear the error-bar caps; title `NetITH x Treatment` → `NetITH × Treatment`.
5. No data, statistics or ordering changed.

Audit after: `ok=True`, 173.92 × 159.81 mm, `type3_count=0`, `text_collisions=[]`, `line_through_text=[]`, warnings none.
Caption: `reviews/parallel_caption_updates/FigS14_caption.md` — 137 words (was 123), no cns warnings (was "no dispersion cue"). Edits: `HR =` spacing; (A) `bars: 95% CIs` → `points: HR; error bars: 95% CI` (forest plot, not bars); (B) `95% CIs shown` → `error bars: 95% CI`; (C) describes the redesigned panel; colour word kept as `ochre` to match the rest of the SI.

## FigS15 (`code/R/figures/figS15_calibration.R`)

1. **Notation.** Panel B title `B  DCA: delta net benefit vs treat-all (tau=0.20)` → `B  DCA: Δ net benefit vs treat-all (τ = 0.20)`; x axis `Delta net benefit (…)` → `Δ net benefit (…)` (matches the caption's Δ / τ; Arial has both glyphs, no font fallback added).
2. **Script header.** `figS16_calibration.R — Supplementary Figure 16` → `figS15_calibration.R — Supplementary Figure 15` (comment/usage only; the file already produced `FigS15_calibration_dca_nomogram`).
3. Nothing else changed; the figure was already audit-clean.

Audit after: `ok=True`, 173.92 × 69.85 mm, `type3_count=0`, `text_collisions=[]`, `line_through_text=[]`, warnings none.
Caption: `reviews/parallel_caption_updates/FigS15_caption.md` — 108 words, no cns warnings; edits: `τ=0.20` → `τ = 0.20`, `labeled` → `labelled`, colour word kept as `ochre`.

## Files changed

- `code/R/figures/figS13_emt_stemness.R`
- `code/R/figures/figS14_chemo_subset.R`
- `code/R/figures/figS15_calibration.R`
- `results/figures/r/FigS13_emt_stemness_dtp.{pdf,png}`, `FigS14_treatment_stratified.{pdf,png}`, `FigS15_calibration_dca_nomogram.{pdf,png}` (+ regenerated `results/figures/r/panels/` exports)
- `results/submission/figures/FigS13_emt_stemness_dtp.{pdf,png}`, `FigS14_treatment_stratified.{pdf,png}`, `FigS15_calibration_dca_nomogram.{pdf,png}` (byte-identical to the `results/figures/r/` outputs)
- `reviews/parallel_caption_updates/FigS13_caption.md`, `FigS14_caption.md`, `FigS15_caption.md`
- This note.

No shared files (manuscript, SI captions, atlas JSON/build, manifest, git state) were modified; `results/figure_review/FigureReviewAtlas.pdf` was not rebuilt.

## Unresolved / notes for parent

- Caption changes are proposals only; apply them to `results/submission/Supplementary_Information.md` and rebuild the Atlas / manifest hashes for these three figures.
- `FigS13` Panel A/B superscripts `⁻⁴³` fall back to Helvetica-Bold (macOS Arial lacks U+207B/U+2074); same as Fig. 1 and Fig. S12 — a project-wide plotmath switch would be needed to remove the fallback.
- `FigS13` Panel C y axis keeps `-log10(p)` with an ASCII hyphen, consistent with the sibling figures.
- Colour vocabulary: `S14`/`S15` fill is `COL_GDSC` #D8B84C, which main Fig. 2 calls "gold" while the SI captions (S10, S11, S13, S14, S15) say "ochre"; left as `ochre` in the proposals for SI-internal consistency. Only normalise globally if desired.
- `FigS14` Panel C is now a paired dot plot; the caption proposal reflects that, but the Atlas/manifest titles for FigS14 may still read "treatment-stratified" (unchanged) — no caption title change needed.
