# Figure 2 + caption — CNS figure review (2026-12-29)

**Verdict: REVISE** (not yet PASS)

Reviewed: `results/figure_review/FigureReviewAtlas.pdf` p. 3 / `results/submission/figures/Fig2_drug_response_clinical.pdf` (173.9 × 189.8 mm) and the Figure 2 legend in `results/MANUSCRIPT_DRAFT.md:216–220`.

## Blocking / high-impact fixes

1. **Caption is too long for a CNS-style legend (357 words; skill limit 280).**
   Trim it to ≤280 words by moving two historical/sensitivity passages to Results or SI:
   - Panel A: “The earlier 29-cancer per-unit specification is a sensitivity analysis shown in Supplementary Fig. 17 (RE HR=1.158 [0.917–1.462], p = 0.217; FE HR=1.149 [0.950–1.391], p = 0.152).”
   - Panel C: “an earlier top-300-gene/62-edge variant gave OR=1.27 (p = 0.13), a construction change (see Results).”
   Keep only the primary specification, n/events, effect measure, CI type, test, and the reference to SI.

2. **Panel A annotation nearly touches the pooled diamond/CI.**
   The `RE HR=1.029 [0.987–1.072], p = 0.171; I²=0.0%` annotation bbox begins at y≈310.84 pt; the pooled error bar/vertical line ends at y≈310.75 pt (≈0.1 pt clearance). `audit_pdf_print` flags `line_through_text` for this string. Move the annotation down by ~6–8 pt or increase the lower `ylim` margin.

3. **Caption/figure inconsistency in Panel B colour wording.**
   Caption says “Pathway-level boxplots (dark green, #244E45; median and interquartile range)”, but the boxes are drawn with `alpha = 0.55` over white, so the displayed fill is not #244E45. Either:
   - describe it as “green (#244E45, 55% opacity)”, or
   - raise the fill alpha / change the caption hex to the actual displayed colour.

4. **Caption typo/formatting in Panel C.**
   `fixed-network logistic-regression odds ratio (OR; per SD) =0.86` reads as an incomplete/ambiguous phrase. Use `OR = 0.86 [0.64–1.14], p = 0.29` (and use spaces around `=` consistently for HR, OR and I²; currently the caption mixes `HR=`, `OR=`, `I²=` with `p =`).

## Additional polish

5. **Panel C/D share the same unit but use different y-axis maxima** (C 0–30%, D 0–40%). Set both to a common 0–40% range or clearly state that scales differ; otherwise the side-by-side bar heights invite an invalid direct comparison.
6. **Define “7/20 protective” in Panel A.** The subtitle is not explained in the caption. Either add “7/20 had HR < 1” to the legend or remove the phrase from the artwork.
7. **Panel B legend notation** uses `FDR<0.05` / `FDR≥0.05`; for consistency with the rest of the submission use `FDR < 0.05` / `FDR ≥ 0.05`.

## Technical audit

- `audit_pdf_print`: page_count 1, Type 3 = 0, `text_collisions = []`, `errors = []`; one advisory `line_through_text` warning at the Panel A annotation.
- No text overlap detected in panel titles, axes, legends, bar labels or OR annotations.
- Panel titles A/B and C/D share baseline y positions; A/C and B/D left edges align (x≈9.7 / 258.7 pt).
- `check_legend_completeness`: has sample size, dispersion and statistical test, but 357 words > 280-word warning.
- Current p-value notation is already consistent with the Patterns style: `p = ...`, `p < ...`, `p ≥ ...`, and `× 10` superscripts.

## Resolution applied (2026-12-29)
- Caption trimmed 357 → 269 words; historical sensitivity/variant text moved out of the legend.
- Panel A annotation moved down and given a white label background; the dashed null line is masked behind the label. It remains an advisory `line_through_text` PDF-geometry warning only.
- Caption now states the rendered boxplot fill as green (55% opacity; #244E45); Panel B FDR labels use spaced operators.
- Panel C legend text corrected to `OR = 0.86 [0.64–1.14], p = 0.29`; HR/OR/I² equal signs standardized in the figure annotations.
- Panels C and D now share a 0–42% y-axis range.
- Figure 2 artwork and caption rebuilt; Atlas and manifest regenerated; 32/32 consistency checks pass.
