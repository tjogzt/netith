# Figure 1 caption — CNS figure review (2026-12-29)

**Verdict: REVISE (minor; caption content is scientifically sound, but needs style/sync fixes).**

Reviewed: Figure 1 caption in `results/MANUSCRIPT_DRAFT.md:210–214` and the Figure 1 page in `results/figure_review/FigureReviewAtlas.pdf` (p. 2).

## Required fixes

1. **Legend length is 285 words; the skill limit is 280.**
   Trim at least 5 words. The simplest edit is:
   - `Boxes and arrows illustrate the pipeline; no data plotted.` → `Schematic; no data plotted.`
   - Result: 279 words.

2. **Atlas caption is stale and has broken scientific notation.**
   Atlas p. 2 currently says `p = 1.5 × 1e-13` (instead of `p = 1.5 × 10⁻¹³`) and `show overlapping distributions` (instead of the manuscript's `largely overlap`). Rebuild the Atlas legend from the current manuscript caption, not the old hard-coded text.

3. **Markdown backticks are rendering as curly quotes in the PDF.**
   `including 9 duplicate `.1` rows` appears in the PDF as `9 duplicate ‘.1‘ rows`. Remove the backticks and write `including 9 duplicate .1 rows` (or explain the duplicate barcode rule in SI).

4. **Scientific notation / operator spacing.**
   - `[1e-12,1]` → `[10⁻¹², 1]` and add a space after the comma.
   - `z=3.35` → `z = 3.35`.

## Caption–figure synchronization check

- Panel A formula notation matches the artwork (`A + Aᵀ`, `ρᵢ`, `λᵢ`, `log₂`).
- Panel B n values and medians match the labels (GDSC n=1,013, median 5.70; TCGA n=11,069, median 5.64).
- Panel C n values and annotation match (tumour n=9,702, normal n=737; median 5.64 vs 5.60; p = 1.5 × 10⁻¹³).
- Panel D real/null labels and SD error bar match the artwork (`0.232` vs `0.127 ± 0.031`).
- No text overlap or clipping detected on the Figure 1 page; the current atlas page audit is clean.

## Not a blocker

- The `7/20`-level description and the 712/737 same-patient sensitivity sentence are informative; if space is needed, keep them and trim only the schematic sentence as above.

## Resolution applied (2026-12-29)
- Caption trimmed to 278 words (cns `check_legend_completeness`: no warnings).
- `[1e-12,1]` → `[10⁻¹², 1]`; `z=3.35` → `z = 3.35`; backticks around `.1` removed.
- Atlas Figure 1 legend now mirrors the current manuscript caption; Unicode superscripts are preserved (Atlas body font switched to DejaVu Sans to avoid missing glyphs).
- Main manuscript and Atlas rebuilt; 32/32 consistency checks pass; manifest 21 figures with no hash mismatch.
