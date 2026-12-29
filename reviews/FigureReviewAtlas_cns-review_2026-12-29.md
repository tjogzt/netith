# FigureReviewAtlas — cns-figure-skill review (2026-12-29)

**Verdict: PASS after rebuild** (structural blockers fixed; remaining notes are minor).

## What was checked
- Mode: Mode 1-style composite review document (cover + 21 figure pages), using the CNS figure-skill print/visual criteria: hierarchy, margins, caption sync, font embedding, white-space balance, clipping/overlap, palette consistency.
- File: `results/figure_review/FigureReviewAtlas.pdf` (22 pages).
- Manifest: `results/figure_review/FIGURE_MANIFEST.json` (21 figures).

## Structural findings (fixed)
1. **Stale figure taxonomy.** The pre-existing Atlas still described **4 main + 17 supplementary** figures and kept the NER figure as main Figure 4; it omitted the new **Supplementary Fig. 18**. This contradicted the current submission (3 main + 18 SI).
   - Fixed: removed main Figure 4; added Supplementary Fig. 18; cover, contents, footer, manifest and QA note updated to **3 main + 18 supplementary = 21 figures**; pages 2–22.
2. **Stale source path.** Build referenced `submission/figures` rather than the current `results/submission/figures`.
   - Fixed: Atlas footer, cover note, manifest paths and source hashes now point to `results/submission/figures`; 21/21 hashes match current source PDFs.
3. **Figure 3 caption was stale on the DepMap result.** It reported only 109/18,435 FDR<0.05.
   - Fixed: caption now states the unadjusted median-split result and the lineage-adjusted null: **0/18,435 FDR<0.05 after cancer-type fixed effects (SI-N7)**.

## Technical audit (current build)
- 22 pages: cover + 21 figure pages; 21/21 source PDFs present and hash-matched.
- Minimum rendered font span: **8.0 pt**; no spans below 8 pt.
- Type 3 fonts: **0**; embedded fonts: Arial Regular/Bold (Type0/ttf).
- `cns_fig1_kit.audit_pdf_print`: **no text collisions, no line-through-text, no warnings**; the only `errors` entry is the expected multi-page overflow warning from a single-figure auditor.
- Cover count/date/contents reconciled: **21 figures (3 main + 18 SI)**, pages 2–22, generated 2026-12-29.
- No clipping or overlap found in the cover/contents audit; caption/footer present on every figure page.

## Minor notes (not blocking)
- The Atlas cover uses a spaced hyphen in "NetITH - spectral-entropy…"; an en dash would be typographically cleaner.
- Footer and secondary metadata are light gray at 8 pt; legible in PDF but low-contrast in print.
- The source figures retain their own Arial/Matplotlib fonts; Atlas chrome is DejaVu/Arial as previously documented.

## Delivered changes
- `results/figure_review/FigureReviewAtlas.pdf` regenerated.
- `results/figure_review/FIGURE_MANIFEST.json` regenerated (21 entries; current SHA-256).
- `results/figure_review/FigureReviewAtlas_QA.md` refreshed for 2026-12-29.
