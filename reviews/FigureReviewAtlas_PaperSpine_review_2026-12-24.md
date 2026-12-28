# PaperSpine Figures review — NetITH FigureReviewAtlas

- **Review mode**：`paper-spine-figures`，review-only；未修改 Atlas。
- **Object**：`results/figure_review/FigureReviewAtlas.pdf`（21 pages：1 cover + 20 figure pages）
- **Context**：NetITH *Patterns* submission；figures 1–4 and S1–S16；all 20 source PDFs at 17.4 cm width.
- **Inspection**：all 21 pages' text/bounding boxes; rendered page 1 (cover), page 2 (Figure 1), page 21 (Figure S16); source footers/dimensions; SI legend and `k562_gwps_bulk_kd_calibration.json` for numeric cross-check.

## Verdict

**Good visual contact sheet, not yet a polished review atlas.** Figure order, headers, source paths and vector reproduction are clean, and the new 17.4 cm Figure S16 is included. The main gaps are: (i) the atlas has no captions or panel maps despite being called a *review* atlas; (ii) all figures are placed on fixed A4 portrait pages, leaving 50–80% blank space on many pages; (iii) page 21 exposes a real figure-to-caption numeric mismatch for Figure S16. These are repairable without changing figure science.

## Findings

### F1. MAJOR — “Review atlas” currently provides no caption, panel map, or review checkpoints

**Location**: all figure pages, e.g. p. 2 (Figure 1), p. 21 (Figure S16).

**Observed**: each figure page contains only the figure number/title, the embedded artwork and a source-path footer. The cover states that the atlas “does not replace the full figure legends or the source data,” but there is no one-line panel map, no key sample size/statistic, no legend pointer and no review prompt. A reader must leave the atlas to understand what panels A–D test.

**Why it matters**: the stated purpose is “visual review before submission”; a review atlas needs enough decoding to inspect each figure without switching to the 56-page SI. A pure image contact sheet is useful, but it should be named as such or augmented. The prior CRNCR FigureReviewAtlas included a short panel map and points to check; this one does not.

**Required recommendation**: add a compact caption/panel map per page (2–4 lines: panels, n, unit, key comparison, legend pointer) and optionally a one-line “check before submission” note; or explicitly sub-title the document “Figure contact sheet” if no captions are intended.

**Confidence**: high (structural observation).

### F2. MAJOR — fixed A4 portrait pages waste most of the canvas for short figures

**Locations/measurements**:
- p. 2 / Figure 1: 17.4 × 11.1 cm, figure blocks occupy only ~31% of A4 page area; large blank above and below.
- p. 6 / Figure S1: 17.4 × 6.1 cm (~17% of page area).
- p. 10 / Figure S5: 17.4 × 6.2 cm (~17%).
- p. 20 / Figure S15: 17.4 × 7.0 cm (~20%).
- p. 21 / Figure S16: 17.4 × 11.0 cm (~31%).
- Only the tallest pages (e.g. p. 4 Fig 3, 19.5 cm; p. 15/16 ~19.5–19.6 cm) approach half-page fill.

**Evidence**: page 2 figure content is placed around y≈272–581 pt on an 842 pt page (roughly 200 pt blank above and 180 pt below); the cover callout box also has ~110 pt empty below its paragraph. This is exactly the PaperSpine warning against shrinking content into a largely empty page.

**Recommendation**: use a page size/aspect matched to each figure (or landscape A4 for wide figures), or group short S1/S5/S8/S15 pages 2-up; keep the 17.4 cm figure width and the header/footer fixed. Do not enlarge beyond the intended review size unless the atlas is explicitly a screen-review aid.

**Confidence**: high (measured geometry).

### F3. MAJOR (scientific consistency) — Figure S16 says effective-KD r=0.001; SI legend/methods say r=0.002

**Location**: Atlas p. 21 (Figure S16 panel C); SI legend `Supplementary_Information.md` line 544 and SI-N24C line 401; source `results/P01_supplement/k562_gwps_bulk_kd_calibration.json`.

**Observed**:
- Figure S16 panel C: `effective KD (fold<0.5) r=0.001, p=0.89, n=8,783`.
- SI legend / SI text: `r=0.002 (p=0.89)`.
- Source JSON: `effective_kd.r = 0.001453806677928439` → correctly rounds to **0.001**.

**Finding**: the current figure is correct against the JSON; the SI legend and SI-N24C are stale (0.002). This is a genuine figure/caption/manuscript numeric mismatch and should be fixed before submission.

**Recommendation**: change SI legend line 544 and SI-N24C line 401 to `r=0.001` (or report `r=0.0015` consistently in both places), then rebuild SI PDF. Add a numeric reconciliation check for all figure annotations against their source JSON/SI text.

**Confidence**: high.

### F4. MINOR — cover hierarchy and callout-box whitespace

**Location**: p. 1 cover.

**Observed**: the pale callout box extends to y≈520 pt but its paragraph ends at y≈410 pt, leaving ~110 pt blank inside the box; footer sits isolated at y≈760. Title uses a spaced ASCII hyphen (`NetITH - ...`) rather than an en dash; metadata/footer are low-contrast light grey.

**Recommendation**: size the callout box to its content or reduce its height; darken/enlarge metadata slightly; use an en dash; add a small version line (`source commit / figure set date / generated date`) for auditability.

**Confidence**: high.

### F5. MINOR — navigation and audit metadata

**Location**: whole atlas (21 pages).

**Observed**: no page numbers, no table of contents/figure index, no source commit/version or generation date beyond “24 December 2026,” and no status column showing figure size/QA. With 21 pages, reviewers cannot cite “Atlas p. X” or confirm which release produced the file.

**Recommendation**: add page numbers in the footer, a one-page TOC or compact index with figure number/page/title, and an audit line with commit hash/date/source directory (e.g. `source: submission @ d8f1b57; generated 2026-12-24`).

**Confidence**: high.

## What is strong

- Vector reproduction via source PDFs; no rasterized figure pages.
- Correct order: main Figures 1–4 followed by Supplementary S1–S16; 21 pages total.
- Consistent headers/footers and source-path provenance on every page.
- New 17.4 × 11.0 cm S16 is present and no legacy exception note remains.
- No page-boundary clipping observed in text/block inspection; all 20 source figures are present.

## Suggested fix order

1. F3 first: update SI S16 legend/methods to `r=0.001` and rebuild SI PDF.
2. F1: add compact panel maps/captions or rename as contact sheet.
3. F2: recompose page geometry / 2-up short figures to remove dead space.
4. F4–F5: cover polish, page numbers, TOC, version line.

*Review performed under the PaperSpine Figure workflow; review-only, no Atlas edits were made.*
