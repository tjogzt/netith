# Nature-figure review — NetITH FigureReviewAtlas (v2)

- **Skill route**: `nature-figure` router + `static/core/contract.md`, `static/core/stance.md`, `references/qa-contract.md`, `references/figure-legend-conventions.md`, `references/multipanel-evidence-architecture.md`.
- **Object**: `results/figure_review/FigureReviewAtlas.pdf` (21 pages: cover + 20 figure pages, current 25 Dec 2026 build).
- **Mode**: review-only; no Atlas edits in this review step.
- **Inspection**: all 21 pages via PyMuPDF page sizes/blocks/text extraction; rendered cover, page 2 (Figure 1), page 21 (Figure S16) inspected visually; source footer dimensions checked; actual PDF text spans measured; `audit_pdf_text.py --min-pt 5` run.

## Verdict

**Pass as an internal review atlas.** The v2 rebuild fixes the previous structural problems: figure pages now have panel maps, pages are sized to the artwork (378–759 pt high), figure width is the true 17.4 cm, the cover has a two-column index, and every page has a page number and source footer. No blocking Nature-figure QA finding remains for its stated role: an internal pre-submission review aid, not a journal upload file.

It is **not** a submission-grade manuscript figure/legend by itself, and the cover correctly says so. The remaining items are minor polish or conditional Nature-family notes.

## Findings

### N1. MINOR — Panel-map typography is ASCII-simplified rather than final-symbol typography

**Where**: all figure pages, e.g. p.2 `rho=0.232`, `->`; p.21 `DeltaNetITH`, `p=2e-95` on p.6 etc.

**Observed**: captions use `rho`, `Delta`, `->`, `x`, and scientific notation such as `2e-95` to stay within Helvetica/WinAnsi glyph support. This is legible at 8.3 pt, but it looks less polished than the figure artwork itself, which uses proper Greek letters, arrows and superscripts.

**Nature-figure criterion**: typography should remain consistent and legible; symbols/units need not be flattened if the font supports them.

**Recommendation**: switch Atlas caption text to a font with Greek/arrow coverage (e.g. DejaVu Sans/Liberation Sans in a non-manuscript review package) and use `ρ`, `Δ`, `→`, `×`, `≤`, `≥`, or render the few symbols as editable text with the chosen font. Recheck that no `?` replacement glyphs appear.

**Priority**: cosmetic; does not affect decoding.

### N2. MINOR — Panel map is a review aid, not a self-contained Nature-style legend

**Where**: all pages; header format is `Figure 1` + short title; caption block begins `Panel map:` and ends `Legend: Fig. 1.`

**Observed**: the current maps include panel roles, n and key statistics, but do not repeat every error-bar definition, multiple-comparison rule, or source-data statement. That is acceptable because the cover explicitly states that the atlas “does not replace the full figure legends or the source data.” A Nature-family legend is expected to be self-contained and normally follows `Fig. N | Noun phrase` then `a`, `b`, `c` sentences, with `n`, error type, test/correction and source-data boilerplate.

**Recommendation**: keep the current internal-map format but avoid presenting it as a caption substitute; label the block `Panel map (full legend: Fig. 1)` or `Review map — legend pointer`, not `Legend:`. If the atlas ever doubles as a submission legend file, build full Nature-style legends separately rather than expanding these compact maps.

**Priority**: minor / scope clarification.

### N3. MINOR — Nature-family panel-label case is not applied (conditional)

**Where**: source figures, e.g. Figure 1 panels `A`–`D`; S16 `A`–`C`.

**Observed**: source artwork uses uppercase panel letters. Nature-family figure conventions typically use lowercase bold `a`, `b`, `c`; however, the target journal here is *Patterns* (Cell Press), where the current source style may be acceptable. This is therefore not an Atlas defect; it is a submission-target conditional.

**Recommendation**: do not change the Atlas. If the manuscript is later retargeted to a Nature-family journal, relabel panel letters in the source figures and rebuild all figure PDFs and the Atlas together.

**Priority**: conditional only.

### N4. MINOR — Automated PDF text audit gives a false-positive 1 pt result on embedded figure streams

**Where**: `audit_pdf_text.py --min-pt 5 results/figure_review/FigureReviewAtlas.pdf`

**Observed**: the script reports `minimum_found_pt=1.0`, `below_minimum_count=412` out of 698 text runs. Independent PyMuPDF span measurement of the actual rendered text reports:
- Atlas spans: **min 7.50 pt**, 5th percentile **7.9 pt**, captions **8.3 pt**, figure text mostly **8.5 pt**, cover title **20 pt**.
- Source Fig1 PDF spans: **min 8.5 pt**, max 9.0 pt.

The 1.0 pt values are PDF content-stream `Tf` operands inside embedded figure XObjects; the effective text matrix scales them to the actual 8–9 pt spans. They are not visually 1 pt text.

**Recommendation**: record this in QA notes as an instrument false positive, not a readability failure. If a production pipeline uses the same audit script as a hard gate, run the audit on the source figure PDFs or use a matrix-aware check; do not shrink or re-export figures merely to satisfy the raw `Tf` count.

**Priority**: technical QA note; no visual change required.

### N5. MINOR — Cover/audit metadata can be tightened

**Where**: p.1 cover.

**Observed**: the cover includes the journal, 20-figure count, date, `generated 2026-12-25`, source directory and internal-review disclaimer. It does not include a git commit/release tag; the title uses an ASCII hyphen (`NetITH - ...`); the footer remains light grey.

**Recommendation**: add one audit line if this atlas will be archived or cited internally: `figure set: submission @ <commit/tag> · generated 2026-12-25`. Replace the hyphen with an en dash only if using a font with the glyph (otherwise leave the ASCII hyphen). Darken the footer slightly if printed.

**Priority**: cosmetic.

## What passes the Nature-figure QA contract

- **Figure contract / role**: cover clearly states the artifact is an internal review atlas, not a journal upload file; panel maps give the scientific job of each figure.
- **Page architecture**: each figure page has a clear header, figure, panel map and source footer; no out-of-page text blocks detected across 21 pages.
- **Final-size legibility**: true 17.4 cm figure width; actual text spans 7.5–20 pt (above the 5 pt floor); no overlap/clipping found on inspected pages.
- **Panel-map accuracy**: sample audit of Fig. 1, Fig. 2, S1–S16 maps matches the manuscript/SI anchors; S16 now uses `r=0.001`, consistent with the source JSON.
- **Navigation**: two-column Contents index with correct page numbers 2–21; page footer `p. n / 21`.
- **Vector/export**: figures embedded as vector PDF pages, not screenshots; no raster degradation of line art.
- **Color/structure**: Atlas pages use a restrained olive/grey palette with clear hierarchy; no decorative color encoding introduced by the Atlas layer.
- **Integrity**: S16’s prior caption mismatch is resolved in the current SI and Atlas; no “legacy exception” note remains.

## Suggested close-out order

1. Keep the current page geometry and panel-map layout.
2. Fix only N1 typography if you want final-symbol polish; do not change figure science.
3. Add the commit/tag audit line if archiving the Atlas.
4. Record N4 in QA notes and treat `audit_pdf_text.py` output as a matrix-aware check for embedded figures.
5. No Atlas rebuild is needed for a journal submission because the Atlas is explicitly internal; the submission figures themselves remain separate PDFs.

*Review performed under the Nature-figure skill route; review-only. The current Atlas is acceptable as an internal review package with the minor items above.*
