# Vivid Illustration review — NetITH FigureReviewAtlas

- **Skill route**: `vivid-illustration-skill` → full-atlas planning / `vivid-figure-skill` data-figure review criteria.
- **Object**: `results/figure_review/FigureReviewAtlas.pdf` (21 pages: cover + 20 figure pages; 2026-12-25/26 build).
- **Mode**: review-only; no Atlas edits in this review step.
- **Inspection**: all 21 pages checked via PDF text/block bounds and page geometry; cover and Figure 1 opened visually; source dimensions/font spans checked; `FigureReviewAtlas_QA.md` reviewed.

## Verdict

**Pass as a visual review artifact.** The Atlas is complete (20/20 figures), readable at the intended 17.4 cm width, and the teal/vermilion chrome is coherent with pale mist panels. No blocking clipping, missing page, or data-integrity problem was found.

Two vivid-specific process/scope gaps remain, both non-blocking for reading:

1. No `FIGURE_PLAN.json` / `FIGURE_MANIFEST.md` for the 20-page Atlas.
2. The new palette is applied to Atlas chrome, not to the embedded source figures.

## Findings

### V1. MODERATE — no machine-readable Atlas manifest

**Where**: `results/figure_review/` contains only `FigureReviewAtlas.pdf` and `FigureReviewAtlas_QA.md`.

**Vivid contract**: a complete atlas/paper set should maintain one anchored `FIGURE_PLAN` / `FIGURE_MANIFEST`; after each pass reconcile planned outputs against delivered files.

**Observed**: the PDF is complete and the QA note documents build rules, but there is no manifest listing the 20 figure IDs, source PDFs, pages, dimensions, class/purpose, and inclusion status. Coverage was verified manually by page text/footer checks, not by a machine-readable contract.

**Recommendation**: add `results/figure_review/FIGURE_MANIFEST.json` or `.md` with one row per figure:
`id, class=DATA/SCHEMATIC, source_path, page_no, width_cm, height_cm, output_pdf, status`.
This is a small audit improvement and would make the 20/20 claim reproducible without parsing the PDF.

### V2. MODERATE — palette change is chrome-only; source figures remain olive/apricot

**Where**: cover/header/footer use 石青 `#2F5F73` + 朱砂 `#C23531`, while Figure 1 and the other source artwork retain olive/sage/tan/ochre colors (e.g. Fig. 1 panel A–D).

**Vivid rule**: use one semantic palette per figure/atlas; user-specified colors take priority; color must carry meaning rather than merely decorate.

**Assessment**: the current split is defensible as **two layers** — teal/vermilion for the review apparatus (navigation, page numbers, structural headings) and original warm colors for scientific evidence. It makes the Atlas chrome visually distinct from data. However, if “换个调色板” means a unified Atlas palette, it has not been applied to the 20 source figures; the Atlas still reads as teal-framed olive/tan figures.

**Recommendation**: choose one of two policies:
- **A (recommended for now)**: keep the current two-layer system and state it in the QA/README: “teal/vermilion = review chrome; source artwork retains submission palette.” This avoids re-running 20 figures and preserves data color semantics.
- **B**: schedule a separate 20-figure recolor pass using the proposed data palette (石青 `#2F5F73`, 朱砂 `#C23531`, 藤黄 `#D99B3D`, 灰青 `#7A9A9B`, neutral grey), then rebuild all figure PDFs, `submission/`, and the Atlas together. Do not mix this with text/layout edits.

### V3. MINOR — review-map micro-typography

**Where**: all figure pages, e.g. p.2 `Review map: Panels A–D: ... full legend: Fig. 1.`

**Observed**:
- `Review map: Panels A–D: A, ...` has a double colon/colon-chain structure.
- `full legend:` begins lowercase after a sentence period.
- Atlas captions use DejaVu Sans while headers use Helvetica; the contrast is subtle but visible when zoomed.

**Recommendation**: optional polish only: `Review map — panels A–D. A, ... Full legend: Fig. 1.`; use one punctuation style. Do not change symbols back to ASCII.

### V4. MINOR — mixed page heights are good for screen, not for print

**Where**: cover A4 842 pt; figure pages vary from 378 pt (S1) to 759 pt (S11); all width 595 pt.

**Assessment**: this is the correct fix for the previous dead whitespace and works well for on-screen review. If a printed/bound Atlas is needed, mixed page heights make pagination awkward; produce a separate uniform A4/Letter print edition rather than reverting the screen version.

### V5. MINOR — cover metadata still has one stale version phrase outside CITATION

**Where**: `docs/COVER_LETTER.md` still says `tagged release v5.8`; `docs/submission_package/CITATION.cff` is now `v5.8.1`.

**Assessment**: this is outside the Atlas itself but relevant to the project release narrative. It was deliberately not changed in the v5.8.1 version sync because changing the cover letter would require rebuilding its PDF and exceed the approved export diff. Record it for the B1 manuscript line.

## What passes

- **Coverage**: 21 pages total; 20/20 figure pages; main 1–4 + S1–S16 in order.
- **Final size**: all figures embedded at 17.4 cm width; FigS16 measured 17.399 × 11.049 cm, min text 8.0 pt, 0 spans below 8 pt.
- **Page integrity**: no out-of-page text blocks; cover TOC page numbers 2–21 correct; captions fit above footer.
- **Readability**: actual rendered text spans min 7.5 pt; review maps 8.3 pt; source figure text ≥8 pt; no replacement `?` glyphs.
- **Data fidelity**: Atlas reproduces submission artwork; S16 `r=0.001` matches SI/source JSON; no fabricated replacement.
- **Chrome palette**: teal structure / vermilion navigation / mist fill / neutral ink is coherent and semantic for the review layer.
- **QA**: `FigureReviewAtlas_QA.md` records geometry, font audit false-positive note, and verification.

## Suggested close-out

1. Keep current Atlas as final visual review artifact; no rebuild required.
2. Add missing `FIGURE_MANIFEST` if reproducible 20/20 audit is wanted.
3. Decide palette policy A (two-layer, recommended now) or B (full 20-figure recolor later).
4. Fold the `COVER_LETTER.md v5.8` phrase into the next manuscript-line revision.

*Review performed under the vivid-illustration-skill route; review-only.*

## Resolution (2026-12-26)

Author accepted the two-layer palette policy A and requested the structural fix. The Atlas was rebuilt with:

- DejaVu Sans regular/bold across all Atlas chrome, captions, TOC and footers;
- `Review map — panels ...` and `Full legend: ...` micro-typography;
- `results/figure_review/FIGURE_MANIFEST.json` (20 entries, reconciled; not in release tree);
- QA note updated with palette policy A and manifest coverage contract.

Source figures were intentionally not recolored and remain the original evidence layer.

