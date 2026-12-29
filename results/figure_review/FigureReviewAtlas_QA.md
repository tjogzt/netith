# FigureReviewAtlas QA note — 2026-12-29

- **File**: `results/figure_review/FigureReviewAtlas.pdf`
- **Build**: 22 pages (cover + 21 figure pages), vector source figures embedded with `PyMuPDF.show_pdf_page`.
- **Figure width**: 17.4 cm; page height matched to artwork and legend length (352–849 pt) to avoid dead A4 space.
- **Caption font**: DejaVu Sans (regular + bold) for all Atlas chrome, captions, TOC and footers; Unicode symbols implemented as text (`ρ`, `Δ`, `→`, `×`, `⁻⁹⁵`, `R²`). Embedded source artwork retains its own Arial/Matplotlib fonts.
- **Unified palette A**: 青瓷 #5B8C85 = NetITH / structural; 藤黄 #D7A33D = GDSC / drug; 紫檀 #6B3F4B = TCGA / clinical and navigation accent; 黛蓝 #355C7D = NER / AP-1; 烟灰 #7A7F83 = neutral; 宣纸 #F7F3EA = paper background. Applied to all 21 source figures and Atlas chrome.
- **Palette tokens**: 青瓷 #5B8C85 structural teal; 紫檀 #6B3F4B navigation page-number accent; pale paper #F7F3EA cover callout; ink #1F2429 text.
- **Cover metadata**: `Figure set: results/submission/figures · base commit HEAD · local working tree`; generated 2026-12-29. 3 main figures + 18 supplementary figures.
- **Legend layout**: all pages 2–22 use formal journal-style figure-above, caption-below layout: the source artwork is placed at the top, followed by a `Figure N.` / `Figure S N.` title and a full legend paragraph in a single text block. No pages use the old `Review map` format.
- **Coverage contract**: `results/figure_review/FIGURE_MANIFEST.json` lists all 21 figures with id, label, title, class, page, source path, source SHA-256, source dimensions, placed width, Atlas page geometry and inclusion status.

## PDF text audit note

`nature-figure/scripts/audit_pdf_text.py --min-pt 5` reports 412 text runs at 1.0 pt in the Atlas. This is a matrix-unaware false positive from embedded figure PDF XObjects: the raw content stream uses `Tf 1.0`, with the actual text matrix scaling the glyphs to 8–9 pt.

Independent PyMuPDF span check (`page.get_text("dict")`) of the actual rendered Atlas:

- minimum span: 6.4 pt (only mathematical superscripts/subscripts in Figure 1A)
- body/footer text: 8.0–8.5 pt
- figure legend body: 8.2 pt; legend title: 9.2 pt
- figure text: mostly 8.5 pt (source Fig1 min 8.5 pt)
- cover title: 20 pt
- no question-mark replacement glyphs in rendered text (`?` count = 0)

Record this as an audit-instrument false positive; no visual change needed. If a production gate uses this script, use a matrix-aware text-size checker or audit the source figure PDFs instead. After the 2026-12-29 Figure 1A restyle, the only spans below 8 pt are deliberate 6.4 pt math superscripts/subscripts; body labels remain 8.0–8.5 pt.

## Verification

- 22 pages; 21 figure PDFs present.
- No out-of-page text blocks; captions fit above footer.
- Cover TOC page numbers 2–22 correct; two columns non-overlapping.
- All 21 figure pages checked for a `Figure N.` / `Figure S N.` title and a complete single-block legend below the artwork; no `Review map` labels remain.
- All Atlas chrome text uses Arial regular/bold; source artwork fonts are embedded inside source PDFs and are also Arial across all 21 figures.
- `FIGURE_MANIFEST.json` reconciled: 21/21 entries, page numbers 2–22, placed widths 17.392–17.399 cm, all status `included`.
- Figure S16 map uses `effective-KD r=0.001, p=0.89`, matching SI and `k562_gwps_bulk_kd_calibration.json`.
- 2026-12-29 Figure 1 final: Panel D CollecTRI bar moved to deep green so ochre is reserved for final NetITH output; caption formula notation aligned with Panel A (`A + Aᵀ`, `ρᵢ`, `log₂`).
- 2026-12-29 Figure 1A restyle: true italic/sub/superscript math (ggtext), lighter 0.65 pt boxes/fill, rounded/darkened connectors, gold reserved for final NetITH box; source/repository and Atlas regenerated.
- 2026-12-29 refresh: old main Fig. 4 (NER) removed from main-figure order; added as Supplementary Fig. 18; main set now 3 figures; SI set S1–S18; cover/contents/manifest updated to 21 figures (3 main + 18 SI).
- Figure 3 legend updated for the lineage-adjusted DepMap null (0/18,435 FDR<0.05 after cancer-type fixed effects; unadjusted 109/18,435 retained with wording).
- Atlas page layout: formal journal-style figure-above, legend-below; 17.4 cm submission width; page height auto-fits the legend block; 22 pages total (cover + 21 figure pages).
