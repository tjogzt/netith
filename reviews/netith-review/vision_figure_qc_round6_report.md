# Vision Figure QC — Round 6 (post-submission-package final visual audit)

**Date**: 2026-09-12
**Method**: 20/20 submission figures queried via four-team vision bridge (Qwen3-VL-32B,
SiliconFlow) with a 7-item standard QC question; all VL claims cross-verified against
`pdftotext -bbox` word-coordinate extraction (decisive for page-edge clipping) and the
generating R scripts in `code/R/figures/`.

## Decisive verification method

VL truncation claims are validated by `pdftotext -bbox`: any word whose bbox extends
beyond the PDF page bounds (xMax > page width − 0.5 pt etc.) is rendered outside the
page and therefore visually clipped — this is the ground truth, independent of the VL
model's perception. VL range/number readings are NOT trusted without script/text-layer
confirmation (four-team vision iron rule).

## Confirmed defects (fixed)

| Figure | Defect | Evidence | Fix |
|---|---|---|---|
| FigS4 panel B | annotation line 2 last word "strength" rendered 4 pt past right page edge (visually clipped) | bbox x1=244 > 240 pt | annotation re-anchored from x=3 to x=2.0 (hjust=0.5), now floats over the empty region between bars, verified clear of bar-1/bar-3 extents |
| FigS5 titles A/B | "(Cohen's d)" and "(hazard ratio)" run past right page edge (long y-axis cohort labels push the panel right; titles anchored at panel left overflow) | bbox: "(C" x1=241, "(haza" x1=242 vs 240 pt page | y-axis cohort labels wrapped to 2 lines (panel shifts left); titles shortened to "A  Outcome contrast" / "B  Overall survival" (parentheticals redundant with x-axis labels) |
| Fig2 panel B title | "...(n=286 drugs, one bar per drug)" runs 5 pt past right page edge | bbox: "drug" x1=512 > 510 pt | title shortened to "B  GDSC pan-drug resistance (n=286 drugs)" |
| FigS2 GDSC / TCGA columns | longest count strings touch/overflow box borders at 8 pt in 180-mm 5-column layout (VL flagged; box-fit confirmed by char-width arithmetic) | script arithmetic: "with IC50; median 900+ per drug" 30 chars > box budget 28; "10,535 tumour samples (TOIL)" 28 chars ≈ budget with ~0 margin | strings rewrapped: "with IC50; ≥900 per drug" (25 ch), "10,535 tumour samples\n(TOIL)" |

## VL false alarms (rejected after verification)

| Figure | VL claim | Verdict |
|---|---|---|
| EDFig6 | "truncation=yes" | bbox 0/81 words violate page bounds — no clipping |
| EDFig10 | "Wasserstein distance label cut off at top left" | bbox 0/77 violations — no clipping; minor panel-B crowding is within legibility |
| EDFig1/EDFig2/EDFig9 | "legend missing" | by design: `guide = "none"` in scripts; colors decoded by axis labels / SI captions |
| Fig2 | "axes/legend missing, readable=no" | VL read difficulty on dense 190-mm composite; bbox found only the (real, fixed) title overflow |
| FigS5 | "panel B has no data points, orphaned legend; 0.5 rendered as −0.5" | misreading of log-scale HR forest; points/errorbars present (script-verified) |
| FigS2 | "NetITH + pCR annotation overlaps box above" | geometric check: text y=0.728 vs box-bottom y=0.82 — no overlap |

## Figures passing first-pass VL with zero issues

Fig1, Fig3, Fig4, EDFig3, EDFig4, EDFig5, EDFig7, EDFig8, FigS1, FigS3, FigS6
(Fig3/FigS2/FigS5/EDFig10 re-queried after parse failures; Fig3 and EDFig10 fully pass).

## Files

- Raw VL responses: `reviews/netith-review/vision_figure_qc/*.json` (+ `*_rerun.txt`)
- Bbox evidence scripts: `/tmp/bbox_clip_check.py`, `/tmp/bbox_detail.py`, `/tmp/bbox_region.py`
- Vision audit log: `~/.fourteam/vision_runs/`
