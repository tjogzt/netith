# Parallel SI figure review summary (2026-12-29)

Six parallel subagents reviewed S1–S18 under `cns-figure-skill`; the parent verified all final submission PDFs, merged all 18 caption proposals into `Supplementary_Information.md` and `atlas_captions.json`, rebuilt the PDFs/Atlas, and ran consistency checks.

## Figure outcomes

| Figure | Result | Main changes |
|---|---|---|
| S1 | PASS | Panel B bars → median ± SD point-and-whisker; Panel C annotation moved off points; notation fixed |
| S2 | PASS | No artwork change; caption updated |
| S3 | PASS | Jitter made deterministic; operator spacing; hairline strokes removed |
| S4 | PASS | Panel D value labels moved above error-bar cap; λ/tr(L) and minus/approx signs fixed |
| S5 | PASS | `d =`/`HR =` spacing; caption wording corrected |
| S6 | PASS | Overprinted x ticks `2.00/2.50` fixed; caption sample-size cue added |
| S7 | PASS | Label–edge collisions removed (`JUN`, `Proliferation`, `DrugSensitivity`) |
| S8 | PASS | `HEMK2`/`DLG5` moved off Bonferroni line; p-value annotation to `× 10` style |
| S9 | PASS | Panel C legend order/annotation clarified |
| S10 | PASS (2 advisory line-through) | Panel A labels converted to opaque labels and threshold lines moved behind them; Panel B % labels off zero |
| S11 | PASS | Panel B overlapping bars made both visible; Panel C title margin fixed; notation |
| S12 | PASS | `SR` spelled out; histogram wording corrected |
| S13 | PASS | Panel D clipped significance line/legend fixed |
| S14 | PASS | Panel C redesigned as paired log-scale dot plot; all 12 cancer rows visible |
| S15 | PASS | τ/Δ notation corrected; header comment fixed |
| S16 | PASS | Panel B x-axis margin; Panel C label/lines cleaned; caption 321→274 words |
| S17 | PASS | x-axis expanded so all 29 CIs visible; vline/annotation fixed |
| S18 | PASS | Panel C `ln(IC50)` wording; caption aligned |

## Audit caveats
- `FigS3` Panel F 45° labels retain the geometric `audit_pdf_print` bbox advisory (visually verified clean by image inspection).
- `FigS10` has 2 `line_through_text` advisory hits (`IKZF1`, `CD84`) from leader segments terminating behind opaque label boxes.
- `FigS5` (160 mm) and `FigS8` (84.7 mm) use their authored widths, not 174 mm; no text collisions or line-through.
- `FigS2` intentionally retains bottom whitespace in the two 3-stage columns.
- `FigS13`/`FigS12` superscript minus glyphs use the project-wide Helvetica fallback.

## Checks
- Main manuscript: 25 pages; SI: 63 pages; Cover: 3 pages; Atlas: 22 pages / 21 figures.
- `verify_consistency.py`: 32/32 PASS.
- `check_cover_consistency.py`: PASS.
- Atlas manifest: 21 figures, no hash mismatch.
