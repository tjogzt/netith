# R Figure-Script Development Template (Mandatory)

## Goal

Rewrite the NetITH project's matplotlib figures in R/ggplot2, with numbers matching the manuscript exactly and formatting suitable for SCI journals.

## Fixed File Header for Each Script (copy and change NAME)

```r
.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
NAME <- "FigX_..."   # output file name (without extension)
```

## Available API (provided by 00_global_config.R)

- Path: `RESULTS_DIR` (the project `results/` directory)
- Colours (palette B, 墨绿—柠金): `COL_NETITH=#244E45`, `COL_GDSC=#D8B84C`,
  `COL_TCGA=#7B9D83`, `COL_SIG=#4F7264`, `COL_NER=#A9832F`, `COL_NS=#89918A`,
  `COL_REF=#6F7A73`, `COL_GREY=#EFE1A2`, `COL_ACCENT=#8A7A43`, `NPG_COLORS` (10 colours)
- Theme: `theme_pub()` — 7 pt base font size, 0.3 pt axis lines, no frame
- Saving: `save_fig(composite, NAME, height_mm, width_mm=180)` → `results/figures/r/{NAME}.pdf/.png`
  `save_panels(panel_list, NAME)` → `results/figures/r/panels/{NAME}_panel{A,B,...}.pdf/.png`
- Utilities: `spearman_test(x,y)` returns `c(rho,p,n)`; `fmt_p(p)`; `set.seed(49)` is already set

## Hard Requirements (violations require rework)

1. **Dimensions**: combined-figure width is fixed at 180 mm; height = Python original `figsize` height / 7.0866 × 180 mm (e.g. 5.8360 in → 148.2 mm).
2. **Font size**: `base_size=7` (`theme_pub` default); panel title 8 pt bold; no text below 7 pt (physical font size).
3. **Colours**: use only `NPG_COLORS` / `COL_*` constants, with the same semantics as the original figure.
4. **All text inside figures must be English**; comments must be English.
5. **Number consistency**: every statistic annotated in a figure (`rho`, `p`, `HR`, `OR`, `n`, `median`, `R²`, percentages) must match the cached CSV/JSON under `results/` and the manuscript values; do not substitute ad hoc calculations; print key numbers after the script runs.
6. **Data reading**: use `data.table::fread`; if a CSV's first column is an unnamed index column, first run `netith[,1:=NULL]` or handle it explicitly.
7. Compose combined figures with `patchwork`; keep `pA`, `pB`, ... as separate objects, then pass `panels <- list(pA,pB,...)` to `save_panels`.
8. **Run the script**: `Rscript code/R/figures/figXX_xxx.R`; after output, verify with PyMuPDF:
   `python3 -c "import fitz; d=fitz.open('results/figures/r/NAME.pdf'); print(d[0].rect.width/72*25.4)"` → ~180 mm
   and verify all span sizes >= 7 (using `Counter`).
9. **Original Python figure code**: `scripts/07_figures/generate_manuscript_figures_v2.py` (Fig1–4, FigS1, EDFig10),
   `scripts/archive/generate_manuscript_figures.py` (EDFig1–5), `scripts/02_controls/03_benchmark_teschendorff_entropy.py` (EDFig6),
   `scripts/04_singlecell/01_analyze_emt_stemness_dtp.py` (EDFig7), `scripts/06_clinical/01_chemo_subset_analysis.py` (EDFig8),
   `scripts/07_figures/generate_figS11_neoadjuvant.py` (EDFig9), `scripts/archive/generate_figS14_sample_flow.py` (FigS2),
   `scripts/07_figures/generate_tf_subset_figure.py` (FigS3)
10. If a panel is a schematic (text/arrows only), implement it with `ggplot` `annotate` and keep it simple.

## Completion Criteria

- Script + PDF/PNG + panels all generated
- 180 mm width and font size ≥ 7 pt verified
- Key numbers cross-checked against cached CSV/JSON (printed in the script)
- Final report produced: file list + content of each panel + verification results
