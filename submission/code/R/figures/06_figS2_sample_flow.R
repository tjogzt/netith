# ============================================================================
# figS2_sample_flow.R — Supplementary Figure S2: sample-flow diagram per dataset (initial -> expression -> NetITH -> annotation -> analysis). Five columns: GDSC, TCGA, GSE25066, IMvigor210, single-cell compendium.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-06
# Inputs  : none required for the diagram (published cohort counts); row counts
#           cross-checked at runtime against results/gdsc/gdsc_netith_cell_lines.csv,
#           results/tcga/tcga_netith.csv, results/tcga/multicancer_meta_analysis.csv,
#           results/neoadjuvant/gse25066_netith_pcr.csv,
#           results/imvigor210/imvigor210_netith_results.csv,
#           results/scrnaseq_validation/patient_netith.csv
# Outputs : results/figures/r/FigS2_sample_flow.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS2_sample_flow.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

NAME <- "FigS2_sample_flow"

# ---- flow content: label (bold) + count text (one or two lines) -------------
# Every number below is the published cohort count (see header); the long
# count strings are manually wrapped so that no line exceeds the column width
# at 7 pt. "167 samples / 223 patients" follows the verified manuscript
# correction (RERUN_VERIFICATION_REPORT: compendium = 167 samples from 223
# patients, 9 cancer types).
flows <- list(
  "GDSC cell lines" = list(
    list("RNA expression", "1,018 profiled"),
    list("Mapped cell lines", "1,013 with expression\n+ NetITH"),
    list("Drug screening", "286 drugs; 969 lines\nwith IC50; n=191\u2013911\n(median 840)"),
    list("Analysis", "1,013 lines, 286 drugs\n(per-drug n reported)")),
  "TCGA tumours" = list(
    list("RNA expression", "10,535 tumour\nprofiles (TOIL)"),
    list("NetITH computed", "11,069 samples:\n9,706 tumour\n737 normal; 626 other"),
    list("Survival annotation", "10,350 tumours\nwith OS"),
    list("Meta-analysis", "29 cancer types;\n3,232 events\n(fixed network)")),
  "GSE25066" = list(
    list("Profiled", "508 patients\n(Affymetrix\nHG-U133A)"),
    list("NetITH + pCR", "306 patients\n(202 without pCR\nannotation)"),
    list("pCR events", "57 pCR (18.6%)")),
  "IMvigor210" = list(
    list("RNA-seq", "348 patients"),
    list("Response", "298 (68 CR/PR)"),
    list("Multivariable", "205 complete\ncases")),
  "Single-cell compendium" = list(
    list("Raw", "355,941 cells\n167 samples / 223 pts\n9 cancer types"),
    list("Post-QC", "24,943 cells\n113 patients (7 types)\n24,887 in patient table"),
    list("+ GSE131907", "6,834 cells / 58 patients\n(lung)"),
    list("Total", "31,777 reported cells\n(24,943 + 6,834)"))
)

# ---- one column: boxes + arrows via annotate (theme_void canvas) ------------
col_plot <- function(title, stages) {
  n <- length(stages)
  yc <- seq(0.93, by = -0.27, length.out = n)          # box centres (pitch 0.27)
  p <- ggplot() + xlim(0, 1) + ylim(-0.02, 1.06) +
    labs(title = title) +
    theme_void(base_size = FONT_BASE) +
    theme(plot.title = element_text(size = FONT_TITLE, face = "bold", hjust = 0.5,
                                    margin = margin(b = 0.8, unit = "mm")))
  for (i in seq_len(n)) {
    p <- p +
      annotate("rect", xmin = 0.02, xmax = 0.98,
               ymin = yc[i] - 0.12, ymax = yc[i] + 0.12,
               fill = COL_NETITH, alpha = 0.10, colour = COL_NETITH, linewidth = 0.5) +
      annotate("text", x = 0.5, y = yc[i] + 0.070, size = FONT_BASE/.pt, fontface = "bold",
               label = stages[[i]][1]) +
      annotate("text", x = 0.5, y = yc[i] + 0.018, size = FONT_BASE/.pt, colour = COL_SIG,
               vjust = 1, lineheight = 0.95, label = stages[[i]][2])
    if (i < n) {
      p <- p + annotate("segment", x = 0.5, xend = 0.5,
                        y = yc[i] - 0.125, yend = yc[i + 1] + 0.125,
                        arrow = arrow(length = unit(1.2, "mm"), type = "closed"),
                        colour = "#89918A", linewidth = 0.4)
    }
  }
  p
}

p1 <- col_plot("GDSC cell lines", flows[["GDSC cell lines"]])
p2 <- col_plot("TCGA tumours", flows[["TCGA tumours"]])
p3 <- col_plot("GSE25066", flows[["GSE25066"]])
p4 <- col_plot("IMvigor210", flows[["IMvigor210"]])
p5 <- col_plot("Single-cell compendium", flows[["Single-cell compendium"]])

# ---- assemble: 5 columns, 174 mm full width, 95 mm tall --------------------
# Unequal widths give the longest columns (Single-cell, TCGA) more room.
panels <- list(p1, p2, p3, p4, p5)
composite <- (p1 | p2 | p3 | p4 | p5) +
  plot_layout(widths = c(1.08, 1.18, 0.88, 0.78, 1.18))
HEIGHT_MM <- 95
save_fig(composite, NAME, height_mm = HEIGHT_MM)
save_panels(panels, NAME)

# ---- key numbers: cross-check row counts against cached CSVs -----------------
cat("=== FigS2 key numbers (cross-checked vs cached CSVs) ===\n")
gdsc <- fread(file.path(RESULTS_DIR, "gdsc", "gdsc_netith_cell_lines.csv"))
drugc <- fread(file.path(RESULTS_DIR, "gdsc", "gdsc_drug_netith_correlations.csv"))
tcga <- fread(file.path(RESULTS_DIR, "tcga", "tcga_netith.csv")); tcga[, 1 := NULL]
meta <- fread(file.path(RESULTS_DIR, "tcga", "multicancer_meta_analysis_fixed.csv"))
gse  <- fread(file.path(RESULTS_DIR, "neoadjuvant", "gse25066_netith_pcr.csv"))
imv  <- fread(file.path(RESULTS_DIR, "imvigor210", "imvigor210_netith_results.csv"))
sc   <- fread(file.path(RESULTS_DIR, "scrnaseq_validation", "patient_netith.csv"))
stopifnot(nrow(gdsc) == 1013L, nrow(drugc) == 286L,
          min(drugc$n_cells) == 191L, median(drugc$n_cells) == 840L,
          max(drugc$n_cells) == 911L, nrow(tcga) == 11069L)
cat(sprintf("GDSC cell lines with NetITH: %d; drugs: %d; per-drug n=%d-%d, median %.0f (flow says 1,013 / 286 / 191-911 / 840)\n",
            nrow(gdsc), nrow(drugc), min(drugc$n_cells), max(drugc$n_cells), median(drugc$n_cells)))
samp <- as.character(tcga$sample)
stype <- substr(samp, 14, 15)
n_tum <- sum(stype == "01"); n_norm <- sum(stype == "11"); n_other <- sum(!stype %in% c("01", "11"))
stopifnot(n_tum == 9706L, n_norm == 737L, n_other == 626L)
cat(sprintf("TCGA NetITH samples: %d (%d tumour + %d normal + %d other; includes 9 duplicate-aliquot records) (flow says 11,069 / 9,706 + 737 + 626)\n",
            nrow(tcga), n_tum, n_norm, n_other))
stopifnot(meta$k[1] == 29L, meta$n_total[1] == 10350L, meta$n_events_total[1] == 3232L)
cat(sprintf("TCGA survival meta-analysis (fixed): %d cancer types, n=%d, %d events (flow says 29 / 10,350 / 3,232)\n",
            meta$k[1], meta$n_total[1], meta$n_events_total[1]))
pcr <- gse$pathologic_response_pcr_rd
stopifnot(nrow(gse) == 306L, sum(pcr == "pCR") == 57L)
cat(sprintf("GSE25066: %d patients with NetITH+pCR, %d pCR (%.1f%%) (flow says 306 / 57 / 18.6%%)\n",
            nrow(gse), sum(pcr == "pCR"), 100 * sum(pcr == "pCR") / nrow(gse)))
resp <- imv[binaryResponse != ""]
stopifnot(nrow(imv) == 348L, nrow(resp) == 298L, sum(resp$binaryResponse == "CR/PR") == 68L)
cat(sprintf("IMvigor210: %d with RNA-seq, %d with response annotation, %d CR/PR (flow says 348 / 298 / 68)\n",
            nrow(imv), nrow(resp), sum(resp$binaryResponse == "CR/PR")))
stopifnot(nrow(sc) == 113L, sum(sc$n_cells) == 24887L)
cat(sprintf("Single-cell compendium post-QC: %d patients, %d cells in patient-level table; validation_stats n_cells=24,943 (flow shows both 24,943 and 24,887)\n",
            nrow(sc), sum(sc$n_cells)))
cat(sprintf("[figS2] composite %.0f mm wide x %.1f mm tall\n", 180, HEIGHT_MM))
