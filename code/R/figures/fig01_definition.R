# ============================================================================
# fig01_definition.R — Figure 1: NetITH definition and distributions. Panels A-D: (A) computation schematic, (B) GDSC/TCGA distributions, (C) TCGA primary tumour vs matched normal, (D) drug-association strength vs degree-preserving null.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/gdsc/gdsc_netith_cell_lines.csv, results/tcga/tcga_netith.csv,
#           results/control/random_graph_null_summary.json
# Outputs : results/figures/r/Fig1_netith_definition_distribution.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/fig01_definition.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

NAME <- "Fig1_netith_definition_distribution"

gdsc <- fread(file.path(RESULTS_DIR, "gdsc", "gdsc_netith_cell_lines.csv"))
tcga <- fread(file.path(RESULTS_DIR, "tcga", "tcga_netith_fixed_network.csv"))
null <- jsonlite::fromJSON(file.path(RESULTS_DIR, "control", "random_graph_null_summary.json"))

# ---- Panel A: schematic (pure ggplot annotation) ----------------------------
# 2 columns x 3 rows: 1.45-unit boxes with 0.65-unit gaps leave room for visible wrap arrows.
pA <- ggplot() +
  scale_x_continuous(limits = c(0, 7.6), breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 6), breaks = NULL, expand = c(0, 0)) +
  annotate("rect", xmin = c(0.15, 0.15), xmax = c(3.55, 3.55),
           ymin = c(4.375, 2.275), ymax = c(5.825, 3.725),
           fill = COL_NETITH, alpha = 0.12, colour = COL_NETITH, linewidth = 1.0) +
  annotate("rect", xmin = c(4.15, 4.15), xmax = c(7.55, 7.55),
           ymin = c(4.375, 2.275), ymax = c(5.825, 3.725),
           fill = COL_NETITH, alpha = 0.12, colour = COL_NETITH, linewidth = 1.0) +
  annotate("rect", xmin = c(0.15, 4.15), xmax = c(3.55, 7.55),
           ymin = c(0.175, 0.175), ymax = c(1.625, 1.625),
           fill = COL_NER, alpha = 0.12, colour = COL_NER, linewidth = 1.0) +
  annotate("text", x = c(1.85, 5.85, 1.85, 5.85, 1.85, 5.85),
           y = c(5.10, 5.10, 3.00, 3.00, 0.90, 0.90),
           label = c("TF\u2192Target\n(CollecTRI)", "Weighted graph\nA = w\u00b7|z|\u00b7|z\u2032|\nA \u2190 A + A^T",
                     "Laplacian\nL = D \u2212 A", "Eigendecomp.\n\u03bb1 \u2026 \u03bbn",
                     "vN entropy\n\u03c1i = \u03bbi / Tr(L)\nH = \u2212\u03a3 \u03c1i\u00b7log2 \u03c1i", "NetITH"),
           size = FONT_BASE/.pt, fontface = "bold", colour = c(COL_NETITH, COL_NETITH,
                                                         COL_NETITH, COL_NETITH,
                                                         COL_NER, COL_NER)) +
  # row 1 left -> right
  annotate("segment", x = 3.55, xend = 4.15, y = 5.10, yend = 5.10,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"), colour = "#89918A", linewidth = 0.5) +
  # wrap: row 1 right -> row 2 left
  annotate("segment", x = 5.85, xend = 5.85, y = 4.375, yend = 4.05, colour = "#89918A", linewidth = 0.5) +
  annotate("segment", x = 5.85, xend = 1.85, y = 4.05, yend = 4.05, colour = "#89918A", linewidth = 0.5) +
  annotate("segment", x = 1.85, xend = 1.85, y = 4.05, yend = 3.725,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"), colour = "#89918A", linewidth = 0.5) +
  # row 2 left -> right
  annotate("segment", x = 3.55, xend = 4.15, y = 3.00, yend = 3.00,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"), colour = "#89918A", linewidth = 0.5) +
  # wrap: row 2 right -> row 3 left
  annotate("segment", x = 5.85, xend = 5.85, y = 2.275, yend = 1.95, colour = "#89918A", linewidth = 0.5) +
  annotate("segment", x = 5.85, xend = 1.85, y = 1.95, yend = 1.95, colour = "#89918A", linewidth = 0.5) +
  annotate("segment", x = 1.85, xend = 1.85, y = 1.95, yend = 1.625,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"), colour = "#89918A", linewidth = 0.5) +
  # row 3 left -> right
  annotate("segment", x = 3.55, xend = 4.15, y = 0.90, yend = 0.90,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"), colour = "#89918A", linewidth = 0.5) +
  labs(title = "A  NetITH computation") +
  theme_void(base_size = FONT_BASE) +
  theme(plot.title = element_text(size = FONT_TITLE, face = "bold", hjust = 0,
                                  margin = margin(t = 0, b = 0.5)))

# ---- Panel B: GDSC / TCGA distributions --------------------------------------
g_vals <- gdsc$NetITH[!is.na(gdsc$NetITH)]
t_vals <- tcga$netith_fixed[!is.na(tcga$netith_fixed)]
pB <- ggplot() +
  geom_histogram(aes(g_vals, after_stat(density), fill = "GDSC"), bins = 60,
                 alpha = 0.45, colour = COL_GDSC, linewidth = 0.3) +
  geom_histogram(aes(t_vals, after_stat(density), fill = "TCGA"), bins = 60,
                 alpha = 0.45, colour = COL_TCGA, linewidth = 0.3, linetype = "solid") +
  geom_vline(xintercept = median(g_vals), colour = COL_GDSC, linetype = "dashed", linewidth = 0.55) +
  geom_vline(xintercept = median(t_vals), colour = COL_TCGA, linetype = "dashed", linewidth = 0.55) +
  scale_fill_manual(
    values = c(GDSC = COL_GDSC, TCGA = COL_TCGA),
    labels = c(GDSC = sprintf("GDSC (n=%s cell lines), median %.2f",
                              format(length(g_vals), big.mark = ","), median(g_vals)),
               TCGA = sprintf("TCGA (n=%s samples; all types), median %.2f",
                              format(length(t_vals), big.mark = ","), median(t_vals))),
    name = NULL) +
  guides(fill = guide_legend(override.aes = list(colour = NA, linewidth = 0.2))) +
  labs(title = "B  NetITH distribution", x = "NetITH", y = "Density") +
  theme_pub() +
  theme(legend.position = "top", legend.title = element_blank(),
        legend.direction = "vertical", legend.key.size = unit(0.22, "cm"),
        legend.key.height = unit(0.12, "cm"), legend.key.width = unit(0.23, "cm"),
        legend.key.spacing.y = unit(0.08, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0, "cm"))

# ---- Panel C: TCGA tumour vs normal -------------------------------------------
tcga_c <- unique(tcga, by = "sample")
samp <- as.character(tcga_c$sample)
# Primary tumours = sample-type code "01", solid-tissue normals = "11"
# (TCGA barcode positions 14-15; other codes (02/03/05/06/07 metastases/other) excluded)
is_tum <- endsWith(samp, "01")
is_norm <- endsWith(samp, "11")
tv <- tcga_c$netith_fixed[is_tum]; nv <- tcga_c$netith_fixed[is_norm]
mw_p <- suppressWarnings(wilcox.test(tv, nv)$p.value)
pC <- ggplot() +
  geom_histogram(aes(tv, after_stat(density), fill = "tumour"), bins = 60,
                 alpha = 0.5, colour = NA) +
  geom_histogram(aes(nv, after_stat(density), fill = "normal"), bins = 60,
                 alpha = 0.5, colour = NA) +
  scale_fill_manual(
    values = c(tumour = COL_TCGA, normal = COL_NER),
    labels = c(tumour = sprintf("tumour (n=%s), median %.2f",
                                format(length(tv), big.mark = ","), median(tv)),
               normal = sprintf("normal (n=%s), median %.2f",
                                format(length(nv), big.mark = ","), median(nv))),
    name = NULL) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.2, size = FONT_BASE/.pt,
           colour = "#6F7A73",
           label = if (mw_p < 0.001) sprintf("Mann-Whitney p=%.1e", mw_p) else sprintf("Mann-Whitney p=%.2f", mw_p)) +
  labs(title = "C  TCGA primary tumour vs. normal",
       x = "NetITH", y = "Density") +
  theme_pub() +
  theme(plot.title = element_text(size = FONT_TITLE, face = "bold", hjust = -0.66),
        legend.position = "top", legend.title = element_blank(),
        legend.direction = "vertical", legend.key.size = unit(0.25, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0, "cm"))

# ---- Panel D: real vs null drug-association strength ---------------------------
pD <- local({
  d <- data.frame(
    x = factor(c("CollecTRI\nnetwork", "1,000 rewired\nnetworks"),
               levels = c("CollecTRI\nnetwork", "1,000 rewired\nnetworks")),
    y = c(null$real_median_rho, null$null_median_rho_mean),
    sd = c(0, null$null_median_rho_sd))
  ggplot(d, aes(x, y, fill = x)) +
    geom_col(width = 0.55, alpha = 0.8) +
    geom_errorbar(aes(ymin = y - sd, ymax = y + sd), width = 0.15, linewidth = 0.3) +
    scale_fill_manual(values = c("CollecTRI\nnetwork" = COL_NER, "1,000 rewired\nnetworks" = "#B6C8B4"),
                      guide = "none") +
    labs(title = "D  Drug-association strength vs.\ndegree-preserving null",
         x = NULL, y = "median Spearman \u03c1 (286 drugs)") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    annotate("text", x = 1, y = null$real_median_rho - 0.006, vjust = 1.2, size = FONT_BASE/.pt,
             colour = "white", fontface = "bold",
             label = sprintf("%.3f", null$real_median_rho)) +
    annotate("text", x = 2, y = null$null_median_rho_mean + null$null_median_rho_sd,
             vjust = -0.8, size = FONT_BASE/.pt,
             label = sprintf("%.3f \u00b1 %.3f (SD)", null$null_median_rho_mean, null$null_median_rho_sd)) +
    theme_pub()
})

# ---- assemble: 2x2 grid, double-column 180 mm ----------------------------------
panels <- list(pA, pB, pC, pD)
composite <- (free(pA) | pB) / (pC | pD)
HEIGHT_MM <- 132.0   # further increased for taller 2x3 panel A boxes
save_fig(composite, NAME, height_mm = HEIGHT_MM)
save_panels(panels, NAME)
cat(sprintf("[fig01] done; p(tumour vs normal) = %.3e\n", mw_p))
