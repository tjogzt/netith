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
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggtext) })

NAME <- "Fig1_netith_definition_distribution"

gdsc <- fread(file.path(RESULTS_DIR, "gdsc", "gdsc_netith_cell_lines.csv"))
tcga <- fread(file.path(RESULTS_DIR, "tcga", "tcga_netith_fixed_network.csv"))
null <- jsonlite::fromJSON(file.path(RESULTS_DIR, "control", "random_graph_null_summary.json"))

# ---- Panel A: schematic (pure ggplot annotation; CNS-style restyle) ----
# 2 columns x 3 rows: 1.45-unit boxes with 0.65-unit gaps leave room for visible wrap arrows.
# Math is typeset with italic variables and true super/subscripts (ggtext/HTML);
# green = graph construction/entropy steps; ochre = final scalar output.
box_labels <- c(
  "<span style='font-weight:700;font-size:8.5pt'>TF→Target</span><br><span style='font-weight:400;font-size:8.0pt'>(CollecTRI)</span>",
  "<span style='font-weight:700;font-size:8.5pt'>Weighted graph</span><br><span style='font-weight:400;font-size:8.0pt'><i>A</i> = <i>w</i>·|<i>z</i>|·|<i>z</i>′|<br><i>A</i> ← <i>A</i> + <i>A</i><sup>T</sup></span>",
  "<span style='font-weight:700;font-size:8.5pt'>Laplacian</span><br><span style='font-weight:400;font-size:8.0pt'><i>L</i> = <i>D</i> − <i>A</i></span>",
  "<span style='font-weight:700;font-size:8.5pt'>Eigendecomposition</span><br><span style='font-weight:400;font-size:8.0pt'><i>λ</i><sub>1</sub> … <i>λ</i><sub><i>n</i></sub></span>",
  "<span style='font-weight:700;font-size:8.5pt'>von Neumann entropy</span><br><span style='font-weight:400;font-size:8.0pt'><i>ρ</i><sub><i>i</i></sub> = <i>λ</i><sub><i>i</i></sub> / Tr(<i>L</i>)<br><i>H</i> = −Σ <i>ρ</i><sub><i>i</i></sub>·log<sub>2</sub> <i>ρ</i><sub><i>i</i></sub></span>",
  "<span style='font-weight:700;font-size:8.5pt'>NetITH</span><br><span style='font-weight:400;font-size:8.0pt'>scalar output</span>"
)
box_x <- c(1.85, 5.85, 1.85, 5.85, 1.85, 5.85)
box_y <- c(5.10, 5.10, 3.00, 3.00, 0.90, 0.90)
box_fill <- c(rep(COL_NETITH, 5), COL_NER)
box_text <- c(rep(COL_NETITH, 5), COL_NER)
arrow_col <- "#5F6F66"

pA <- ggplot() +
  scale_x_continuous(limits = c(0, 7.6), breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 6), breaks = NULL, expand = c(0, 0)) +
  annotate("rect", xmin = c(0.15, 0.15), xmax = c(3.55, 3.55),
           ymin = c(4.375, 2.275), ymax = c(5.825, 3.725),
           fill = COL_NETITH, alpha = 0.07, colour = COL_NETITH, linewidth = 0.65) +
  annotate("rect", xmin = c(4.15, 4.15), xmax = c(7.55, 7.55),
           ymin = c(4.375, 2.275), ymax = c(5.825, 3.725),
           fill = COL_NETITH, alpha = 0.07, colour = COL_NETITH, linewidth = 0.65) +
  annotate("rect", xmin = 0.15, xmax = 3.55, ymin = 0.10, ymax = 1.67,
           fill = COL_NETITH, alpha = 0.07, colour = COL_NETITH, linewidth = 0.65) +
  annotate("rect", xmin = 4.15, xmax = 7.55, ymin = 0.10, ymax = 1.67,
           fill = COL_NER, alpha = 0.08, colour = COL_NER, linewidth = 0.7) +
  geom_richtext(data = data.frame(x = box_x, y = box_y, label = box_labels, colour = box_text),
                aes(x, y, label = label, colour = colour), fill = NA, label.color = NA,
                family = "Arial", size = FONT_BASE / .pt, lineheight = 1.02,
                label.padding = unit(0, "pt"), label.margin = unit(0, "pt"),
                hjust = 0.5, vjust = 0.5) +
  scale_colour_identity() +
  # row 1 left -> right
  annotate("segment", x = 3.55, xend = 4.15, y = 5.10, yend = 5.10,
           arrow = arrow(length = unit(1.0, "mm"), type = "closed"), colour = arrow_col, linewidth = 0.65, lineend = "round") +
  # wrap: row 1 right -> row 2 left (single rounded path)
  annotate("path", x = c(5.85, 5.85, 1.85, 1.85), y = c(4.375, 4.02, 4.02, 3.725),
           arrow = arrow(length = unit(1.0, "mm"), type = "closed"), colour = arrow_col, linewidth = 0.65, lineend = "round", linejoin = "round") +
  # row 2 left -> right
  annotate("segment", x = 3.55, xend = 4.15, y = 3.00, yend = 3.00,
           arrow = arrow(length = unit(1.0, "mm"), type = "closed"), colour = arrow_col, linewidth = 0.65, lineend = "round") +
  # wrap: row 2 right -> row 3 left
  annotate("path", x = c(5.85, 5.85, 1.85, 1.85), y = c(2.275, 1.92, 1.92, 1.67),
           arrow = arrow(length = unit(1.0, "mm"), type = "closed"), colour = arrow_col, linewidth = 0.65, lineend = "round", linejoin = "round") +
  # row 3 left -> right
  annotate("segment", x = 3.55, xend = 4.15, y = 0.89, yend = 0.89,
           arrow = arrow(length = unit(1.0, "mm"), type = "closed"), colour = arrow_col, linewidth = 0.65, lineend = "round") +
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

fmt_p_sci <- function(p, digits = 1) {
  s <- formatC(p, format = "e", digits = digits)
  parts <- strsplit(s, "e", fixed = TRUE)[[1]]
  exp <- as.integer(parts[2])
  sup <- c("-" = "⁻", "+" = "⁺", "0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
           "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹")
  paste0(parts[1], " × 10", paste(sup[strsplit(as.character(exp), "")[[1]]], collapse = ""))
}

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
           colour = COL_REF,
           label = if (mw_p < 0.001) sprintf("Mann-Whitney\np = %s", fmt_p_sci(mw_p)) else sprintf("Mann-Whitney\np = %.2f", mw_p)) +
  labs(title = "C  TCGA primary tumour vs. normal",
       x = "NetITH", y = "Density") +
  theme_pub() +
  theme(plot.title.position = "plot", plot.title = element_text(size = FONT_TITLE, face = "bold"),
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
    scale_fill_manual(values = c("CollecTRI\nnetwork" = COL_NETITH, "1,000 rewired\nnetworks" = "#B6C8B4"),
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
