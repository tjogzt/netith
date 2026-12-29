# ============================================================================
# figS1_spatial.R — Supplementary Figure S1: spatial transcriptomics. Panels A-C: (A) BRCA Visium radial profile, (B) Xenium tumor vs other cells, (C) ovarian Visium exploratory second cancer.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/depmap/spatial_visium_radial_profile.csv,
#           results/depmap/spatial_visium_netith.csv,
#           results/depmap/spatial_xenium_netith.csv,
#           results/depmap/spatial_visium_OV_netith.csv
# Outputs : results/figures/r/FigS1_spatial_transcriptomics.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS1_spatial.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

NAME <- "FigS1_spatial_transcriptomics"

fmt_p_sci <- function(p, digits = 1) {
  s <- formatC(p, format = "e", digits = digits)
  parts <- strsplit(s, "e", fixed = TRUE)[[1]]
  exp <- as.integer(parts[2])
  sup <- c("-" = "⁻", "+" = "⁺", "0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
           "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹")
  paste0(parts[1], " × 10", paste(sup[strsplit(as.character(exp), "")[[1]]], collapse = ""))
}

fmt_p_html <- function(p, digits = 1) {
  s <- formatC(p, format = "e", digits = digits)
  parts <- strsplit(s, "e", fixed = TRUE)[[1]]
  exp <- as.integer(parts[2])
  paste0(parts[1], " \u00d7 10<sup>", sub("^-", "\u2212", as.character(exp)), "</sup>")
}

# ---- data ------------------------------------------------------------------
rad <- fread(file.path(RESULTS_DIR, "depmap", "spatial_visium_radial_profile.csv"))
vis <- fread(file.path(RESULTS_DIR, "depmap", "spatial_visium_netith.csv"))
xn  <- fread(file.path(RESULTS_DIR, "depmap", "spatial_xenium_netith.csv"))
ov  <- fread(file.path(RESULTS_DIR, "depmap", "spatial_visium_OV_netith.csv"))

# ---- Panel A: BRCA Visium radial gradient -----------------------------------
stA <- spearman_test(vis$dist_norm, vis$NetITH)          # rho=+0.152, p=8.6e-19
n_spots <- format(sum(rad$n_spots), big.mark = ",")
# signed rho with a true Unicode minus (U+2212) for negative values
fmt_rho <- function(r) sub("^-", "\u2212", sprintf("%+.3f", r))
pA <- ggplot(rad, aes(dist_mid, netith_mean)) +
  geom_line(colour = COL_NETITH, linewidth = 0.6) +
  geom_point(colour = COL_NETITH, size = 1.4) +
  ggtext::geom_richtext(
    data = data.frame(x = 0.5, y = 9.552,
                      lab = sprintf("\u03c1 = %s<br>p = %s (nominal)", fmt_rho(stA["rho"]), fmt_p_html(stA["p"], 1))),
    aes(x = x, y = y, label = lab), inherit.aes = FALSE,
    hjust = 0.5, vjust = 1, size = FONT_BASE/.pt, colour = COL_SIG,
    family = "Arial", fill = NA, label.color = NA,
    label.padding = unit(0.03, "lines")) +
  labs(title = sprintf("A  BRCA Visium (1 section,\nn = %s spots)", n_spots),
       x = "distance from centroid (normalized)",
       y = "mean NetITH (spot-level)") +
  coord_cartesian(ylim = c(9.435, 9.560)) +
  theme_pub()

# ---- Panel B: Xenium tumour vs non-tumour -----------------------------------
xn <- xn[!is.na(cell_type) & !is.na(NetITH)]
tumour_mask <- grepl("tumor|epithelial|malignant", xn$cell_type, ignore.case = TRUE)
tu <- xn$NetITH[tumour_mask]
nt <- xn$NetITH[!tumour_mask]
stopifnot(length(tu) == 15000L, length(nt) == 15000L)
mw_p <- suppressWarnings(wilcox.test(tu, nt)$p.value)     # p=2.07e-95
grp_df <- data.frame(
  group  = factor(c("tumour", "other"), levels = c("tumour", "other")),
  median = c(median(tu), median(nt)),
  sdev   = c(sd(tu), sd(nt)))
# Point-and-whisker display (median +/- SD); bar baselines are not truncated.
ymin <- min(grp_df$median - grp_df$sdev) - 0.03
ymax <- max(grp_df$median + grp_df$sdev) + 0.22
pB <- ggplot(grp_df, aes(group, median)) +
  geom_errorbar(aes(ymin = median - sdev, ymax = median + sdev),
                width = 0.16, linewidth = 0.4, colour = COL_DARK) +
  geom_point(aes(colour = group), size = 2.4) +
  scale_colour_manual(values = c(COL_GDSC, COL_NS), guide = "none") +
  scale_x_discrete(labels = c(sprintf("tumour\n(n=%s)", format(length(tu), big.mark = ",")),
                              sprintf("other\n(n=%s)", format(length(nt), big.mark = ",")))) +
  coord_cartesian(ylim = c(ymin, ymax)) +
  ggtext::geom_richtext(
    data = data.frame(x = 1.5, y = ymax - 0.004,
                      lab = sprintf("tumour > other cells<br>p = %s (Mann-Whitney)", fmt_p_html(mw_p, 1))),
    aes(x = x, y = y, label = lab), inherit.aes = FALSE,
    hjust = 0.5, vjust = 1, size = FONT_BASE/.pt, colour = COL_SIG,
    family = "Arial", fill = NA, label.color = NA,
    label.padding = unit(0.03, "lines")) +
  labs(title = "B  Xenium (1 IDC section;\n30,000-cell random sample)",
       x = NULL, y = "NetITH (per-cell)") +
  theme_pub()

# ---- Panel C: Ovarian Visium negative control --------------------------------
stC <- spearman_test(ov$dist_norm, ov$NetITH)            # rho=-0.017, p=0.28
pC <- ggplot(ov, aes(dist_norm, NetITH)) +
  geom_point(colour = COL_NETITH, alpha = 0.25, size = 0.5) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.35, size = FONT_BASE/.pt,
           colour = COL_REF,
           label = sprintf("\u03c1 = %s\np = %.2f (nominal)", fmt_rho(stC["rho"]), stC["p"])) +
  labs(title = "C  Ovarian Visium\n(1 section; exploratory)",
       x = "distance from centroid (normalized)",
       y = "NetITH (spot-level)") +
  theme_pub()

# ---- assemble: 1x3, double-column 180 mm (original figsize 7.0866 x 2.4297) --
panels <- list(pA, pB, pC)
composite <- pA | pB | pC
HEIGHT_MM <- round(2.4297 / 7.0866 * 180, 1)             # 61.7 mm
save_fig(composite, NAME, height_mm = HEIGHT_MM)
save_panels(panels, NAME)

# ---- key numbers (must match cached data / manuscript) ----------------------
cat("=== FigS1 key numbers ===\n")
cat(sprintf("A BRCA Visium: %s spots; per-spot Spearman rho=%.3f, p=%.1e\n",
            n_spots, stA["rho"], stA["p"]))
cat(sprintf("B Xenium: tumour n=%d median=%.4f | other n=%d median=%.4f | Mann-Whitney p=%.2e\n",
            length(tu), median(tu), length(nt), median(nt), mw_p))
cat(sprintf("C OV Visium: n=%d spots; Spearman rho=%.3f, p=%.3f (nominal; second-cancer exploratory)\n",
            nrow(ov), stC["rho"], stC["p"]))
cat(sprintf("[figS1] composite %.0f mm wide x %.1f mm tall\n", 180, HEIGHT_MM))
