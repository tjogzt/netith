# ============================================================================
# figS8_crispr_volcano.R — Supplementary Figure 8
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-06
# Inputs  : results/depmap/ext_d1_crispr_netith_correlations.csv
# Outputs : results/figures/r/FigS8_crispr_volcano.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS8_crispr_volcano.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrepel) })

NAME <- "FigS8_crispr_volcano"
DEP <- file.path(RESULTS_DIR, "depmap")

cat("=== EDFig2: CRISPR-NetITH volcano ===\n")

cr <- fread(file.path(DEP, "ext_d1_crispr_netith_correlations.csv"))
stopifnot(all(c("gene", "rho_crispr_netith", "p_crispr_netith") %in% names(cr)))
cr <- cr[is.finite(rho_crispr_netith) & is.finite(p_crispr_netith) & p_crispr_netith > 0]
n_g <- nrow(cr)
bonf <- 0.05 / n_g
cr[, neg_log_p := -log10(pmax(p_crispr_netith, 1e-100))]
cr[, sig := p_crispr_netith < bonf]
n_sig <- sum(cr$sig)

cr[, grp := ifelse(sig, "Bonferroni-significant", "not significant")]
cr[, dir := factor(ifelse(!sig, "n.s.",
                          ifelse(rho_crispr_netith > 0, "\u03c1 > 0", "\u03c1 < 0")),
                   levels = c("\u03c1 > 0", "\u03c1 < 0", "n.s."))]
lab <- cr[sig == TRUE][order(p_crispr_netith)][1:8]
# HEMK2 and DLG5 sat directly on the dashed Bonferroni threshold line; nudge
# them upward so the labels clear the line while staying just above their points.
lab$nudge_y <- ifelse(lab$gene %in% c("HEMK2", "DLG5"), 0.4, 0)
lab$nudge_x <- 0

# Scientific-notation formatter using Unicode superscripts (project p-value style)
fmt_p_sci <- function(p, digits = 1) {
  s <- formatC(p, format = "e", digits = digits)
  parts <- strsplit(s, "e", fixed = TRUE)[[1]]
  exp <- as.integer(parts[2])
  sup <- c("-" = "⁻", "+" = "⁺", "0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
           "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹")
  paste0(parts[1], " × 10", paste(sup[strsplit(as.character(exp), "")[[1]]], collapse = ""))
}

pA <- ggplot(cr, aes(rho_crispr_netith, neg_log_p, colour = dir)) +
  geom_point(data = cr[sig == FALSE], size = 0.3, alpha = 0.15, shape = 16) +
  geom_point(data = cr[sig == TRUE], size = 1.5, alpha = 0.80, shape = 16) +
  geom_text_repel(data = lab, aes(rho_crispr_netith, neg_log_p, label = gene),
                  inherit.aes = FALSE, size = FONT_BASE/.pt, fontface = "italic",
                  colour = "black", seed = SEED, box.padding = 0.35,
                  point.padding = 0.20, min.segment.length = 0,
                  nudge_x = lab$nudge_x, nudge_y = lab$nudge_y,
                  segment.colour = COL_NS, segment.size = 0.25,
                  max.overlaps = Inf) +
  geom_hline(yintercept = -log10(bonf), linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = COL_NS, linewidth = 0.3) +
  scale_colour_manual(values = c("\u03c1 > 0" = COL_NER, "\u03c1 < 0" = COL_SIG,
                                 "n.s." = COL_NS), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  scale_x_continuous(limits = c(-0.44, 0.39),
                     breaks = c(-0.3, -0.15, 0, 0.15, 0.3)) +
  scale_y_continuous(limits = c(0, 19.2), breaks = c(0, 5, 10, 15)) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = FONT_BASE/.pt,
           fontface = "plain", colour = COL_NETITH, lineheight = 0.95,
           label = sprintf("%d genes\nBonferroni p < %s", n_sig, fmt_p_sci(bonf, 1))) +
  labs(title = "CRISPR\u2013NetITH genome-wide (DepMap)",
       x = "\u03c1 (CRISPR Chronos vs. NetITH)",
       y = "-log10(p)") +
  theme_pub() + theme_fig1_legend() +
  theme(legend.direction = "horizontal", legend.box = "horizontal",
        legend.key.spacing.x = unit(0.25, "cm"),
        plot.title = element_text(size = FONT_TITLE, face = "bold", hjust = 0.5))

save_fig(pA, NAME, height_mm = 90, width_mm = 85)
save_panels(list(pA), NAME)

cat(sprintf("  Genes tested: %d\n", n_g))
cat(sprintf("  Bonferroni threshold: %.3e\n", bonf))
cat(sprintf("  Significant (p < bonf): %d / %d (%.1f%%)\n",
            n_sig, n_g, 100 * n_sig / n_g))
cat(sprintf("  rho range: %.3f .. %.3f\n", min(cr$rho_crispr_netith), max(cr$rho_crispr_netith)))
cat(sprintf("  PDF: %s\n", file.path(FIG_DIR, paste0(NAME, ".pdf"))))
