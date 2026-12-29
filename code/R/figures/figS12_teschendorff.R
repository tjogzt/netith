# ============================================================================
# figS12_teschendorff.R — Supplementary Figure 12
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-06
# Inputs  : results/gdsc/teschendorff/signaling_entropy_gdsc.csv,
#           results/gdsc/gdsc_netith_cell_lines.csv,
#           results/gdsc/gdsc_drug_netith_correlations.csv,
#           results/gdsc/teschendorff_benchmark_results.csv
# Outputs : results/figures/r/FigS12_teschendorff_benchmark.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS12_teschendorff.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

NAME <- "FigS12_teschendorff_benchmark"
H_MM <- 4.0495 / 7.0866 * 180   # 102.9 mm (Python figsize 7.0866 x 4.0495 in)

GDSC_D <- file.path(RESULTS_DIR, "gdsc")

# ---- data: SR per cell line, NetITH per cell line, cached benchmark ----------
sr  <- fread(file.path(GDSC_D, "teschendorff", "signaling_entropy_gdsc.csv"))
ni  <- fread(file.path(GDSC_D, "gdsc_netith_cell_lines.csv"))
bm  <- fread(file.path(GDSC_D, "teschendorff_benchmark_results.csv"))

d <- merge(ni, sr, by = "cell_line")
d <- d[is.finite(NetITH) & is.finite(signaling_entropy)]
stopifnot(nrow(d) == bm$n_common[1])   # cached n_common = 507

st <- spearman_test(d$NetITH, d$signaling_entropy)
fmt_p_sci <- function(p, digits = 1) {
  s <- formatC(p, format = "e", digits = digits)
  parts <- strsplit(s, "e", fixed = TRUE)[[1]]
  exp <- as.integer(parts[2])
  sup <- c("-" = "⁻", "+" = "⁺", "0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
           "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹")
  paste0(parts[1], " × 10", paste(sup[strsplit(as.character(exp), "")[[1]]], collapse = ""))
}

rho <- unname(st["rho"]); pv <- unname(st["p"]); nn <- unname(st["n"])
stopifnot(abs(rho - bm$sr_netith_rho[1]) < 1e-3)

# ---- Panel A: SR vs NetITH scatter -------------------------------------------
pA <- ggplot(d, aes(NetITH, signaling_entropy)) +
  geom_point(colour = COL_SIG, alpha = 0.4, size = 1.2) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4,
           size = FONT_BASE/.pt, colour = COL_REF, label = sprintf("n=%d", nn)) +
  labs(title = sprintf("A  Signaling entropy vs NetITH\n\u03c1 = %.3f, p = %s", rho, fmt_p_sci(pv, 1)),
       x = "NetITH (CollecTRI)", y = "Signaling entropy (correlation PPI)") +
  theme_pub() +
  theme(plot.title = element_text(lineheight = 1.3))

# ---- Panel B: distribution comparison (density histograms) --------------------
db <- rbind(
  data.table(value = d$NetITH, metric = "NetITH"),
  data.table(value = d$signaling_entropy, metric = "Signaling entropy (correlation)"))
db <- db[is.finite(value)]
pB <- ggplot(db, aes(value, fill = metric, colour = metric)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, alpha = 0.5,
                 position = "identity", linewidth = 0.2) +
  scale_fill_manual(values = c("NetITH" = COL_NETITH, "Signaling entropy (correlation)" = COL_GDSC)) +
  scale_colour_manual(values = c("NetITH" = COL_NETITH, "Signaling entropy (correlation)" = COL_GDSC)) +
  guides(fill = guide_legend(override.aes = list(colour = NA, linewidth = 0.2)),
         colour = "none") +
  labs(title = "B  Distribution comparison", x = "Entropy value", y = "Density") +
  theme_pub() + theme_fig1_legend() +
  theme(legend.direction = "horizontal", legend.box = "horizontal",
        legend.spacing.x = unit(0.25, "cm"), legend.spacing.y = unit(0, "pt"),
        legend.key.spacing.x = unit(0.08, "cm"))

# ---- composite + save (panels A and B only; no text-only panel) ------------------
p <- pA | pB
save_fig(p, NAME, height_mm = 64.0)
save_panels(list(pA, pB), NAME)

# ---- print key numbers (must match cached CSV) -----------------------------------
cat("=== EDFig6 key numbers ===\n")
cat(sprintf("SR vs NetITH (recomputed): rho=%.4f, p=%.2e, n=%d\n", rho, pv, nn))
cat(sprintf("Cached benchmark CSV    : rho=%.4f, p=%.2e, n_common=%d\n",
            bm$sr_netith_rho[1], bm$sr_netith_p[1], bm$n_common[1]))
cat(sprintf("NetITH directional consistency: %.0f%%\n",
            bm$netith_directional_consistency[1] * 100))
