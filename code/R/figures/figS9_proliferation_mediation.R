# ============================================================================
# figS9_proliferation_mediation.R — Supplementary Figure 9
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/depmap/ext_d3_proliferation_mediation.csv,
#           results/control/mediation_bootstrap.csv,
#           results/gdsc/gdsc_drug_netith_correlations.csv
# Outputs : results/figures/r/FigS9_proliferation_mediation.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS9_proliferation_mediation.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

NAME <- "FigS9_proliferation_mediation"
DEP <- file.path(RESULTS_DIR, "depmap")
GDSC <- file.path(RESULTS_DIR, "gdsc")

cat("=== EDFig3: Proliferation mediation ===\n")

med  <- fread(file.path(DEP, "ext_d3_proliferation_mediation.csv"))
medb <- fread(file.path(RESULTS_DIR, "control", "mediation_bootstrap.csv"))
dc   <- fread(file.path(GDSC, "gdsc_drug_netith_correlations.csv"))
pr   <- fread(file.path(RESULTS_DIR, "control", "prolif_partial_fdr_recompute.csv"))
stopifnot(all(c("drug", "sobel_p", "prop_mediated") %in% names(med)),
          all(c("drug", "prop_median", "ind_ci_excludes_0") %in% names(medb)),
          all(c("drug", "rho", "pathway") %in% names(dc)),
          all(c("drug", "rho_partial_prolif") %in% names(pr)))

# ---- Panel A: mean mediated proportion by drug pathway -----------------------
medb[, drug_upper := toupper(drug)]
dc[, drug_upper := toupper(drug)]
mb <- merge(medb, dc[, .(drug_upper, pathway)], by = "drug_upper", allow.cartesian = TRUE)
cp <- mb[, .(m = median(prop_median)), by = pathway][order(-m)]
cp[, pathway := factor(pathway, levels = rev(pathway))]  # descending, largest at top after coord_flip
overall <- median(mb$prop_median)
pA <- ggplot(cp, aes(pathway, 100 * m)) +
  geom_col(fill = COL_NER, alpha = 0.85, width = 0.6) +
  geom_hline(yintercept = 100 * overall, linetype = "dashed", colour = COL_SIG, linewidth = 0.4) +
  coord_flip() +
  labs(title = "A  Bootstrap median mediated proportion by drug class",
       x = NULL, y = "Median mediated proportion (%)") +
  theme_pub() +
  theme(axis.text.y = element_text(size = FONT_BASE))

# ---- Panel B: per-drug bootstrap indirect-effect estimates (waterfall) ------
ms <- medb[order(-prop_median)]
ms[, rank := .I]
ms[, ci0 := ind_ci_excludes_0 %in% c(TRUE, "True", "TRUE")]
ms[, col := ifelse(ci0, COL_SIG, COL_NS)]
pB <- ggplot(ms, aes(rank, 100 * prop_median)) +
  geom_col(aes(fill = col), width = 0.8) +
  scale_fill_identity() +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = COL_DARK) +
  annotate("text", x = 0.02 * nrow(ms), y = Inf, hjust = 0, vjust = 1.4,
           size = FONT_BASE/.pt, colour = COL_NER, family = "Arial",
           label = sprintf("%d/286 CI excludes zero", sum(ms$ci0))) +
  labs(title = "B  Per-drug mediated proportion",
       x = "Drug rank", y = "Bootstrap median mediated proportion (%)") +
  theme_pub()

# ---- Panel C: raw vs proliferation-adjusted NetITH-IC50 rho ------------------
# Use the proliferation partial correlation (same 286 drugs); do not mix with
# the MAD partial-correlation file, which is a different adjustment.
pr[, drug_upper := toupper(drug)]
rho_adj <- merge(dc[, .(drug_upper, rho_raw = rho)],
                 pr[, .(drug_upper, rho_adj = rho_partial_prolif)],
                 by = "drug_upper")
stopifnot(nrow(rho_adj) == 286L, sum(is.finite(rho_adj$rho_adj)) == 286L)
rho_long <- rbind(
  data.table(construction = "raw", rho = rho_adj$rho_raw),
  data.table(construction = "proliferation-adjusted", rho = rho_adj$rho_adj)
)
mean_raw <- mean(rho_adj$rho_raw)
mean_adj <- mean(rho_adj$rho_adj)
n_pos_raw <- sum(rho_adj$rho_raw > 0)
n_pos_adj <- sum(rho_adj$rho_adj > 0)

pC <- ggplot(rho_long, aes(rho, fill = construction)) +
  geom_histogram(position = "identity", bins = 40, alpha = 0.45,
                 colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = c(raw = COL_NETITH, `proliferation-adjusted` = COL_NER),
                    breaks = c("raw", "proliferation-adjusted"), name = NULL) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = FONT_BASE/.pt,
           colour = "black", family = "Arial",
           label = sprintf("mean \u03c1: raw %.3f, adjusted %.3f\npositive: raw %d/286, adjusted %d/286",
                           mean_raw, mean_adj, n_pos_raw, n_pos_adj)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(title = "C  NetITH\u2013IC50 correlation",
       x = "Spearman \u03c1 (NetITH vs. ln IC50)", y = "Drug count") +
  theme_pub() +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = FONT_BASE))

# keep A independent of B/C axis alignment so B and C each take half the width
p <- (wrap_elements(pA) / (pB | pC)) + plot_layout(heights = c(1, 0.55))
save_fig(p, NAME, height_mm = 190)
save_panels(list(pA, pB, pC), NAME)

cat(sprintf("  A: %d drugs, %d pathways; overall bootstrap median = %.1f%%\n",
            nrow(medb), nrow(cp), 100 * overall))
cat(sprintf("  B: bootstrap CI excludes zero: %d / %d (%.1f%%)\n",
            sum(ms$ci0), nrow(ms), 100 * sum(ms$ci0) / nrow(ms)))
cat(sprintf("  C: mean rho raw=%.3f, adjusted=%.3f; positive raw=%d, adjusted=%d\n",
            mean_raw, mean_adj, n_pos_raw, n_pos_adj))
cat(sprintf("  PDF: %s\n", file.path(FIG_DIR, paste0(NAME, ".pdf"))))
