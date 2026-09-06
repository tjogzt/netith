# ============================================================================
# Purpose : Extended Data Figure 3 (R/ggplot2 rewrite of manuscript FigS5):
#           proliferation mediation (D3). (A) mean mediated proportion by drug
#           pathway; (B) per-drug Sobel mediation p-values; (C) NetITH-IC50
#           Spearman rho distribution.
# Inputs  : results/depmap/ext_d3_proliferation_mediation.csv,
#           results/gdsc/gdsc_drug_netith_correlations.csv
# Outputs : results/figures/r/EDFig3_proliferation_mediation.{pdf,png} + panels
# Usage   : Rscript code/R/figures/figED3_proliferation_mediation.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

NAME <- "EDFig3_proliferation_mediation"
DEP <- file.path(RESULTS_DIR, "depmap")
GDSC <- file.path(RESULTS_DIR, "gdsc")

cat("=== EDFig3: Proliferation mediation ===\n")

med <- fread(file.path(DEP, "ext_d3_proliferation_mediation.csv"))
dc  <- fread(file.path(GDSC, "gdsc_drug_netith_correlations.csv"))
stopifnot(all(c("drug", "sobel_p", "prop_mediated") %in% names(med)),
          all(c("drug", "rho", "pathway") %in% names(dc)))

# ---- Panel A: mean mediated proportion by drug pathway -----------------------
med[, drug_upper := toupper(drug)]
dc[, drug_upper := toupper(drug)]
m2 <- merge(med, dc[, .(drug_upper, pathway)], by = "drug_upper", all.x = TRUE)
m2[is.na(pathway), pathway := "Other"]
cp <- m2[, .(m = mean(prop_mediated)), by = pathway][order(-m)]
cp[, pathway := factor(pathway, levels = pathway)]
overall <- mean(med$prop_mediated)

pA <- ggplot(cp, aes(pathway, m)) +
  geom_col(fill = COL_NETITH, alpha = 0.6, width = 0.6) +
  geom_hline(yintercept = overall, linetype = "dashed", colour = COL_NER, linewidth = 0.5) +
  annotate("text", x = -Inf, y = overall, hjust = -0.02, vjust = -0.8, size = FONT_BASE/.pt,
           fontface = "bold", colour = COL_NER,
           label = sprintf("Overall = %.1f%%", 100 * overall)) +
  labs(title = "A  Mediated proportion by drug class",
       x = NULL, y = "Mean mediated proportion") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# ---- Panel B: per-drug Sobel mediation p-values (waterfall) -------------------
ms <- med[order(sobel_p)]
ms[, rank := seq_len(.N)]
ms[, neg_log_sobel := -log10(pmax(sobel_p, 1e-50))]
ms[, sigb := sobel_p < 0.05]
n_sig_b <- sum(ms$sigb)

pB <- ggplot(ms, aes(rank, neg_log_sobel)) +
  geom_col(aes(fill = sigb), width = 1, alpha = 0.7) +
  scale_fill_manual(values = c(`TRUE` = COL_SIG, `FALSE` = COL_NS), guide = "none") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = FONT_BASE/.pt,
           fontface = "bold", colour = COL_SIG,
           label = sprintf("%d/%d sig\n(%.1f%%)", n_sig_b, nrow(ms), 100 * n_sig_b / nrow(ms))) +
  labs(title = "B  Per-drug Sobel mediation p-values",
       x = "Drug rank", y = "-log\u2081\u2080(Sobel p)") +
  theme_pub()

# ---- Panel C: NetITH-IC50 rho distribution -----------------------------------
rho_b <- dc$rho[is.finite(dc$rho)]
n_pos <- sum(rho_b > 0)
mean_rho <- mean(rho_b)

pC <- ggplot(data.frame(rho = rho_b), aes(rho)) +
  geom_histogram(bins = 40, fill = COL_NETITH, alpha = 0.6, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = mean_rho, linetype = "dashed", colour = COL_NER, linewidth = 0.5) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = FONT_BASE/.pt,
           fontface = "bold",
           label = sprintf("%d/%d positive\nmean \u03c1=%.3f", n_pos, length(rho_b), mean_rho)) +
  labs(title = "C  NetITH\u2013IC\u2085\u2080 \u03c1: before vs. after proliferation adjustment",
       x = "Spearman \u03c1 (NetITH vs. ln IC\u2085\u2080)", y = "Drug count") +
  theme_pub()

p <- pA / pB / pC
save_fig(p, NAME, height_mm = 185.7)
save_panels(list(pA, pB, pC), NAME)

cat(sprintf("  A: %d drugs, %d pathways; overall mean mediated = %.1f%%\n",
            nrow(med), nrow(cp), 100 * overall))
cat(sprintf("  A: extreme pathway mean: %s = %.2f (driven by Sepantronium bromide, prop=%.1f)\n",
            as.character(cp$pathway[nrow(cp)]), cp$m[nrow(cp)], med[drug == "Sepantronium bromide"]$prop_mediated))
cat(sprintf("  B: Sobel p < 0.05: %d / %d (%.1f%%)\n", n_sig_b, nrow(ms), 100 * n_sig_b / nrow(ms)))
cat(sprintf("  C: rho distribution: %d/%d positive, mean rho = %.3f\n",
            n_pos, length(rho_b), mean_rho))
cat(sprintf("  PDF: %s\n", file.path(FIG_DIR, paste0(NAME, ".pdf"))))
