# ============================================================================
# figS10_perturb_seq.R — Supplementary Figure 10
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-06
# Inputs  : results/depmap/perturbation/virtual_perturbation_genome_wide.csv,
#           results/depmap/ext_d5_tf_perturb_mediation.csv,
#           results/depmap/ext_d5_perturb_drug_signature.csv,
#           results/depmap/ext_d5_combinatorial_screen.csv
# Outputs : results/figures/r/FigS10_perturb_seq.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS10_perturb_seq.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrepel) })

NAME <- "FigS10_perturb_seq"
DEP <- file.path(RESULTS_DIR, "depmap")
PERT <- file.path(DEP, "perturbation")

cat("=== EDFig4: Perturb-seq landscape ===\n")

# ---- Panel A: virtual perturbation volcano -----------------------------------
vp <- fread(file.path(PERT, "virtual_perturbation_genome_wide.csv"))
stopifnot(all(c("gene", "cohens_d", "fdr") %in% names(vp)))
vp <- vp[is.finite(cohens_d) & is.finite(fdr) & fdr > 0]
n_vp <- nrow(vp)
bonf_vp <- 0.05 / n_vp
vp[, neg_log_p := -log10(pmax(fdr, 1e-50))]
vp[, sig := fdr < bonf_vp]
n_sig_vp <- sum(vp$sig)

vp[, sig_class := factor(ifelse(!sig, "n.s.",
                                ifelse(cohens_d > 0, "Sig. d > 0", "Sig. d < 0")),
                         levels = c("Sig. d > 0", "Sig. d < 0", "n.s."))]
vp <- vp[order(sig)]

labA <- head(vp[order(fdr)], 6)
pA <- ggplot(vp, aes(cohens_d, neg_log_p, colour = sig_class)) +
  geom_point(aes(size = sig, alpha = sig), shape = 16) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", colour = COL_NER, linewidth = 0.4) +
  geom_hline(yintercept = -log10(bonf_vp), linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_label_repel(data = labA, aes(x = cohens_d, y = neg_log_p, label = gene),
                   inherit.aes = FALSE, size = FONT_BASE / .pt, fontface = "italic",
                   family = "Arial", colour = COL_NETITH,
                   fill = "white", label.size = 0, linewidth = 0,
                   label.padding = unit(0.10, "lines"),
                   box.padding = 0.40, point.padding = 0.30, min.segment.length = 0,
                   segment.colour = COL_REF, segment.size = 0.25,
                   max.overlaps = Inf, seed = SEED) +
  scale_size_manual(values = c(`FALSE` = 0.3, `TRUE` = 1.2), guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 0.15, `TRUE` = 0.6), guide = "none") +
  scale_colour_manual(values = c("Sig. d > 0" = COL_NER, "Sig. d < 0" = COL_SIG,
                                 "n.s." = COL_NS), name = NULL) +
  labs(title = "A  Virtual perturbation effect sizes",
       x = "Cohen's d", y = "-log10(FDR)") +
  theme_pub() +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.key.width = unit(0.20, "cm"), legend.key.height = unit(0.15, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "pt"))

# ---- Panel B: TF perturbation mediation forest -------------------------------
tf <- fread(file.path(DEP, "ext_d5_tf_perturb_mediation.csv"))
stopifnot(all(c("tf", "prop_mediated", "ci95_low", "ci95_high") %in% names(tf)))
top <- tf[which.max(prop_mediated)]
tb <- head(tf[order(-prop_mediated)], 12)
tb <- tb[order(indirect_ab)]                 # lowest indirect effect at bottom
tb[, tf := factor(tf, levels = tf)]
tb[, direction := factor(ifelse(ci95_low > 0, "CI > 0",
                                ifelse(ci95_high < 0, "CI < 0", "CI crosses 0")),
                         levels = c("CI > 0", "CI < 0", "CI crosses 0"))]
pB <- ggplot(tb, aes(indirect_ab, tf, colour = direction)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = COL_DARK) +
  geom_linerange(aes(xmin = ci95_low, xmax = ci95_high), linewidth = 0.35) +
  geom_point(size = 1.7, shape = 16) +
  geom_text(aes(x = pmax(ci95_high, 0), label = sprintf("%.0f%%", 100 * prop_mediated)),
            hjust = -0.18, size = FONT_BASE / .pt, colour = COL_DARK,
            show.legend = FALSE) +
  scale_colour_manual(values = c("CI > 0" = COL_NER, "CI < 0" = COL_SIG,
                                 "CI crosses 0" = COL_NS), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.32))) +
  labs(title = "B  TF perturbation mediation",
       subtitle = "right labels: proportion mediated (%)",
       x = "Indirect effect (a \u00d7 b), bootstrap 95% CI", y = NULL) +
  theme_pub() +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.key.width = unit(0.20, "cm"), legend.key.height = unit(0.15, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "pt"),
        plot.subtitle = element_text(size = FONT_BASE, colour = COL_REF))

# ---- Panel C: perturbation-drug signature coherence ---------------------------
pds <- fread(file.path(DEP, "ext_d5_perturb_drug_signature.csv"))
stopifnot(all(c("drug", "rho_perturb_ic50") %in% names(pds)))
rp <- pds$rho_perturb_ic50[is.finite(pds$rho_perturb_ic50)]
n_neg <- sum(rp < 0)
mean_rp <- mean(rp)
lblC <- sub("=-", "=\u2212", sprintf("%d/%d negative\nmean \u03c1=%.3f",
                                     n_neg, length(rp), mean_rp))

pC <- ggplot(data.frame(rho = rp), aes(rho)) +
  geom_histogram(bins = 40, fill = COL_NETITH, alpha = 0.55, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = mean_rp, linetype = "dashed", colour = COL_NER, linewidth = 0.5) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = FONT_BASE/.pt,
           fontface = "bold", colour = COL_NER,
           label = lblC) +
  labs(title = "C  Perturbation-drug signature coherence",
       x = "\u03c1 (perturbation effect vs. drug sensitivity)", y = "Drug count") +
  theme_pub()

# ---- Panel D: combinatorial TF interactions -----------------------------------
comb <- fread(file.path(DEP, "ext_d5_combinatorial_screen.csv"))
stopifnot(all(c("tf_a", "tf_b", "p_interaction") %in% names(comb)))
n_sig_comb <- sum(comb$p_interaction < 0.05)
n_comb <- nrow(comb)
db <- data.frame(status = factor(c("Significant", "Not significant"),
                                 levels = c("Significant", "Not significant")),
                 n = c(n_sig_comb, n_comb - n_sig_comb))

pD <- ggplot(db, aes(status, n, fill = status)) +
  geom_col(alpha = 0.6, width = 0.5) +
  scale_fill_manual(values = c("Significant" = COL_SIG, "Not significant" = COL_NS), guide = "none") +
  geom_text(data = db, aes(x = status, y = n,
                           label = sprintf("%d\n(%.1f%%)", n, 100 * n / n_comb)),
            vjust = -0.25, size = FONT_BASE/.pt, fontface = "bold",
            colour = COL_REF) +
  labs(title = "D  TF interaction screen (nominal p < 0.05)",
       x = NULL, y = "TF pairs") +
  theme_pub() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18)))

p <- (pA | pB) / (pC | pD)
save_fig(p, NAME, height_mm = 170.0)
save_panels(list(pA, pB, pC, pD), NAME)

cat(sprintf("  A: %d perturbations; Bonferroni %.2e; significant %d (%.1f%%)\n",
            n_vp, bonf_vp, n_sig_vp, 100 * n_sig_vp / n_vp))
cat(sprintf("  B: top mediator: %s, %.1f%% mediated (indirect %.3f/total %.3f), CI95 [%.2f, %.2f] on the indirect scale; strongest of %d TFs\n",
            top$tf, 100 * top$prop_mediated, top$indirect_ab, top$total_c,
            top$ci95_low, top$ci95_high, nrow(tf)))
cat(sprintf("  C: %d/%d negative, mean rho = %.3f\n", n_neg, length(rp), mean_rp))
cat(sprintf("  D: %d/%d interaction pairs significant (%.1f%%)\n",
            n_sig_comb, n_comb, 100 * n_sig_comb / n_comb))
cat(sprintf("  PDF: %s\n", file.path(FIG_DIR, paste0(NAME, ".pdf"))))
