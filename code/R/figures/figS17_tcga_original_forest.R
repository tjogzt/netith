# ============================================================================
# figS17_tcga_original_forest.R — Supplementary Figure 17: original 29-cancer
# per-unit TCGA survival forest (sensitivity specification, not primary).
# Inputs : results/tcga/tcga_survival_results_fixed.csv,
#          results/tcga/multicancer_meta_analysis_fixed.csv
# Output : results/figures/r/FigS17_tcga_original_spec_forest.{pdf,png}
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
set.seed(SEED)

NAME <- "FigS17_tcga_original_spec_forest"
TCGA_D <- file.path(RESULTS_DIR, "tcga")

surv <- fread(file.path(TCGA_D, "tcga_survival_results_fixed.csv"))
surv <- surv[is.finite(cox_hr) & cox_hr > 0 & n_events >= 10]
setorder(surv, cox_hr)
surv[, ci_lo := exp(log(cox_hr) - 1.96 * cox_se)]
surv[, ci_hi := exp(log(cox_hr) + 1.96 * cox_se)]
surv[, sig := cox_p < 0.05]
surv[, cancer := factor(cancer_type, levels = rev(cancer_type))]
surv[, sig_lab := factor(ifelse(sig, "p < 0.05", "p \u2265 0.05"),
                         levels = c("p < 0.05", "p \u2265 0.05"))]
meta <- fread(file.path(TCGA_D, "multicancer_meta_analysis_fixed.csv"))[1]

p <- ggplot(surv, aes(cox_hr, cancer)) +
  geom_blank() +
  annotate("segment", x = 1, xend = 1, y = 0.5, yend = nrow(surv) + 0.5,
           linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi, colour = sig_lab),
                 height = 0.25, linewidth = 0.45, show.legend = FALSE) +
  geom_point(aes(colour = sig_lab), size = 1.4) +
  scale_colour_manual(values = setNames(c(COL_SIG, COL_NS), c("p < 0.05", "p \u2265 0.05")),
                      name = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  annotate("point", x = meta$re_hr, y = 0.3, shape = 23, size = 2.5,
           fill = COL_NER, colour = COL_NER) +
  annotate("errorbarh", xmin = meta$re_ci_lower, xmax = meta$re_ci_upper, y = 0.3,
           height = 0.18, colour = COL_NER, linewidth = 0.8) +
  annotate("label", x = 400, y = -1.2, hjust = 1, vjust = 0,
           size = FONT_BASE/.pt, fontface = "bold", colour = COL_NER,
           fill = "white", linewidth = 0,
           label.padding = unit(0.05, "lines"), lineheight = 0.9,
           label = sprintf("RE HR = %.3f [%.3f\u2013%.3f], p = %.3f; FE HR = %.3f; I\u00b2 = %.1f%%",
                           meta$re_hr, meta$re_ci_lower, meta$re_ci_upper,
                           meta$re_p, meta$fe_hr, meta$I2)) +
  scale_x_log10(breaks = c(0.01, 0.1, 1, 10, 100),
                labels = c("0.01", "0.1", "1", "10", "100")) +
  coord_cartesian(xlim = c(0.004, 600), ylim = c(-1.5, nrow(surv) + 1.0)) +
  labs(title = "A  TCGA pan-cancer survival: original 29-cancer per-unit specification",
       subtitle = "Sensitivity specification, not primary; 10,350 samples, 3,232 events; continuous per-unit Cox",
       x = "Hazard ratio per unit NetITH (original specification)", y = NULL) +
  theme_pub() +
  theme(plot.subtitle = element_text(size = FONT_BASE, colour = COL_REF,
                                     hjust = 0, lineheight = 1.15,
                                     margin = margin(t = 0, b = -16, l = 40, unit = "pt")),
        legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.title = element_blank(), legend.direction = "vertical",
        legend.key.size = unit(0.45, "cm"), legend.spacing.y = unit(0.15, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.background = element_blank())

save_fig(p, NAME, height_mm = 165)
cat("[FigS17] saved\n")
