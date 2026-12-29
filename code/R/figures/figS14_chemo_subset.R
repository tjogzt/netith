# ============================================================================
# figS14_chemo_subset.R — Supplementary Figure 14
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/chemo_subset/chemo_results.json,
#           results/chemo_subset/chemo_per_cancer_results.csv,
#           results/chemo_subset/tcga_treatment_classified.csv
# Outputs : results/figures/r/FigS14_treatment_stratified.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS14_chemo_subset.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(jsonlite); library(ggrepel); library(survival) })

NAME <- "FigS14_treatment_stratified"
H_MM <- 160

CHEMO_D <- file.path(RESULTS_DIR, "chemo_subset")
pan <- fromJSON(file.path(CHEMO_D, "chemo_results.json"), simplifyVector = FALSE)
pc <- fread(file.path(CHEMO_D, "chemo_per_cancer_results.csv"))
tc <- fread(file.path(CHEMO_D, "tcga_treatment_classified.csv"))

# darken helper (keeps NPG hues, alters value only)
shade <- function(col, f) {
  m <- col2rgb(col)[, 1]
  rgb(m[1] * f, m[2] * f, m[3] * f, maxColorValue = 255)
}

sig_star <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))

# ---- Panel A: forest plot (All / Treated / Untreated) --------------------------
fa <- data.table(
  label = factor(c("All", "Treated", "Untreated"), levels = c("Untreated", "Treated", "All")),
  hr = c(pan$All$hr, pan$Treated$hr, pan$Untreated$hr),
  lo = c(pan$All$ci_lower, pan$Treated$ci_lower, pan$Untreated$ci_lower),
  hi = c(pan$All$ci_upper, pan$Treated$ci_upper, pan$Untreated$ci_upper),
  p  = c(pan$All$p, pan$Treated$p, pan$Untreated$p),
  col = c(COL_SIG, COL_GDSC, COL_NETITH))
fa[, star := sig_star(p)]

pA <- ggplot(fa, aes(hr, label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi, y = label), width = 0.2, linewidth = 0.5,
                orientation = "y") +
  geom_point(aes(colour = label), size = 2.2) +
  scale_colour_manual(values = setNames(fa$col, fa$label), guide = "none") +
  annotate("text", x = fa$hi + 0.02, y = fa$label,
           label = sprintf("HR = %.3f %s", fa$hr, fa$star), size = FONT_BASE/.pt, hjust = 0) +
  coord_cartesian(xlim = c(0.55, 2.20)) +
  labs(title = "A  NetITH HR by\nTreatment Status", x = "Hazard Ratio (95% CI)", y = NULL) +
  theme_pub() + theme(plot.title = element_text(lineheight = 1.3), aspect.ratio = 1)

# ---- Panel B: 3-year survival by NetITH median split x treatment ---------------
tc2 <- tc[!is.na(netith_bulk) & !is.na(OS.time) & !is.na(OS.event) & OS.time > 0]
med <- median(tc2$netith_bulk)
tc2[, nt := ifelse(netith_bulk > med, "High", "Low")]
tc2[, trt := ifelse(treated == 1, "Trt", "Unt")]
g_counts <- tc2[, .(n = .N), by = .(trt, nt)][n > 50]
km <- summary(survfit(Surv(OS.time, OS.event) ~ trt + nt, data = tc2), times = 1095)
g <- data.table(strata = km$strata, surv3 = km$surv, lo = km$lower, hi = km$upper)
g[, trt := ifelse(grepl("trt=Trt", strata), "Trt", "Unt")]
g[, nt := ifelse(grepl("nt=High", strata), "High", "Low")]
g <- merge(g, g_counts, by = c("trt", "nt"))
g[, lbl := paste0(trt, "-", nt)]
g[, col := ifelse(trt == "Trt", shade(COL_GDSC, ifelse(nt == "Low", 1, 0.8)),
                                  shade(COL_NETITH, ifelse(nt == "Low", 1, 0.8)))]
g[, lbl := factor(lbl, levels = c("Trt-Low", "Trt-High", "Unt-Low", "Unt-High"))]
g <- g[order(lbl)]
cat(sprintf("  [B] KM 3-year survival groups: %s\n",
            paste(sprintf("%s=%.3f (%.3f-%.3f; n=%d)", g$lbl, g$surv3, g$lo, g$hi, g$n), collapse = ", ")))

pB <- ggplot(g, aes(lbl, surv3)) +
  geom_col(aes(fill = lbl), width = 0.6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.35, colour = "black") +
  scale_fill_manual(values = setNames(g$col, g$lbl), guide = "none") +
  geom_text(aes(y = hi + 0.035, label = sprintf("%.0f%%", 100 * surv3)), size = FONT_BASE/.pt,
            vjust = 0) +
  scale_x_discrete(labels = c("Trt-Low" = "Trt\nLow", "Trt-High" = "Trt\nHigh",
                              "Unt-Low" = "Unt\nLow", "Unt-High" = "Unt\nHigh")) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  labs(title = "B  KM 3-Year Survival by\nNetITH \u00d7 Treatment",
       x = NULL, y = "3-Year Survival Probability") +
  theme_pub() + theme(plot.title = element_text(lineheight = 1.3),
                      axis.text.x = element_text(lineheight = 1.25), aspect.ratio = 1)

# ---- Panel C: per-cancer treated vs untreated HR (paired, log scale) -------------
pv <- dcast(pc, cancer ~ group, value.var = "HR")
pv <- pv[!is.na(Treated) & !is.na(Untreated)]
pv[, ratio := Treated / Untreated]
pv[, cancer := factor(cancer, levels = rev(cancer[order(ratio)]))]
cat(sprintf("  [C] per-cancer pairs analysed: %d\n", nrow(pv)))

pcl <- melt(pv[, .(cancer, Treated, Untreated)], id.vars = "cancer",
            variable.name = "stratum", value.name = "HR")
pcl[, stratum := factor(stratum, levels = c("Untreated", "Treated"))]

pC <- ggplot(pcl, aes(HR, cancer)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_line(aes(group = cancer), colour = COL_NS, linewidth = 0.4) +
  geom_point(aes(colour = stratum, shape = stratum), size = 1.7) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), limits = c(0.2, 8),
                labels = c("0.25", "0.5", "1", "2", "4", "8")) +
  scale_colour_manual(values = c(Treated = COL_GDSC, Untreated = COL_NETITH)) +
  scale_shape_manual(values = c(Treated = 16, Untreated = 1)) +
  labs(title = "C  Per-cancer HR:\nTreated vs Untreated",
       x = "Hazard ratio (log scale)", y = NULL) +
  theme_pub() + theme_fig1_legend() +
  theme(plot.title = element_text(lineheight = 1.3),
        legend.direction = "horizontal", legend.box = "horizontal")

# ---- Panel D: NetITH distribution by treatment ----------------------------------
pD <- ggplot(tc2, aes(netith_bulk, fill = treated_label)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, alpha = 0.5, position = "identity",
                 linewidth = 0.2) +
  scale_fill_manual(values = c("Treated" = COL_GDSC, "Untreated/Unknown" = COL_NETITH)) +
  labs(title = "D  NetITH Distribution\nby Treatment", x = "NetITH", y = "Density") +
  theme_pub() + theme_fig1_legend() + theme(plot.title = element_text(lineheight = 1.3), aspect.ratio = 1)

# ---- Panel E: NetITH HR in treated patients (by cancer) --------------------------
trt <- pc[group == "Treated"][order(-n)][1:min(20, .N)]
trt[, y := .N:1]
trt[, col := ifelse(p < 0.05, COL_GDSC, COL_GREY)]
cat(sprintf("  [E] treated cancers plotted: %d\n", nrow(trt)))

pE <- ggplot(trt, aes(log2(pmin(pmax(HR, 0.125), 8)), y)) +
  geom_col(aes(fill = col), width = 0.7) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linewidth = 0.5) +
  scale_y_continuous(breaks = trt$y, labels = sprintf("%s (n=%d)", trt$cancer, trt$n)) +
  labs(title = "E  NetITH HR in\nTreated Patients", x = "log2(HR)", y = NULL) +
  theme_pub() + theme(plot.title = element_text(lineheight = 1.3), aspect.ratio = 1)

# ---- composite + save --------------------------------------------------------------
# Five panels: A/B/C on top, D/E below at their original panel size; F removed.
p <- (pA | pB | pC) / (pD | pE) + plot_layout(heights = c(1, 1))
save_fig(p, NAME, height_mm = H_MM)
save_panels(list(pA, pB, pC, pD, pE), NAME)

# ---- print key numbers ---------------------------------------------------------------
int_p <- as.numeric(pan$interaction_p)
cat("\n=== EDFig8 key numbers ===\n")
cat(sprintf("  All:      HR=%.3f [%.3f-%.3f], p=%.3f, n=%d\n",
            pan$All$hr, pan$All$ci_lower, pan$All$ci_upper, pan$All$p, pan$All$n))
cat(sprintf("  Treated:  HR=%.3f [%.3f-%.3f], p=%.3f, n=%d\n",
            pan$Treated$hr, pan$Treated$ci_lower, pan$Treated$ci_upper, pan$Treated$p, pan$Treated$n))
cat(sprintf("  Untreated:HR=%.3f [%.3f-%.3f], p=%.3f, n=%d\n",
            pan$Untreated$hr, pan$Untreated$ci_lower, pan$Untreated$ci_upper, pan$Untreated$p, pan$Untreated$n))
cat(sprintf("  Interaction p = %.4f\n", int_p))
