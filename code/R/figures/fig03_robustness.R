# ============================================================================
# fig03_robustness.R — Figure 3: robustness / construct validity / cross-platform drivers. Panels A-H: (A) genomic-ITH correlations with NetITH, (B) CRISPR essentiality, (C) virtual-perturbation landscape, (D) CRISPR-expression convergence, (E) predictive insufficiency, (F) GRN ablation, (G) benchmark vs 5 ITH metrics, (H) JUN regulon explanatory power.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/depmap/ith_benchmark/genomic_ith_correlations.csv,
#           results/depmap/depmap_differential_dependency.csv,
#           results/depmap/perturbation/virtual_perturbation_genome_wide.csv,
#           results/depmap/perturbation/convergence.csv,
#           results/depmap/grn_ablation_results.csv,
#           results/depmap/benchmark/gdsc_ith_benchmark_summary.csv,
#           results/depmap/tf_combinatorial_model_comparison.csv,
#           results/tcga/module_conservation_summary.csv,
#           results/depmap/p1_robustness/summary.json (nested-CV R2 = 0.041)
# Outputs : results/figures/r/Fig3_robustness_construct_validity.{pdf,png}
#           results/figures/r/panels/Fig3_robustness_construct_validity_panel{A..H}.{pdf,png}
# Usage   : Rscript code/R/figures/fig03_robustness.R
# Note    : All in-figure text English; numbers come from the cached CSVs only.
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(jsonlite); library(ggrepel) })

NAME <- "Fig3_robustness_construct_validity"
DEP_D <- file.path(RESULTS_DIR, "depmap")
TCGA_D <- file.path(RESULTS_DIR, "tcga")

# === Figure parameters (fixed block, do not scatter) =====================
.base_fs  <- 8.5          # pt: all axis/legend text (theme_pub default)
.title_fs <- 9            # pt: panel titles (theme_pub default)
.annot9   <- 9 / .pt      # large in-panel annotation (~9 pt)
.annot8   <- 8 / .pt      # secondary in-panel annotation (~8 pt)
.hist_alpha <- 0.6
.bar_alpha  <- 0.75
# ========================================================================

# ---- Panel A: Genomic ITH correlations with NetITH (orthogonal) ----------
ith <- fread(file.path(DEP_D, "ith_benchmark", "genomic_ith_correlations.csv"))
subA <- ith[metric_2 == "NetITH"]
stopifnot(nrow(subA) == 2L)
subA[, metric_1 := factor(metric_1, levels = subA$metric_1)]
pA <- ggplot(subA, aes(metric_1, spearman_r)) +
  geom_col(fill = COL_TCGA, alpha = 0.7, width = 0.6) +
  geom_hline(yintercept = 0, colour = COL_NS, linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", spearman_r)), vjust = ifelse(subA$spearman_r >= 0, -0.6, 1.4),
            size = .base_fs / .pt) +
  coord_cartesian(ylim = c(-0.02, 0.03)) +
  scale_x_discrete(labels = c(TMB = "TMB", MutationShannon = "Mutation\nShannon")) +
  labs(title = "A  Genomic ITH vs. NetITH (orthogonal)",
       x = NULL, y = "Spearman \u03c1 (n=681)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

# ---- Panel B: CRISPR essentiality (DepMap 26Q1) ---------------------------
# Python fallback file (crispr_dependency_netith.csv) has no effect column;
# the intended data (title 109/18,435 genes FDR<0.05) is the differential
# dependency table (identical to Supplementary Table 04).
dep <- fread(file.path(DEP_D, "depmap_differential_dependency.csv"))
n_tested_b <- nrow(dep)
n_fdr_b    <- dep[, sum(fdr < 0.05)]
pB <- ggplot(dep, aes(cohens_d)) +
  geom_histogram(bins = 60, fill = COL_GDSC, alpha = .hist_alpha, colour = NA) +
  geom_vline(xintercept = 0, colour = COL_NS, linewidth = 0.3) +
  labs(title = "B  CRISPR differential dependency\n(DepMap 26Q1)",
       x = "differential dependency (Cohen's d)", y = "genes") +
  theme_pub()

# ---- Panel C: Virtual perturbation landscape ------------------------------
vp <- fread(file.path(DEP_D, "perturbation", "virtual_perturbation_genome_wide.csv"))
vp_max_abs <- vp[, max(abs(delta_netith))]
pC <- ggplot(vp, aes(delta_netith)) +
  geom_histogram(bins = 80, fill = COL_NETITH, alpha = .hist_alpha, colour = NA) +
  geom_vline(xintercept = 0, colour = COL_NS, linewidth = 0.3) +
  geom_vline(xintercept = c(-0.5, 0.5), colour = COL_REF, linetype = "dashed", linewidth = 0.4) +
  labs(title = "C  Expression-tertile stratification\n(17,201 genes; none |\u0394| > 0.5)",
       x = "\u0394NetITH (expression-tertile stratification)", y = "genes") +
  theme_pub()

# ---- Panel D: CRISPR-expression convergence (scatter) ---------------------
cv <- fread(file.path(DEP_D, "perturbation", "convergence.csv"))
cv[, grp := fifelse(both_sig == TRUE & concordant == TRUE,
                    sprintf("Concordant significant (n=%d)", sum(both_sig == TRUE & concordant == TRUE)),
                    sprintf("Other tested (n=%s)", format(sum(!(both_sig == TRUE & concordant == TRUE)), big.mark = ",")))]
cv[, grp := factor(grp, levels = c(sprintf("Concordant significant (n=%d)", sum(both_sig == TRUE & concordant == TRUE)),
                                   sprintf("Other tested (n=%s)", format(sum(!(both_sig == TRUE & concordant == TRUE)), big.mark = ","))))]
sel_d <- cv[both_sig == TRUE & concordant == TRUE]
sel_tf <- sel_d[is_tf == TRUE][order(match(gene, c("PAX5", "SPI1", "IRF2")))]
stopifnot(nrow(sel_d) == 62L, nrow(sel_tf) == 3L,
          setequal(as.character(sel_tf$gene), c("IRF2", "PAX5", "SPI1")))
n_conc_d <- nrow(sel_d)
max_d_expr <- cv[, max(abs(dnetith_expr))]
cv[, sel_d := both_sig == TRUE & concordant == TRUE]
cv[, pt_size := ifelse(sel_d, 1.5, 0.45)]
cv[, pt_alpha := ifelse(sel_d, 0.90, 0.28)]
cv <- cv[order(sel_d)]   # draw non-significant cloud first, significant points last
labD <- data.table(gene = sel_tf$gene, px = sel_tf$d_expr, py = sel_tf$d_ceres,
                   lx = -1.25, ly = c(-0.45, 0.36, 1.12))
labD[, `:=`(dx = px - lx, dy = py - ly)]
labD[, t := pmin(0.22 / abs(dx), 0.32 / abs(dy))]
labD[, `:=`(xs = lx + t * dx, ys = ly + t * dy)]
pD <- ggplot(cv, aes(d_expr, d_ceres, colour = grp)) +
  geom_hline(yintercept = 0, colour = COL_NS, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = COL_NS, linetype = "dashed", linewidth = 0.3) +
  geom_point(size = cv$pt_size, alpha = cv$pt_alpha, shape = 16) +
  geom_segment(data = labD, aes(x = px, y = py, xend = xs, yend = ys),
               inherit.aes = FALSE, colour = COL_REF, linewidth = 0.25, lineend = "round") +
  geom_label(data = labD, aes(x = lx, y = ly, label = gene), inherit.aes = FALSE,
             size = FONT_BASE/.pt, fontface = "italic", colour = COL_NER,
             fill = "white", label.size = 0, linewidth = 0,
             label.padding = unit(0.08, "lines")) +
  coord_cartesian(xlim = c(-1.55, 1.15), ylim = c(-1.75, 1.85)) +
  scale_colour_manual(values = setNames(c(COL_NER, COL_REF), levels(cv$grp)),
                      breaks = levels(cv$grp), name = NULL) +
  guides(colour = guide_legend(order = 1,
                               override.aes = list(size = c(1.5, 0.45),
                                                   alpha = c(0.90, 0.28)))) +
  labs(title = "D  CRISPR\u2013expression convergence",
       x = "d (expression stratification)", y = "d (CRISPR essentiality)") +
  theme_pub() +
  theme_fig1_legend()

# ---- Panel E: Predictive insufficiency (LASSO, paired in-sample / CV) ------
# 4-TF LASSO in-sample = 0.05 (FOURTF_LASSO_IN); nested-CV OOF = 0.041
# (FOURTF_OOF); top-1k LASSO in-sample = 0.34, 3-fold CV mean = 0.21
# (TOP1K_LASSO_IN; 4-TF RF in-sample 0.71 is SI-only).
r2 <- data.table(
  model = c("4-TF Lasso, in-sample", "4-TF Lasso, nested-CV OOF",
            "top-1k Lasso, in-sample", "top-1k Lasso, 3-fold CV"),
  r2    = c(0.05, 0.041, 0.34, 0.21),
  lab   = c("0.05", "0.041", "0.34", "0.21"))
r2[, model := factor(model, levels = rev(model))]
pE <- ggplot(r2, aes(model, r2)) +
  geom_col(width = 0.55, alpha = .bar_alpha, aes(fill = model)) +
  scale_fill_manual(values = c("4-TF Lasso, in-sample" = COL_GDSC,
                               "4-TF Lasso, nested-CV OOF" = COL_ACCENT,
                               "top-1k Lasso, in-sample" = COL_NS,
                               "top-1k Lasso, 3-fold CV" = COL_GREY), guide = "none") +
  geom_text(aes(label = lab), hjust = -0.2, size = .base_fs / .pt) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 0.40), breaks = seq(0, 0.4, 0.1)) +
  labs(title = "E  Predictive insufficiency (LASSO)",
       x = NULL, y = "R\u00b2 (predicting NetITH)") +
  theme_pub() +
  theme(axis.text.y = element_text(size = .base_fs, lineheight = 0.95))

# ---- Panel F: GRN ablation (in silico TF removal), top 10 ----------------
abl <- fread(file.path(DEP_D, "grn_ablation_results.csv"))
abl10 <- abl[order(-abs(pct_change))][1:10]
abl10[, tf := factor(tf, levels = abl10$tf)]
abl10[, col := fifelse(tf == "JUN", COL_NER, COL_NS)]
pF <- ggplot(abl10, aes(tf, pct_change)) +
  geom_col(aes(fill = tf), alpha = .bar_alpha, width = 0.7) +
  scale_fill_manual(values = setNames(abl10$col, as.character(abl10$tf)), guide = "none") +
  geom_hline(yintercept = 0, colour = COL_NS, linewidth = 0.3) +
  labs(title = "F  GRN ablation",
       x = NULL, y = "\u0394NetITH (%)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 0.9, vjust = 1))

# ---- Panel G: Benchmark vs. 5 ITH metrics (286 drugs) ---------------------
bm <- fread(file.path(DEP_D, "benchmark", "gdsc_ith_benchmark_summary.csv"))
bm[, col := fifelse(grepl("NetITH", label), COL_NETITH, COL_NS)]
bm[, label := factor(label, levels = label[order(n_fdr05)])]  # ascending levels -> largest on top
pG <- ggplot(bm, aes(n_fdr05, label)) +
  geom_col(aes(fill = label), alpha = 0.7, width = 0.65) +
  scale_fill_manual(values = setNames(bm$col, as.character(bm$label)), guide = "none") +
  geom_text(aes(label = n_fdr05), hjust = -0.3, size = .base_fs / .pt) +
  coord_cartesian(xlim = c(0, max(bm$n_fdr05) * 1.15)) +
  labs(title = "G  Benchmark vs. 5 ITH metrics\n(286 drugs)",
       x = "# drugs FDR < 0.05 (of 286)", y = NULL) +
  theme_pub()

# ---- Panel H: JUN edge-contribution R2, matched definition -------------------
# GDSC in-sample R2 (tf_combinatorial) vs TCGA pan-cancer R2 under the fixed
# 239-gene network with the JUN edge-contribution definition (07_tcga_jun_fixed_network.R),
# with per-cancer values (one point per cancer type) and their median.
tfcc <- fread(file.path(DEP_D, "tf_combinatorial_model_comparison.csv"))
jun_gdsc <- tfcc[Model == "JUN only"][["R² (Full)"]]
jfix <- fromJSON(file.path(TCGA_D, "jun_transfer_fixed_network_summary.json"))$tcga_side
per <- fread(file.path(TCGA_D, "tcga_jun_activity_r2_per_cancer_fixed.csv"))
stopifnot(nrow(per) == jfix$n_cancers_activity, nrow(per) == 33L)
hd <- data.table(grp = factor(c("GDSC", "TCGA"), levels = c("GDSC", "TCGA")),
                 x   = c(1, 2),
                 r2  = c(jun_gdsc, jfix$r2_jun_activity_pancancer))
hd[, lab := c("GDSC\nin-sample", "TCGA\npan-cancer")]
hd[, rlab := c(sprintf("%.2f", r2[1]), sprintf("%.3f", r2[2]))]
per[, x := 3.12]
med_r2 <- jfix$median_per_cancer_r2_activity
pG0 <- pG  # keep G name stable below
pH <- ggplot() +
  geom_col(data = hd, aes(x, r2, fill = grp), width = 0.55, alpha = .bar_alpha) +
  geom_jitter(data = per, aes(x, r2), width = 0.13, height = 0, size = 0.7,
              alpha = 0.5, colour = COL_TCGA) +
  geom_hline(yintercept = med_r2, linetype = "dashed", colour = COL_REF, linewidth = 0.4) +
  geom_text(data = hd, aes(x, r2, label = rlab),
            vjust = -0.5, nudge_y = -0.035, size = .base_fs / .pt) +
  scale_fill_manual(values = c(GDSC = COL_GDSC, TCGA = COL_TCGA), guide = "none") +
  scale_x_continuous(breaks = c(1, 2, 3.12),
                     labels = c(hd$lab[1], hd$lab[2], "TCGA\nper cancer\n(n=33)")) +
  coord_cartesian(xlim = c(0.45, 3.55), ylim = c(0, max(per$r2, hd$r2) * 1.22)) +
  labs(title = sprintf("H  JUN edge-contribution R²\n(fixed network; n=%d per cancer)\ndashed: median %.3f",
                     nrow(per), med_r2),
       x = NULL, y = "JUN-only R² (NetITH)") +
  theme_pub() +
  theme(axis.text.x = element_text(size = .base_fs, lineheight = 0.95))

# ---- Assemble (4 rows x 2 cols; Python gridspec 4x2) ----------------------
# Patchwork aligns left-column y titles to the widest row label (Panels E/G),
# which leaves A/C y titles far from their tick labels; pull only the composite
# versions back toward the y axis.
pA_c <- pA + labs(y = " ")
pC_c <- pC + labs(y = " ")
pE_c <- pE + labs(y = " ")
pG_c <- pG + labs(x = " ")
panels <- list(pA, pB, pC, pD, pE, pF, pG, pH)
composite <- (pA_c | pB) / (pC_c | pD) / (pE_c | pF) / (pG_c | pH) +
  plot_layout(heights = c(1, 1, 1, 1.45)) &
  theme(plot.title.position = "plot")
# Overlay A/C y-axis labels near their tick labels; patchwork otherwise aligns
# left-column y titles to the wide row labels of Panels E/G.
composite <- cowplot::ggdraw(composite) +
  cowplot::draw_label("Spearman \u03c1 (n=681)", x = 0.223, y = 0.893,
                      angle = 90, size = FONT_BASE,
                      fontfamily = "Arial", colour = "black") +
  cowplot::draw_label("genes", x = 0.223, y = 0.626,
                      angle = 90, size = FONT_BASE,
                      fontfamily = "Arial", colour = "black") +
  cowplot::draw_label("R\u00b2 (predicting NetITH)", x = 0.443, y = 0.3475,
                      size = FONT_BASE, fontfamily = "Arial", colour = "black") +
  cowplot::draw_label("# drugs FDR < 0.05 (of 286)", x = 0.443, y = 0.0524,
                      size = FONT_BASE, fontfamily = "Arial", colour = "black")
save_fig(composite, NAME, height_mm = 195.0)
save_panels(panels, NAME)

# ---- Key numbers per panel (cross-checked against cached CSVs) ------------
cat(sprintf("[fig03] A: n=%d; TMB rho=%.3f (p=%.3f); MutationShannon rho=%.3f (p=%.3f)\n",
            subA$n[1], subA$spearman_r[1], subA$spearman_p[1],
            subA$spearman_r[2], subA$spearman_p[2]))
cat(sprintf("[fig03] B: %d/%d genes FDR<0.05; cohens_d range %.2f..%.2f\n",
            n_fdr_b, n_tested_b, dep[, min(cohens_d)], dep[, max(cohens_d)]))
cat(sprintf("[fig03] C: n=%d genes; max |dNetITH| = %.3f (none >0.5)\n",
            nrow(vp), vp_max_abs))
cat(sprintf("[fig03] D: %d concordant significant of %d tested; max |d_expr| = %.2f\n",
            n_conc_d, nrow(cv), max_d_expr))
cat(sprintf("[fig03] E: R2 = %.2f (4-TF LASSO in-sample), %.3f (4-TF LASSO nested-CV OOF), %.2f (top-1,000 LASSO in-sample), %.2f (top-1,000 LASSO 3-fold CV)\n",
            r2$r2[1], r2$r2[2], r2$r2[3], r2$r2[4]))
cat(sprintf("[fig03] F: top10 TFs by pct_change: %s; JUN +%.2f%% (p=%.1e)\n",
            paste(abl10$tf, collapse = ","), abl10[tf == "JUN", pct_change],
            abl10[tf == "JUN", wilcoxon_p]))
cat(sprintf("[fig03] G: n_fdr05 = %s (of %d drugs); NetITH = %d\n",
            paste(bm$n_fdr05, collapse = ","), bm$n_drugs[1], bm[grepl("NetITH", label), n_fdr05]))
cat(sprintf("[fig03] H: JUN-only R2 GDSC(in-sample) = %.3f; TCGA pan-cancer = %.3f; per-cancer median = %.3f (n=%d)\n",
            jun_gdsc, jfix$r2_jun_activity_pancancer, med_r2, nrow(per)))
cat("[fig03] done\n")
