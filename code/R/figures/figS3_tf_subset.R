# ============================================================================
# figS3_tf_subset.R — Supplementary Figure S3: random 50% TF-subset robustness (GDSC). Panels A-C: (A) association strength (per-subset median rho), (B) directionality (drugs with rho>0), (C) construct consistency (subset vs full-set rho).
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/control/tf_subset_50pct_per_subset.csv,
#           results/control/tf_subset_50pct_summary.json
# Outputs : results/figures/r/FigS3_tf_subset_50pct.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/figS3_tf_subset.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(jsonlite) })

NAME <- "FigS3_tf_subset_50pct"

df <- fread(file.path(RESULTS_DIR, "control", "tf_subset_50pct_per_subset.csv"))
summ <- fromJSON(file.path(RESULTS_DIR, "control", "tf_subset_50pct_summary.json"))

stopifnot(nrow(df) == summ$n_subsets)          # 50 subsets
stopifnot(summ$n_drugs == 286L)                # 286 drugs

# ---- Panel A: association strength (per-subset median rho) -------------------
# All 50 subsets shown as jittered points over the box; no bar/histogram binning.
pA <- ggplot(df, aes(x = median_rho, y = "")) +
  geom_boxplot(width = 0.28, fill = COL_NETITH, alpha = 0.18, outlier.shape = NA,
               colour = COL_NETITH, linewidth = 0.3) +
  geom_jitter(position = position_jitter(height = 0.13, width = 0, seed = 49),
              size = 0.7, alpha = 0.55, colour = COL_NETITH) +
  geom_vline(xintercept = summ$full_median_rho, linetype = "dashed",
             colour = COL_GDSC, linewidth = 0.5) +
  scale_x_continuous(limits = c(0, 0.32), breaks = c(0, 0.1, 0.2, 0.3)) +
  labs(title = "A  Association strength",
       x = "median Spearman \u03c1\n(286 drugs)", y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ---- Panel B: directionality (count of drugs with rho > 0) -------------------
pB <- ggplot(df, aes(x = n_pos, y = "", size = n_edges)) +
  geom_jitter(position = position_jitter(height = 0.13, width = 0, seed = 49),
              alpha = 0.55, colour = COL_NETITH) +
  geom_vline(xintercept = summ$full_n_pos, linetype = "dashed",
             colour = COL_GDSC, linewidth = 0.5) +
  scale_x_continuous(limits = c(150, 300), breaks = c(175, 200, 225, 250, 275)) +
  scale_size_continuous(range = c(1.1, 3.4), breaks = c(200, 300, 400),
                        name = "Retained edges") +
  labs(title = "B  Directionality",
       x = "drugs with \u03c1 > 0 (of 286)", y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ---- Panel C: construct consistency (subset vs full-set NetITH) --------------
pC <- ggplot(df, aes(x = rho_with_full, y = "", size = n_edges)) +
  geom_jitter(position = position_jitter(height = 0.13, width = 0, seed = 49),
              alpha = 0.55, colour = COL_NETITH) +
  geom_vline(xintercept = median(df$rho_with_full), linetype = "dotted",
             colour = COL_REF, linewidth = 0.5) +
  scale_x_continuous(limits = c(0.34, 0.86), breaks = c(0.4, 0.5, 0.6, 0.7, 0.8)) +
  scale_size_continuous(range = c(1.1, 3.4), breaks = c(200, 300, 400),
                        name = "Retained edges") +
  labs(title = "C  Construct consistency",
       x = "Spearman \u03c1\n(subset vs full-set NetITH)", y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ---- assemble: one row, double-column 174 mm; shared size legend at bottom --
panels <- list(pA, pB, pC)
composite <- (pA | pB | pC) +
  plot_layout(widths = c(1, 1, 1), guides = "collect") &
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.title = element_text(size = FONT_BASE),
        legend.text = element_text(size = FONT_BASE),
        legend.margin = margin(0, 0, 0, 0))
HEIGHT_MM <- 72
save_fig(composite, NAME, height_mm = HEIGHT_MM, width_mm = 174)
save_panels(panels, NAME)

# ---- key numbers (must match cached CSV / JSON / manuscript) -----------------
n_ge <- sum(df$n_pos >= 283L)
cat("=== FigS3 key numbers ===\n")
cat(sprintf("Subsets: %d (of %d drugs); full-set median rho = %.4f (dashed line in A)\n",
            nrow(df), summ$n_drugs, summ$full_median_rho))
cat(sprintf("Per-subset median rho: median %.4f (range %.4f-%.4f)\n",
            median(df$median_rho), min(df$median_rho), max(df$median_rho)))
cat(sprintf("Drugs with rho>0: median %d / 286 (range %d-%d); %d/50 subsets >= 283\n",
            as.integer(median(df$n_pos)), min(df$n_pos), max(df$n_pos), n_ge))
cat(sprintf("Subset vs full-set NetITH rho: median %.4f (range %.4f-%.4f)\n",
            median(df$rho_with_full), min(df$rho_with_full), max(df$rho_with_full)))
cat(sprintf("[figS3] composite %.0f mm wide x %.1f mm tall\n", 180, HEIGHT_MM))
