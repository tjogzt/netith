# ============================================================================
# fig02_drug_response.R — Figure 2: drug-response and clinical associations. Panels A-D: (A) TCGA pan-cancer survival meta-analysis forest, (B) GDSC pan-drug resistance (286 drugs), (C) GSE25066 neoadjuvant pCR by NetITH tertile, (D) IMvigor210 immunotherapy response by tertile.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : results/meta_analysis/continuous/{per_cancer,summary}.json/csv,
#           results/gdsc/gdsc_drug_netith_correlations.csv,
#           results/neoadjuvant/gse25066_netith_pcr.csv,
#           results/neoadjuvant/gse25066_fixed_network_netith.csv,
#           results/neoadjuvant/gse25066_fixed_network_summary.json,
#           results/imvigor210/imvigor210_netith_results.csv
# Outputs : results/figures/r/Fig2_drug_response_clinical.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : Rscript code/R/figures/fig02_drug_response.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
set.seed(SEED)

NAME <- "Fig2_drug_response_clinical"
TCGA_D <- file.path(RESULTS_DIR, "tcga"); GDSC_D <- file.path(RESULTS_DIR, "gdsc")

# ---- Panel A: primary per-SD 20-cancer survival forest plot -------------------
pc <- fread(file.path(TCGA_D, "..", "meta_analysis", "continuous", "per_cancer.csv"))
pc[, hr := exp(loghr_per_sd)]
pc[, ci_lo := exp(loghr_per_sd - 1.96 * se_per_sd)]
pc[, ci_hi := exp(loghr_per_sd + 1.96 * se_per_sd)]
pc <- pc[is.finite(hr) & is.finite(se_per_sd) & events >= 50]
setorder(pc, hr)
pc[, cancer := factor(cancer_type, levels = rev(cancer_type))]
pc[, sig_lab := factor(ifelse(p_per_sd < 0.05, "p < 0.05", "p \u2265 0.05"),
                       levels = c("p < 0.05", "p \u2265 0.05"))]
meta <- jsonlite::fromJSON(file.path(TCGA_D, "..", "meta_analysis", "continuous", "summary.json"))$primary_per_sd_REML_HK
pA <- ggplot(pc, aes(hr, cancer)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi, colour = sig_lab),
                 height = 0.25, linewidth = 0.5, show.legend = FALSE) +
  geom_point(aes(colour = sig_lab), size = 1.5) +
  scale_colour_manual(values = setNames(c(COL_SIG, COL_NS), c("p < 0.05", "p \u2265 0.05")),
                      name = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  annotate("point", x = meta$hr, y = 0.25, shape = 23, size = 2.5,
           fill = COL_NER, colour = COL_NER) +
  annotate("errorbarh", xmin = meta$ci[1], xmax = meta$ci[2], y = 0.25,
           height = 0.18, colour = COL_NER, linewidth = 0.8) +
  annotate("label", x = 0.71, y = -2.44, hjust = 0, vjust = 0,
           size = FONT_BASE/.pt, fontface = "bold", colour = COL_NER, fill = "white", label.size = 0,
           label.padding = unit(0.05, "lines"), lineheight = 0.85, linewidth = 0,
           label = sprintf("RE HR = %.3f [%.3f-%.3f]\np = %.3f; I\u00b2 = %.1f%%",
                           meta$hr, meta$ci[1], meta$ci[2], meta$p, meta$I2)) +
  scale_x_log10(labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(xlim = c(0.70, 1.45), ylim = c(-2.50, nrow(pc) + 1.0)) +
  labs(title = "A  TCGA pan-cancer survival (primary per-SD)",
       subtitle = sprintf("20 cancers; 7,822 patients; 2,742 events\nunpenalised Cox; one tumour per patient; 7/20 HR < 1"),
       x = "Hazard ratio per SD of NetITH", y = NULL) +
  theme_pub() +
  theme(plot.subtitle = element_text(size = FONT_BASE, colour = COL_REF,
                                     hjust = 0, lineheight = 1.15,
                                     margin = margin(t = 0, b = -18, l = 38, unit = "pt")),
        legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.title = element_blank(), legend.direction = "vertical",
        legend.key.size = unit(0.45, "cm"), legend.spacing.y = unit(0.15, "cm"), legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank())

# ---- Panel B: GDSC pan-drug resistance (pathway boxplots + drug points) -------
dc <- fread(file.path(GDSC_D, "gdsc_drug_netith_correlations.csv"))
dc[is.na(pathway), pathway := "Unclassified"]
keep <- dc[, .N, by = pathway][N >= 10, pathway]
n_minor <- dc[!pathway %in% keep, .N]
dc[, display := fcase(
  !pathway %in% keep, sprintf("Other/rare (n=%d)", n_minor),
  pathway == "Chromatin histone methylation", "Chromatin methylation",
  pathway == "Chromatin histone acetylation", "Chromatin acetylation",
  pathway == "Other, kinases", "Other kinases",
  pathway == "PI3K/MTOR signaling", "PI3K/MTOR",
  pathway == "ERK MAPK signaling", "ERK/MAPK",
  default = pathway)]
ord <- dc[, .(m = median(rho, na.rm = TRUE)), by = display][order(m), display]
dc[, display := factor(display, levels = ord)]
pB <- ggplot(dc, aes(rho, display)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_boxplot(aes(fill = "Pathway"), width = 0.62, outlier.shape = NA,
               alpha = 0.55, colour = COL_DARK, linewidth = 0.3,
               show.legend = c(fill = TRUE, colour = FALSE)) +
  geom_jitter(aes(colour = fdr < 0.05), height = 0.12, width = 0,
              size = 0.95, alpha = 0.65) +
  scale_fill_manual(values = setNames(COL_NETITH, "Pathway"),
                    labels = c("Pathway (median, IQR)"), name = NULL) +
  scale_colour_manual(
    values = setNames(c(COL_GDSC, COL_TCGA), c("TRUE", "FALSE")),
    breaks = c(TRUE, FALSE),
    labels = c(`TRUE` = sprintf("FDR < 0.05 (n=%d)", sum(dc$fdr < 0.05)),
               `FALSE` = sprintf("FDR \u2265 0.05 (n=%d)", sum(dc$fdr >= 0.05))),
    name = NULL) +
  guides(fill = guide_legend(order = 1, override.aes = list(alpha = 0.55)),
         colour = guide_legend(order = 2, key_glyph = draw_key_point,
                               override.aes = list(size = 1.9, alpha = 1))) +
  labs(title = "B  GDSC pan-drug resistance",
       x = "Spearman \u03c1 (NetITH vs. ln(IC50))", y = NULL) +
  theme_pub() +
  theme(plot.title = element_text(size = FONT_TITLE, face = "bold", hjust = 0,
                                  margin = margin(l = 32.5, unit = "pt")),
        legend.position = "top", legend.title = element_blank(),
        legend.direction = "vertical", legend.box = "vertical",
        legend.box.just = "left", legend.key.width = unit(0.50, "cm"),
        legend.spacing.y = unit(0.15, "cm"), legend.key.size = unit(0.45, "cm"),
        legend.key = element_rect(fill = "transparent", colour = "transparent"),
        legend.margin = margin(0, 0, 0, 0))

# ---- Panel C: GSE25066 neoadjuvant pCR ----------------------------------------
pcr <- fread(file.path(RESULTS_DIR, "neoadjuvant", "gse25066_netith_pcr.csv"))
pcr <- pcr[!is.na(pcr_bin) & !is.na(netith_z)]
pcr[, tert := cut(netith_z, breaks = quantile(netith_z, c(0, 1/3, 2/3, 1)),
                  labels = c("Low", "Mid", "High"), include.lowest = TRUE)]
# Fixed 239-gene network construction (R2 recomputation; cached 62-edge variant was a
# construction artefact: OR 1.27 -> 0.86 when the network was held fixed)
fix <- data.table::fread(file.path(RESULTS_DIR, "neoadjuvant", "gse25066_fixed_network_netith.csv"))
fix[, tert := cut(NetITH_239, breaks = quantile(NetITH_239, c(0, 1/3, 2/3, 1)),
                  labels = c("Low", "Mid", "High"), include.lowest = TRUE)]
rate <- fix[, .(rate = 100 * mean(pcr_bin), n = .N), by = tert]
rate[, tert := factor(tert, levels = c("Low", "Mid", "High"))]
nj <- jsonlite::fromJSON(file.path(RESULTS_DIR, "neoadjuvant", "gse25066_fixed_network_summary.json"))$construction_A
pC <- ggplot(rate, aes(tert, rate, fill = tert)) +
  geom_col(width = 0.6, alpha = 0.75) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", rate, n)), vjust = -0.4, size = FONT_BASE/.pt) +
  scale_fill_manual(values = c(Low = COL_TCGA, Mid = COL_NS, High = COL_GDSC), guide = "none") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = FONT_BASE/.pt, colour = COL_REF,
           label = sprintf("OR = %.2f [%.2f-%.2f]\np = %.2f", nj$or_per_sd, nj$ci[1], nj$ci[2], nj$p)) +
  coord_cartesian(ylim = c(0, 42)) +
  labs(title = "C  GSE25066 neoadjuvant pCR",
       x = "NetITH tertile", y = "pCR rate (%)") +
  theme_pub()

# inset (lower-right): NetITH by pCR status on the fixed 239-gene network
# (absorbed from former Supplementary Fig. 15C; n=306, 57 pCR / 249 RD)
n1 <- sum(fix$pcr_bin == 1); n0 <- sum(fix$pcr_bin == 0)
fix[, resp := factor(ifelse(pcr_bin == 1, sprintf("pCR\n(n=%d)", n1),
                            sprintf("RD\n(n=%d)", n0)),
                     levels = c(sprintf("pCR\n(n=%d)", n1), sprintf("RD\n(n=%d)", n0)))]
mw_fix <- suppressWarnings(wilcox.test(NetITH_239 ~ pcr_bin, data = fix))
mw_lab <- ifelse(mw_fix$p.value < 0.05, "*", "ns")
pC_inset <- ggplot(fix, aes(resp, NetITH_239)) +
  geom_boxplot(aes(fill = resp), width = 0.45, outlier.shape = NA, alpha = 0.75,
               linewidth = 0.3) +
  scale_fill_manual(values = setNames(c(COL_GDSC, COL_TCGA),
                                      c(sprintf("pCR\n(n=%d)", n1),
                                        sprintf("RD\n(n=%d)", n0))), guide = "none") +
  geom_jitter(width = 0.06, size = 0.3, alpha = 0.35) +
  annotate("text", x = 1.5, y = max(fix$NetITH_239) - 0.02 * diff(range(fix$NetITH_239)),
           hjust = 0.5, size = FONT_BASE/.pt,
           label = sprintf("MW %s (p = %.3f)", mw_lab, mw_fix$p.value)) +
  labs(x = NULL, y = "NetITH (fixed network)") +
  theme_pub() +
  theme(axis.text.x = element_text(size = FONT_BASE),
        axis.title.y = element_text(size = FONT_BASE))
# Inset removed from Figure 2C: it obscured the primary tertile bars and was
# not described in the Figure 2 legend. The fixed-network pCR/RD comparison is
# reported in the text and SI (GSE25066 fixed-network analysis).

# ---- Panel D: IMvigor210 immunotherapy ------------------------------------------
imv <- fread(file.path(RESULTS_DIR, "imvigor210", "imvigor210_netith_results.csv"))
imv[, bres := fcase(binaryResponse == "CR/PR", 1, binaryResponse == "SD/PD", 0, default = NA_real_)]
imv <- imv[!is.na(bres) & !is.na(NetITH)]
imv[, z := (NetITH - mean(NetITH)) / sd(NetITH)]
imv[, tert := cut(z, breaks = quantile(z, c(0, 1/3, 2/3, 1)),
                  labels = c("Low", "Mid", "High"), include.lowest = TRUE)]
rate2 <- imv[, .(rate = 100 * mean(bres), n = .N), by = tert]
rate2[, tert := factor(tert, levels = c("Low", "Mid", "High"))]
glm_d <- suppressWarnings(glm(bres ~ z, family = binomial(), data = imv))
or_d <- exp(coef(glm_d)[["z"]]); p_d <- summary(glm_d)$coefficients["z", 4]
se_d <- summary(glm_d)$coefficients["z", 2]
or_d_lo <- exp(coef(glm_d)[["z"]] - 1.96 * se_d); or_d_hi <- exp(coef(glm_d)[["z"]] + 1.96 * se_d)
pD <- ggplot(rate2, aes(tert, rate, fill = tert)) +
  geom_col(width = 0.6, alpha = 0.75) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", rate, n)), vjust = -0.4, size = FONT_BASE/.pt) +
  scale_fill_manual(values = c(Low = COL_TCGA, Mid = COL_NS, High = COL_GDSC), guide = "none") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = FONT_BASE/.pt, colour = COL_REF,
           label = sprintf("OR = %.2f per SD [%.2f-%.2f]\np = %.2f", or_d, or_d_lo, or_d_hi, p_d)) +
  coord_cartesian(ylim = c(0, 42)) +
  labs(title = "D  IMvigor210 anti-PD-L1 response",
       x = "NetITH tertile", y = "Response rate (%)") +
  theme_pub()

panels <- list(pA, pB, pC, pD)
composite <- (((pA | pB) / (pC | pD)) + plot_layout(heights = c(2, 1))) &
  theme(plot.title.position = "plot")
save_fig(composite, NAME, height_mm = 190.0)   # 174 mm full width; C/D compact row
save_panels(panels, NAME)
cat(sprintf("[fig02] done; IMvigor210 OR=%.2f p=%.2f\n", or_d, p_d))
