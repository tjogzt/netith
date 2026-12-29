# ============================================================================
# figS13_emt_stemness.R — Supplementary Figure 13
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : NetITH Project Team
# Created : 2026-09-07
# Inputs  : data/gdsc/{rna_expr,cell_annot,ensg_symbol_map}.csv,
#           results/gdsc/gdsc_netith_cell_lines.csv, results/tcga/tcga_netith.csv,
#           results/depmap/emt_stemness_results.csv (cached headline stats),
#           $NETITH_DATA_ROOT/xena/tcgapancan/StemnessScores_RNAexp_20170127.2.tsv.gz
#           (data disk via NETITH_DATA_DISK env; see Usage)
# Outputs : results/figures/r/FigS13_emt_stemness_dtp.{pdf,png}
#           + per-panel exports in results/figures/r/panels/
# Usage   : NETITH_DATA_ROOT=$NETITH_DATA_DISK/data Rscript code/R/figures/figS13_emt_stemness.R
# Note    : Former placeholder panel B (TCGA Hallmark EMT ssGSEA) removed: ssGSEA scores unavailable; GDSC EMT panel A suffices.
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrepel) })

NAME <- "FigS13_emt_stemness_dtp"
H_MM <- 4.4291 / 7.0866 * 180   # 112.5 mm (Python figsize 7.0866 x 4.4291 in)

DATA_ROOT <- Sys.getenv("NETITH_DATA_ROOT", unset = file.path(PROJECT_ROOT, "data"))
GDSC_D <- file.path(RESULTS_DIR, "gdsc"); TCGA_D <- file.path(RESULTS_DIR, "tcga")
DEP_D  <- file.path(RESULTS_DIR, "depmap")

# cached headline statistics (authoritative, from Python pipeline)
res <- fread(file.path(DEP_D, "emt_stemness_results.csv"))
stopifnot(nrow(res) == 1L)

# ---- 76-gene EMT signature (Byers/EMT consensus; from Python source) ----------
EMT_EPITHELIAL <- c('CDH1','OCLN','CLDN4','CLDN7','TJP1','TJP2','TJP3','DSP','PKP3',
  'KRT5','KRT7','KRT8','KRT18','KRT19','EPCAM','ESRP1','ESRP2','RAB25','MUC1','ST14',
  'MARVELD2','MARVELD3','GRHL2','OVOL2','ELF3','ELF5','SPINT1','SPINT2','CDS1','LLGL2')
EMT_MESENCHYMAL <- c('CDH2','VIM','FN1','SNAI1','SNAI2','ZEB1','ZEB2','TWIST1','TWIST2',
  'FOXC2','GSC','LEF1','TCF3','TCF4','MMP2','MMP3','MMP9','COL1A1','COL1A2','COL3A1',
  'COL5A2','FBN1','THBS1','THBS2','SPARC','TNC','ITGA5','ITGB1','POSTN','LOX','LOXL2',
  'PDGFRB','TAGLN','ACTA2','ACTG2','MYL9','CNN1','DES','S100A4','FAP','VCAN','CD44',
  'ABCC4','PLOD2','PCOLCE','SERPINE1')
stopifnot(length(EMT_EPITHELIAL) + length(EMT_MESENCHYMAL) == 76L)

# ---- DTP up-regulated markers (Sharma 2010 / Ramirez 2016 / DTP consensus) ----
DTP_UPREGULATED <- c('KDM5A','KDM5B','KDM6A','KDM6B','CDKN1A','CDKN1B','SOX2','SOX10',
  'NGFR','NES','ALDH1A1','ALDH1A3','ABCG2','ABCB1','HES1','HEY1','NOTCH1','NOTCH3',
  'IGF1R','IGFBP2','IGFBP3','WNT5A','FZD7','AXIN2','HDAC1','HDAC2','HDAC3','EZH2',
  'SUZ12','BCL2L1','MCL1','BIRC5','XIAP','NFKB1','NFKB2','RELA','RELB','GDF15',
  'TGFB1','TGFBR1','EPHA2','MET','AXL','EGFR','ATF4','DDIT3','XBP1','GPX4','SLC7A11','NFE2L2')
DTP_DOWNREGULATED <- c('MKI67','PCNA','TOP2A','CCNB1','CCNA2','CDK1','CDK2','PLK1',
  'AURKA','AURKB','MYC','E2F1','E2F2','E2F3','FOXM1','BRCA1','RAD51','TYMS','RRM2','DHFR')

# ==============================================================================
#  load GDSC expression (ENSG x cell lines) and NetITH
# ==============================================================================
cat("=== [EDFig7] loading GDSC expression ===\n")
expr <- fread(file.path(DATA_DIR, "gdsc", "rna_expr.csv"))
setnames(expr, 1, "ensg")
annot <- fread(file.path(DATA_DIR, "gdsc", "cell_annot.csv"))
setnames(annot, 1, "cel_id")
cell_map <- annot[, .(cel_id, cl = `Characteristics.cell.line.`)][cl != "" & !is.na(cl)]

cols_keep <- intersect(names(expr)[-1], cell_map$cel_id)
expr <- expr[, c("ensg", cols_keep), with = FALSE]
setnames(expr, cols_keep, cell_map[match(cols_keep, cel_id), cl])
dup_cl <- duplicated(names(expr))
expr <- expr[, !dup_cl, with = FALSE]
cat(sprintf("  GDSC expression: %d genes x %d cell lines\n", nrow(expr), ncol(expr) - 1))

gmap <- fread(file.path(DATA_DIR, "gdsc", "ensg_symbol_map.csv"))
ensg2sym <- setNames(gmap$symbol, gmap$ensg)
matched <- expr$ensg %in% names(ensg2sym)
cat(sprintf("  Gene coverage: %d/%d (%.1f%%)\n", sum(matched), nrow(expr),
            100 * sum(matched) / nrow(expr)))
expr <- expr[matched]
expr[, ensg := ensg2sym[ensg]]
expr <- expr[!duplicated(ensg)]

m <- as.matrix(expr[, -1, with = FALSE])
rownames(m) <- expr$ensg
rm(expr); gc()

ni <- fread(file.path(GDSC_D, "gdsc_netith_cell_lines.csv"))
common_cells <- intersect(colnames(m), ni$cell_line)
m <- m[, common_cells, drop = FALSE]
netith_vals <- ni[match(common_cells, cell_line), NetITH]
cat(sprintf("  Common cell lines (expr x NetITH): %d\n", length(common_cells)))

# ==============================================================================
#  Panel A: GDSC EMT score (76-gene) vs NetITH
# ==============================================================================
epi <- intersect(EMT_EPITHELIAL, rownames(m)); mes <- intersect(EMT_MESENCHYMAL, rownames(m))
cat(sprintf("  EMT genes available: %d epi + %d mes = %d/76\n",
            length(epi), length(mes), length(epi) + length(mes)))
emt_score <- colMeans(m[mes, , drop = FALSE]) - colMeans(m[epi, , drop = FALSE])
emt_d <- data.table(cell_line = common_cells, emt = emt_score, NetITH = netith_vals)
emt_d <- emt_d[is.finite(emt) & is.finite(NetITH)]
st_emt <- spearman_test(emt_d$emt, emt_d$NetITH)
r2_emt <- summary(lm(NetITH ~ emt, data = emt_d))$r.squared
cat(sprintf("  [A] EMT (GDSC): rho=%.4f, p=%.2e, n=%d (cached: %.4f, %.2e, %d)\n",
            st_emt["rho"], st_emt["p"], st_emt["n"], res$emt_gdsc_rho, res$emt_gdsc_p, res$emt_gdsc_n))
stopifnot(abs(st_emt["rho"] - res$emt_gdsc_rho) < 0.01, st_emt["n"] == res$emt_gdsc_n)

fmt_p_sci <- function(p, digits = 1) {
  s <- formatC(p, format = "e", digits = digits)
  parts <- strsplit(s, "e", fixed = TRUE)[[1]]
  exp <- as.integer(parts[2])
  sup <- c("-" = "⁻", "+" = "⁺", "0" = "⁰", "1" = "¹", "2" = "²", "3" = "³",
           "4" = "⁴", "5" = "⁵", "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹")
  paste0(parts[1], " × 10", paste(sup[strsplit(as.character(exp), "")[[1]]], collapse = ""))
}



pA <- ggplot(emt_d, aes(emt, NetITH)) +
  geom_point(colour = COL_SIG, alpha = 0.4, size = 1.2) +
  geom_smooth(method = "lm", se = FALSE, colour = COL_GDSC, linewidth = 0.5) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4,
           size = FONT_BASE/.pt, colour = COL_REF,
           label = sprintf("n=%d", st_emt["n"])) +
  labs(title = sprintf("A  GDSC: EMT vs NetITH\nρ=%.2f, p = %s", st_emt["rho"],
          ifelse(st_emt["p"] < 0.001, fmt_p_sci(st_emt["p"], 1), sprintf("%.2f", st_emt["p"]))),
       x = "EMT Score (76-gene)", y = "NetITH") +
  theme_pub() + theme(plot.title = element_text(lineheight = 1.3))

# ==============================================================================
#  Panel B: TCGA mRNAsi / EREG (Malta 2018) vs bulk NetITH
# ==============================================================================
cat("=== [EDFig7] loading TCGA mRNAsi (Xena stemness) ===\n")
stem_file <- file.path(DATA_ROOT, "xena", "tcgapancan", "StemnessScores_RNAexp_20170127.2.tsv.gz")
stopifnot(file.exists(stem_file))
# NOTE: file layout is features-as-rows x samples-as-columns (Xena); transpose
stem <- fread(stem_file)
feat_names <- stem[[1]]
samp_ids   <- names(stem)[-1]
m_stem <- as.matrix(stem[, -1, with = FALSE])        # features x samples
stopifnot(all(c("RNAss", "EREG.EXPss") %in% feat_names))
keep <- grepl("-01$", samp_ids)                       # primary tumours only
m_stem <- m_stem[, keep]; samp_ids <- samp_ids[keep]
patient <- substr(samp_ids, 1, 12)                    # first sample per patient
first <- !duplicated(patient)
m_stem <- m_stem[, first]; samp_ids <- samp_ids[first]
i_rna  <- which(feat_names == "RNAss")
i_ereg <- which(feat_names == "EREG.EXPss")
stem <- data.table(sample_id = samp_ids,
                   RNAss     = as.numeric(m_stem[i_rna, ]),
                   EREG.EXPss = as.numeric(m_stem[i_ereg, ]))
cat(sprintf("  mRNAsi primary tumours (deduped): %d\n", nrow(stem)))

tnet <- fread(file.path(TCGA_D, "tcga_netith.csv"))
setnames(tnet, 1, "sample_id")          # unnamed index col duplicates sample
md <- merge(stem[, .(sample_id, RNAss, EREG.EXPss)], tnet, by = "sample_id")
md <- md[is.finite(RNAss) & is.finite(EREG.EXPss) & is.finite(netith_bulk)]
st_m <- spearman_test(md$RNAss, md$netith_bulk)
st_e <- spearman_test(md$EREG.EXPss, md$netith_bulk)
r2_stem <- summary(lm(netith_bulk ~ RNAss, data = md))$r.squared
cat(sprintf("  [B] mRNAsi: rho=%.4f, p=%.2e, n=%d (cached: %.4f, %.2e, %d)\n",
            st_m["rho"], st_m["p"], st_m["n"], res$mrnasi_rho, res$mrnasi_p, res$mrnasi_n))
cat(sprintf("  [B] EREG  : rho=%.4f, p=%.2e, n=%d (cached: %.4f, %.2e)\n",
            st_e["rho"], st_e["p"], st_e["n"], res$ereg_rho, res$ereg_p))
stopifnot(abs(st_m["rho"] - res$mrnasi_rho) < 0.01, st_m["n"] == res$mrnasi_n)

pB <- ggplot(md, aes(RNAss, netith_bulk)) +
  geom_point(colour = COL_SIG, alpha = 0.3, size = 0.8) +
  geom_smooth(method = "lm", se = FALSE, colour = COL_GDSC, linewidth = 0.5) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4,
           size = FONT_BASE/.pt, colour = COL_REF,
           label = sprintf("n=%d", st_m["n"])) +
  labs(title = sprintf("B  TCGA: Stemness vs NetITH\nρ=%.2f, p = %s", st_m["rho"],
          ifelse(st_m["p"] < 0.001, fmt_p_sci(st_m["p"], 1), sprintf("%.2f", st_m["p"]))),
       x = "mRNAsi (Malta 2018)", y = "NetITH (bulk)") +
  theme_pub() + theme(plot.title = element_text(lineheight = 1.3))

# ==============================================================================
#  Panel C: DTP gene enrichment volcano (per-gene NetITH correlations, GDSC)
# ==============================================================================
cat("=== [EDFig7] per-gene NetITH correlations (Spearman) ===\n")
rnk <- t(apply(m, 1, rank, ties.method = "average"))
n_cells <- ncol(m)
netith_r <- rank(netith_vals, ties.method = "average")
rho_g <- as.numeric(cor(t(rnk), netith_r))
tval <- rho_g * sqrt((n_cells - 2) / pmax(1 - rho_g^2, 1e-12))
pval <- 2 * pt(-abs(tval), df = n_cells - 2)
corr_df <- data.table(gene = rownames(m), rho = rho_g, pval = pval)
corr_df[, fdr := p.adjust(pval, method = "BH")]
rm(rnk); gc()

# top-10% |rho| gene set (primary DTP enrichment definition)
thr <- as.numeric(quantile(abs(corr_df$rho), 0.90))
top10 <- corr_df[abs(rho) >= thr, gene]
dtp_expr <- intersect(DTP_UPREGULATED, corr_df$gene)
dtp_down_expr <- intersect(DTP_DOWNREGULATED, corr_df$gene)
a_ <- sum(dtp_expr %in% top10); b_ <- length(dtp_expr) - a_
c_ <- length(setdiff(top10, dtp_expr)); d_ <- nrow(corr_df) - a_ - b_ - c_
ft <- fisher.test(matrix(c(a_, b_, c_, d_), nrow = 2), alternative = "greater")
ad <- sum(dtp_down_expr %in% top10); bd <- length(dtp_down_expr) - ad
cd <- length(setdiff(top10, dtp_down_expr)); dd <- nrow(corr_df) - ad - bd - cd
ftd <- fisher.test(matrix(c(ad, bd, cd, dd), nrow = 2), alternative = "greater")
cat(sprintf("  [C] DTP-up in expr: %d | overlap with top10%%|rho|: %d\n", length(dtp_expr), a_))
cat(sprintf("  [C] DTP-down in expr: %d | overlap with top10%%|rho|: %d (Fisher p=%.4f, OR=%.2f)\n",
            length(dtp_down_expr), ad, ftd$p.value, ftd$estimate))
cat(sprintf("  [C] Fisher exact (one-sided greater): OR=%.3f, p=%.4f (cached: OR=%.3f, p=%.4f, overlap=%d/%d)\n",
            ft$estimate, ft$p.value, res$dtp_odds_ratio, res$dtp_fisher_p,
            res$dtp_overlap_n, res$dtp_total_up))
stopifnot(abs(ft$p.value - res$dtp_fisher_p) < 0.05, a_ == res$dtp_overlap_n,
          length(dtp_expr) == res$dtp_total_up)

set.seed(SEED)   # project-wide seed (49) for the gray subsample
sample_n <- min(5000, nrow(corr_df))
idx <- sample(nrow(corr_df), sample_n)
vol <- rbind(
  corr_df[idx, .(rho, pval, grp = "All genes")],
  corr_df[gene %in% dtp_expr, .(rho, pval, grp = sprintf("DTP-up (n=%d)", length(dtp_expr)))],
  corr_df[gene %in% dtp_down_expr, .(rho, pval, grp = sprintf("DTP-down (n=%d)", length(dtp_down_expr)))])
vol[, neglogp := -log10(pmax(pval, 1e-300))]

pC <- ggplot(vol, aes(rho, neglogp, colour = grp)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = COL_NS, linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = COL_NS, linewidth = 0.3) +
  geom_point(data = vol[grp == "All genes"], alpha = 0.3, size = 0.4) +
  geom_point(data = vol[grp != "All genes"], alpha = 0.85, size = 1.6) +
  geom_text_repel(data = rbind(
                    corr_df[gene %in% dtp_expr][order(pval)][1:5,
                      .(rho, neglogp = -log10(pmax(pval, 1e-300)), gene,
                        grp = sprintf("DTP-up (n=%d)", length(dtp_expr)))],
                    corr_df[gene %in% dtp_down_expr][order(pval)][1:3,
                      .(rho, neglogp = -log10(pmax(pval, 1e-300)), gene,
                        grp = sprintf("DTP-down (n=%d)", length(dtp_down_expr)))]),
                  aes(x = rho, y = neglogp, label = gene, colour = grp), inherit.aes = FALSE,
                  size = FONT_BASE/.pt, fontface = "italic", family = "Arial",
                  box.padding = 0.28, point.padding = 0.22,
                  min.segment.length = 0, segment.colour = COL_REF,
                  segment.size = 0.25, bg.colour = "white", bg.r = 0.10,
                  max.overlaps = Inf, seed = SEED) +
  scale_colour_manual(values = setNames(c(COL_NS, COL_EREG, COL_NER),
                                          c("All genes",
                                            sprintf("DTP-up (n=%d)", length(dtp_expr)),
                                            sprintf("DTP-down (n=%d)", length(dtp_down_expr))))) +
  labs(title = sprintf("C  DTP-marker overlap\nFisher p = %.3f, OR=%.2f",
                       res$dtp_fisher_p, res$dtp_odds_ratio),
       x = "Spearman \u03c1 (gene vs NetITH)", y = "-log10(p)") +
  theme_pub() + theme_fig1_legend() +
  theme(legend.direction = "horizontal", legend.box = "horizontal",
        legend.spacing.x = unit(0.12, "cm"), legend.spacing.y = unit(0, "pt"),
        legend.key.spacing.x = unit(0.04, "cm"),
        plot.title = element_text(lineheight = 1.3))

# ==============================================================================
#  Panel D: biological anchoring summary bars (cached statistics)
# ==============================================================================
bar_d <- data.table(
  label = c("EMT\n(GDSC)", "mRNAsi\n(TCGA)", "EREG\n(TCGA)"),
  rho   = c(res$emt_gdsc_rho, res$mrnasi_rho, res$ereg_rho),
  p     = c(res$emt_gdsc_p,   res$mrnasi_p,   res$ereg_p),
  col   = c(COL_SIG, COL_MRNASI, COL_EREG))
bar_d[, sig := ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))]

pD <- ggplot(bar_d, aes(label, rho)) +
  geom_col(aes(fill = label), width = 0.6, alpha = 0.75, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = setNames(bar_d$col, bar_d$label), name = NULL,
                    breaks = bar_d$label,
                    labels = c("EMT (GDSC)", "mRNAsi (TCGA)", "EREG (TCGA)")) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_text(aes(y = rho + ifelse(rho >= 0, 0.012, -0.010),
                label = sprintf("\u03c1=%.3f (%s)", rho, sig)),
            size = FONT_BASE/.pt, fontface = "bold") +
  labs(title = "D  Anchoring summary\n(*** p < 0.001; ** p < 0.01; * p < 0.05; ns p \u2265 0.05)", x = NULL, y = "Spearman \u03c1 with NetITH") +
  theme_pub() + theme_fig1_legend() +
  theme(legend.direction = "horizontal", legend.box = "horizontal",
        legend.spacing.x = unit(0.16, "cm"), legend.spacing.y = unit(0, "pt"),
        legend.key.spacing.x = unit(0.02, "cm"), legend.key.width = unit(0.18, "cm"),
        plot.title = element_text(lineheight = 1.3),
        axis.text.x = element_text(lineheight = 1.25))

# ==============================================================================
#  composite + save
# ==============================================================================
p <- wrap_plots(list(pA, pB, pC, pD), design = "AB\nCD") +
  plot_layout(heights = c(1, 1), widths = c(1, 1))
save_fig(p, NAME, height_mm = 135.0)
save_panels(list(pA, pB, pC, pD), NAME)

# ---- print key numbers ----------------------------------------------------------
cat("\n=== EDFig7 key numbers ===\n")
cat(sprintf("  EMT (GDSC):    rho=%.4f, p=%.2e, n=%d, R2=%.4f\n", st_emt["rho"], st_emt["p"], st_emt["n"], r2_emt))
cat(sprintf("  mRNAsi (TCGA): rho=%.4f, p=%.2e, n=%d, R2=%.4f\n", st_m["rho"], st_m["p"], st_m["n"], r2_stem))
cat(sprintf("  EREG.EXPss:    rho=%.4f, p=%.2e, n=%d\n", st_e["rho"], st_e["p"], st_e["n"]))
cat(sprintf("  DTP enrichment: Fisher p=%.4f, OR=%.2f, overlap=%d/%d\n",
            res$dtp_fisher_p, res$dtp_odds_ratio, res$dtp_overlap_n, res$dtp_total_up))
