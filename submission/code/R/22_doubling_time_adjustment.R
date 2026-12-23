# ============================================================================
# 22_doubling_time_adjustment.R — Does measured proliferation rate explain the
#                                  NetITH - ln(IC50) association?
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
# Created : 2026-11-30
# Purpose : The proliferation control in the manuscript uses an expression metagene.
#           Here the measured doubling time of each cell line (CCLE annotation,
#           "Doubling.Time.Calculated.hrs") is used instead. Reports
#           rho(NetITH, doubling time) and, per drug, the Spearman association with
#           ln(IC50) and AUC before and after partialling out doubling time, on the
#           same cell lines. Growth-rate-inhibition (GR) metrics themselves are NOT
#           computed: they need the raw dose-response viability curves and assay
#           durations, which are not in the GDSC2 summary table used here.
# Inputs  : results/gdsc/gdsc_netith_cell_lines.csv
#           data/external/ccle/Cell_lines_annotations_20181226.txt
#             (https://data.broadinstitute.org/ccle/Cell_lines_annotations_20181226.txt)
#           $NETITH_DATA_DISK/data/gdsc_download/GDSC2_IC50_all.csv
# Outputs : results/control/doubling_time/{per_drug.csv,summary.json}
# ============================================================================
.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
source(file.path(PROJECT_ROOT, "code", "R", "00_global_config.R"))
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
OUT <- file.path(RESULTS_DIR, "control", "doubling_time"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
MIN_N <- 30L
norm <- function(s) gsub("[^A-Z0-9]", "", toupper(as.character(s)))

netith <- fread(file.path(RESULTS_DIR, "gdsc", "gdsc_netith_cell_lines.csv"))[!is.na(NetITH)]
netith[, key := norm(cell_line)]; netith <- netith[!key %in% key[duplicated(key)]]
an <- fread(file.path(DATA_DIR, "external", "ccle", "Cell_lines_annotations_20181226.txt"), sep = "\t", quote = "")
an[, key := norm(Name)]; an[, dt_h := suppressWarnings(as.numeric(Doubling.Time.Calculated.hrs))]
an <- an[is.finite(dt_h) & dt_h > 0 & !key %in% key[duplicated(key)]]
m <- merge(netith, an[, .(key, dt_h)], by = "key")
ct0 <- cor.test(m$NetITH, m$dt_h, method = "spearman", exact = FALSE)
cat(sprintf("[dt] %d GDSC lines with a measured doubling time; rho(NetITH, doubling time) = %.3f (p = %.2g)\n", nrow(m), ct0$estimate, ct0$p.value))

g <- fread(file.path(DATA_DISK, "data", "gdsc_download", "GDSC2_IC50_all.csv")); g[, key := norm(CELL_LINE_NAME)]; g <- g[key %in% m$key]
one <- function(v) {
  w <- dcast(g, key ~ DRUG_NAME, value.var = v, fun.aggregate = mean); mat <- as.matrix(w[match(m$key, key), -1])
  rbindlist(lapply(colnames(mat), function(d) {
    y <- mat[, d]; ok <- is.finite(y); if (sum(ok) < MIN_N) return(NULL)
    x <- m$NetITH[ok]; z <- m$dt_h[ok]; y <- y[ok]
    raw <- cor(x, y, method = "spearman")
    rx <- resid(lm(rank(x) ~ rank(z))); ry <- resid(lm(rank(y) ~ rank(z))); pr <- cor(rx, ry)
    df <- length(y) - 3; t <- pr * sqrt(df / (1 - pr^2))
    data.table(readout = v, drug = d, n = length(y), rho_raw = raw, p_raw = cor.test(x, y, method = "spearman", exact = FALSE)$p.value,
               rho_partial_dt = pr, p_partial_dt = 2 * pt(-abs(t), df), rho_dt_vs_response = cor(z, y, method = "spearman"))
  }))
}
res <- rbind(one("LN_IC50"), one("AUC"))
res[, `:=`(fdr_raw = p.adjust(p_raw, "BH"), fdr_partial_dt = p.adjust(p_partial_dt, "BH")), by = readout]
fwrite(res, file.path(OUT, "per_drug.csv"))
sm <- function(x) list(n_drugs = nrow(x), median_n_lines = median(x$n), median_rho_raw = median(x$rho_raw), n_pos_raw = sum(x$rho_raw > 0), n_fdr05_raw = sum(x$fdr_raw < 0.05),
  median_rho_partial_dt = median(x$rho_partial_dt), n_pos_partial_dt = sum(x$rho_partial_dt > 0), n_fdr05_partial_dt = sum(x$fdr_partial_dt < 0.05),
  median_rho_doubling_time_vs_response = median(x$rho_dt_vs_response))
s <- list(n_lines = nrow(m), rho_netith_vs_doubling_time = unname(ct0$estimate), p_netith_vs_doubling_time = ct0$p.value,
  doubling_time_source = "CCLE Cell_lines_annotations_20181226.txt, Doubling.Time.Calculated.hrs",
  ln_ic50 = sm(res[readout == "LN_IC50"]), auc = sm(res[readout == "AUC"]))
write_json(s, file.path(OUT, "summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat(toJSON(s, auto_unbox = TRUE, digits = 3, pretty = TRUE), "\n")
