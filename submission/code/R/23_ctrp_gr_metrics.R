# ============================================================================
# 23_ctrp_gr_metrics.R — Growth-rate-inhibition (GR) readout in CTRPv2
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
# Created : 2026-11-30
# Purpose : Compute GR metrics from the RAW dose-response curves in
#           PSet_CTRPv2.rds (395,263 experiments x up to 29 doses x
#           (Dose, Viability)), then correlate per-cell-line NetITH with
#           per-drug GR_AOC, raw and after lineage residualization — the same
#           analysis as SI-N25 for AAC / ln IC50, now on a growth-corrected
#           readout. This closes the gap noted in Limitations: GR metrics were
#           previously not computed because the GDSC2 summary table lacks raw
#           curves; CTRPv2 provides them.
# Formula : Hafner et al. 2016. With V(c) = x(c)/x_ctrl and x_ctrl = x0*2^(T/tau):
#             GR(c) = 2^(1 + tau*log2(V(c))/T) - 1,  V<=0 -> GR = -1.
#           GR_AOC = - trapezoid(GR over log10 dose); higher = more sensitive.
#           Assay duration T = 72 h (CTRPv2 standard).
# Inputs  : $NETITH_DATA_DISK/data/PSet_CTRPv2.rds (raw dose-response slot)
#           results/gdsc/gdsc_netith_cell_lines.csv
#           data/external/ccle/Cell_lines_annotations_20181226.txt (doubling times)
#           results/cell_info/cell_line_info.csv or CCLE tissue annotation for lineage
# Outputs : results/readout_panels/gr/ctrp_gr_aoc_drugs.csv
#           results/readout_panels/gr/ctrp_gr_lineage_adjusted.csv
#           results/readout_panels/gr/ctrp_gr_summary.json
# ============================================================================
.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
source(file.path(PROJECT_ROOT, "code", "R", "00_global_config.R"))
suppressPackageStartupMessages({library(data.table); library(PharmacoGx); library(jsonlite)})
OUT <- file.path(RESULTS_DIR, "readout_panels", "gr"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
T_ASSAY <- 72  # CTRPv2 assay duration in hours
MIN_N  <- 30L  # minimum cell lines per drug for a correlation
MIN_DOSES <- 4L  # minimum finite dose points per experiment to integrate

norm <- function(s) gsub("[^A-Z0-9]", "", toupper(as.character(s)))
netith <- fread(file.path(RESULTS_DIR, "gdsc", "gdsc_netith_cell_lines.csv"))[!is.na(NetITH)]
netith[, key := norm(cell_line)]; netith <- netith[!key %in% key[duplicated(key)]]

# ---- doubling times ---------------------------------------------------------
an <- fread(file.path(DATA_DIR, "external", "ccle", "Cell_lines_annotations_20181226.txt"), sep = "\t", quote = "")
an[, key := norm(Name)]; an[, dt_h := suppressWarnings(as.numeric(Doubling.Time.Calculated.hrs))]
an <- an[is.finite(dt_h) & dt_h > 0 & !key %in% key[duplicated(key)]]
m <- merge(netith, an[, .(key, dt_h)], by = "key")
cat(sprintf("[dt] %d GDSC-NetITH lines with a measured doubling time\n", nrow(m)))

# ---- raw CTRPv2 dose-response ----------------------------------------------
ps <- readRDS(file.path(DATA_DISK, "data", "PSet_CTRPv2.rds"))
tr <- if (!is.null(attr(ps, "treatmentResponse"))) attr(ps, "treatmentResponse") else attr(ps, "sensitivity")
stopifnot(!is.null(tr), all(c("info", "raw") %in% names(tr)))
raw <- tr$raw                       # experiments x doses x {Dose, Viability}
info <- as.data.table(as.data.frame(tr$info), keep.rownames = "exp")
cell_col <- intersect(c("sampleid", "cellid"), names(info))[1]
drug_col <- intersect(c("treatmentid", "drugid"), names(info))[1]
info[, key := norm(get(cell_col))]
keep_exp <- info$key %in% m$key & info$exp %in% dimnames(raw)[[1]]
info <- info[keep_exp]
cat(sprintf("[raw] %d experiments on %d matched cell lines, %d drugs\n",
            nrow(info), uniqueN(info$key), uniqueN(info[[drug_col]])))

# melt only the kept experiments
sub <- raw[info$exp, , , drop = FALSE]
dose  <- as.data.table(sub[, , "Dose"], keep.rownames = "exp")
viab  <- as.data.table(sub[, , "Viability"], keep.rownames = "exp")
dl <- melt(dose, id.vars = "exp", variable.name = "dose_ix", value.name = "dose")
vl <- melt(viab, id.vars = "exp", variable.name = "dose_ix", value.name = "viab_pct")
d <- merge(dl, vl, by = c("exp", "dose_ix"))
d <- merge(d, info[, .(exp, key, drug = get(drug_col))], by = "exp")
d <- merge(d, m[, .(key, dt_h)], by = "key")
d <- d[is.finite(dose) & dose > 0 & is.finite(viab_pct)]
d[, ld := log10(dose)]
d[, V := pmax(viab_pct / 100, 0)]
d[V <= 0, GR := -1]; d[V > 0, GR := 2^(1 + dt_h * log2(V) / T_ASSAY) - 1]
d <- d[order(exp, ld)]

# GR_AOC per experiment (negative trapezoid area over log10 dose)
setkey(d, exp, ld)
aoc <- d[, if (.N >= MIN_DOSES) .(
  gr_aoc = -sum(0.5 * (GR[-1] + GR[-.N]) * diff(ld)),
  gr_mean = -sum(0.5 * (GR[-1] + GR[-.N]) * diff(ld)) / (max(ld) - min(ld)),
  n_doses = .N), by = .(exp, key, drug)]
cat(sprintf("[aoc] %d experiments integrated\n", nrow(aoc)))

# aggregate per cell line x drug (mean over replicate experiments)
agg <- aoc[, .(gr_aoc = mean(gr_aoc), gr_mean = mean(gr_mean)), by = .(key, drug)]
lines <- intersect(m$key, unique(agg$key))
nt <- m$NetITH[match(lines, m$key)]
dt_map <- m$dt_h[match(lines, m$key)]
cat(sprintf("[match] %d lines with NetITH + doubling time + GR data\n", length(lines)))

wide <- function(v) { w <- dcast(agg, key ~ drug, value.var = v); mm <- as.matrix(w[match(lines, key), -1]); mm[is.nan(mm)] <- NA; mm }
gr_mat <- wide("gr_aoc")

per_drug <- function(mat, x) rbindlist(lapply(colnames(mat), function(dd) {
  y <- mat[, dd]; ok <- is.finite(y); if (sum(ok) < MIN_N) return(NULL)
  ct <- cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)
  data.table(drug = dd, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
}))
res_gr <- per_drug(gr_mat, nt)
res_gr[, fdr := p.adjust(p, "BH")]
fwrite(res_gr, file.path(OUT, "ctrp_gr_aoc_drugs.csv"))

# ---- lineage-adjusted partial correlation -----------------------------------
ci_path <- file.path(DATA_DIR, "external", "ccle", "Cell_lines_annotations_20181226.txt")
ci <- fread(ci_path, sep = "\t", quote = "")
ci[, key := norm(Name)]
tissue_col <- intersect(c("Site_Primary", "Site_primary", "lineage"), names(ci))[1]
lin <- ci$tissueid
if (!"tissueid" %in% names(ci)) { ci[, tissueid := get(tissue_col)] }
lin <- ci$tissueid[match(lines, ci$key)]

partial_per_drug <- function(mat, x, lin) rbindlist(lapply(colnames(mat), function(dd) {
  y <- mat[, dd]; ok <- is.finite(y) & !is.na(lin); if (sum(ok) < MIN_N) return(NULL)
  rx <- resid(lm(rank(x[ok]) ~ factor(lin[ok]))); ry <- resid(lm(rank(y[ok]) ~ factor(lin[ok])))
  pr <- cor(rx, ry); df <- sum(ok) - 3; t <- pr * sqrt(df / (1 - pr^2))
  data.table(drug = dd, n = sum(ok), rho_partial_lineage = pr, p = 2 * pt(-abs(t), df))
}))
p_gr <- partial_per_drug(gr_mat, nt, lin)
p_gr[, fdr := p.adjust(p, "BH")]
fwrite(p_gr, file.path(OUT, "ctrp_gr_lineage_adjusted.csv"))

sm <- function(x, rho_col = "rho") list(
  n_drugs = nrow(x), median_n_lines = median(x$n),
  median_rho = median(x[[rho_col]]), n_pos = sum(x[[rho_col]] > 0),
  n_fdr05 = sum(x$fdr < 0.05), median_abs = median(abs(x[[rho_col]])))
s <- list(
  assay_duration_h = T_ASSAY,
  formula = "GR(c) = 2^(1 + tau*log2(V)/T) - 1 (Hafner 2016); GR_AOC = -trapezoid(GR, log10 dose); higher GR_AOC = more sensitive, so resistance direction is negative rho.",
  n_experiments_integrated = nrow(aoc),
  n_lines_matched = length(lines), n_lineages = uniqueN(na.omit(lin)),
  n_lines_with_dt = nrow(m), n_drugs_total = uniqueN(agg$drug),
  gr_aoc_raw = sm(res_gr), gr_aoc_lineage_adjusted = sm(p_gr, "rho_partial_lineage"),
  median_doubling_time_h = median(m$dt_h),
  resistance_direction_note = "Reported rho is raw Spearman on GR_AOC (sensitivity-directed); multiply by -1 for resistance direction comparability with ln IC50.")
write_json(s, file.path(OUT, "ctrp_gr_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("[GR]", toJSON(s, auto_unbox = TRUE, digits = 4, pretty = TRUE), "\n")
