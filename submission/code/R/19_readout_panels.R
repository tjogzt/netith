# ============================================================================
# 19_readout_panels.R — Readout-robustness panels for the NetITH drug association
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
# Created : 2026-11-30
# Purpose : (1) Reproduce the PRISM Repurposing result from its input matrix.
#           (2) Test the same GDSC-derived NetITH values against CTRPv2, which
#               reports an area-type (AAC) and a potency-type (IC50) readout for
#               the same experiments, to separate "readout" from "platform".
#           NetITH is NOT recomputed: the GDSC NetITH value of each cell line is
#           carried over by cell-line identity. These are therefore readout
#           robustness checks, not network-transfer tests.
# Inputs  : results/gdsc/gdsc_netith_cell_lines.csv
#           data/external/prism/PRISM_log2AUC.csv   (PRISM 19Q4 secondary, log2 AUC)
#           data/external/depmap_metadata.csv
#           $NETITH_DATA_DISK/data/PSet_CTRPv2.rds  (PharmacoGx PharmacoSet)
# Outputs : results/readout_panels/prism_reproduction_{drugs.csv,summary.json}
#           results/readout_panels/ctrp_{aac,ic50}_drugs.csv, ctrp_summary.json
# ============================================================================
.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
source(file.path(PROJECT_ROOT, "code", "R", "00_global_config.R"))
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
`%||%` <- function(a, b) if (is.null(a)) b else a
OUT <- file.path(RESULTS_DIR, "readout_panels"); dir.create(OUT, showWarnings = FALSE)
MIN_N <- 30L
norm <- function(s) gsub("[^A-Z0-9]", "", toupper(as.character(s)))

netith <- fread(file.path(RESULTS_DIR, "gdsc", "gdsc_netith_cell_lines.csv"))
netith <- netith[!is.na(NetITH)]
netith[, key := norm(cell_line)]
# distinct GDSC lines whose names collapse to the same normalised key (e.g. "TT" / "T-T") cannot be
# matched unambiguously by name; drop both members and report how many were dropped
amb <- netith[key %in% key[duplicated(key)]]
cat(sprintf("[match] %d GDSC lines dropped for ambiguous normalised names: %s\n", nrow(amb), paste(amb$cell_line, collapse = ", ")))
netith <- netith[!key %in% amb$key]

per_drug <- function(mat, nt) {
  # mat: lines x drugs numeric matrix (rows aligned to nt)
  res <- rbindlist(lapply(colnames(mat), function(d) {
    y <- mat[, d]; ok <- is.finite(y) & is.finite(nt)
    if (sum(ok) < MIN_N) return(NULL)
    ct <- suppressWarnings(cor.test(nt[ok], y[ok], method = "spearman", exact = FALSE))
    data.table(drug = d, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
  }))
  res[, fdr := p.adjust(p, method = "BH")]
  res[]
}
summarise <- function(res, extra = list()) c(list(
  n_drugs = nrow(res), median_rho = median(res$rho), iqr_rho = unname(quantile(res$rho, c(.25, .75))),
  n_rho_pos = sum(res$rho > 0), frac_rho_pos = mean(res$rho > 0), n_fdr05 = sum(res$fdr < 0.05),
  median_n_lines = median(res$n)), extra)

# ---------------------------------------------------------------- 1. PRISM ---
prism_path <- Sys.getenv("PRISM_PATH", file.path(DATA_DIR, "external", "prism", "PRISM_log2AUC.csv"))
stopifnot(file.exists(prism_path))
pr <- fread(prism_path); setnames(pr, 1, "row_id")
meta <- fread(file.path(DATA_DIR, "external", "depmap_metadata.csv"))
id_by_name <- c(setNames(meta$depmap_id, norm(meta$cell_line_name)),
                setNames(meta$depmap_id, norm(meta$stripped_cell_line_name)))
id_by_name <- id_by_name[!duplicated(names(id_by_name)) & names(id_by_name) != "" & names(id_by_name) != "NAN"]
pr_norm <- setNames(pr$row_id, norm(pr$row_id))
netith[, prism_row := ifelse(key %in% names(pr_norm), pr_norm[key], NA_character_)]
netith[is.na(prism_row), prism_row := {x <- id_by_name[key]; ifelse(x %in% pr$row_id, x, NA_character_)}]
m <- netith[!is.na(prism_row)]
m <- m[!duplicated(prism_row)]
pm <- as.matrix(pr[match(m$prism_row, row_id), -1]); storage.mode(pm) <- "double"
res_prism <- per_drug(pm, m$NetITH)
fwrite(res_prism, file.path(OUT, "prism_reproduction_drugs.csv"))
cached <- fread(file.path(RESULTS_DIR, "control", "prism_validation_drugs.csv"))
cmp <- merge(res_prism, cached[, .(drug, rho_cached = rho)], by = "drug")
s_prism <- summarise(res_prism, list(
  input = "PRISM 19Q4 secondary log2 AUC (lower = more sensitive)", input_md5 = unname(tools::md5sum(prism_path)),
  prism_dim = dim(pm), n_matched_lines = nrow(m),
  n_drugs_shared_with_cached = nrow(cmp), spearman_vs_cached_per_drug_rho = cor(cmp$rho, cmp$rho_cached, method = "spearman"),
  max_abs_diff_vs_cached = max(abs(cmp$rho - cmp$rho_cached))))
write_json(s_prism, file.path(OUT, "prism_reproduction_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("[PRISM]", toJSON(s_prism, auto_unbox = TRUE, digits = 4), "\n")

# ----------------------------------------------------------------- 2. CTRP ---
suppressPackageStartupMessages(library(PharmacoGx))
ps <- readRDS(file.path(DATA_DISK, "data", "PSet_CTRPv2.rds"))
# the stored object predates the PharmacoGx slot rename (sensitivity -> treatmentResponse); read whichever exists
tr <- if (!is.null(attr(ps, "treatmentResponse"))) attr(ps, "treatmentResponse") else attr(ps, "sensitivity")
stopifnot(!is.null(tr), all(c("info", "profiles") %in% names(tr)))
si <- as.data.table(as.data.frame(tr$info), keep.rownames = "exp")
sp <- as.data.table(as.data.frame(tr$profiles), keep.rownames = "exp")
cell_col <- intersect(c("sampleid", "cellid"), names(si))[1]; drug_col <- intersect(c("treatmentid", "drugid"), names(si))[1]
dt <- merge(si[, .(exp, cell = get(cell_col), drug = get(drug_col))], sp, by = "exp")
dt[, key := norm(cell)]
dt <- dt[key %in% netith$key]
dt[, ln_ic50 := ifelse(is.finite(ic50_recomputed) & ic50_recomputed > 0, log(ic50_recomputed), NA_real_)]
agg <- dt[, .(aac = mean(aac_recomputed, na.rm = TRUE), ln_ic50 = mean(ln_ic50, na.rm = TRUE),
              ln_ec50 = mean(ifelse(is.finite(ec50_published) & ec50_published > 0, log(ec50_published), NA_real_), na.rm = TRUE)),
          by = .(key, drug)]
lines <- intersect(netith$key, unique(agg$key))
nt <- netith$NetITH[match(lines, netith$key)]
wide <- function(v) { w <- dcast(agg, key ~ drug, value.var = v); mm <- as.matrix(w[match(lines, key), -1]); mm[is.nan(mm)] <- NA; mm }
res_aac  <- per_drug(wide("aac"), nt);     fwrite(res_aac,  file.path(OUT, "ctrp_aac_drugs.csv"))
res_ic50 <- per_drug(wide("ln_ic50"), nt); fwrite(res_ic50, file.path(OUT, "ctrp_ic50_drugs.csv"))
res_ec50 <- per_drug(wide("ln_ec50"), nt); fwrite(res_ec50, file.path(OUT, "ctrp_ec50_drugs.csv"))
# fraction of cell x drug pairs with a finite recomputed IC50 (potency readouts are censored when not reached)
frac_ic50 <- mean(is.finite(agg$ln_ic50))
s_ctrp <- list(n_matched_lines = length(lines), n_drugs_total = uniqueN(agg$drug), frac_pairs_finite_ic50 = frac_ic50,
  note = "AAC: higher = more sensitive, so resistance-direction corresponds to negative rho; ln IC50/EC50: higher = more resistant.",
  aac = summarise(res_aac), ln_ic50_recomputed = summarise(res_ic50), ln_ec50_published = summarise(res_ec50))
write_json(s_ctrp, file.path(OUT, "ctrp_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("[CTRP]", toJSON(s_ctrp, auto_unbox = TRUE, digits = 4), "\n")

# ------------------------------------------- 3. Lineage-adjusted comparison ---
# Partial Spearman: rank both variables, residualise the ranks on lineage dummies, correlate residuals.
# Applied identically to CTRP (AAC, ln IC50) and GDSC2 (AUC, ln IC50) so the four readouts are comparable.
partial_per_drug <- function(mat, nt, lin) {
  res <- rbindlist(lapply(colnames(mat), function(d) {
    y <- mat[, d]; ok <- is.finite(y) & is.finite(nt) & !is.na(lin)
    if (sum(ok) < MIN_N) return(NULL)
    l <- factor(lin[ok]); if (nlevels(l) < 2) return(NULL)
    rx <- resid(lm(rank(nt[ok]) ~ l)); ry <- resid(lm(rank(y[ok]) ~ l))
    df <- sum(ok) - nlevels(l) - 1; if (df < 10) return(NULL)
    r <- cor(rx, ry); t <- r * sqrt(df / (1 - r^2))
    data.table(drug = d, n = sum(ok), rho = r, p = 2 * pt(-abs(t), df))
  }))
  res[, fdr := p.adjust(p, method = "BH")]; res[]
}
ci <- as.data.table(as.data.frame(attr(ps, "sample") %||% attr(ps, "cell")), keep.rownames = "cell_rn")
ci[, key := norm(if ("cellid" %in% names(ci)) cellid else cell_rn)]
lin_ctrp <- ci$tissueid[match(lines, ci$key)]
p_aac  <- partial_per_drug(wide("aac"), nt, lin_ctrp);     fwrite(p_aac,  file.path(OUT, "ctrp_aac_lineage_adjusted.csv"))
p_ic50 <- partial_per_drug(wide("ln_ic50"), nt, lin_ctrp); fwrite(p_ic50, file.path(OUT, "ctrp_ic50_lineage_adjusted.csv"))

g <- fread(file.path(DATA_DISK, "data", "gdsc_download", "GDSC2_IC50_all.csv"))
g[, key := norm(CELL_LINE_NAME)]; g <- g[key %in% netith$key]
gl <- intersect(netith$key, unique(g$key)); gnt <- netith$NetITH[match(gl, netith$key)]
glin <- g[, .(lin = CANCER_TYPE[1]), by = key]; glin <- glin$lin[match(gl, glin$key)]
gw <- function(v) { w <- dcast(g, key ~ DRUG_NAME, value.var = v, fun.aggregate = mean); as.matrix(w[match(gl, key), -1]) }
g_ic50 <- per_drug(gw("LN_IC50"), gnt); g_auc <- per_drug(gw("AUC"), gnt)
gp_ic50 <- partial_per_drug(gw("LN_IC50"), gnt, glin); gp_auc <- partial_per_drug(gw("AUC"), gnt, glin)
fwrite(g_ic50, file.path(OUT, "gdsc_ic50_drugs.csv")); fwrite(g_auc, file.path(OUT, "gdsc_auc_drugs.csv")); fwrite(gp_ic50, file.path(OUT, "gdsc_ic50_lineage_adjusted.csv")); fwrite(gp_auc, file.path(OUT, "gdsc_auc_lineage_adjusted.csv"))
s_cmp <- list(
  note = "Sign convention: GDSC AUC and ln IC50 higher = more resistant; CTRP AAC higher = more sensitive (sign flipped below so that positive = resistance direction for every row).",
  gdsc = list(n_lines = length(gl), n_lineages = uniqueN(glin),
    ln_ic50_raw = summarise(g_ic50), auc_raw = summarise(g_auc), ln_ic50_lineage_adj = summarise(gp_ic50), auc_lineage_adj = summarise(gp_auc)),
  ctrp = list(n_lines = length(lines), n_lineages = uniqueN(na.omit(lin_ctrp)),
    ln_ic50_raw = summarise(res_ic50), aac_raw_sign_flipped = summarise(copy(res_aac)[, rho := -rho]),
    ln_ic50_lineage_adj = summarise(p_ic50), aac_lineage_adj_sign_flipped = summarise(copy(p_aac)[, rho := -rho])))
write_json(s_cmp, file.path(OUT, "readout_comparison_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
for (nm in c("gdsc", "ctrp")) for (k in setdiff(names(s_cmp[[nm]]), c("n_lines", "n_lineages"))) { x <- s_cmp[[nm]][[k]]
  cat(sprintf("[%s] %-30s drugs=%4d median rho=%+.3f  pos=%.0f%%  FDR<0.05=%d\n", nm, k, x$n_drugs, x$median_rho, 100 * x$frac_rho_pos, x$n_fdr05)) }
cat(sprintf("lines gdsc=%d (lineages %d) ctrp=%d (lineages %d)\n", length(gl), uniqueN(glin), length(lines), uniqueN(na.omit(lin_ctrp))))
