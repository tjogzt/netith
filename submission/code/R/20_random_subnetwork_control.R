# ============================================================================
# 20_random_subnetwork_control.R — Is the focused 239-gene set special?
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
# Created : 2026-11-30
# Purpose : The focused set was chosen on single-cell data (highly variable genes
#           intersected with CollecTRI; scripts/archive/run_collectri_pipeline.py),
#           not on GDSC. This control asks how the GDSC drug association of the
#           focused set compares with size-matched CollecTRI sub-networks drawn at
#           random: 64 TFs sampled from TFs measured in GDSC, plus 175 non-TF genes
#           sampled from their curated targets, same formula, same cell lines.
#           For each draw the same-gene-set MAD baseline is computed as well.
# Inputs  : data/gdsc/rna_expr.csv (+ annotation maps), data/collectri_network.csv,
#           results/focused_genes_collectri.txt, GDSC2_IC50_all.csv (data disk)
# Outputs : results/control/random_subnetwork/{draws.csv,summary.json}
# ============================================================================
.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
source(file.path(CODE_DIR, "00_global_config.R"))
suppressPackageStartupMessages({library(data.table); library(jsonlite); library(parallel)})
OUT <- file.path(RESULTS_DIR, "control", "random_subnetwork"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
N_DRAWS <- as.integer(Sys.getenv("NETITH_N_DRAWS", "500")); N_TF <- 64L; N_TARGET <- 175L
CORES <- max(1L, min(8L, detectCores() - 2L))

e <- new.env(); sys.source(file.path(CODE_DIR, "02_netith_core.R"), envir = e)   # defines netith_one / compute_netith only
e2 <- new.env(); sys.source(file.path(CODE_DIR, "01_data_import.R"), envir = e2)
net <- e2$import_collectri(); expr <- as.matrix(e2$import_gdsc_expression()$expr); focused <- e2$import_focused_genes()
net <- net[source %in% rownames(expr) & target %in% rownames(expr)]

ic50 <- fread(file.path(DATA_DISK, "data", "gdsc_download", "GDSC2_IC50_all.csv"))
icm <- dcast(ic50, CELL_LINE_NAME ~ DRUG_NAME, value.var = "LN_IC50", fun.aggregate = mean)
lines <- intersect(colnames(expr), icm$CELL_LINE_NAME)
Y <- as.matrix(icm[match(lines, CELL_LINE_NAME), -1])
RY <- apply(Y, 2, function(y) { r <- rank(y, na.last = "keep"); r })     # per-drug ranks (NA kept)
med_rho <- function(score) {                                              # median over drugs of Spearman rho
  rs <- vapply(seq_len(ncol(Y)), function(j) { ok <- !is.na(RY[, j]); cor(rank(score[ok]), rank(Y[ok, j])) }, numeric(1))
  c(median = median(rs), n_pos = sum(rs > 0))
}
score_set <- function(genes) {
  genes <- intersect(genes, rownames(expr))
  ne <- suppressMessages(e$compute_netith(expr[, lines, drop = FALSE], net, genes))
  mad_score <- apply(expr[genes, lines, drop = FALSE], 2, mad)
  ed <- net[source %in% genes & target %in% genes]
  a <- med_rho(ne); b <- med_rho(mad_score)
  list(n_genes = length(genes), n_edges = nrow(ed), frac_repressive = mean(ed$weight < 0),
       netith_median_rho = a[["median"]], netith_n_pos = a[["n_pos"]], mad_median_rho = b[["median"]], mad_n_pos = b[["n_pos"]],
       rho_netith_vs_mad = cor(ne, mad_score, method = "spearman"))
}
obs <- score_set(focused)
cat(sprintf("[focused] genes=%d edges=%d NetITH median rho=%.4f (%d/%d positive); same-set MAD median rho=%.4f\n",
            obs$n_genes, obs$n_edges, obs$netith_median_rho, obs$netith_n_pos, ncol(Y), obs$mad_median_rho))

tfs <- unique(net$source)
draw_one <- function(i) {
  set.seed(SEED + i)
  tf <- sample(tfs, N_TF)
  pool <- setdiff(unique(net[source %in% tf, target]), tf)
  if (length(pool) < N_TARGET) return(NULL)
  as.data.table(c(list(draw = i), score_set(c(tf, sample(pool, N_TARGET)))))
}
draws <- rbindlist(mclapply(seq_len(N_DRAWS), draw_one, mc.cores = CORES))
fwrite(draws, file.path(OUT, "draws.csv"))
emp <- function(x, o) (1 + sum(x >= o)) / (1 + length(x))
s <- list(design = sprintf("%d random CollecTRI sub-networks: %d TFs + %d non-TF targets of those TFs, among genes measured in GDSC; identical NetITH formula; %d cell lines, %d drugs",
                           nrow(draws), N_TF, N_TARGET, length(lines), ncol(Y)),
  focused = obs,
  random_netith_median_rho = as.list(quantile(draws$netith_median_rho, c(0, .025, .25, .5, .75, .975, 1))),
  random_mad_median_rho = as.list(quantile(draws$mad_median_rho, c(0, .025, .25, .5, .75, .975, 1))),
  random_n_edges = as.list(quantile(draws$n_edges, c(0, .5, 1))),
  frac_random_with_all_drugs_positive = mean(draws$netith_n_pos == ncol(Y)),
  empirical_p_focused_netith_ge_random = emp(draws$netith_median_rho, obs$netith_median_rho),
  frac_draws_netith_exceeds_same_set_mad = mean(draws$netith_median_rho > draws$mad_median_rho),
  median_paired_difference_netith_minus_mad = median(draws$netith_median_rho - draws$mad_median_rho),
  focused_difference_netith_minus_mad = obs$netith_median_rho - obs$mad_median_rho,
  spearman_n_edges_vs_netith_median_rho = cor(draws$n_edges, draws$netith_median_rho, method = "spearman"))
write_json(s, file.path(OUT, "summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat(toJSON(s[-1], auto_unbox = TRUE, digits = 3, pretty = TRUE), "\n")
