# ============================================================================
# Purpose : Master runner for the NetITH R re-analysis: sources the analysis
#           scripts (core computation + validation) and all figure scripts in
#           dependency order. Figures are also runnable individually.
# Inputs  : all data under data/ and results/ (see each script header)
# Outputs : results/gdsc/netith_r_cell_lines.csv,
#           results/gdsc/gdsc_drug_netith_correlations_r.csv,
#           results/tcga/tcga_survival_results_r.csv,
#           results/figures/r/* (composite figures + panels)
# Usage   : Rscript code/R/run_all.R
# ============================================================================

.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
CODE_DIR <- file.path(PROJECT_ROOT, "code", "R")
FIG_DIR_R <- file.path(CODE_DIR, "figures")

run <- function(script) {
  message(sprintf("\n=== %s ===", basename(script)))
  sys.source(file.path(CODE_DIR, script), envir = globalenv())
  invisible(TRUE)
}

# 1) core analysis chain (writes results/*_r.csv, cross-checks vs Python)
run("02_netith_core.R")
run("03_gdsc_drug_sensitivity.R")
run("04_tcga_validation.R")

# 2) figures (each also exports per-panel files)
figs <- sort(list.files(FIG_DIR_R, pattern = "^fig.*\\.R$", full.names = TRUE))
for (f in figs) {
  message(sprintf("\n=== %s ===", basename(f)))
  sys.source(f, envir = globalenv())
}
message("\n[run_all] complete: figures in results/figures/r/")
