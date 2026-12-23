# ============================================================================
# 02_scent_external_pipeline.R — analysis script.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
# Created : 2026-12-23
# Inputs  : See the path definitions in this script; external data root resolved by code/R/00_global_config.R
# Outputs : Result tables/figures under results/ (paths defined in this script)
# ============================================================================

#!/usr/bin/env Rscript
# Run the published SCENT signaling-entropy pipeline on the GDSC panel.
#
# External code: SCENT v1.2 (Teschendorff lab), GitHub aet21/SCENT, GPL-3. The script expects
# SCENT_DIR to point to an extracted SCENT source tree (e.g. a checkout of commit
# 149687320240c34d5b4818e1d598730b1634e854). We source SCENT's DoIntegPPI.R and CompSRana.R rather
# than re-implementing the formula, so the signaling-entropy computation is the published one.
#
# Inputs:
#   data/gdsc/rna_expr.csv, data/gdsc/cell_annot.csv, data/gdsc/ensg_symbol_map.csv
#   data/imvigor210/entrez_symbol_map.csv (Entrez <-> symbol)
#   <SCENT_DIR>/R/{DoIntegPPI.R,CompSRana.R}, <SCENT_DIR>/data/net13Jun12.rda (HPRD PPI)
# Output:
#   results/control/scent_sr_gdsc.csv (cell_line, SR)
suppressPackageStartupMessages({library(Matrix); library(parallel)})
SCENT_DIR <- Sys.getenv("SCENT_DIR", "/tmp/SCENT-master")
.args <- commandArgs(trailingOnly = FALSE)
.script <- sub("^--file=", "", .args[grep("^--file=", .args)])
ROOT <- normalizePath(file.path(dirname(.script), "..", "..", ".."))  # repo root, relative to this script
OUT <- file.path(ROOT, "results/control/scent_sr_gdsc.csv")

source(file.path(SCENT_DIR, "R/DoIntegPPI.R"))
source(file.path(SCENT_DIR, "R/CompSRana.R"))
load(file.path(SCENT_DIR, "data/net13Jun12.rda"))  # net13Jun12.m: 8434 x 8434 HPRD adjacency

expr <- read.csv(file.path(ROOT, "data/gdsc/rna_expr.csv"), row.names = 1, check.names = FALSE)
cat("expression:", dim(expr), "\n")
# CEL -> cell line
annot <- read.csv(file.path(ROOT, "data/gdsc/cell_annot.csv"), row.names = 1, check.names = FALSE)
cl <- as.character(annot[["Characteristics.cell.line."]])
names(cl) <- rownames(annot)
keep <- colnames(expr) %in% names(cl)
expr <- expr[, keep, drop = FALSE]
colnames(expr) <- cl[colnames(expr)]
expr <- expr[, !duplicated(colnames(expr)), drop = FALSE]
# ENSG -> symbol, one symbol per ENSG (highest mean expression for duplicates)
emap <- read.csv(file.path(ROOT, "data/gdsc/ensg_symbol_map.csv"), stringsAsFactors = FALSE)
e2s <- setNames(emap$symbol, emap$ensg)
sym <- e2s[rownames(expr)]
ok <- !is.na(sym) & sym != ""
expr <- expr[ok, , drop = FALSE]; sym <- sym[ok]
ord <- order(rowMeans(expr), decreasing = TRUE)
expr <- expr[ord, , drop = FALSE]; sym <- sym[ord]
expr <- expr[!duplicated(sym), , drop = FALSE]; sym <- sym[!duplicated(sym)]
rownames(expr) <- sym
# symbol -> Entrez (first per symbol), one Entrez per row
gmap <- read.csv(file.path(ROOT, "data/imvigor210/entrez_symbol_map.csv"), stringsAsFactors = FALSE)
s2e <- gmap$entrez[!duplicated(gmap$symbol)]; names(s2e) <- gmap$symbol[!duplicated(gmap$symbol)]
ent <- s2e[rownames(expr)]
expr <- expr[!is.na(ent), , drop = FALSE]; ent <- ent[!is.na(ent)]
expr <- expr[!duplicated(ent), , drop = FALSE]; ent <- ent[!duplicated(ent)]
rownames(expr) <- as.character(ent)
expr.m <- as.matrix(expr)
if (min(expr.m) <= 0) expr.m <- expr.m + abs(min(expr.m)) + 1e-3
cat("mapped expression:", dim(expr.m), "range", range(expr.m), "\n")
integ <- DoIntegPPI(expr.m, net13Jun12.m)
cat("network:", nrow(integ$adjMC), "genes,", ncol(integ$expMC), "samples\n")
sr <- CompSRana(integ, mc.cores = 4)
write.csv(data.frame(cell_line = colnames(integ$expMC), SR = as.numeric(sr$SR)),
          OUT, row.names = FALSE, quote = FALSE)
cat("SR range:", range(sr$SR), "written", OUT, "\n")
