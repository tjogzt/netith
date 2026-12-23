# ============================================================================
# 21_tcga_continuous_meta.R — TCGA survival meta-analysis with continuous coding
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
# Created : 2026-11-30
# Purpose : Primary-analysis candidate for the pan-cancer survival meta-analysis:
#           per-cancer unpenalised Cox model of overall survival on NetITH scaled
#           per SD within cancer type, pooled by REML random effects with the
#           Hartung-Knapp adjustment. Tertile coding and DerSimonian-Laird pooling
#           are reported as sensitivity analyses. Writes one archived row for
#           EVERY cancer type analysed (the earlier archive held 20 of 26).
# Inputs  : results/tcga/tcga_netith.csv
#           $NETITH_DATA_DISK/data/xena/tcgapancan/Survival_SupplementalTable_S1_20171025_xena_sp
# Outputs : results/meta_analysis/continuous/per_cancer.csv, summary.json
# ============================================================================
.d <- getwd()
while (!file.exists(file.path(.d, "data", "collectri_network.csv")) && nchar(.d) > 1) .d <- dirname(.d)
PROJECT_ROOT <- .d
source(file.path(PROJECT_ROOT, "code", "R", "00_global_config.R"))
suppressPackageStartupMessages({library(data.table); library(survival); library(metafor); library(jsonlite)})
OUT <- file.path(RESULTS_DIR, "meta_analysis", "continuous"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
MIN_EVENTS <- 50L

# The local copy of the survival table has a stray R snippet fused onto its header line; cut it off.
raw <- readLines(file.path(DATA_DISK, "data", "xena", "tcgapancan", "Survival_SupplementalTable_S1_20171025_xena_sp"), warn = FALSE)
h <- grep("sample\t_PATIENT", raw, fixed = TRUE)[1]; stopifnot(!is.na(h))
raw[h] <- sub("^.*?(sample\t_PATIENT)", "\\1", raw[h], perl = TRUE)
surv <- fread(text = raw[h:length(raw)], sep = "\t", fill = TRUE, quote = "")
setnames(surv, "cancer type abbreviation", "cancer_type")
surv <- surv[, .(sample, patient = `_PATIENT`, cancer_type, OS = as.numeric(OS), OS.time = as.numeric(OS.time))]

nt <- fread(file.path(RESULTS_DIR, "tcga", "tcga_netith.csv")); nt <- nt[, .(sample, netith = netith_bulk)]
d <- merge(surv, nt, by = "sample")
d <- d[is.finite(OS) & is.finite(OS.time) & OS.time > 0 & is.finite(netith)]
# tumour samples only (TCGA sample-type codes 01-09), one sample per patient (lowest code = primary preferred)
d[, type_code := as.integer(substr(sample, 14, 15))]
d <- d[type_code < 10][order(patient, type_code)][!duplicated(patient)]
cat(sprintf("[data] %d patients, %d events, %d cancer types before the event filter\n", nrow(d), sum(d$OS), uniqueN(d$cancer_type)))

fit_one <- function(x) {
  x <- copy(x); x[, z := as.numeric(scale(netith))]
  f <- coxph(Surv(OS.time, OS) ~ z, data = x); s <- summary(f)$coefficients
  ph <- tryCatch(cox.zph(f)$table["z", "p"], error = function(e) NA_real_)
  q <- quantile(x$netith, c(1/3, 2/3)); x[, grp := fifelse(netith <= q[1], 0L, fifelse(netith >= q[2], 1L, NA_integer_))]
  ft <- coxph(Surv(OS.time, OS) ~ grp, data = x[!is.na(grp)]); st <- summary(ft)$coefficients
  data.table(n = nrow(x), events = sum(x$OS), loghr_per_sd = s[1, "coef"], se_per_sd = s[1, "se(coef)"], p_per_sd = s[1, "Pr(>|z|)"],
             ph_test_p = ph, loghr_tertile = st[1, "coef"], se_tertile = st[1, "se(coef)"], p_tertile = st[1, "Pr(>|z|)"])
}
ev <- d[, .(events = sum(OS)), by = cancer_type]
keep <- ev[events >= MIN_EVENTS, cancer_type]
pc <- d[cancer_type %in% keep, fit_one(.SD), by = cancer_type][order(cancer_type)]
pc[, `:=`(hr_per_sd = exp(loghr_per_sd), hr_tertile = exp(loghr_tertile))]
fwrite(pc, file.path(OUT, "per_cancer.csv"))

pool <- function(yi, sei, method, knha) {
  m <- rma(yi = yi, sei = sei, method = method, test = if (knha) "knha" else "z")
  list(k = m$k, hr = exp(as.numeric(m$b)), ci = exp(c(m$ci.lb, m$ci.ub)), p = m$pval, I2 = m$I2, tau2 = m$tau2, Q = m$QE, Q_p = m$QEp,
       prediction_interval = exp(c(as.numeric(predict(m)$pi.lb), as.numeric(predict(m)$pi.ub))))
}
res <- list(
  design = "Overall survival; one tumour sample per patient; cancer types with >= 50 events; unpenalised Cox models.",
  n_patients = sum(pc$n), n_events = sum(pc$events), k = nrow(pc), n_direction_protective_per_sd = sum(pc$loghr_per_sd < 0),
  n_ph_violations_p05 = sum(pc$ph_test_p < 0.05, na.rm = TRUE),
  primary_per_sd_REML_HK = pool(pc$loghr_per_sd, pc$se_per_sd, "REML", TRUE),
  sensitivity_per_sd_DL = pool(pc$loghr_per_sd, pc$se_per_sd, "DL", FALSE),
  sensitivity_tertile_REML_HK = pool(pc$loghr_tertile, pc$se_tertile, "REML", TRUE),
  sensitivity_tertile_DL = pool(pc$loghr_tertile, pc$se_tertile, "DL", FALSE))
write_json(res, file.path(OUT, "summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
for (k in names(res)[grepl("REML|DL", names(res))]) { x <- res[[k]]
  cat(sprintf("%-30s k=%d HR=%.3f [%.3f-%.3f] p=%.3f I2=%.1f%% PI=[%.2f-%.2f]\n", k, x$k, x$hr, x$ci[1], x$ci[2], x$p, x$I2, x$prediction_interval[1], x$prediction_interval[2])) }
cat(sprintf("patients=%d events=%d k=%d protective(per SD)=%d PH violations=%d\n", res$n_patients, res$n_events, res$k, res$n_direction_protective_per_sd, res$n_ph_violations_p05))
