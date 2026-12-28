# 25_tcga_persd_subgroup.R — tissue-lineage subgroup test on the primary per-SD TCGA meta-analysis
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Purpose : Reconcile the lineage-heterogeneity claim with the primary per-SD estimand.
# Inputs  : results/meta_analysis/continuous/per_cancer.csv
#           results/P01_supplement/meta_heterogeneity_per_cancer.csv
# Output  : results/meta_analysis/continuous/subgroup_per_sd.json

suppressPackageStartupMessages({library(data.table); library(metafor); library(jsonlite)})

pc <- fread('results/meta_analysis/continuous/per_cancer.csv')
lin <- fread('results/P01_supplement/meta_heterogeneity_per_cancer.csv')[, .(cancer, lineage)]
# COAD is in the primary per-SD table but absent from the earlier tertile archive table.
lin <- rbind(lin, data.table(cancer = 'COAD', lineage = 'Adenocarcinoma'))
d <- merge(pc, lin, by.x = 'cancer_type', by.y = 'cancer')
stopifnot(nrow(d) == nrow(pc))

m <- rma(yi = loghr_per_sd, sei = se_per_sd, mods = ~factor(lineage),
         method = 'REML', test = 'knha', data = d)

subgroups <- list()
for (g in unique(d$lineage)) {
  x <- d[lineage == g]
  mm <- suppressWarnings(rma(yi = loghr_per_sd, sei = se_per_sd,
                             method = 'REML', test = 'knha', data = x))
  subgroups[[g]] <- list(k = mm$k,
                         hr = exp(as.numeric(mm$b)),
                         ci = exp(c(mm$ci.lb, mm$ci.ub)),
                         p = mm$pval,
                         I2 = mm$I2)
}

out <- list(
  design = 'Primary per-SD unpenalised Cox estimates; one tumour per patient; >=50 events; REML/knha moderator test.',
  k = nrow(d),
  moderator_test = list(QM = unname(m$QM), df1 = unname(m$QMdf[1]),
                        df2 = unname(m$QMdf[2]), p = unname(m$QMp)),
  residual_I2 = unname(m$I2),
  subgroups = subgroups,
  note = 'The earlier tertile-log-HR decomposition is a different estimand and remains a sensitivity analysis.'
)
write_json(out, 'results/meta_analysis/continuous/subgroup_per_sd.json',
           auto_unbox = TRUE, pretty = TRUE, digits = 6)
print(out)
