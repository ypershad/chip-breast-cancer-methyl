#!/usr/bin/env Rscript
# Build the analysis phenotype file: drops failed-QC samples and adds analysis-set flags.
# usage: Rscript make_ewas_pheno.R <phenotypes.tsv> <exclude_samples.txt> <out.tsv> [min control follow-up, years; default 2]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); ph <- fread(a[1]); ph <- ph[!meth_sample_id %in% readLines(a[2])]
min_fu <- if (length(a) >= 4) as.numeric(a[4]) else 2
# discovery (case-control): DMFS set; cases = metastasis ever; controls need >= min_fu years of metastasis-free follow-up
ph[, disc_all := in_dmfs_set & (met_event == 1 | dmfs_time_dx_years >= min_fu)]
ph[, disc_dnmt3a := disc_all & subset_dnmt3a == 1]; ph[, disc_tet2 := disc_all & subset_tet2 == 1]
# prospective (Cox): exact draw date and event-free at the draw; outcome = metastasis after draw, death censored
ph[, cox_all := dmfs_at_risk_at_draw %in% TRUE]
ph[, cox_dnmt3a := cox_all & subset_dnmt3a == 1]; ph[, cox_tet2 := cox_all & subset_tet2 == 1]
ph[, stage_num := match(stage, c("0 (DCIS)", "I", "II", "III")) - 1L]
fwrite(ph, a[3], sep = "\t")
for (s in c("disc_all", "disc_dnmt3a", "disc_tet2")) cat(sprintf("%-12s n=%3d  metastasis cases=%2d\n", s, sum(ph[[s]]), sum(ph$met_event[ph[[s]]])))
for (s in c("cox_all", "cox_dnmt3a", "cox_tet2")) cat(sprintf("%-12s n=%3d  metastases after draw=%2d\n", s, sum(ph[[s]]), sum(ph$met_event_draw[ph[[s]]])))
