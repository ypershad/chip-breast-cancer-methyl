#!/usr/bin/env Rscript
# Phenotype rows for the samples added on 2026-12-18 (women from other methylation projects and bridge replicates),
# in the same columns as pheno_analysis.tsv. Cell fractions are left NA: they are added from EpiDISH afterwards.
# Run from ewas/. Output: pheno_added_12182026.tsv
suppressPackageStartupMessages(library(data.table))
a  <- fread("pheno_analysis.tsv")
k  <- fread("~/Library/CloudStorage/OneDrive-Vanderbilt/biovu_methyl_excel_sheets/twist_methylation_samples_keep_11032026.csv")
st <- fread("../terra/bcchip_added48_sample_table_12182026.tsv")
br <- sub("[.]CX_report[.]txt[.]gz$", "", basename(readLines("../terra/bcchip_bridge12_cx_report_paths_12182026.txt")))
f  <- as.data.table(readRDS("~/bc_chip_local/results/bc_chip_cohort_full.rds"))
d  <- as.data.table(readRDS("~/bc_chip_local/results/bc_chip_dmfs_analysis.rds"))
dr <- fread("~/bc_chip_local/data/sample_draw_dates.csv")[
  , .(GRID = as.character(GRID), draw = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y"))]

s <- k[sample_name %in% st$sample_name, .(GRID = biovu_grid_id, meth_sample_id = sample_name, project)]
s <- merge(s, st[, .(meth_sample_id = sample_name, chip_group)], by = "meth_sample_id")
x <- merge(merge(s, f, by = "GRID"), dr, by = "GRID", all.x = TRUE); stopifnot(nrow(x) == 48)
x[, chip := as.integer(grepl("^CHIP", chip_group))]
x[, in_dmfs_set := GRID %in% d$GRID]
x[, met_event := as.integer(in_dmfs_set & dmfs_event_type %in% c("metastasis", "metastasis first"))]
x[, dxd := as.Date(dx_date)]; x[, t0 := pmax(draw, dxd)]
x[, tfd := as.numeric(as.Date(dmfs_end_date) - t0) / 365.25]
x[, atrisk := in_dmfs_set & !is.na(draw) & !is.na(tfd) & tfd > 0]
new <- x[, .(meth_sample_id, seq_sample_id = NA_character_, GRID,
  subset_dnmt3a = as.integer(chip == 1 & dnmt3a_any %in% c(1, TRUE)), subset_tet2 = as.integer(chip == 1 & tet2_any %in% c(1, TRUE)),
  in_dmfs_set, dmfs_event = fifelse(in_dmfs_set, as.integer(dmfs_event %in% c(1, TRUE)), NA_integer_), met_event,
  dmfs_time_dx_years = fifelse(in_dmfs_set, dmfs_time_years, NA_real_),
  draw_date_known = !is.na(draw), yrs_dx_to_draw = as.numeric(draw - dxd) / 365.25,
  dmfs_at_risk_at_draw = atrisk,
  dmfs_event_draw = fifelse(atrisk, as.integer(dmfs_event %in% c(1, TRUE)), NA_integer_),
  met_event_draw = fifelse(atrisk, as.integer(met_event == 1 & as.Date(met_event_date) > t0), NA_integer_),
  dmfs_time_draw_years = fifelse(atrisk, tfd, NA_real_),
  age_at_draw = as.numeric(draw - as.Date(dob)) / 365.25, age_at_draw_source = "exact draw date", age_at_dx,
  receptor = fifelse(is.na(receptor), "Unknown", as.character(receptor)), stage = fifelse(is.na(stage), "Unknown", as.character(stage)), race_grp,
  chip, n_chip_variants = fifelse(chip == 1, as.integer(n_chip), 0L), top_gene = fifelse(chip == 1, as.character(top_gene), NA_character_),
  top_vaf = fifelse(chip == 1 & !is.na(top_vaf), top_vaf, 0), project, chip_group, replicate_of = NA_character_)]
# bridge replicates: copy the woman's SC row, swap in the other-project sample name
b <- merge(k[sample_name %in% br, .(GRID = biovu_grid_id, new_id = sample_name, project)], a, by = "GRID")
b[, replicate_of := meth_sample_id][, meth_sample_id := new_id][, new_id := NULL][, chip_group := "CHIP (DTS)"]
out <- rbindlist(list(new, b), fill = TRUE)
ct <- c("Bcell","CD4T","CD8T","Eosinophil","Mono","NK","Neutrophil"); out[, (ct) := NA_real_]
# analysis flags, same rules as make_ewas_pheno.R (min control follow-up 2 years); replicates are never analysed as extra women
out[, disc_all := is.na(replicate_of) & in_dmfs_set & (met_event == 1 | dmfs_time_dx_years >= 2)]
out[, cox_all := is.na(replicate_of) & dmfs_at_risk_at_draw %in% TRUE]
out[, stage_num := match(stage, c("0 (DCIS)", "I", "II", "III")) - 1L]
fwrite(out, "pheno_added_12182026.tsv", sep = "\t")
writeLines(out$meth_sample_id, "samples_needing_cell_fractions_12182026.txt")
cat("rows:", nrow(out), " new women:", sum(is.na(out$replicate_of)), " replicates:", sum(!is.na(out$replicate_of)), "\n")
print(out[is.na(replicate_of), .(n = .N, in_dmfs = sum(in_dmfs_set), disc = sum(disc_all), met_cases_in_disc = sum(met_event[disc_all]),
  cox = sum(cox_all), met_after_draw = sum(met_event_draw[cox_all], na.rm = TRUE), stage_IV = sum(stage == "IV"), stage_unknown = sum(stage == "Unknown"), receptor_unknown = sum(receptor == "Unknown")), by = chip])
print(out[is.na(replicate_of), table(project, chip)])
