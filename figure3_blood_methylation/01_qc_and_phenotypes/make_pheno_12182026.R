#!/usr/bin/env Rscript
# Combined analysis phenotype for the 12182026 objects: the existing carriers (pheno_analysis.tsv, unchanged)
# plus the added samples (pheno_added_12182026.tsv) with EpiDISH fractions from epidish_local_rpc.R.
# Run from ewas/ after make_added_pheno_12182026.R and epidish_local_rpc.R. Output: pheno_analysis_12182026.tsv
MAIN_RUN_ID <- Sys.getenv("BC_MAIN_RUN_ID", "MAIN_RUN")  # label of the main sequencing run in the phenotype file (project column); set to your own
suppressPackageStartupMessages(library(data.table))
a <- fread("pheno_analysis.tsv"); n <- fread("pheno_added_12182026.tsv"); e <- fread("results_12182026/epidish/cell_proportions_12182026.tsv")
ct <- c("Bcell","CD4T","CD8T","Eosinophil","Mono","NK","Neutrophil")
m <- match(n$meth_sample_id, e$sample_id); stopifnot(!anyNA(m)); for (k in ct) set(n, j = k, value = e[[k]][m])
a[, `:=`(project = MAIN_RUN_ID, chip_group = "CHIP (DTS)", replicate_of = NA_character_)]
x <- rbindlist(list(a, n), use.names = TRUE, fill = TRUE)
x[replicate_of == "", replicate_of := NA_character_]
x[, is_replicate := !is.na(replicate_of)]
x[, other_project := as.integer(project != MAIN_RUN_ID)]
for (v in c("disc_dnmt3a","disc_tet2","cox_dnmt3a","cox_tet2")) x[is.na(get(v)), (v) := FALSE]
x[, disc_controls := disc_all & chip == 0]      # metastasis EWAS among non-carriers
x[, disc_cohort   := disc_all]                  # carriers + non-carriers, replicates excluded
fwrite(x, "pheno_analysis_12182026.tsv", sep = "\t")
for (s in c("disc_all","disc_controls","disc_cohort","disc_dnmt3a","disc_tet2")) cat(sprintf("%-14s n=%3d  metastasis cases=%2d\n", s, sum(x[[s]]), sum(x$met_event[x[[s]]])))
cat("\ncell fractions, mean (SD):\n"); x[, grp := fifelse(is_replicate, "bridge replicate", fifelse(project == MAIN_RUN_ID, "SC carriers", fifelse(chip == 1, "added carriers", "added non-carriers")))]
print(x[, c(.(n = .N), lapply(.SD, function(v) sprintf("%.3f (%.3f)", mean(v), sd(v)))), by = grp, .SDcols = ct])
r <- merge(x[is_replicate == TRUE, c("replicate_of", ct), with = FALSE], a[, c("meth_sample_id", ct), with = FALSE], by.x = "replicate_of", by.y = "meth_sample_id", suffixes = c(".rep", ".sc"))
cat("\nbridge pairs, same woman (other project vs SC): correlation / mean difference\n")
print(rbindlist(lapply(ct, function(k) data.table(cell = k, r = round(cor(r[[paste0(k, ".rep")]], r[[paste0(k, ".sc")]]), 3), mean_diff = round(mean(r[[paste0(k, ".rep")]] - r[[paste0(k, ".sc")]]), 4), max_abs = round(max(abs(r[[paste0(k, ".rep")]] - r[[paste0(k, ".sc")]])), 3)))))
