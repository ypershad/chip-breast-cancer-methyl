#!/usr/bin/env Rscript
# The hit screen for (1) the CpGs with p < 0.01 in both the DNMT3A and TET2 EWAS, scored in each of the two sets, and
# (2) every CpG coloured on the volcano plots (p < 1e-5, or inside a DMR). Run from ewas/ after the two extract scripts.
# Output: results/hit_screen/shared_cpgs_screen.tsv (one row per CpG; flagged = flagged in either set), results/hit_screen/volcano_cpgs_screen.tsv
source("scripts/hit_screen_functions.R"); ph <- fread("pheno_analysis.tsv"); ref <- screen_ref(ph$meth_sample_id)
ld <- function(dir) { L <- lapply(list.files(dir, "rds$", full.names = TRUE), readRDS); j <- match(ph$meth_sample_id, colnames(L[[1]]$M)); list(chr = unlist(lapply(L, function(r) rep(r$chr, length(r$pos)))), pos = unlist(lapply(L, `[[`, "pos")), M = do.call(rbind, lapply(L, `[[`, "M"))[, j], C = do.call(rbind, lapply(L, `[[`, "C"))[, j]) }
run <- function(x, s) { w <- as.logical(ph[[paste0("disc_", s)]]); cbind(set = s, chr = x$chr, pos = x$pos, screen_matrix(x$M[, w], x$C[, w], ref[w])) }
x <- ld("results/hit_screen/shared_counts"); a <- run(x, "dnmt3a"); b <- run(x, "tet2"); sh <- merge(a[, -"set"], b[, -"set"], by = c("chr", "pos"), suffixes = c(".dnmt3a", ".tet2"))
g <- fread("results/overlap_dnmt3a_tet2_four_groups_p01.tsv"); cat("four-group file columns:", names(g), "\n")
sh[, flagged := flag.dnmt3a != "no flag" | flag.tet2 != "no flag"][, artefact_type := flag.dnmt3a %in% c("tracks read depth", "discrete clusters") | flag.tet2 %in% c("tracks read depth", "discrete clusters")]
fwrite(sh, "results/hit_screen/shared_cpgs_screen.tsv", sep = "\t"); cat("shared CpGs:", nrow(sh), "| flagged in either set:", sum(sh$flagged), "| depth/cluster type:", sum(sh$artefact_type), "\n"); print(table(dnmt3a = sh$flag.dnmt3a, tet2 = sh$flag.tet2))
v <- ld("results/hit_screen/counts"); vv <- rbindlist(lapply(c("all", "dnmt3a", "tet2"), function(s) run(v, s))); fwrite(vv, "results/hit_screen/volcano_cpgs_screen.tsv", sep = "\t")
old <- fread("results/hit_screen/hit_screen.tsv"); cmp <- merge(old[, .(set, chr, pos, old = flag)], vv[, .(set, chr, pos, new = flag)], by = c("set", "chr", "pos")); cat("agreement with hit_screen.tsv flags:", sum(cmp$old == cmp$new), "of", nrow(cmp), "\n"); print(cmp[old != new])
