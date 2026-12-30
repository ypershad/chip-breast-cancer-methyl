#!/usr/bin/env Rscript
# Screen every suggestive EWAS hit (p < 1e-5) for the GPSM1-type artefact: methylation that is all-or-nothing between women and/or tied to
# how many reads the woman has at the locus, which points to a sequence or mapping difference rather than methylation.
# Run from ewas/ after hit_screen_extract.R (all chromosomes). Each hit is scored in the women of the set where it was found.
# Per-woman methylation = methylated / total reads, only where the woman has >= 10 reads. Relative depth = reads at the CpG divided by the
# woman's median reads over all screened CpGs (so deeply sequenced women do not look "high coverage" everywhere).
# Measures:  far_pct      % of women more than 40 points from the set median (binomial noise at >= 10 reads cannot do this often)
#            mid_pct      % of women between 30% and 70% (a heterozygous-looking cluster)
#            depth_ratio  relative depth of the far women / of the rest;  rho_depth = Spearman(methylation, relative depth)
#            lowcov_pct   % of the set's women with < 10 reads at the CpG
#            p_w10        Wilcoxon, metastasis vs not, women with >= 10 reads;  p_main = same after dropping the far women
# Flags (in this order): "tracks read depth" = |rho_depth| >= 0.3, or >= 3 far women whose relative depth is < 0.6x or > 1.67x the rest;
#   "discrete clusters" = >= 3 far women making up >= 2% of the set (sequence variant or allele-specific pattern likely);
#   "low coverage" = >= 30% of the set's women have < 10 reads; else "no flag".
# effect_without_far = share of the >= 10-read mean difference that remains after dropping the far women.
# Output: results/hit_screen/hit_screen.tsv, results/hit_screen/hit_screen_per_woman.tsv.gz
suppressPackageStartupMessages(library(data.table))
L <- lapply(list.files("results/hit_screen/counts", "rds$", full.names = TRUE), readRDS); ph <- fread("pheno_analysis.tsv")
id <- unlist(lapply(L, function(r) paste(r$chr, r$pos))); M <- do.call(rbind, lapply(L, `[[`, "M")); C <- do.call(rbind, lapply(L, `[[`, "C")); j <- match(ph$meth_sample_id, colnames(M)); M <- M[, j]; C <- C[, j]; rownames(M) <- rownames(C) <- id
rel <- sweep(C, 2, pmax(apply(C, 2, median), 1), "/"); lab <- fread("results/volcano_styled_labels.tsv")
hits <- rbindlist(lapply(c("all", "dnmt3a", "tet2"), function(s) fread(sprintf("results/%s/genome.hits_cpg.tsv", s))[, set := s])); out <- list(); pw <- list()
for (i in seq_len(nrow(hits))) { h <- hits[i]; k <- as.logical(ph[[paste0("disc_", h$set)]]); r <- paste(h$chr, h$pos); m <- M[r, k]; cv <- C[r, k]; rl <- rel[r, k]; met <- ph$met_event[k]; ok <- cv >= 10; b <- 100 * m[ok] / cv[ok]
  md <- median(b); far <- abs(b - md) > 40; wt <- function(sel) if (sum(sel & met[ok] == 1) >= 3 && sum(sel & met[ok] == 0) >= 3) suppressWarnings(wilcox.test(b[sel] ~ met[ok][sel])$p.value) else NA_real_
  rho <- suppressWarnings(cor(b, rl[ok], method = "spearman")); dr <- if (sum(far) >= 2) median(rl[ok][far]) / median(rl[ok][!far]) else NA_real_
  d_w10 <- mean(b[met[ok] == 1]) - mean(b[met[ok] == 0]); d_main <- mean(b[!far & met[ok] == 1]) - mean(b[!far & met[ok] == 0])
  nf <- sum(far); flag <- if ((!is.na(rho) && abs(rho) >= 0.3) || (nf >= 3 && !is.na(dr) && (dr < 0.6 || dr > 1.67))) "tracks read depth" else if (nf >= 3 && 100 * mean(far) >= 2) "discrete clusters" else if (100 * mean(!ok) >= 30) "low coverage" else "no flag"
  out[[i]] <- data.table(set = h$set, chr = h$chr, pos = h$pos, p_ewas = h$pval, delta_ewas = 100 * h$delta, n_set = sum(k), n_w10 = sum(ok), cases_w10 = sum(met[ok]), lowcov_pct = 100 * mean(!ok), median_reads = median(cv), median_meth = md,
    far_pct = 100 * mean(far), n_far = sum(far), far_cases = sum(far & met[ok] == 1), mid_pct = 100 * mean(b >= 30 & b <= 70), exact_0_or_100_pct = 100 * mean(b == 0 | b == 100), depth_ratio = dr, rho_depth = rho,
    delta_w10 = d_w10, p_w10 = wt(rep(TRUE, length(b))), delta_main = d_main, p_main = wt(!far), flag = flag)
  pw[[i]] <- data.table(set = h$set, chr = h$chr, pos = h$pos, meth_sample_id = ph$meth_sample_id[k], met = met, reads = cv, rel_depth = round(rl, 3), meth = ifelse(ok, round(100 * m / cv, 2), NA)) }
res <- rbindlist(out); res <- merge(res, lab[, .(set, chr, pos, gene, in_dmr)], by = c("set", "chr", "pos"), all.x = TRUE)[order(set, p_ewas)]
res[, same_direction_main := sign(delta_main) == sign(delta_ewas)][, effect_without_far := round(delta_main / delta_w10, 2)][, fdr_ewas := hits[res, on = .(set, chr, pos), fdr]]; fwrite(res, "results/hit_screen/hit_screen.tsv", sep = "\t"); fwrite(rbindlist(pw), "results/hit_screen/hit_screen_per_woman.tsv.gz", sep = "\t")
options(width = 250); cat("hits screened:", nrow(res), "\n"); print(dcast(res, set ~ flag, fun.aggregate = length, value.var = "pos"))
sh <- function(z) z[, .(set, chr, pos, gene, p = signif(p_ewas, 2), d = round(delta_ewas, 1), n10 = n_w10, case10 = cases_w10, low = round(lowcov_pct), reads = median_reads, med = round(median_meth), far = round(far_pct, 1), n_far, far_cases, mid = round(mid_pct, 1), dr = round(depth_ratio, 2), rho = round(rho_depth, 2), p_w10 = signif(p_w10, 2), d_main = round(delta_main, 1), p_main = signif(p_main, 2), keep = effect_without_far, fdr = signif(fdr_ewas, 2), flag)]
cat("\nflagged hits:\n"); print(sh(res[flag != "no flag"]), nrows = 200); cat("\nunflagged, by Wilcoxon support (>= 10 reads): p_w10 < 0.05:", sum(res[flag == "no flag"]$p_w10 < 0.05, na.rm = TRUE), "of", sum(res$flag == "no flag"), "\n")
cat("\nGPSM1 reference values (chr9:136352254, TET2 set), same measures:\n"); r <- readRDS("results/gpsm1/gpsm1_region_counts.rds"); k <- ph$disc_tet2 == TRUE; jj <- match(ph$meth_sample_id, colnames(r$M)); i <- match(136352254, r$pos); cv <- r$C[i, jj][k]; b <- 100 * r$M[i, jj][k] / cv; ok <- cv >= 10
cat("far_pct", round(100 * mean(abs(b[ok] - median(b[ok])) > 40), 1), "| lowcov_pct", round(100 * mean(!ok)), "| median reads", median(cv), "\n")
