#!/usr/bin/env Rscript
# Combine per-chromosome QC into genome-wide sample QC, the sample exclusion list and locus summaries. Run from the ewas/ folder.
suppressPackageStartupMessages(library(data.table))
s <- rbindlist(lapply(list.files("qc", "\\.samples\\.tsv$", full.names = TRUE), fread))
ord <- s[, .(k = paste(sample, collapse = "|")), by = chr]; cat("chromosomes:", nrow(ord), " identical sample order in all:", uniqueN(ord$k) == 1, "\n")
l <- rbindlist(lapply(list.files("qc", "\\.loci\\.tsv\\.gz$", full.names = TRUE), fread)); nl <- l[, .N, by = chr]
s <- merge(s, nl, by = "chr"); s[, x := chr == "chrX"]
a <- s[x == FALSE, .(mean_cov = sum(sum_cov) / sum(N), frac_cov5 = sum(n_cov5) / sum(N), frac_cov10 = sum(n_cov10) / sum(N), global_meth = sum(sum_M) / sum(sum_cov)), by = sample]
xx <- s[x == TRUE, .(sample, x_mean_cov = sum_cov / N, x_meth = sum_M / sum_cov)]
q <- merge(a, xx, by = "sample"); q[, x_auto_cov_ratio := x_mean_cov / mean_cov]
ph <- fread("bc_chip_ewas_phenotypes.tsv"); q[, in_pheno := sample %in% ph$meth_sample_id]
q[, fail_cov := mean_cov < 10]; ok <- q[fail_cov == FALSE]
z <- function(v, ref) (v - median(ref)) / mad(ref)
q[, z_meth := z(global_meth, ok$global_meth)]; q[, z_xratio := z(x_auto_cov_ratio, ok$x_auto_cov_ratio)]; q[, z_xmeth := z(x_meth, ok$x_meth)]
qq <- function(v) round(quantile(v, c(0, .01, .05, .5, .95, .99, 1)), 3)
cat("\nAutosomal mean coverage (all 658):\n"); print(qq(q$mean_cov))
cat("samples <1x:", sum(q$mean_cov < 1), " 1-10x:", sum(q$mean_cov >= 1 & q$mean_cov < 10), " 10-15x:", sum(q$mean_cov >= 10 & q$mean_cov < 15), " >=15x:", sum(q$mean_cov >= 15), "\n")
cat("\nFailing coverage (<10x):\n"); print(q[fail_cov == TRUE][order(mean_cov), .(sample, mean_cov = round(mean_cov, 2), frac_cov10 = round(frac_cov10, 3), in_pheno)])
old <- if (file.exists("exclude_samples_chr21_lowcov.txt")) readLines("exclude_samples_chr21_lowcov.txt") else character(0)
cat("\nAmong passing samples: global meth:\n"); print(qq(ok$global_meth)); cat("X/autosome coverage ratio:\n"); print(qq(ok$x_auto_cov_ratio)); cat("chrX methylation:\n"); print(qq(ok$x_meth))
cat("\nOutliers among passing samples (|z|>5 on any):\n"); print(q[fail_cov == FALSE & (abs(z_meth) > 5 | abs(z_xratio) > 5 | abs(z_xmeth) > 5), .(sample, mean_cov = round(mean_cov, 1), global_meth = round(global_meth, 3), x_ratio = round(x_auto_cov_ratio, 3), x_meth = round(x_meth, 3), z_meth = round(z_meth, 1), z_xratio = round(z_xratio, 1), z_xmeth = round(z_xmeth, 1), in_pheno)])
writeLines(q[fail_cov == TRUE]$sample, "qc/exclude_samples.txt"); fwrite(q[order(mean_cov)], "qc/sample_qc_genomewide.tsv", sep = "\t")
cat("\nLoci:", nrow(l), " never covered:", sum(l$mean_cov == 0), "\n")
n <- 658; cat(">=5x in >=75% of all samples:", sum(l$n_cov5 >= .75 * n), sprintf("(%.1f%%)", 100 * mean(l$n_cov5 >= .75 * n)), " >=90%:", sum(l$n_cov5 >= .9 * n), "\n")
p <- l[n_cov5 >= .75 * n]; cat("mean coverage of passing loci:\n"); print(qq(p$mean_cov))
hi <- median(p$mean_cov) * 5; cat("passing loci with mean coverage > 5x the median (", round(hi, 1), "):", sum(p$mean_cov > hi), "\n")
cat("passing loci by SD of methylation: <0.01:", sum(p$sd_meth < .01, na.rm = TRUE), " 0.01-0.02:", sum(p$sd_meth >= .01 & p$sd_meth < .02, na.rm = TRUE), " >=0.02:", sum(p$sd_meth >= .02, na.rm = TRUE), "\n")
cat("passing loci by mean methylation:\n"); print(table(cut(p$mean_meth, c(0, .02, .1, .9, .98, 1), include.lowest = TRUE)))
print(p[, .(loci = .N), by = chr][order(-loci)][1:3]); cat("per-chr pass rate range:", paste(round(range(l[, mean(n_cov5 >= .75 * n), by = chr]$V1), 3), collapse = " - "), "\n")
