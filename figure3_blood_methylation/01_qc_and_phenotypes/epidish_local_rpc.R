#!/usr/bin/env Rscript
# Local version of terra/epidish_gather.R. EpiDISH is not installed here, so its RPC method is written out:
# per sample, MASS::rlm(beta ~ reference, maxit = 50); negative coefficients set to 0; rescaled to sum to 1.
# Check: the fractions already in pheno_analysis.tsv (from EpiDISH on Terra) are recomputed and compared.
# To stay comparable with them, only reference CpGs present in the ORIGINAL objects are used, and missing values are
# filled with the row mean over the ORIGINAL samples (the 658 in ewas/qc_old_objects/chr*.samples.tsv).
# Run from ewas/. Output: results_12182026/epidish/cell_proportions_12182026.tsv
suppressPackageStartupMessages({library(data.table); library(MASS)})
ref <- as.matrix(read.csv("reference/epidish_ref/nature_comm_850k_median_matrix.csv", row.names = 1, check.names = FALSE))
L <- rbindlist(lapply(list.files("results_12182026/epidish/per_chr", full.names = TRUE), fread), use.names = TRUE)
B <- as.matrix(L[, -1]); rownames(B) <- L$site_id
old_loci <- rbindlist(lapply(list.files("qc_old_objects", "loci.tsv.gz$", full.names = TRUE), fread, select = c("chr", "pos")))[, paste0(chr, ":", pos)]
old_samples <- fread("qc_old_objects/chr21.samples.tsv")$sample
in_old <- rownames(B) %in% old_loci
cat("reference CpGs:", nrow(ref), " in new objects:", nrow(B), " in original objects:", sum(in_old), "\n")
rpc <- function(Bm, rows, mean_cols) {
  Bm <- Bm[rows, , drop = FALSE]; rmn <- rowMeans(Bm[, mean_cols, drop = FALSE], na.rm = TRUE)
  na <- which(is.na(Bm), arr.ind = TRUE); if (nrow(na)) Bm[na] <- rmn[na[, 1]]
  Bm <- Bm[is.finite(rowMeans(Bm)), , drop = FALSE]; R <- ref[rownames(Bm), , drop = FALSE]
  t(apply(Bm, 2, function(y) { co <- coef(rlm(y ~ R, maxit = 50))[-1]; co[co < 0] <- 0; co / sum(co) })) |>
    (\(m) { colnames(m) <- colnames(ref); m })()
}
E_old <- rpc(B, in_old, old_samples)            # comparable with the existing fractions
E_all <- rpc(B, rep(TRUE, nrow(B)), colnames(B))   # every reference CpG, for reference only
ph <- fread("pheno_analysis.tsv"); ct <- colnames(ref)
m <- match(ph$meth_sample_id, rownames(E_old)); stopifnot(!anyNA(m))
d <- E_old[m, ct] - as.matrix(ph[, ..ct])
cat("\nCheck against existing fractions (", nrow(ph), "women):\n")
print(round(rbind(max_abs_diff = apply(abs(d), 2, max), mean_abs_diff = colMeans(abs(d)), correlation = sapply(ct, function(k) cor(E_old[m, k], ph[[k]]))), 5))
d2 <- E_all[m, ct] - as.matrix(ph[, ..ct])
cat("\nSame check using all 570 reference CpGs instead:\n"); print(round(rbind(max_abs_diff = apply(abs(d2), 2, max), correlation = sapply(ct, function(k) cor(E_all[m, k], ph[[k]]))), 5))
out <- data.table(sample_id = rownames(E_old), E_old)
fwrite(out, "results_12182026/epidish/cell_proportions_12182026.tsv", sep = "\t")
cat("\nwrote fractions for", nrow(out), "samples\n")
