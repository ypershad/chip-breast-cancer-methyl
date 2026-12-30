#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
#
# Gather per-chr reference-CpG beta TSVs, run EpiDISH, write proportions.
# Reference panel is the in-house 850k median reference matrix (chr:pos hg38).
# Mirrors row-mean imputation from her Rmd workflow.
#
# Args (positional):
#   1. ref_betas_files_txt     newline-delimited list of per-chr beta TSVs
#   2. ref_csv                 reference panel CSV
#   3. method                  "RPC" (default), "CBS", or "CP"
#   4. min_ref_coverage_frac   abort if covered fraction below this
#   5. out_tsv                 output proportions TSV

suppressPackageStartupMessages({
  library(data.table)
  library(EpiDISH)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 5)

ref_betas_files_txt   <- args[1]
ref_csv               <- args[2]
method                <- args[3]
min_ref_coverage_frac <- as.numeric(args[4])
out_tsv               <- args[5]

cat("=== EpiDISH gather + run ===\n")
cat("Method:           ", method, "\n")
cat("Min ref coverage: ", min_ref_coverage_frac, "\n\n")

# --- Load reference panel ---
ref_df <- read.csv(ref_csv, row.names = 1, check.names = FALSE)
ref    <- as.matrix(ref_df)
cat("Reference matrix:", nrow(ref), "CpGs x", ncol(ref), "cell types\n")
cat("Cell types:", paste(colnames(ref), collapse = ", "), "\n\n")

# --- Read per-chr beta TSVs ---
files <- readLines(ref_betas_files_txt)
files <- files[nzchar(files)]
cat("Per-chr files:", length(files), "\n")

blocks       <- list()
sample_order <- NULL
for (f in files) {
  dt <- fread(f)
  if (nrow(dt) == 0) next
  if (is.null(sample_order)) {
    sample_order <- setdiff(colnames(dt), "site_id")
  } else {
    chr_samples <- setdiff(colnames(dt), "site_id")
    if (!identical(sample_order, chr_samples)) {
      stop("Sample order/membership differs across per-chr files: ", f)
    }
  }
  blocks[[length(blocks) + 1]] <- dt
}

if (length(blocks) == 0) {
  stop("No reference CpGs covered in any chromosome.")
}

combined <- rbindlist(blocks, use.names = TRUE)
beta_mat <- as.matrix(combined[, sample_order, with = FALSE])
rownames(beta_mat) <- combined$site_id
cat("Combined matrix:", nrow(beta_mat), "ref CpGs x", ncol(beta_mat), "samples\n")

frac_covered <- nrow(beta_mat) / nrow(ref)
cat("Reference coverage:", round(100 * frac_covered, 1), "% (",
    nrow(beta_mat), "/", nrow(ref), ")\n")
if (frac_covered < min_ref_coverage_frac) {
  stop("Reference coverage ", round(100 * frac_covered, 1), "% below threshold ",
       round(100 * min_ref_coverage_frac, 1), "%.")
}

# --- Row-mean imputation (matches the lab reference workflow) ---
n_na_total <- sum(is.na(beta_mat))
if (n_na_total > 0) {
  cat("Imputing", n_na_total, "NA values with row means\n")
  row_means <- rowMeans(beta_mat, na.rm = TRUE)
  for (i in seq_len(nrow(beta_mat))) {
    na_cols <- is.na(beta_mat[i, ])
    if (any(na_cols)) beta_mat[i, na_cols] <- row_means[i]
  }
}

# Drop rows that were entirely NA (row mean = NaN)
all_na_rows <- !is.finite(rowMeans(beta_mat))
if (any(all_na_rows)) {
  cat("Dropping", sum(all_na_rows), "ref CpGs with all-NA across samples\n")
  beta_mat <- beta_mat[!all_na_rows, , drop = FALSE]
}

# --- Run EpiDISH ---
cat("\nRunning EpiDISH (method =", method, ")...\n")
res   <- epidish(beta.m = beta_mat, ref.m = ref, method = method)
props <- res$estF
cat("Proportions matrix:", nrow(props), "samples x", ncol(props), "cell types\n")

row_sums <- rowSums(props)
cat("\nPer-sample proportion sums (should be ~1.0):\n")
cat("  min   =", round(min(row_sums), 3), "\n")
cat("  median=", round(median(row_sums), 3), "\n")
cat("  max   =", round(max(row_sums), 3), "\n")

cat("\nMean proportions across samples:\n")
print(round(colMeans(props), 4))

out <- as.data.table(props, keep.rownames = "sample_id")
fwrite(out, out_tsv, sep = "\t")
cat("\nWrote:", out_tsv, "\n")
