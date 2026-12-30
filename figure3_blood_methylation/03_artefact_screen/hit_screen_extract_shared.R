#!/usr/bin/env Rscript
# Per-woman methylated / total read counts at the CpGs with p < 0.01 in both the DNMT3A and TET2 EWAS, one chromosome.
# usage (from ewas/): Rscript scripts/hit_screen_extract_shared.R <chrN>     Output: results/hit_screen/shared_counts/<chrN>.rds
suppressPackageStartupMessages({library(bsseq); library(HDF5Array); library(data.table)}); ch <- commandArgs(TRUE)[1]
h <- fread("results/enrichment/shared_cpgs_context.tsv")[chr == ch]; if (!nrow(h)) { cat(ch, "none\n"); quit() }
ex <- tempfile("bs_"); dir.create(ex); untar(sprintf("../12182026_with_controls/%s_bsseq.tar", ch), exdir = ex); bs <- loadHDF5SummarizedExperiment(dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1])); k <- which(start(bs) %in% h$pos)
saveRDS(list(chr = ch, pos = start(bs)[k], M = as.matrix(getCoverage(bs[k, ], type = "M")), C = as.matrix(getCoverage(bs[k, ], type = "Cov"))), sprintf("results/hit_screen/shared_counts/%s.rds", ch)); unlink(ex, recursive = TRUE); cat(ch, "CpGs:", length(k), "\n")
