#!/usr/bin/env Rscript
# Methylated and total read counts for every woman at the clock CpGs on one chromosome.
# usage (from ewas/): Rscript clock_probe_counts_chr.R <chrN_bsseq.tar> <chrN> <out.rds>
suppressPackageStartupMessages({library(bsseq); library(HDF5Array); library(data.table)})
a <- commandArgs(TRUE); ch <- a[2]; p <- fread("results/clocks/reference/clock_probes_hg38.tsv")[chr == ch]
ex <- tempfile("bs_"); dir.create(ex); untar(a[1], exdir = ex); bs <- loadHDF5SummarizedExperiment(dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1])); pos <- start(bs)
off <- sapply(c(-1, 0, 1), function(o) sum((p$pos + o) %in% pos)); names(off) <- c("-1", "0", "+1")
i <- match(p$pos, pos); ok <- !is.na(i); u <- sort(unique(i[ok]))
M <- as.matrix(getCoverage(bs[u, ], type = "M")); C <- as.matrix(getCoverage(bs[u, ], type = "Cov")); r <- match(i[ok], u)
M <- M[r, , drop = FALSE]; C <- C[r, , drop = FALSE]; rownames(M) <- rownames(C) <- p$probe[ok]
saveRDS(list(M = M, C = C, offsets = off, n_probes = nrow(p)), a[3])
cat(ch, "clock probes:", nrow(p), " found:", sum(ok), " matches at offset -1/0/+1:", off, "\n")
