#!/usr/bin/env Rscript
# Per-chromosome QC of an HDF5-backed BSseq tar: integrity checks, per-sample coverage sums, per-locus summaries.
# usage: Rscript qc_bsseq_chr.R <chrN_bsseq.tar> <out prefix>
suppressPackageStartupMessages({library(bsseq); library(HDF5Array); library(data.table)})
a <- commandArgs(TRUE); ex <- tempfile("bs_"); dir.create(ex); untar(a[1], exdir = ex)
bs <- loadHDF5SummarizedExperiment(dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1]))
chr <- unique(as.character(seqnames(bs))); pos <- start(bs); n <- nrow(bs)
S <- matrix(0, ncol(bs), 5, dimnames = list(colnames(bs), c("sum_cov", "sum_M", "n_cov1", "n_cov5", "n_cov10"))); L <- list(); bad <- 0
for (s in seq(1, n, by = 50000)) { i <- s:min(s + 49999, n)
  M <- as.matrix(getCoverage(bs[i, ], type = "M")); C <- as.matrix(getCoverage(bs[i, ], type = "Cov"))
  bad <- bad + sum(is.na(M)) + sum(is.na(C)) + sum(M > C, na.rm = TRUE) + sum(C < 0, na.rm = TRUE)
  S <- S + cbind(colSums(C), colSums(M), colSums(C >= 1), colSums(C >= 5), colSums(C >= 10))
  B <- M / C; B[C < 5] <- NA
  L[[length(L) + 1]] <- data.table(chr = chr[1], pos = pos[i], mean_cov = rowMeans(C), n_cov5 = rowSums(C >= 5), mean_meth = rowMeans(B, na.rm = TRUE), sd_meth = matrixStats::rowSds(B, na.rm = TRUE)) }
fwrite(data.table(chr = chr[1], sample = colnames(bs), S), paste0(a[2], ".samples.tsv"), sep = "\t")
fwrite(rbindlist(L), paste0(a[2], ".loci.tsv.gz"), sep = "\t")
cat(sprintf("%s\tclass=%s\tvalid=%s\tn_chr=%d\tloci=%d\tsamples=%d\tsorted=%s\tdup_pos=%d\tadjacent_1bp=%d\tbad_counts=%d\tfirst_last=%s\n", chr[1], class(bs)[1], isTRUE(validObject(bs)), length(chr), n, ncol(bs),
  !is.unsorted(pos), sum(duplicated(pos)), sum(diff(pos) == 1), bad, paste(colnames(bs)[c(1, ncol(bs))], collapse = ",")), file = paste0(a[2], ".summary.txt"))
