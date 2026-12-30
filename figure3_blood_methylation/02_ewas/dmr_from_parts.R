#!/usr/bin/env Rscript
# Bind the slices of one chromosome, write the per-CpG table and call DMRs.
# usage: Rscript dmr_from_parts.R <parts dir> <chr> <out prefix> [per-CpG p threshold, default 1e-3]
suppressPackageStartupMessages({library(DSS); library(data.table)})
a <- commandArgs(TRUE); p <- if (length(a) >= 4) as.numeric(a[4]) else 1e-3
f <- list.files(a[1], paste0("^", a[2], "\\.part_[0-9]+\\.dml\\.tsv\\.gz$"), full.names = TRUE)
res <- rbindlist(lapply(f, fread))[order(pos)]; stopifnot(!anyDuplicated(res$pos))
ok <- res[!is.na(pval)]; dml <- data.frame(chr = ok$chr, pos = ok$pos, stat = ok$stat, pvals = ok$pval, fdrs = p.adjust(ok$pval, "BH")); class(dml) <- c("DMLtest.multiFactor", "data.frame")
dmr <- suppressWarnings(callDMR(dml, p.threshold = p))
fwrite(res, paste0(a[3], ".dml.tsv.gz"), sep = "\t")
if (is.null(dmr)) writeLines("chr\tstart\tend\tlength\tnCG\tareaStat", paste0(a[3], ".dmr.tsv")) else fwrite(as.data.table(dmr), paste0(a[3], ".dmr.tsv"), sep = "\t")
cat(sprintf("%s: %d CpGs tested from %d slices, %d DMRs\n", a[2], nrow(res), length(f), if (is.null(dmr)) 0L else nrow(dmr)))
