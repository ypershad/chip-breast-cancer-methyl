#!/usr/bin/env Rscript
# Restrict a finished DSS run to assay target regions without refitting: per-CpG DSS fits do not borrow information across CpGs,
# so dropping off-target CpGs and then recomputing FDR and DMRs gives the same result as running dss_ewas_chr.R with --targets.
# usage: Rscript apply_target_bed.R <targets.bed(.gz)> <in dir with chrN.dml.tsv.gz> <out dir> [per-CpG p threshold for DMRs, default 1e-3]
suppressPackageStartupMessages({library(DSS); library(data.table); library(GenomicRanges)})
a <- commandArgs(TRUE); p <- if (length(a) >= 4) as.numeric(a[4]) else 1e-3; dir.create(a[3], recursive = TRUE, showWarnings = FALSE)
bed <- fread(a[1], header = FALSE, select = 1:3); bg <- GRanges(bed$V1, IRanges(bed$V2 + 1, bed$V3))
f <- list.files(a[2], "^chr[0-9XY]+\\.dml\\.tsv\\.gz$", full.names = TRUE); tot <- c(0, 0, 0)
for (x in f) { res <- fread(x); ch <- sub("\\.dml\\.tsv\\.gz$", "", basename(x)); n0 <- nrow(res)
  res <- res[overlapsAny(GRanges(chr, IRanges(pos, pos)), bg)][order(pos)]; ok <- res[!is.na(pval)]
  dml <- data.frame(chr = ok$chr, pos = ok$pos, stat = ok$stat, pvals = ok$pval, fdrs = p.adjust(ok$pval, "BH")); class(dml) <- c("DMLtest.multiFactor", "data.frame")
  dmr <- suppressWarnings(callDMR(dml, p.threshold = p)); fwrite(res, file.path(a[3], paste0(ch, ".dml.tsv.gz")), sep = "\t")
  if (is.null(dmr)) writeLines("chr\tstart\tend\tlength\tnCG\tareaStat", file.path(a[3], paste0(ch, ".dmr.tsv"))) else fwrite(as.data.table(dmr), file.path(a[3], paste0(ch, ".dmr.tsv")), sep = "\t")
  tot <- tot + c(n0, nrow(res), if (is.null(dmr)) 0 else nrow(dmr)) }
cat(sprintf("%s: %d chromosomes, %d CpGs before, %d on target (%.1f%%), %d DMRs\n", a[3], length(f), tot[1], tot[2], 100 * tot[2] / tot[1], tot[3]))
