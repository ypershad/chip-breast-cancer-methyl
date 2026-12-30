#!/usr/bin/env Rscript
# Merge per-chromosome DSS outputs: genome-wide BH FDR, genomic inflation, CpG hit list, combined DMR table.
# usage: Rscript dss_ewas_merge.R <dir with *.dml.tsv.gz / *.dmr.tsv> <out prefix> [p cutoff for hits; default = FDR < 0.05]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); dir <- a[1]; out <- a[2]
f <- list.files(dir, "\\.dml\\.tsv\\.gz$", full.names = TRUE); f <- f[!grepl("dml_all", f)]
res <- rbindlist(lapply(f, fread)); res[, fdr := p.adjust(pval, "BH")]
lam <- median(res$stat^2, na.rm = TRUE) / qchisq(0.5, 1)
hits <- if (length(a) >= 3) res[pval < as.numeric(a[3])] else res[fdr < 0.05]
cat(sprintf("loci tested: %d | lambda: %.3f | FDR<0.05: %d | min p: %.2e | hits written: %d\n", sum(!is.na(res$pval)), lam, sum(res$fdr < 0.05, na.rm = TRUE), min(res$pval, na.rm = TRUE), nrow(hits)))
fwrite(res[order(pval)], paste0(out, ".dml_all.tsv.gz"), sep = "\t")
fwrite(hits[order(pval)], paste0(out, ".hits_cpg.tsv"), sep = "\t")
g <- list.files(dir, "\\.dmr\\.tsv$", full.names = TRUE); g <- g[file.size(g) > 1]
dmr <- rbindlist(lapply(g, fread), fill = TRUE); if (nrow(dmr)) dmr <- dmr[order(-abs(areaStat))]
fwrite(dmr, paste0(out, ".dmr_all.tsv"), sep = "\t"); cat("DMRs:", nrow(dmr), "\n")
