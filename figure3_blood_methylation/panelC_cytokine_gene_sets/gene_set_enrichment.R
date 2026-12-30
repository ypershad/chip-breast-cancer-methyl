#!/usr/bin/env Rscript
# Ranked gene-set enrichment (GSEA, fgsea) of promoter methylation differences for one analysis set.
# 1) Gene score: mean DSS z-statistic of the CpGs in the promoter (1,500 bp upstream to 500 bp downstream of the canonical start site),
#    genes with >= 3 CpGs; scores are centred and scaled within deciles of CpG count so that genes with few CpGs do not dominate the extremes.
# 2) fgsea on GO (BP, MF, CC) and KEGG gene sets from MSigDB 7.5.1 (msigdbr), 10-500 genes per set.
# Positive NES = the set's promoters are more methylated in women with metastasis.
# usage (from ewas/): Rscript gene_set_enrichment.R <all|dnmt3a|tet2>   -- resumable per collection; BC_RES sets the results folder (default results)
.libPaths(c(file.path(Sys.getenv("HOME"), "rlib_extra"), .libPaths()))
suppressPackageStartupMessages({library(data.table); library(GenomicRanges); library(fgsea); library(msigdbr)})
s <- commandArgs(TRUE)[1]; RES <- Sys.getenv("BC_RES", "results"); od <- file.path(RES, "enrichment"); dir.create(od, showWarnings = FALSE); gf <- file.path(od, sprintf("gene_scores_%s.tsv", s))
if (!file.exists(gf)) {
  g <- fread("results/enrichment/ensembl_protein_coding_tss_grch38.tsv"); g[, tss := transcription_start_site]
  pr <- GRanges(paste0("chr", g$chromosome_name), IRanges(ifelse(g$strand == 1, g$tss - 1500, g$tss - 500), ifelse(g$strand == 1, g$tss + 500, g$tss + 1500)))
  d <- fread(file.path(RES, s, "genome.dml_all.tsv.gz"), select = c("chr", "pos", "stat", "pval", "delta"))[!is.na(stat)]
  ov <- findOverlaps(GRanges(d$chr, IRanges(d$pos, d$pos)), pr)
  x <- data.table(gene = g$external_gene_name[subjectHits(ov)], ensembl_gene_id = g$ensembl_gene_id[subjectHits(ov)], d[queryHits(ov), .(stat, pval, delta)])
  gs <- x[, .(n_cpg = .N, mean_z = mean(stat), mean_delta = mean(delta), min_p = min(pval)), by = .(gene, ensembl_gene_id)][n_cpg >= 3]
  gs <- gs[order(-n_cpg)][!duplicated(gene)]
  gs[, cpg_bin := cut(rank(n_cpg, ties.method = "first"), 10, labels = FALSE)]; gs[, score := (mean_z - mean(mean_z)) / sd(mean_z), by = cpg_bin]
  fwrite(gs[order(-score)], gf, sep = "\t")
  cat(sprintf("%s: %d CpGs in promoters, %d genes scored; cor(|mean_z|, n_cpg) = %.3f before, cor(|score|, n_cpg) = %.3f after binning\n", s, length(ov), nrow(gs), cor(abs(gs$mean_z), gs$n_cpg, method = "spearman"), cor(abs(gs$score), gs$n_cpg, method = "spearman")))
}
gs <- fread(gf); st <- setNames(gs$score, gs$gene)
cols <- list(GO_BP = c("C5", "GO:BP"), GO_MF = c("C5", "GO:MF"), GO_CC = c("C5", "GO:CC"), KEGG = c("C2", "CP:KEGG"))
for (k in names(cols)) { of <- file.path(od, sprintf("gsea_%s_%s.tsv", s, k)); if (file.exists(of)) next
  m <- msigdbr(species = "Homo sapiens", category = cols[[k]][1], subcategory = cols[[k]][2]); pw <- split(m$gene_symbol, m$gs_name)
  set.seed(1); r <- fgsea(pw, st, minSize = 10, maxSize = 500, eps = 0, nproc = 4)
  r[, leadingEdge := sapply(leadingEdge, paste, collapse = ";")]; r[, `:=`(set = s, collection = k)]
  fwrite(r[order(pval)], of, sep = "\t")
  cat(sprintf("%s %s: %d gene sets tested, %d at FDR < 0.05, %d at FDR < 0.25, smallest FDR %.3g\n", s, k, nrow(r), sum(r$padj < .05), sum(r$padj < .25), min(r$padj))) }
cat("DONE", s, "\n")
