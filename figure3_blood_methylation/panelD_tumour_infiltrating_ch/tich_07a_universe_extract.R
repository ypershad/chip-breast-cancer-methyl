#!/usr/bin/env Rscript
# CpG universe for the tumour-vs-blood compartment comparison, and extraction of those CpGs from the BioVU Twist blood data.
# Universe (array probes tested in both tumour cohorts, matched to Twist CpGs by hg38 position):
#   (a) 20,000 random probes  -> used for unbiased genome-level correlations
#   (b) probes at P < 0.01 in the BioVU bulk metastasis EWAS among DNMT3A carriers or among TET2 carriers -> enriched for blood metastasis signal
# Output: tich_signature/gene/universe.tsv ; tich_signature/gene/biovu_counts.rds (individual-level M / Cov, stays local)
suppressPackageStartupMessages({library(bsseq); library(HDF5Array); library(data.table); library(parallel)}); set.seed(20261226); EW <- path.expand("~/Downloads/bc_bsseq")
common <- fread("tich_signature/probes_common.txt", header = FALSE)$V1; hm <- fread(cmd = sprintf("gzcat '%s'", path.expand("~/Downloads/HM450.hg38.manifest.tsv.gz")), select = c("CpG_chrm", "CpG_beg", "Probe_ID"))[Probe_ID %in% common][, pos := CpG_beg + 1L][CpG_chrm %in% paste0("chr", 1:22)]
U <- hm[, .(probe = Probe_ID, chr = CpG_chrm, pos)]; for (s in c("dnmt3a", "tet2")) { ew <- fread(file.path(EW, "ewas/results_12182026", s, "genome.dml_all.tsv.gz"), select = c("chr", "pos", "stat", "pval")); setnames(ew, c("stat", "pval"), paste0(c("bulk_stat_", "bulk_p_"), s)); U <- merge(U, ew, by = c("chr", "pos")) }
cat("array probes tested in tumours and in both BioVU carrier EWASes:", nrow(U), "\n"); U[, random := probe %in% sample(probe, 20000)]; U <- U[random | bulk_p_dnmt3a < 0.01 | bulk_p_tet2 < 0.01]
cat("universe:", nrow(U), "| random:", sum(U$random), "| bulk P<0.01 DNMT3A carriers:", sum(U$bulk_p_dnmt3a < 0.01), "| TET2 carriers:", sum(U$bulk_p_tet2 < 0.01), "\n"); fwrite(U, "tich_signature/gene/universe.tsv", sep = "\t")
ph <- fread(file.path(EW, "ewas/pheno_analysis_12182026.tsv")); ph <- ph[is_replicate == FALSE | is.na(is_replicate)]; tmp <- file.path(Sys.getenv("TMPDIR"), "tich_extract2"); unlink(tmp, recursive = TRUE); dir.create(tmp)
one <- function(ch) { ex <- file.path(tmp, ch); dir.create(ex); untar(file.path(EW, sprintf("12182026_with_controls/%s_bsseq.tar", ch)), exdir = ex); bs <- loadHDF5SummarizedExperiment(dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1]))
  h <- U[chr == ch]; i <- match(h$pos, start(bs)); h <- h[!is.na(i)]; i <- i[!is.na(i)]; o <- order(i); b <- bs[i[o], match(ph$meth_sample_id, colnames(bs))]; M <- as.matrix(getCoverage(b, type = "M")); C <- as.matrix(getCoverage(b, type = "Cov")); rownames(M) <- rownames(C) <- h$probe[o]; unlink(ex, recursive = TRUE); list(M = M, C = C) }
L <- mclapply(unique(U$chr), one, mc.cores = 4); stopifnot(all(sapply(L, is.list))); M <- do.call(rbind, lapply(L, `[[`, "M")); C <- do.call(rbind, lapply(L, `[[`, "C")); colnames(M) <- colnames(C) <- ph$meth_sample_id
saveRDS(list(M = M, Cov = C), "tich_signature/gene/biovu_counts.rds"); unlink(tmp, recursive = TRUE); cat("extracted:", nrow(M), "CpGs x", ncol(M), "samples | median coverage", median(C), "\n")
