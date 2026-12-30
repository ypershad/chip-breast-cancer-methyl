#!/usr/bin/env Rscript
# Per-woman methylated / total read counts at every suggestive EWAS CpG (p < 1e-5 in any set) and every CpG inside a called DMR, one chromosome.
# usage (from ewas/): Rscript scripts/hit_screen_extract.R <chrN>     Output: results/hit_screen/counts/<chrN>.rds
suppressPackageStartupMessages({library(bsseq); library(HDF5Array); library(data.table)}); ch <- commandArgs(TRUE)[1]
h <- unique(rbindlist(lapply(c("all", "dnmt3a", "tet2"), function(s) fread(sprintf("results/%s/genome.hits_cpg.tsv", s))[, .(chr, pos)])))[chr == ch]
dm <- rbindlist(lapply(c("all", "dnmt3a", "tet2"), function(s) fread(sprintf("results/%s/genome.dmr_all.tsv", s))[, .(chr, start, end)]))[chr == ch]
if (!nrow(h) && !nrow(dm)) { cat(ch, "no hits\n"); quit() }
ex <- tempfile("bs_"); dir.create(ex); untar(sprintf("../12182026_with_controls/%s_bsseq.tar", ch), exdir = ex); bs <- loadHDF5SummarizedExperiment(dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1])); pos <- start(bs)
k <- which(pos %in% h$pos); for (i in seq_len(nrow(dm))) k <- c(k, which(pos >= dm$start[i] & pos <= dm$end[i])); k <- sort(unique(k))
saveRDS(list(chr = ch, pos = pos[k], M = as.matrix(getCoverage(bs[k, ], type = "M")), C = as.matrix(getCoverage(bs[k, ], type = "Cov"))), sprintf("results/hit_screen/counts/%s.rds", ch)); unlink(ex, recursive = TRUE); cat(ch, "CpGs:", length(k), "\n")
