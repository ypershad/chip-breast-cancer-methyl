#!/usr/bin/env Rscript
# Local version of terra/epidish_extract_per_chr.R: raw beta (M/Cov) at reference CpGs, matched by chr:pos.
# usage: epidish_local_extract_chr.R <bsseq tar> <ref csv> <out tsv>
suppressPackageStartupMessages({library(data.table); library(bsseq); library(HDF5Array)})
a <- commandArgs(TRUE); ex <- tempfile("bs_"); dir.create(ex); untar(a[1], exdir = ex)
bs <- loadHDF5SummarizedExperiment(dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1]))
cc <- as.character(seqnames(bs))[1]
ref <- fread(a[2]); ids <- ref[[1]]; p <- tstrsplit(ids, ":", fixed = TRUE)
r <- data.table(site_id = ids, rchr = p[[1]], pos = as.integer(p[[2]]))
r <- r[rchr == cc]
i <- match(r$pos, start(bs)); r <- r[!is.na(i)]; i <- i[!is.na(i)]
B <- as.matrix(getMeth(bs[i, ], type = "raw")); colnames(B) <- sampleNames(bs)
fwrite(cbind(data.table(site_id = r$site_id), as.data.table(B)), a[3], sep = "\t")
cat(cc, ": ref CpGs matched", nrow(r), "of", sum(p[[1]] == cc), "\n")
