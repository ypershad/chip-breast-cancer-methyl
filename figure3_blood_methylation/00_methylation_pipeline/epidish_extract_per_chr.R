#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
#
# Extract reference-CpG methylation values from one chromosome's BSseq object
# for downstream EpiDISH deconvolution. Reference panel is the Nature Comms
# 850k median matrix with rownames in "chr:pos" hg38 format. Direct match to
# BSseq sites by (chr, pos) — no probe ID mapping, no liftover.
#
# Args (positional):
#   1. bsseq_dir    path to HDF5SummarizedExperiment dir (untarred)
#   2. chromosome   chromosome name (e.g. "chr1")
#   3. ref_csv      reference panel CSV (chr:pos rownames, cell-type columns)
#   4. out_tsv      output TSV path

suppressPackageStartupMessages({
  library(data.table)
  library(bsseq)
  library(HDF5Array)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 4)

bsseq_dir  <- args[1]
chromosome <- args[2]
ref_csv    <- args[3]
out_tsv    <- args[4]

cat("=== Ref-CpG extraction:", chromosome, "===\n")

# --- Load BSseq sites for this chr ---
bs    <- loadHDF5SummarizedExperiment(bsseq_dir)
loci  <- granges(bs)
bs_dt <- data.table(
  chr = as.character(seqnames(loci)),
  pos = start(loci),
  idx = seq_len(length(loci))
)
setkey(bs_dt, chr, pos)
cat("BSseq sites on", chromosome, ":", nrow(bs_dt), "\n")

# --- Parse reference panel rownames into (chr, pos) ---
ref    <- fread(ref_csv)
id_col <- names(ref)[1]
ids    <- ref[[id_col]]
parts  <- tstrsplit(ids, ":", fixed = TRUE)
ref_dt <- data.table(
  site_id = ids,
  chr     = parts[[1]],
  pos     = as.integer(parts[[2]])
)
ref_dt <- ref_dt[chr == chromosome]
setkey(ref_dt, chr, pos)
cat("Reference CpGs on this chr:", nrow(ref_dt), "/", length(ids),
    "(total in panel)\n")

# --- Inner join by (chr, pos) ---
matched <- bs_dt[ref_dt, nomatch = 0L, on = c("chr", "pos")]
cat("Ref CpGs covered in BSseq:", nrow(matched), "\n")

sample_names <- sampleNames(bs)
if (nrow(matched) == 0) {
  empty <- data.table(site_id = character(0))
  for (s in sample_names) empty[[s]] <- numeric(0)
  fwrite(empty, out_tsv, sep = "\t")
  cat("No ref CpGs covered on this chromosome; wrote empty TSV.\n")
  quit(status = 0)
}

# --- Extract beta values ---
bs_subset <- bs[matched$idx, ]
beta_blk  <- as.matrix(getMeth(bs_subset, type = "raw"))
rownames(beta_blk) <- matched$site_id
colnames(beta_blk) <- sample_names

out <- as.data.table(beta_blk, keep.rownames = "site_id")
fwrite(out, out_tsv, sep = "\t")
cat("Wrote:", out_tsv, "(", nrow(out), "sites x", ncol(out) - 1, "samples)\n")
