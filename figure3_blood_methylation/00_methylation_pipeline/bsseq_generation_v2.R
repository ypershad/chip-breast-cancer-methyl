#!/usr/bin/env Rscript
# Per-chromosome HDF5-backed BSseq object generation (v2, 2026-12-18).
#
# Change from v1: capture CpGs are selected with subsetByOverlaps(type = "within")
# instead of GenomicRanges::intersect() + width == 2. intersect() merges CpGs that
# touch (CGCG), so v1 dropped every CpG adjacent to another CpG. Every v1 locus is
# still present in v2; v2 adds the ones v1 lost.
#
# Args (positional):
#   1. chromosome_index    integer index into BSgenome.Hsapiens.UCSC.hg38 seqnames
#                          (1..22 for chr1..chr22, 23 for chrX)
#   2. twist_bed           path to Twist Methylome capture BED (hg38)
#   3. cg_dir              directory containing per-sample CG reports for this chr
#                          (files ending in .CG_report.txt)
#   4. tmp_dir             temp dir for HDF5Array backend (created if missing)
#   5. out_dir             output dir for saveHDF5SummarizedExperiment
#                          (created if missing; existing contents replaced)
#   6. n_thread            integer, threads for read.bismark

suppressPackageStartupMessages({
  library(Biostrings)
  library(bsseq)
  library(GenomicRanges)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(HDF5Array)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 6)

chr_index <- as.numeric(args[1])
twist_bed <- args[2]
cg_dir    <- args[3]
tmp_dir   <- args[4]
out_dir   <- args[5]
n_thread  <- as.integer(args[6])

chr <- names(Hsapiens)[chr_index]
cat("Chromosome index:", chr_index, "-> name:", chr, "\n")
cat("Twist BED:", twist_bed, "\n")
cat("CG dir:   ", cg_dir,    "\n")
cat("Tmp dir:  ", tmp_dir,   "\n")
cat("Out dir:  ", out_dir,   "\n")
cat("Threads:  ", n_thread,  "\n")

dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)

# --- Reference CpG sites on this chromosome (forward strand, width = 2 CG dinucleotides) ---
cg_start <- start(matchPattern("CG", Hsapiens[[chr]]))
cpgr     <- GRanges(chr, IRanges(cg_start, width = 2))

# --- Twist capture regions on this chromosome, padded +/- 200 bp (same arithmetic as v1) ---
twist_regions <- read.delim(twist_bed, header = FALSE)[, 1:3]
colnames(twist_regions) <- c("chr", "start", "end")
twist_regions <- twist_regions[twist_regions$chr == chr, ]
stopifnot(nrow(twist_regions) > 0)
twist_gr <- reduce(GRanges(twist_regions$chr,
                           IRanges(twist_regions$start - 200, twist_regions$end + 200)))

# --- CpGs lying wholly inside a padded capture region ---
cpg_in_twist <- subsetByOverlaps(cpgr, twist_gr, type = "within")
cpg_pos      <- start(cpg_in_twist)
cat("CpGs on", chr, ":", length(cpgr), "\n")
cat("CpGs in padded capture regions:", length(cpg_pos), "\n")
cat("  of which adjacent to another CpG (dropped by v1):",
    sum(c(diff(cpg_pos) == 2, FALSE) | c(FALSE, diff(cpg_pos) == 2)), "\n")
stopifnot(length(cpg_pos) > 0, !anyDuplicated(cpg_pos))

# Both strands of each CpG: C on '+' at pos, C on '-' at pos + 1. read.bismark
# collapses them onto the '+' position when strandCollapse = TRUE.
loci <- sort(c(
  GRanges(chr, IRanges(cpg_pos,     width = 1), strand = "+"),
  GRanges(chr, IRanges(cpg_pos + 1, width = 1), strand = "-")
), ignore.strand = TRUE)

# --- Run bsseq for this chromosome ---
cg_files <- list.files(cg_dir, full.names = TRUE, pattern = "\\.CG_report\\.txt$")
cat("CG report files:", length(cg_files), "\n")
stopifnot(length(cg_files) > 0)

bismarkBSseq <- read.bismark(
  files          = cg_files,
  strandCollapse = TRUE,
  loci           = loci,
  verbose        = TRUE,
  BACKEND        = "HDF5Array",
  dir            = tmp_dir,
  replace        = TRUE,
  nThread        = n_thread
)

sampleNames(bismarkBSseq) <- sub(
  "_chr[0-9XYM]+\\.CG_report\\.txt$", "",
  basename(sampleNames(bismarkBSseq))
)
stopifnot(!anyDuplicated(sampleNames(bismarkBSseq)))
cat("BSseq object:", nrow(bismarkBSseq), "loci x", ncol(bismarkBSseq), "samples\n")
stopifnot(nrow(bismarkBSseq) == length(cpg_pos), ncol(bismarkBSseq) == length(cg_files))

saveHDF5SummarizedExperiment(
  x       = bismarkBSseq,
  dir     = out_dir,
  replace = TRUE
)

unlink(tmp_dir, recursive = TRUE)
cat("Saved BSseq object to:", out_dir, "\n")
