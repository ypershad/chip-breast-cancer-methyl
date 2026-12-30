#!/usr/bin/env Rscript
# DSS multi-factor EWAS for one chromosome of an HDF5-backed BSseq object.
# Model per CpG: arcsine-transformed methylation ~ outcome + covariates (DSS DMLfit.multiFactor),
# Wald test on the outcome coefficient, then DMR calling (DSS callDMR).
suppressPackageStartupMessages({library(optparse); library(bsseq); library(HDF5Array); library(DSS); library(data.table); library(parallel)})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--bsseq", help = "saveHDF5SummarizedExperiment directory, or a .tar containing one"),
  make_option("--pheno", help = "CSV/TSV with one row per sample"),
  make_option("--sample_col", default = "sample_id"),
  make_option("--outcome", default = "metastasis", help = "0/1 column; 1 = metastasis"),
  make_option("--covars", default = "", help = "comma-separated covariate columns"),
  make_option("--factor_covars", default = "", help = "covariates to force to factor (e.g. batch)"),
  make_option("--exclude", default = "", help = "optional file of sample IDs to drop (failed QC), one per line"),
  make_option("--keep_col", default = "", help = "optional TRUE/FALSE (or 1/0) pheno column; only rows where it is TRUE are analysed"),
  make_option("--min_cov", type = "integer", default = 5L),
  make_option("--min_frac", type = "double", default = 0.75, help = "locus kept if >= this fraction of samples have >= min_cov reads"),
  make_option("--targets", default = "", help = "optional BED (0-based, half-open; may be .gz) of assay target regions; only CpGs inside them are tested"),
  make_option("--max_mean_cov", type = "double", default = Inf, help = "drop loci whose mean coverage across analysed samples exceeds this (pile-ups)"),
  make_option("--from", type = "integer", default = 1L, help = "first locus index to analyse (for running a chromosome in slices)"),
  make_option("--to", type = "integer", default = 2147483647L, help = "last locus index to analyse"),
  make_option("--skip_dmr", action = "store_true", default = FALSE, help = "write per-CpG results only"),
  make_option("--chunk", type = "integer", default = 20000L, help = "loci per chunk (bounds memory)"),
  make_option("--cores", type = "integer", default = 1L),
  make_option("--dmr_p", type = "double", default = 1e-3, help = "per-CpG p threshold for callDMR"),
  make_option("--out", help = "output prefix, e.g. results/chr21"))))
sp <- function(x) if (nzchar(x)) strsplit(x, ",")[[1]] else character(0)

# ---- load BSseq ----
d <- opt$bsseq
if (grepl("\\.tar(\\.gz)?$", d)) { ex <- tempfile("bs_"); dir.create(ex); untar(d, exdir = ex); d <- dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1]) }
bs <- loadHDF5SummarizedExperiment(d)
stopifnot(is(bs, "BSseq"), length(unique(as.character(seqnames(bs)))) == 1)
chr <- as.character(seqnames(bs))[1]

# ---- phenotype ----
ph <- as.data.frame(fread(opt$pheno))
covs <- sp(opt$covars); need <- c(opt$sample_col, opt$outcome, covs)
if (length(miss <- setdiff(need, names(ph)))) stop("pheno is missing columns: ", paste(miss, collapse = ", "))
if (anyDuplicated(ph[[opt$sample_col]])) stop("duplicated sample IDs in pheno")
if (nzchar(opt$keep_col)) ph <- ph[as.logical(ph[[opt$keep_col]]) %in% TRUE, , drop = FALSE]
ph <- ph[complete.cases(ph[, need]), need, drop = FALSE]
if (nzchar(opt$exclude)) ph <- ph[!ph[[opt$sample_col]] %in% readLines(opt$exclude), , drop = FALSE]
ph <- ph[ph[[opt$sample_col]] %in% colnames(bs), , drop = FALSE]
if (!all(ph[[opt$outcome]] %in% 0:1)) stop("outcome must be coded 0/1")
for (v in covs) if (v %in% sp(opt$factor_covars) || is.character(ph[[v]])) ph[[v]] <- factor(ph[[v]])
bs <- bs[, match(ph[[opt$sample_col]], colnames(bs))]
form <- as.formula(paste("~", paste(c(opt$outcome, covs), collapse = " + ")))
X <- model.matrix(form, ph); coef_i <- match(opt$outcome, colnames(X))
stopifnot(nrow(X) == ncol(bs), !is.na(coef_i), qr(X)$rank == ncol(X))
case <- ph[[opt$outcome]] == 1
message(sprintf("%s: %d loci, %d samples (%d cases / %d controls); model %s", chr, nrow(bs), ncol(bs), sum(case), sum(!case), deparse(form)))

# ---- restrict to assay targets (applied before any model is fitted) ----
ont <- rep(TRUE, nrow(bs))
if (nzchar(opt$targets)) { bed <- fread(opt$targets, header = FALSE, select = 1:3); bed <- bed[V1 == chr]
  ont <- overlapsAny(GRanges(chr, IRanges(start(bs), width = 1)), GRanges(chr, IRanges(bed$V2 + 1, bed$V3))); message(sprintf("%s: %d of %d loci inside target regions", chr, sum(ont), length(ont))) }

# ---- fit in chunks (per-CpG fits are independent, so chunking does not change results) ----
lo <- max(1L, opt$from); hi <- min(nrow(bs), opt$to); starts <- seq(lo, hi, by = opt$chunk)
fit_chunk <- function(s) {
  i <- s:min(s + opt$chunk - 1, hi)
  M <- as.matrix(getCoverage(bs[i, ], type = "M")); Cv <- as.matrix(getCoverage(bs[i, ], type = "Cov"))
  keep <- rowSums(Cv >= opt$min_cov) >= opt$min_frac * ncol(Cv) & rowMeans(Cv) <= opt$max_mean_cov & ont[i]
  if (!any(keep)) return(NULL)
  M <- M[keep, , drop = FALSE]; Cv <- Cv[keep, , drop = FALSE]; pos <- start(bs)[i][keep]
  b <- BSseq(chr = rep(chr, length(pos)), pos = pos, M = M, Cov = Cv, sampleNames = colnames(bs))
  invisible(capture.output(fit <- DMLfit.multiFactor(b, design = ph, formula = form)))
  t <- as.data.frame(DMLtest.multiFactor(fit, coef = coef_i))
  mu <- function(j) rowSums(M[, j, drop = FALSE]) / rowSums(Cv[, j, drop = FALSE])
  data.table(chr = t$chr, pos = t$pos, stat = t$stat, pval = t$pvals, coef_arcsine = fit$fit$beta[, coef_i], phi = fit$fit$phi,
             n_obs = rowSums(Cv > 0), meth_case = mu(case), meth_ctrl = mu(!case))
}
t0 <- Sys.time()
res <- rbindlist(mclapply(starts, fit_chunk, mc.cores = opt$cores, mc.preschedule = FALSE))
if (!is.data.table(res)) stop("a chunk failed")
if (!nrow(res)) res <- data.table(chr = character(), pos = integer(), stat = numeric(), pval = numeric(), coef_arcsine = numeric(), phi = numeric(), n_obs = integer(), meth_case = numeric(), meth_ctrl = numeric())
res[, delta := meth_case - meth_ctrl]
message(sprintf("fitted %d loci in %.1f min; %d fits failed (NA)", nrow(res), as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(is.na(res$pval))))
dir.create(dirname(opt$out), recursive = TRUE, showWarnings = FALSE)
fwrite(res, paste0(opt$out, ".dml.tsv.gz"), sep = "\t")

if (opt$skip_dmr) quit(save = "no")
# ---- DMRs (regions never span chromosomes, so per-chromosome calling is complete) ----
ok <- res[!is.na(pval)]
dml <- data.frame(chr = ok$chr, pos = ok$pos, stat = ok$stat, pvals = ok$pval, fdrs = p.adjust(ok$pval, "BH"))
class(dml) <- c("DMLtest.multiFactor", "data.frame")
dmr <- callDMR(dml, p.threshold = opt$dmr_p)
fwrite(if (is.null(dmr)) data.table() else as.data.table(dmr), paste0(opt$out, ".dmr.tsv"), sep = "\t")
message(sprintf("%s: %d DMRs at per-CpG p < %g", chr, if (is.null(dmr)) 0L else nrow(dmr), opt$dmr_p))
