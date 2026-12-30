#!/usr/bin/env Rscript
# DMR superset (all carriers + DNMT3A + TET2) and the adjusted case-control difference for each region in each set.
# Resumable: one output per chromosome; stops after ~BUDGET seconds. Run from the ewas/ folder; rerun until it prints ALL_DONE.
suppressPackageStartupMessages({library(bsseq); library(HDF5Array); library(data.table); library(GenomicRanges)})
budget <- as.numeric(commandArgs(TRUE)[1]); if (is.na(budget)) budget <- 120; t0 <- Sys.time()
sets <- c("all", "dnmt3a", "tet2")
d <- rbindlist(lapply(sets, function(s) { x <- fread(file.path("results", s, "genome.dmr_all.tsv")); if (nrow(x)) x[, set := s]; x }), fill = TRUE)
gr <- GRanges(d$chr, IRanges(d$start, d$end)); red <- reduce(gr, min.gapwidth = 100); ov <- findOverlaps(gr, red)
sup <- data.table(chr = as.character(seqnames(red)), start = start(red), end = end(red))
sup[, called_in := sapply(seq_along(red), function(i) paste(unique(d$set[queryHits(ov)[subjectHits(ov) == i]]), collapse = ","))]
sup[, region := sprintf("%s:%d-%d", chr, start, end)]; fwrite(sup, "results/dmr_superset/dmr_superset.tsv", sep = "\t")
ph <- fread("pheno_analysis.tsv"); cov <- c("age_at_draw", "stage", "receptor", "Bcell", "CD4T", "CD8T", "Eosinophil", "Mono", "NK", "top_vaf")
for (ch in unique(sup$chr)) { of <- file.path("results/dmr_superset/by_chr", paste0(ch, ".tsv")); if (file.exists(of)) next
  if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) quit(save = "no")
  ex <- file.path(Sys.getenv("HOME"), "ex2"); unlink(ex, recursive = TRUE); dir.create(ex); untar(file.path("..", "12182026_with_controls", paste0(ch, "_bsseq.tar")), exdir = ex)
  bs <- loadHDF5SummarizedExperiment(dirname(list.files(ex, "se.rds", recursive = TRUE, full.names = TRUE)[1])); pos <- start(bs); out <- list()
  for (j in which(sup$chr == ch)) { i <- which(pos >= sup$start[j] & pos <= sup$end[j])
    M <- colSums(as.matrix(getCoverage(bs[i, ], type = "M"))); C <- colSums(as.matrix(getCoverage(bs[i, ], type = "Cov"))); b <- 100 * M / C; b[C < 5] <- NA
    for (s in sets) { p <- ph[as.logical(get(paste0("disc_", s)))]; p[, meth := b[match(meth_sample_id, colnames(bs))]]; p <- p[!is.na(meth)]
      f <- lm(as.formula(paste("meth ~ met_event +", paste(cov, collapse = " + "))), data = p); co <- summary(f)$coefficients["met_event", ]; ci <- confint(f)["met_event", ]
      out[[length(out) + 1]] <- data.table(region = sup$region[j], called_in = sup$called_in[j], n_cpg = length(i), set = s, n = nrow(p), cases = sum(p$met_event), mean_meth_ctrl = mean(p[met_event == 0]$meth),
        diff_pct = co[1], ci_lo = ci[1], ci_hi = ci[2], p = co[4]) } }
  fwrite(rbindlist(out), of, sep = "\t") }
res <- rbindlist(lapply(list.files("results/dmr_superset/by_chr", full.names = TRUE), fread)); fwrite(res, "results/dmr_superset/dmr_superset_effects.tsv", sep = "\t")
cat("ALL_DONE regions:", nrow(sup), "\n"); print(sup[, .(region, width = end - start + 1, called_in)])
