#!/usr/bin/env Rscript
# Epigenetic clocks from sequencing counts at the array clock CpGs. Run from ewas/ after clock_probe_counts_chr.R for all chromosomes.
# Clock definitions and reference medians: biolearn 0.9.1 data files; probe positions: Zhou lab HM450 hg38 manifest.
# Only CpGs inside the Twist target regions are used.
# Optional environment variables: BC_CLOCK_DIR (per-chromosome count files), BC_PHENO (phenotype file), BC_CLOCK_OUT (output folder).
# Missing values: a CpG with < 10 reads in a woman takes the cohort mean for that CpG; a CpG absent from the panel takes the array reference median.
suppressPackageStartupMessages(library(data.table))
rd <- "results/clocks/reference"; CD <- Sys.getenv("BC_CLOCK_DIR", file.path(Sys.getenv("HOME"), "work/clock")); PH <- Sys.getenv("BC_PHENO", "pheno_analysis.tsv"); OD <- Sys.getenv("BC_CLOCK_OUT", "results/clocks")
L <- lapply(list.files(CD, "^chr.*\\.rds$", full.names = TRUE), readRDS); stopifnot(length(L) == 23)
M <- do.call(rbind, lapply(L, `[[`, "M")); C <- do.call(rbind, lapply(L, `[[`, "C"))
ph <- fread(PH); j <- match(ph$meth_sample_id, colnames(M)); M <- M[, j]; C <- C[, j]
B <- M / C; B[C < 10] <- NA; frac_ok <- rowMeans(!is.na(B)); B <- B[frac_ok >= 0.8, ]
# keep only clock CpGs inside the assay target regions; the others are treated as absent from the panel (array reference median)
tb <- "reference/twist_methylome_targets_hg38_annotated.bed.gz"
if (file.exists(tb)) { suppressPackageStartupMessages(library(GenomicRanges)); bed <- fread(tb, header = FALSE, select = 1:3); pp <- fread(file.path(rd, "clock_probes_hg38.tsv"))[match(rownames(B), probe)]
  on <- overlapsAny(GRanges(pp$chr, IRanges(pp$pos, pp$pos)), GRanges(bed$V1, IRanges(bed$V2 + 1, bed$V3))); cat("clock CpGs measured:", nrow(B), " on target:", sum(on), "\n"); B <- B[on, ] }
for (i in which(rowSums(is.na(B)) > 0)) B[i, is.na(B[i, ])] <- mean(B[i, ], na.rm = TRUE)
ref <- fread(file.path(rd, "clock_probes_hg38.tsv")); refmed <- setNames(ref$reference_median, ref$probe)
get <- function(probes) { X <- matrix(NA_real_, length(probes), ncol(B), dimnames = list(probes, colnames(B))); h <- probes %in% rownames(B); X[h, ] <- B[probes[h], ]
  X[!h, ] <- refmed[probes[!h]]; list(X = X, have = h) }
anti <- function(x) ifelse(x < 0, 21 * exp(x) - 1, 21 * x + 20); cov_tab <- list()
linear <- function(file, name, add = 0, trans = identity, X = NULL) { co <- fread(file.path(rd, file)); ic <- co[tolower(CpGmarker) == "intercept"]$CoefficientTraining; co <- co[grepl("^c[gh]", CpGmarker)]
  g <- if (is.null(X)) get(co$CpGmarker) else list(X = X[co$CpGmarker, ], have = rep(TRUE, nrow(co)))
  cov_tab[[name]] <<- data.table(clock = name, cpgs = nrow(co), measured = sum(g$have), weight_measured = sum(abs(co$CoefficientTraining[g$have])) / sum(abs(co$CoefficientTraining)), still_na = sum(is.na(g$X[, 1])))
  trans(colSums(g$X * co$CoefficientTraining, na.rm = TRUE) + (if (length(ic)) ic else 0) + add) }
out <- data.table(meth_sample_id = ph$meth_sample_id)
out[, Horvath := linear("Horvath1.csv", "Horvath", 0.696, anti)]; out[, SkinBlood := linear("Horvath2.csv", "SkinBlood", -0.447119319, anti)]
out[, Hannum := linear("Hannum.csv", "Hannum")]; out[, PhenoAge := linear("PhenoAge.csv", "PhenoAge")]; out[, DNAmTL := linear("DNAmTL.csv", "DNAmTL")]
# GrimAge version 2 (needs chronological age; all participants female)
gcf <- fread(file.path(rd, "GrimAgeV2.csv")); cg <- unique(gcf[grepl("^cg", var)]$var); g <- get(cg); age <- ph$age_at_draw
cov_tab[["GrimAge2"]] <- data.table(clock = "GrimAge2", cpgs = length(cg), measured = sum(g$have), weight_measured = NA_real_, still_na = sum(is.na(g$X[, 1])))
comp <- sapply(setdiff(unique(gcf$Y.pred), c("COX", "transform")), function(k) { z <- gcf[Y.pred == k]; v <- z[grepl("^cg", var)]
  colSums(g$X[v$var, , drop = FALSE] * v$beta, na.rm = TRUE) + sum(z[var == "Intercept"]$beta) + sum(z[var == "Age"]$beta) * age + sum(z[var == "Female"]$beta) })
cx <- gcf[Y.pred == "COX"]; tr <- setNames(gcf[Y.pred == "transform"]$beta, gcf[Y.pred == "transform"]$var)
cox <- as.numeric(comp[, cx[!var %in% c("Age", "Female")]$var] %*% cx[!var %in% c("Age", "Female")]$beta) + cx[var == "Age"]$beta * age + cx[var == "Female"]$beta
out[, GrimAge2 := (cox - tr["m_cox"]) / tr["sd_cox"] * tr["sd_age"] + tr["m_age"]]
# DunedinPACE: quantile-normalise each woman's 20,000 reference CpGs to the published gold-standard means, then apply the weights
gold <- fread(file.path(rd, "DunedinPACE_Gold_Means.csv")); gg <- get(gold$CpGmarker); G <- gg$X; G[!gg$have, ] <- gold$mean[!gg$have]; tg <- sort(gold$mean)
Gn <- apply(G, 2, function(x) tg[rank(x, ties.method = "first")]); rownames(Gn) <- gold$CpGmarker
out[, DunedinPACE := linear("DunedinPACE.csv", "DunedinPACE", X = Gn)]
cov_tab[["DunedinPACE"]]$measured <- sum(fread(file.path(rd, "DunedinPACE.csv"))$CpGmarker %in% rownames(B)); cov_tab[["DunedinGold"]] <- data.table(clock = "DunedinPACE reference set", cpgs = nrow(gold), measured = sum(gg$have), weight_measured = NA_real_, still_na = 0L)
dir.create(OD, showWarnings = FALSE, recursive = TRUE); fwrite(out, file.path(OD, "clock_values.tsv"), sep = "\t"); ct <- rbindlist(cov_tab); fwrite(ct, file.path(OD, "clock_cpg_coverage.tsv"), sep = "\t")
cat("women:", nrow(out), " clock CpGs measured (>=10 reads in >=80% of women):", nrow(B), "\n"); print(ct)
d <- merge(ph, out, by = "meth_sample_id"); ex <- d[age_at_draw_source == "exact draw date"]
cat("\nAgreement with chronological age (", nrow(ex), "women with exact draw date):\n")
print(rbindlist(lapply(c("Horvath", "SkinBlood", "Hannum", "PhenoAge", "GrimAge2", "DNAmTL", "DunedinPACE"), function(k) data.table(clock = k, r = round(cor(ex[[k]], ex$age_at_draw), 3), median_value = round(median(ex[[k]]), 2),
  median_abs_error = if (k %in% c("DNAmTL", "DunedinPACE")) NA else round(median(abs(ex[[k]] - ex$age_at_draw)), 1), mean_diff = if (k %in% c("DNAmTL", "DunedinPACE")) NA else round(mean(ex[[k]] - ex$age_at_draw), 1), slope = round(coef(lm(ex[[k]] ~ ex$age_at_draw))[2], 2)))))
cat("median chronological age:", round(median(ex$age_at_draw), 1), "\n")
