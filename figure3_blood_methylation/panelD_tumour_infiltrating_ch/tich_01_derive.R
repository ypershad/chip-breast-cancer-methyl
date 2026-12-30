#!/usr/bin/env Rscript
# Derive cell-type-specific TI-CH methylation effects genome-wide in tumours (one cohort per run).
# usage: Rscript scripts/tich_01_derive.R tcga | cptac3
# Per probe (CellDMC form, ordinary least squares on beta values):
#   beta ~ Epi + Fib + Lym + Mye                              cell-type means (no intercept; fractions renormalised to sum to 1)
#        + TI-CH x (Epi, Fib, Lym, Mye)                       TI-CH effect within each cell type          <- TI-CH x Mye and TI-CH x Lym are kept
#        + blood-only CH x (Epi, Fib, Lym, Mye)               so the reference is tumours from people without CH, and CH itself is separated from infiltration
#        + cancer type + cancer type x Epi + age + sex
# Probes: those present in both cohorts (cptac3/betas_450k_shared.rds rows). Missing values set to the probe median.
# Output: tich_signature/effects_<cohort>.tsv.gz  (probe, b/t for ti:Mye, ti:Lym, ti:Epi, bl:Mye, bl:Lym)
suppressPackageStartupMessages(library(data.table)); co <- commandArgs(TRUE)[1]; dir <- c(tcga = "pancan", cptac3 = "cptac3")[[co]]
B <- readRDS(file.path(dir, c(tcga = "betas_450k.rds", cptac3 = "betas_450k_shared.rds")[[co]])); fr <- fread(file.path(dir, "fractions.tsv")); stopifnot(identical(colnames(B), fr$case))
common <- if (co == "tcga") intersect(rownames(B), rownames(readRDS("cptac3/betas_450k_shared.rds"))) else intersect(rownames(B), fread("tich_signature/probes_common.txt", header = FALSE)$V1)
if (co == "tcga") writeLines(common, "tich_signature/probes_common.txt"); B <- B[common, ]; invisible(gc())
fr[, age := as.numeric(age)][is.na(age), age := median(fr$age, na.rm = TRUE)][, male := as.integer(tolower(gender) == "male")][, ct := factor(cancer_type)]
Fm <- as.matrix(fr[, .(Epi, Fib, Lym = B + NK + CD4T + CD8T, Mye = Mono + Neutro + Eosino)]); Fm <- pmax(Fm, 0); Fm <- Fm / rowSums(Fm); ti <- as.integer(fr$group == "chip_tum"); bl <- as.integer(fr$group == "no_chip_tum")
I1 <- ti * Fm; colnames(I1) <- paste0("ti:", colnames(Fm)); I2 <- bl * Fm; colnames(I2) <- paste0("bl:", colnames(Fm)); cov <- model.matrix(~ ct + ct:Fm[, "Epi"] + age + male, fr)[, -1]
X <- cbind(Fm, I1, I2, cov); q <- qr(X); X <- X[, q$pivot[seq_len(q$rank)]]; XtXi <- solve(crossprod(X)); H <- XtXi %*% t(X); keep <- c("ti:Mye", "ti:Lym", "ti:Epi", "bl:Mye", "bl:Lym"); stopifnot(all(keep %in% colnames(X)))
cat(co, ":", nrow(B), "probes x", ncol(B), "tumours | TI-CH", sum(ti), "| blood-only CH", sum(bl), "| model terms", ncol(X), "\n"); df <- nrow(X) - ncol(X); d <- diag(XtXi)[keep]
res <- rbindlist(lapply(split(seq_len(nrow(B)), ceiling(seq_len(nrow(B)) / 20000)), function(i) { Y <- B[i, , drop = FALSE]; na <- which(is.na(Y), arr.ind = TRUE); if (nrow(na)) { md <- apply(Y, 1, median, na.rm = TRUE); Y[na] <- md[na[, 1]] }
  Bh <- H %*% t(Y); s2 <- colSums((t(Y) - X %*% Bh)^2) / df; b <- t(Bh[keep, , drop = FALSE]); t <- b / sqrt(outer(s2, d)); o <- data.table(probe = rownames(Y), sd = sqrt(s2)); for (k in keep) { o[[paste0("b_", k)]] <- signif(b[, k], 4); o[[paste0("t_", k)]] <- round(t[, k], 3) }; o }))
fwrite(res, sprintf("tich_signature/effects_%s.tsv.gz", co), sep = "\t"); for (k in keep) cat(sprintf("  %-7s lambda %.2f | P<1e-5: %d (expected %.1f) | min P %.1e\n", k, median(res[[paste0("t_", k)]]^2) / qchisq(.5, 1), sum(2 * pt(-abs(res[[paste0("t_", k)]]), df) < 1e-5), nrow(res) * 1e-5, min(2 * pt(-abs(res[[paste0("t_", k)]]), df))))
