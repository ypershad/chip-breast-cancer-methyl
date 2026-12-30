#!/usr/bin/env Rscript
# Gene-specific TI-CH effects within tumour cell types (TCA) at the CpGs reported by Kirmani et al. (DNMT3A or TET2 blood EWAS, P < 1e-7).  Same model as tich_07b.  usage: Rscript scripts/tich_10a_kirmani_tumour_tca.R tcga | cptac3
# TCA model: cell types Epi, Fib, Lym (B+NK+CD4T+CD8T), Mye (Mono+Neutro+Eosino), fractions from HEpiDISH.
#   cell-type-specific covariates (C1): DNMT3A TI-CH, TET2 TI-CH, other-gene TI-CH, DNMT3A blood-only CH, TET2 blood-only CH, other blood-only CH,
#     cancer type (types with >= 10 tumours).  Reference = tumours from people without CH.   Global covariates (C2): age, sex.
#   The estimate kept is TCA's gamma for (cell type, CH term): the difference in that cell type's methylation with that CH state, with its P value.
# CpGs: tich_signature/kirmani/universe.tsv.   Output: tich_signature/kirmani/tumour_tca_<cohort>.tsv.gz
suppressPackageStartupMessages({library(data.table); library(TCA)}); co <- commandArgs(TRUE)[1]; dir <- c(tcga = "pancan", cptac3 = "cptac3")[[co]]; NC <- 10
B <- readRDS(file.path(dir, c(tcga = "betas_450k.rds", cptac3 = "betas_450k_shared.rds")[[co]])); fr <- fread(file.path(dir, "fractions.tsv")); stopifnot(identical(colnames(B), fr$case)); U <- fread("tich_signature/kirmani/universe.tsv"); X <- B[intersect(U$probe, rownames(B)), ]; rm(B); invisible(gc())
for (i in which(rowSums(is.na(X)) > 0)) X[i, is.na(X[i, ])] <- median(X[i, ], na.rm = TRUE); X <- X[apply(X, 1, sd) > 0.005, ]
fr[, age := as.numeric(age)][is.na(age), age := median(fr$age, na.rm = TRUE)][, ti := group == "chip_tum"][, bl := group == "no_chip_tum"][, ct := factor(cancer_type)][, Lym := B + NK + CD4T + CD8T][, Mye := Mono + Neutro + Eosino][, male := as.integer(tolower(gender) == "male")][, d3 := dnmt3a == "dnmt3a"][, t2 := tet2 == "tet2"]
W <- as.matrix(fr[, .(Epi, Fib, Lym, Mye)]); W <- pmax(W, 0); W <- W / rowSums(W); rownames(W) <- fr$case; CT <- model.matrix(~ ct, fr)[, -1, drop = FALSE]; CT <- CT[, colSums(CT) >= 10, drop = FALSE]
CH <- fr[, cbind(d3_ti = as.integer(ti & d3), t2_ti = as.integer(ti & t2), o_ti = as.integer(ti & !d3 & !t2), d3_bl = as.integer(bl & d3), t2_bl = as.integer(bl & t2), o_bl = as.integer(bl & !d3 & !t2))]; C1 <- cbind(CH, CT); rownames(C1) <- fr$case; C2 <- cbind(age = scale(fr$age)[, 1], male = fr$male); rownames(C2) <- fr$case
cat(co, ":", nrow(X), "CpGs x", ncol(X), "tumours | carriers per term:", paste(colnames(CH), colSums(CH), collapse = ", "), "\n")
m <- tca(X = X, W = W, C1 = C1, C2 = C2, parallel = TRUE, num_cores = NC, verbose = FALSE, log_file = sprintf("tich_signature/kirmani/TCA_%s.log", co)); g <- m$gammas_hat; pv <- m$gammas_hat_pvals; out <- data.table(probe = rownames(g))
for (cell in c("Mye", "Lym", "Epi")) for (tm in c("d3_ti", "t2_ti", "d3_bl", "t2_bl")) { k <- paste0(cell, ".", tm); stopifnot(k %in% colnames(g)); out[[paste0("b_", cell, "_", tm)]] <- signif(g[, k], 4); out[[paste0("z_", cell, "_", tm)]] <- round(sign(g[, k]) * qnorm(pmax(pv[, k], 1e-300) / 2, lower.tail = FALSE), 3) }
fwrite(out, sprintf("tich_signature/kirmani/tumour_tca_%s.tsv.gz", co), sep = "\t"); for (k in grep("^z_", names(out), value = TRUE)) cat(sprintf("  %-12s lambda %.2f | P<1e-4: %d (expected %.1f)\n", sub("z_", "", k), median(out[[k]]^2, na.rm = TRUE) / qchisq(.5, 1), sum(abs(out[[k]]) > qnorm(1 - 5e-5), na.rm = TRUE), nrow(out) * 1e-4))
