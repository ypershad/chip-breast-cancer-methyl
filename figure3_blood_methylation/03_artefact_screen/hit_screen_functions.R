# Shared by the hit-screen scripts: the same measures and flags as hit_screen_score.R, computed for many CpGs at once.
# M, C = methylated / total read matrices (CpGs x women of one analysis set); ref = each woman's reference depth
# (her median reads over the CpGs of results/hit_screen/counts, as in hit_screen_score.R).
suppressPackageStartupMessages({library(data.table); library(matrixStats)})
screen_ref <- function(ids) { L <- lapply(list.files("results/hit_screen/counts", "rds$", full.names = TRUE), readRDS); C <- do.call(rbind, lapply(L, `[[`, "C")); pmax(colMedians(C[, match(ids, colnames(C)), drop = FALSE]), 1) }
screen_matrix <- function(M, C, ref) {
  ok <- C >= 10; b <- 100 * M / C; b[!ok] <- NA; rl <- sweep(C, 2, ref, "/"); rl[!ok] <- NA; n10 <- rowSums(ok); med <- rowMedians(b, na.rm = TRUE); far <- abs(b - med) > 40; far[is.na(far)] <- FALSE; nf <- rowSums(far)
  rb <- rowRanks(b, ties.method = "average"); rr <- rowRanks(rl, ties.method = "average"); rb <- rb - rowMeans(rb, na.rm = TRUE); rr <- rr - rowMeans(rr, na.rm = TRUE); rho <- rowSums(rb * rr, na.rm = TRUE) / sqrt(rowSums(rb^2, na.rm = TRUE) * rowSums(rr^2, na.rm = TRUE))
  dr <- rep(NA_real_, nrow(C)); for (i in which(nf >= 2)) dr[i] <- median(rl[i, far[i, ]]) / median(rl[i, ok[i, ] & !far[i, ]])
  far_pct <- 100 * nf / pmax(n10, 1); low <- 100 * (1 - n10 / ncol(C))
  flag <- ifelse((!is.na(rho) & abs(rho) >= 0.3) | (nf >= 3 & !is.na(dr) & (dr < 0.6 | dr > 1.67)), "tracks read depth", ifelse(nf >= 3 & far_pct >= 2, "discrete clusters", ifelse(low >= 30, "low coverage", "no flag")))
  data.table(n_w10 = n10, lowcov_pct = round(low, 1), median_meth = round(med, 1), n_far = nf, far_pct = round(far_pct, 1), depth_ratio = round(dr, 2), rho_depth = round(rho, 3), flag = flag) }
