#!/usr/bin/env Rscript
# CPTAC-3 replication of the TCGA tumour deconvolution analysis (pancan_01, 04, 05 with the corrected model of pancan_07).
# Tumours: cptac3/manifest.tsv (CH carriers + matched non-carriers; EPIC arrays, restricted to probes on the 450K manifest so signatures match TCGA).
# Steps: (1) HEpiDISH fractions; (2) TCA without any CH term (cancer type on every cell type; age, sex on the bulk), per-tumour myeloid / lymphoid profiles;
#   (3) positive control: blood DNMT3A-VAF hypomethylated CpGs (and TET2-VAF hypermethylated) in bulk and reconstructed profiles, by CH group
#       (lm with every cancer type as covariate, as pancan_04); (4) BioVU metastasis signatures (P < 1e-3, weighted) vs TI-CH among carriers:
#       conditional logistic regression stratified by cancer type, score residualised on cancer type (within-type SD), adjusted for myeloid and
#       lymphoid fraction, age and sex.
# Output: cptac3/fractions.tsv, results_positive_control.tsv, results_metastasis_signature_tich.tsv
suppressPackageStartupMessages({library(data.table); library(EpiDISH); library(TCA); library(survival); library(parallel)}); EW <- path.expand("~/Downloads/bc_bsseq/ewas"); set.seed(20261226); NC <- 10
man <- fread("cptac3/manifest.tsv"); man[, f := file.path("cptac3/betas", paste0(case, ".txt"))]; man <- man[file.exists(f) & file.size(f) > 1e6]; cat("tumours with a file:", nrow(man), "\n")
hm <- fread(cmd = sprintf("gzcat '%s'", path.expand("~/Downloads/HM450.hg38.manifest.tsv.gz")), select = c("CpG_chrm", "CpG_beg", "Probe_ID")); hm[, pos := CpG_beg + 1L]
p0 <- fread(man$f[1], header = FALSE)$V1; keep <- p0 %in% hm$Probe_ID
B <- do.call(cbind, mclapply(man$f, function(f) { d <- fread(f, header = FALSE); if (!identical(d$V1, p0)) d <- d[match(p0, V1)]; d$V2[keep] }, mc.cores = 8)); dimnames(B) <- list(p0[keep], man$case); B <- B[rowMeans(is.na(B)) < 0.2, ]
cat("probes shared with 450K and <20% missing:", nrow(B), "\n"); imp <- function(M) { for (i in which(rowSums(is.na(M)) > 0)) M[i, is.na(M[i, ])] <- median(M[i, ], na.rm = TRUE); M }
data(centEpiFibIC.m); data(centBloodSub.m); X0 <- imp(B[intersect(rownames(B), union(rownames(centEpiFibIC.m), rownames(centBloodSub.m))), ])
Fh <- hepidish(beta.m = X0, ref1.m = centEpiFibIC.m, ref2.m = centBloodSub.m, h.CT.idx = 3, method = "RPC"); fr <- cbind(man[, !"f"], as.data.table(round(Fh, 4))); fr[, Lym := B + NK + CD4T + CD8T][, Mye := Mono + Neutro + Eosino]
fwrite(fr, "cptac3/fractions.tsv", sep = "\t"); cat("median fractions by group:\n"); print(fr[, .(n = .N, Epi = median(Epi), Fib = median(Fib), lymphoid = median(Lym), myeloid = median(Mye)), by = group])
fr[, age := as.numeric(age)][is.na(age), age := median(fr$age, na.rm = TRUE)][, ti := group == "chip_tum"][, ch := group != "no_chip"][, ct := factor(cancer_type)]
# ---- probe sets ----
sig <- fread(file.path(EW, "results/mrs/dnmt3a_vaf_cpg_effects.tsv")); sig <- sig[probe %in% rownames(B)]; d3 <- sig[hypo_d3 == TRUE & fdr_dnmt3a < 0.05, probe]; t2 <- sig[hyper_t2 == TRUE, probe]; bgA <- sample(sig[background == TRUE & !probe %in% c(d3, t2), probe], 6000)
hmB <- hm[Probe_ID %in% rownames(B)]; SIG <- list(); pool <- NULL
for (s in c("all", "dnmt3a", "tet2")) { ew <- fread(file.path(EW, "results_12182026", s, "genome.dml_all.tsv.gz"), select = c("chr", "pos", "stat", "pval")); m <- merge(hmB, ew, by.x = c("CpG_chrm", "pos"), by.y = c("chr", "pos"))
  SIG[[s]] <- m[pval < 1e-3, .(probe = Probe_ID, stat)]; b <- m[pval > 0.5, Probe_ID]; pool <- if (is.null(pool)) b else intersect(pool, b); cat(sprintf("%s metastasis signature: %d CpGs on array\n", s, nrow(SIG[[s]]))) }
bgB <- sample(setdiff(pool, unlist(lapply(SIG, `[[`, "probe"))), 4000); X <- imp(B[unique(c(d3, t2, bgA, unlist(lapply(SIG, `[[`, "probe")), bgB)), ]); rm(B); invisible(gc()); X <- X[apply(X, 1, sd) > 0.005, ]
d3 <- intersect(d3, rownames(X)); t2 <- intersect(t2, rownames(X)); bgA <- intersect(bgA, rownames(X)); for (s in names(SIG)) SIG[[s]] <- SIG[[s]][probe %in% rownames(X)]
W <- as.matrix(fr[, .(Epi, Fib, Lym, Mye)]); W <- pmax(W, 0); W <- W / rowSums(W); rownames(W) <- fr$case; CT <- model.matrix(~ ct, fr)[, -1, drop = FALSE]; CT <- CT[, colSums(CT) >= 10, drop = FALSE]; rownames(CT) <- fr$case
C2 <- cbind(age = scale(fr$age)[, 1], male = as.integer(tolower(fr$gender) == "male")); rownames(C2) <- fr$case
t0 <- Sys.time(); mA <- tca(X = X, W = W, C1 = CT, C2 = C2, parallel = TRUE, num_cores = NC, verbose = FALSE, log_file = "cptac3/TCA.log"); Z <- tensor(X, mA, parallel = TRUE, num_cores = NC, verbose = FALSE, log_file = "cptac3/TCA.log"); names(Z) <- colnames(W)
cat(sprintf("TCA on %d probes x %d tumours: %.1f min\n", nrow(X), ncol(X), as.numeric(difftime(Sys.time(), t0, units = "mins")))); P <- list(Myeloid = Z$Mye, Lymphoid = Z$Lym, Bulk = X)
mk <- function(gene) { g <- fr[[gene]] == gene; data.table(g_ti = as.integer(g & fr$ti), g_bl = as.integer(g & fr$ch & !fr$ti), o_ti = as.integer(!g & fr$ti), o_bl = as.integer(!g & fr$ch & !fr$ti)) }
# ---- positive control ----
out <- list(); for (s in c("dnmt3a", "tet2")) { set <- if (s == "dnmt3a") d3 else t2; G <- mk(s); for (k in names(P)) { v <- 100 * (colMeans(P[[k]][set, ]) - colMeans(P[[k]][bgA, ])); d <- cbind(fr, G, v = v); d[, big := clone_size == "large_clone"]
  co <- coef(summary(lm(v ~ g_ti + g_bl + o_ti + o_bl + ct + age + gender + Mye + Lym, d))); c2 <- coef(summary(lm(v ~ I(g_ti * big) + I(g_ti * !big) + g_bl + o_ti + o_bl + ct + age + gender + Mye + Lym, d)))[2, ]
  out[[length(out) + 1]] <- data.table(signature = if (s == "dnmt3a") "DNMT3A-VAF hypomethylated" else "TET2-VAF hypermethylated", profile = k, term = c("gene TI-CH", "gene blood-only CH", "gene TI-CH, large clone"), n = c(sum(G$g_ti), sum(G$g_bl), sum(G$g_ti & d$big)),
    est_pct = round(c(co[c("g_ti", "g_bl"), 1], c2[1]), 3), se_pct = round(c(co[c("g_ti", "g_bl"), 2], c2[2]), 3), p = signif(c(co[c("g_ti", "g_bl"), 4], c2[4]), 2)) } }
PC <- rbindlist(out); fwrite(PC, "cptac3/results_positive_control.tsv", sep = "\t"); options(width = 200); cat("\npositive control (difference from no CH, percentage points):\n"); print(PC)
# ---- metastasis signatures vs TI-CH (corrected model) ----
car <- fr$ch; out <- list(); cons <- list(list("all", "any TI-CH vs any blood-only CH", car), list("dnmt3a", "any TI-CH vs any blood-only CH", car), list("tet2", "any TI-CH vs any blood-only CH", car), list("dnmt3a", "DNMT3A TI-CH vs DNMT3A blood-only CH", car & fr$dnmt3a == "dnmt3a"), list("tet2", "TET2 TI-CH vs TET2 blood-only CH", car & fr$tet2 == "tet2"))
for (cc in cons) { w <- SIG[[cc[[1]]]]$stat; pr <- SIG[[cc[[1]]]]$probe; for (k in names(P)) { d <- fr[cc[[3]]]; d$score <- (colSums((P[[k]][pr, ] - rowMeans(P[[k]][pr, ])) * w) / sum(abs(w)))[cc[[3]]]; d[, sw := as.numeric(scale(resid(lm(score ~ cancer_type))))][, tiI := as.integer(ti)]
  b <- tryCatch(summary(clogit(tiI ~ sw + Mye + Lym + age + gender + strata(cancer_type), d))$coefficients["sw", ], error = function(e) rep(NA_real_, 5))
  out[[length(out) + 1]] <- data.table(signature = cc[[1]], contrast = cc[[2]], profile = k, n_cpgs = length(pr), ti_ch = sum(d$ti), blood_only = sum(!d$ti), or_per_within_type_sd = round(exp(b[1]), 2), lo = round(exp(b[1] - 1.96 * b[3]), 2), hi = round(exp(b[1] + 1.96 * b[3]), 2), p = signif(b[5], 2), r2_cancer_type = round(summary(lm(score ~ cancer_type, d))$r.squared, 3)) } }
O <- rbindlist(out); fwrite(O, "cptac3/results_metastasis_signature_tich.tsv", sep = "\t"); cat("\nmetastasis signatures vs TI-CH (stratified by cancer type):\n"); print(O)
