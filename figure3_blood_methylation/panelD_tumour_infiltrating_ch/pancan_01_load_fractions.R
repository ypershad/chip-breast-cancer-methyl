#!/usr/bin/env Rscript
# TCGA pan-cancer tumours (CH carriers + matched non-carriers; pancan/manifest.tsv): load 450K betas, estimate cell fractions.
# Fractions: hierarchical EpiDISH (HEpiDISH, robust partial correlations): epithelial / fibroblast / immune from centEpiFibIC.m,
#   then the immune part split into B, NK, CD4T, CD8T, monocytes, neutrophils, eosinophils from centBloodSub.m.
# Output: pancan/betas_450k.rds (probe x sample matrix), pancan/fractions.tsv (one row per tumour with manifest columns)
suppressPackageStartupMessages({library(data.table); library(EpiDISH); library(parallel)})
man <- fread("pancan/manifest.tsv"); man[, f := file.path("pancan/betas", paste0(sample, ".txt"))]; man <- man[file.exists(f) & file.size(f) > 1e6]
cat("tumours with a file:", nrow(man), "\n")
p0 <- fread(man$f[1], header = FALSE)$V1
B <- do.call(cbind, mclapply(man$f, function(f) { d <- fread(f, header = FALSE); if (!identical(d$V1, p0)) d <- d[match(p0, V1)]; d$V2 }, mc.cores = 8))
dimnames(B) <- list(p0, man$case); B <- B[rowMeans(is.na(B)) < 0.2 & grepl("^cg", p0), ]
cat("probes kept (cg, <20% missing):", nrow(B), "\n"); saveRDS(B, "pancan/betas_450k.rds", compress = FALSE)
data(centEpiFibIC.m); data(centBloodSub.m)
X <- B[intersect(rownames(B), union(rownames(centEpiFibIC.m), rownames(centBloodSub.m))), ]; for (i in which(rowSums(is.na(X)) > 0)) X[i, is.na(X[i, ])] <- median(X[i, ], na.rm = TRUE)
cat("reference probes available: epi/fib/immune", sum(rownames(centEpiFibIC.m) %in% rownames(X)), "of", nrow(centEpiFibIC.m), "| blood subtypes", sum(rownames(centBloodSub.m) %in% rownames(X)), "of", nrow(centBloodSub.m), "\n")
Fh <- hepidish(beta.m = X, ref1.m = centEpiFibIC.m, ref2.m = centBloodSub.m, h.CT.idx = 3, method = "RPC")
out <- cbind(man[, !"f"], as.data.table(round(Fh, 4))); out[, IC := B + NK + CD4T + CD8T + Mono + Neutro + Eosino]
fwrite(out, "pancan/fractions.tsv", sep = "\t")
cat("median fractions by group:\n"); print(out[, .(n = .N, Epi = median(Epi), Fib = median(Fib), IC = median(IC), lymphoid = median(B + NK + CD4T + CD8T), myeloid = median(Mono + Neutro + Eosino)), by = group])
