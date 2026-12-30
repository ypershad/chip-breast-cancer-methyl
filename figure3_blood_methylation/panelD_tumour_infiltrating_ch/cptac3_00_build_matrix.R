#!/usr/bin/env Rscript
# Build one probe x tumour matrix from the CPTAC-3 EPIC beta files (cptac3/betas/, cptac3/manifest.tsv), restricted to probes on the 450K manifest
# with < 20% missing, so the raw files are not needed again. Output: cptac3/betas_450k_shared.rds (columns in the order of cptac3/fractions.tsv).
suppressPackageStartupMessages({library(data.table); library(parallel)})
man <- fread("cptac3/manifest.tsv"); man[, f := file.path("cptac3/betas", paste0(case, ".txt"))]; stopifnot(all(file.exists(man$f)), all(file.size(man$f) > 1e6))
hm <- fread(cmd = sprintf("gzcat '%s'", path.expand("~/Downloads/HM450.hg38.manifest.tsv.gz")), select = "Probe_ID"); p0 <- fread(man$f[1], header = FALSE)$V1; keep <- p0 %in% hm$Probe_ID
B <- do.call(cbind, mclapply(man$f, function(f) { d <- fread(f, header = FALSE); if (!identical(d$V1, p0)) d <- d[match(p0, V1)]; d$V2[keep] }, mc.cores = 8)); dimnames(B) <- list(p0[keep], man$case); B <- B[rowMeans(is.na(B)) < 0.2, ]
fr <- fread("cptac3/fractions.tsv"); stopifnot(identical(colnames(B), fr$case)); saveRDS(B, "cptac3/betas_450k_shared.rds", compress = FALSE)
cat("matrix:", nrow(B), "probes x", ncol(B), "tumours | written", round(file.size("cptac3/betas_450k_shared.rds") / 1e9, 2), "GB\n")
B2 <- readRDS("cptac3/betas_450k_shared.rds"); cat("read back identical:", identical(B, B2), "| share missing:", round(mean(is.na(B2)), 4), "| column order matches fractions.tsv:", identical(colnames(B2), fr$case), "\n")
