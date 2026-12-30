#!/usr/bin/env Rscript
# GSEA of the three pre-specified cytokine gene sets (IL-6, IL-1, IL-18 production) on promoter methylation differences, 12182026 results,
# for controls, all CHIP, DNMT3A and TET2. Run from ewas/.
# fgsea and msigdbr are not installed in this environment, so the same test is written out here:
#   gene score  = as gene_set_enrichment.R (mean DSS z in the promoter, >= 3 CpGs, standardised within deciles of CpG count);
#   gene sets   = GO biological process terms with all descendants, from org.Hs.eg.db (MSigDB builds its GOBP sets the same way);
#   statistic   = weighted Kolmogorov-Smirnov enrichment score (weight 1), p from 200,000 random gene sets of the same size,
#                 compared with random sets of the same sign (as fgsea); leading edge = genes before the running-sum peak.
# With BC_CHECK=1 the script instead runs on the old results/ gene scores and prints its p beside the saved fgsea p.
# Output: results_12182026/enrichment/gene_scores_<set>.tsv, cytokine_terms_gsea.tsv
suppressPackageStartupMessages({library(data.table); library(GenomicRanges); library(org.Hs.eg.db)})
CHECK <- Sys.getenv("BC_CHECK") == "1"; RES <- if (CHECK) "results" else "results_12182026"; od <- file.path(RES, "enrichment"); dir.create(od, showWarnings = FALSE)
SETS <- if (CHECK) c("all", "dnmt3a", "tet2") else c("controls", "all", "dnmt3a", "tet2")
GO <- c("IL-6" = "GO:0032635", "IL-1" = "GO:0032612", "IL-18" = "GO:0032621"); MS <- c("IL-6" = "GOBP_INTERLEUKIN_6_PRODUCTION", "IL-1" = "GOBP_INTERLEUKIN_1_PRODUCTION", "IL-18" = "GOBP_INTERLEUKIN_18_PRODUCTION")
pw <- lapply(GO, function(id) unique(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = id, keytype = "GOALL", columns = "SYMBOL"))$SYMBOL))
score <- function(s) { gf <- file.path(od, sprintf("gene_scores_%s.tsv", s)); if (file.exists(gf)) return(fread(gf))
  g <- fread("results/enrichment/ensembl_protein_coding_tss_grch38.tsv"); g[, tss := transcription_start_site]
  pr <- GRanges(paste0("chr", g$chromosome_name), IRanges(ifelse(g$strand == 1, g$tss - 1500, g$tss - 500), ifelse(g$strand == 1, g$tss + 500, g$tss + 1500)))
  d <- fread(file.path(RES, s, "genome.dml_all.tsv.gz"), select = c("chr", "pos", "stat", "pval", "delta"))[!is.na(stat)]
  ov <- findOverlaps(GRanges(d$chr, IRanges(d$pos, d$pos)), pr)
  x <- data.table(gene = g$external_gene_name[subjectHits(ov)], ensembl_gene_id = g$ensembl_gene_id[subjectHits(ov)], d[queryHits(ov), .(stat, pval, delta)])
  gs <- x[, .(n_cpg = .N, mean_z = mean(stat), mean_delta = mean(delta), min_p = min(pval)), by = .(gene, ensembl_gene_id)][n_cpg >= 3]; gs <- gs[order(-n_cpg)][!duplicated(gene)]
  gs[, cpg_bin := cut(rank(n_cpg, ties.method = "first"), 10, labels = FALSE)]; gs[, score := (mean_z - mean(mean_z)) / sd(mean_z), by = cpg_bin]; fwrite(gs[order(-score)], gf, sep = "\t"); gs[order(-score)] }
es <- function(st, hit) { w <- abs(st) * hit; up <- cumsum(w) / sum(w); dn <- cumsum(!hit) / sum(!hit); r <- up - dn; i <- which.max(abs(r)); list(es = r[i], i = i) }
NP <- 2e5; out <- list()
for (s in SETS) { gs <- score(s); st <- sort(setNames(gs$score, gs$gene), decreasing = TRUE); n <- length(st); a <- abs(st)
  for (k in names(pw)) { hit <- names(st) %in% pw[[k]]; m <- sum(hit); e <- es(st, hit); set.seed(1)
    nul <- vapply(seq_len(NP), function(j) { h <- logical(n); h[sample.int(n, m)] <- TRUE; w <- a * h; r <- cumsum(w) / sum(w) - cumsum(!h) / (n - m); r[which.max(abs(r))] }, 0)
    same <- nul[sign(nul) == sign(e$es)]; p <- (sum(abs(same) >= abs(e$es)) + 1) / (length(same) + 1)
    le <- if (e$es > 0) names(st)[hit & seq_len(n) <= e$i] else names(st)[hit & seq_len(n) >= e$i]
    out[[length(out) + 1]] <- data.table(set = s, cytokine = k, go_id = GO[[k]], size = m, ES = e$es, NES = e$es / mean(abs(same)), pval = p, n_lead = length(le), gene_ratio = length(le) / m, leadingEdge = paste(le, collapse = ";")) } }
r <- rbindlist(out); options(width = 200)
if (CHECK) { old <- rbindlist(lapply(SETS, function(s) fread(sprintf("results/enrichment/gsea_%s_GO_BP.tsv", s))[pathway %in% MS, .(set = s, cytokine = names(MS)[match(pathway, MS)], size_fgsea = size, NES_fgsea = round(NES, 2), p_fgsea = signif(pval, 2))]))
  print(merge(r[, .(set, cytokine, size, NES = round(NES, 2), p = signif(pval, 2), n_lead)], old, by = c("set", "cytokine"))) } else {
  fwrite(r, file.path(od, "cytokine_terms_gsea.tsv"), sep = "\t"); print(r[, .(set, cytokine, size, NES = round(NES, 2), p = signif(pval, 2), n_lead, gene_ratio = round(gene_ratio, 2))]) }
