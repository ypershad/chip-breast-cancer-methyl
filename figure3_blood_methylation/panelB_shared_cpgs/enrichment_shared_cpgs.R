#!/usr/bin/env Rscript
# Enrichment analysis of the CpGs associated with metastasis (p < 0.01) in BOTH the DNMT3A and the TET2 EWAS.
# Run from the ewas/ folder:  Rscript scripts/enrichment_shared_cpgs.R
#
# Foreground sets: all shared CpGs; shared and hypomethylated in both; shared and hypermethylated in both;
# shared with opposite directions. Background: every CpG tested in both EWAS.
# A) Genomic location: CpG island context and ENCODE cCRE class. Fisher's exact test of each class
#    against the background (CpGs treated as independent, so p-values are optimistic).
# B) Gene Ontology (BP): CpGs are assigned to protein-coding genes (1,500 bp upstream of the start site
#    to the gene end). limma::goana with the number of tested CpGs per gene as a covariate, so genes with
#    many CpGs are not favoured (the gometh idea). Terms with 10-500 genes; BH FDR across those terms.
# Output: results/enrichment/shared_cpgs_location.tsv, shared_cpgs_GO_BP.tsv, shared_cpgs_genes.tsv,
#         figures/shared_cpgs_location_enrichment.pdf/.png, figures/shared_cpgs_GO_BP.pdf/.png
# With BC_SCREENED=1 (after scripts/hit_screen_shared_and_volcano.R): shared CpGs flagged by the hit screen in either EWAS set are dropped from the
# foreground sets (the background is unchanged: it has not been screened) and every output name gets "_screened" before the extension.
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); SCREENED <- Sys.getenv("BC_SCREENED") == "1"; sfx <- function(f) if (SCREENED) sub("(\\.[a-z]+)$", "_screened\\1", f) else f
suppressPackageStartupMessages({library(data.table); library(GenomicRanges); library(limma); library(org.Hs.eg.db); library(ggplot2)})
P <- 1e-2
rd <- function(s) fread(sprintf("results/%s/genome.dml_all.tsv.gz", s), select = c("chr", "pos", "pval", "delta"))[!is.na(pval)]
m <- merge(rd("dnmt3a"), rd("tet2"), by = c("chr", "pos"), suffixes = c(".d", ".t"))
m[, shared := pval.d < P & pval.t < P]
if (SCREENED) { fl <- fread("results/hit_screen/shared_cpgs_screen.tsv")[flagged == TRUE]; cat("flagged shared CpGs dropped:", sum(m$shared & paste(m$chr, m$pos) %in% paste(fl$chr, fl$pos)), "of", sum(m$shared), "\n"); m[paste(chr, pos) %in% paste(fl$chr, fl$pos), shared := FALSE] }
m[, grp := fifelse(!shared, NA_character_, fifelse(delta.d < 0 & delta.t < 0, "Hypomethylated in both", fifelse(delta.d > 0 & delta.t > 0, "Hypermethylated in both", "Opposite directions")))]
SETS <- list("All shared CpGs" = m$shared, "Hypomethylated in both" = m$grp %in% "Hypomethylated in both", "Hypermethylated in both" = m$grp %in% "Hypermethylated in both", "Opposite directions" = m$grp %in% "Opposite directions")
cat("background CpGs:", nrow(m), "\n"); print(sapply(SETS, sum))
gr <- GRanges(m$chr, IRanges(m$pos, m$pos))

# ---- A) genomic location ----
cgi <- fread("results/regulatory/cpg_islands_hg38.tsv.gz"); isl <- GRanges(cgi$chr, IRanges(cgi$start0 + 1, cgi$end))
shore <- setdiff(reduce(c(flank(isl, 2000, start = TRUE), flank(isl, 2000, start = FALSE))), isl)
m[, cgi := fifelse(overlapsAny(gr, isl), "CpG island", fifelse(overlapsAny(gr, shore), "CpG shore (2 kb)", "Open sea"))]
cc <- fread("results/regulatory/encode_ccre_hg38.tsv.gz"); ccg <- GRanges(cc$chr, IRanges(cc$start0 + 1, cc$end)); h <- findOverlaps(gr, ccg, select = "first")
CCRE <- c(PLS = "Promoter-like", pELS = "Proximal enhancer-like", dELS = "Distal enhancer-like", "CTCF-only" = "CTCF only", "DNase-H3K4me3" = "DNase-H3K4me3")
m[, ccre := ifelse(is.na(h), "No cCRE", CCRE[cc$class[h]])]; m[is.na(ccre), ccre := "Other cCRE"]
loc <- rbindlist(lapply(names(SETS), function(sn) rbindlist(lapply(c("cgi", "ccre"), function(v) rbindlist(lapply(unique(m[[v]]), function(k) {
  fg <- SETS[[sn]]; inx <- m[[v]] == k; tb <- matrix(c(sum(fg & inx), sum(fg & !inx), sum(!fg & inx), sum(!fg & !inx)), 2); ft <- fisher.test(tb)
  data.table(set = sn, annotation = v, class = k, n_set = sum(fg), n_in_class = tb[1, 1], share_set = tb[1, 1] / sum(fg), share_background = mean(inx), odds_ratio = ft$estimate, ci_lo = ft$conf.int[1], ci_hi = ft$conf.int[2], p = ft$p.value) }))))))
loc[, fdr := p.adjust(p, "BH"), by = set]; fwrite(loc, sfx("results/enrichment/shared_cpgs_location.tsv"), sep = "\t")
print(loc[set == "All shared CpGs", .(class, n_in_class, share_set = round(share_set, 3), share_bg = round(share_background, 3), OR = round(odds_ratio, 2), lo = round(ci_lo, 2), hi = round(ci_hi, 2), p = signif(p, 2), fdr = signif(fdr, 2))])

# ---- B) Gene Ontology ----
g <- fread("results/enrichment/ensembl_protein_coding_tss_grch38.tsv")[chromosome_name %in% c(1:22, "X")]
gg <- GRanges(paste0("chr", g$chromosome_name), IRanges(ifelse(g$strand == 1, g$start_position - 1500, g$start_position), ifelse(g$strand == 1, g$end_position, g$end_position + 1500)))
ez <- suppressMessages(mapIds(org.Hs.eg.db, g$ensembl_gene_id, "ENTREZID", "ENSEMBL")); ov <- findOverlaps(gr, gg)
cg <- data.table(i = queryHits(ov), entrez = ez[subjectHits(ov)], gene = g$external_gene_name[subjectHits(ov)])[!is.na(entrez)]
uni <- cg[, .(n_cpg = .N, gene = gene[1]), by = entrez]
cat("CpGs assigned to a gene:", uniqueN(cg$i), "of", nrow(m), "| genes in universe:", nrow(uni), "\n")
de <- lapply(SETS, function(fg) unique(cg[i %in% which(fg), entrez])); print(sapply(de, length))
fwrite(rbindlist(lapply(names(SETS), function(sn) { x <- cg[i %in% which(SETS[[sn]])]; cbind(set = sn, m[x$i, .(chr, pos, dnmt3a_p = pval.d, tet2_p = pval.t, dnmt3a_delta_pct = round(100 * delta.d, 2), tet2_delta_pct = round(100 * delta.t, 2), cgi, ccre)], gene = x$gene) }))[set == "All shared CpGs"][, set := NULL],
       sfx("results/enrichment/shared_cpgs_genes.tsv"), sep = "\t")
go <- goana(de, universe = uni$entrez, species = "Hs", covariate = uni$n_cpg); go <- as.data.table(go, keep.rownames = "go_id")[Ont == "BP" & N >= 10 & N <= 500]
gol <- rbindlist(lapply(seq_along(SETS), function(j) { sn <- make.names(names(SETS))[j]; nm <- names(SETS)[j]
  x <- go[, .(set = nm, go_id, term = Term, genes_in_term = N, genes_in_set = get(sn), p = get(paste0("P.", sn)))]; x[, n_set_genes := length(de[[j]])][, fdr := p.adjust(p, "BH")]; x[order(p)] }))
sym <- setNames(uni$gene, uni$entrez); g2go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, unique(unlist(de)), "GOALL", "ENTREZID"))
gol[, hit_genes := mapply(function(id, sn) paste(sort(unique(sym[intersect(g2go$ENTREZID[g2go$GOALL == id], de[[sn]])])), collapse = ","), go_id, set)]
fwrite(gol[p < 0.05], sfx("results/enrichment/shared_cpgs_GO_BP.tsv"), sep = "\t")
for (sn in names(SETS)) { cat("\n==", sn, "| terms tested", sum(gol$set == sn), "| FDR<0.05:", sum(gol[set == sn]$fdr < 0.05), "| min FDR", signif(min(gol[set == sn]$fdr), 2), "\n")
  print(head(gol[set == sn, .(term = substr(term, 1, 52), in_term = genes_in_term, hits = genes_in_set, p = signif(p, 2), fdr = signif(fdr, 2), genes = substr(hit_genes, 1, 60))], 8)) }

# ---- figures ----
THEME <- theme_bw(base_size = 11) + theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.3), panel.grid.minor = element_blank(), panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.5),
  axis.text = element_text(colour = "black"), plot.title = element_text(size = 12), plot.subtitle = element_text(size = 9.5, colour = "grey25"), strip.background = element_rect(fill = "grey94", colour = "grey60", linewidth = 0.5), strip.text = element_text(size = 10))
qz <- function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)
lv <- c("CpG island", "CpG shore (2 kb)", "Open sea", unname(CCRE), "Other cCRE", "No cCRE")
L <- loc[set == "All shared CpGs" & class %in% lv & n_in_class > 0]; L[, class := factor(class, rev(lv))][, panel := ifelse(annotation == "cgi", "CpG island context", "ENCODE regulatory element")][, sig := fdr < 0.05]
p1 <- ggplot(L, aes(odds_ratio, class)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25, linewidth = 0.7) + geom_point(aes(colour = sig), size = 3) +
  geom_text(aes(x = max(L$ci_hi) * 1.12, label = sprintf("%d (%.0f%% vs %.0f%%)", n_in_class, 100 * share_set, 100 * share_background)), hjust = 0, size = 3) +
  scale_colour_manual(values = c(`TRUE` = "#E41A1C", `FALSE` = "#2B4FD8"), guide = "none") + scale_x_log10(limits = c(min(L$ci_lo) * 0.9, max(L$ci_hi) * 3.2)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Where the shared CpGs sit", subtitle = sprintf("%d CpGs with p < 0.01 in both EWAS; n (share of shared vs all tested CpGs)", sum(SETS[[1]])), x = "Odds ratio vs all tested CpGs (95% CI), log scale", y = NULL) + THEME + theme(strip.text.y = element_text(size = 8))
ggsave(sfx("figures/shared_cpgs_location_enrichment.pdf"), p1, width = 6.6, height = 4.8, device = qz); ggsave(sfx("figures/shared_cpgs_location_enrichment.png"), p1, width = 6.6, height = 4.8, dpi = 300, bg = "white")
G <- gol[set != "Opposite directions", head(.SD, 8), by = set][, set := factor(set, names(SETS))]; G[, lab := paste0(toupper(substr(term, 1, 1)), ifelse(nchar(term) > 56, paste0(substr(term, 2, 54), "…"), substr(term, 2, 56)))][, y := factor(paste(set, lab), levels = rev(paste(set, lab)))]
p2 <- ggplot(G, aes(-log10(p), y)) + geom_segment(aes(x = 0, xend = -log10(p), yend = y), colour = "grey70", linewidth = 0.5) +
  geom_point(aes(size = genes_in_set, colour = fdr < 0.05)) + scale_colour_manual(values = c(`TRUE` = "#E41A1C", `FALSE` = "#3B7BB5"), labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "FDR ≥ 0.05"), name = NULL, drop = FALSE) +
  scale_size_continuous(range = c(1.8, 5), name = "Genes hit", breaks = scales::breaks_pretty(3)) + scale_y_discrete(labels = function(v) sub("^(All shared CpGs|Hypomethylated in both|Hypermethylated in both) ", "", v)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) + facet_grid(set ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Gene Ontology, shared CpGs", subtitle = "Top 8 biological-process terms per set; adjusted for CpGs per gene", x = expression(-log[10] ~ italic(p)), y = NULL) + THEME + theme(legend.position = "right", strip.text.y = element_text(size = 8.5))
ggsave(sfx("figures/shared_cpgs_GO_BP.pdf"), p2, width = 8.8, height = 6.6, device = qz); ggsave(sfx("figures/shared_cpgs_GO_BP.png"), p2, width = 8.8, height = 6.6, dpi = 300, bg = "white")
