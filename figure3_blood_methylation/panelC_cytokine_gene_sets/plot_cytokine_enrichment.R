#!/usr/bin/env Rscript
# Hypothesis-driven look at IL-6, IL-1 and IL-18 gene sets in the EWAS promoter GSEA (results/enrichment/gsea_<set>_GO_BP.tsv,
# from gene_set_enrichment.R). Run from ewas/:  Rscript scripts/plot_cytokine_enrichment.R
# Nominal GSEA p-values are shown (no multiple-testing correction: three pre-specified pathways).
# Main figure: one pre-specified parent term per cytokine (the "production" term). Dot colour = -log10 nominal p;
# dot size = share of the set's genes in the GSEA leading edge. Direction (NES) is in the table: positive = promoters
# more methylated in women with metastasis.
# Second figure: every IL-1 / IL-6 / IL-18 / inflammasome term tested, so the choice of term is visible.
# Output: figures/cytokine_enrichment_dotplot.pdf/.png, figures/cytokine_enrichment_all_terms.pdf/.png, results/enrichment/cytokine_terms_gsea.tsv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
SETS <- c(all = "All CHIP", dnmt3a = "DNMT3A", tet2 = "TET2")
MAIN <- c("IL-6" = "GOBP_INTERLEUKIN_6_PRODUCTION", "IL-1β" = "GOBP_INTERLEUKIN_1_PRODUCTION", "IL-18" = "GOBP_INTERLEUKIN_18_PRODUCTION")
g <- rbindlist(lapply(names(SETS), function(s) fread(sprintf("results/enrichment/gsea_%s_GO_BP.tsv", s))[, set := s]))
g <- g[grepl("INTERLEUKIN_(1|6|18)_|INTERLEUKIN_1$|INFLAMMASOME", pathway) & !grepl("INTERLEUKIN_1[0-79]", pathway)]
g[, n_lead := lengths(strsplit(leadingEdge, "[|,; ]+"))][, gene_ratio := n_lead / size][, set_lab := factor(SETS[set], SETS)]
g[, term := sub("^Il", "IL", gsub("interleukin ", "IL-", gsub("_", " ", tolower(sub("^GOBP_", "", pathway)))))]; g[, term := gsub("il-", "IL-", gsub("nlrp3", "NLRP3", gsub("IL-1 beta", "IL-1β", term)))]
g[, term := paste0(toupper(substr(term, 1, 1)), substr(term, 2, 99))]
fwrite(g[order(pathway, set), .(pathway, set, genes_in_set = size, NES = round(NES, 2), p = signif(pval, 3), fdr = signif(padj, 3), leading_edge_genes = n_lead, gene_ratio = round(gene_ratio, 2), leadingEdge)], "results/enrichment/cytokine_terms_gsea.tsv", sep = "\t")
qz <- function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)
base <- function(p) p + scale_fill_viridis_c(option = "viridis", direction = -1, name = expression(-log[10](italic(P))), limits = c(0, NA)) +
  scale_size_continuous(range = c(2.5, 9), name = "Gene ratio\n(leading edge / N)", breaks = scales::breaks_pretty(3)) +
  guides(size = guide_legend(order = 1, override.aes = list(fill = "grey80")), fill = guide_colourbar(order = 2, barheight = unit(3.2, "cm"), barwidth = unit(0.3, "cm"))) + labs(x = NULL, y = NULL) +
  theme_classic(base_size = 12) + theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.35), axis.text = element_text(colour = "black", size = 11.5), axis.line = element_line(linewidth = 0.5),
    plot.title = element_text(hjust = 0.5, size = 13), legend.title = element_text(size = 9.5), legend.text = element_text(size = 9.5))
m <- g[pathway %in% MAIN]; m[, cyt := factor(names(MAIN)[match(pathway, MAIN)], rev(names(MAIN)))]
p1 <- base(ggplot(m, aes(set_lab, cyt)) + geom_point(aes(size = gene_ratio, fill = -log10(pval)), shape = 21, colour = "black", stroke = 0.4)) + labs(title = "GO Enrichment Analysis") + scale_x_discrete(expand = expansion(add = 0.6)) + scale_y_discrete(expand = expansion(add = 0.6))
ggsave("figures/cytokine_enrichment_dotplot.pdf", p1, width = 4.9, height = 3.3, device = qz); ggsave("figures/cytokine_enrichment_dotplot.png", p1, width = 4.9, height = 3.3, dpi = 300, bg = "white")
ord <- g[, .(mp = min(pval)), by = term][order(-mp)]$term; g[, term := factor(term, ord)]
p2 <- base(ggplot(g, aes(set_lab, term)) + geom_point(aes(size = gene_ratio, fill = -log10(pval)), shape = 21, colour = "black", stroke = 0.4) + geom_text(aes(label = ifelse(NES > 0, "+", "−")), size = 2.6, colour = "grey15", nudge_x = 0.33)) +
  labs(title = "IL-1, IL-6 and IL-18 gene sets", caption = "+ / −: promoters more / less methylated with metastasis (sign of NES)") + theme(axis.text.y = element_text(size = 9.5), plot.caption = element_text(size = 8.5, colour = "grey30"), plot.title = element_text(hjust = 0.5, size = 12))
ggsave("figures/cytokine_enrichment_all_terms.pdf", p2, width = 8.2, height = 5.6, device = qz); ggsave("figures/cytokine_enrichment_all_terms.png", p2, width = 8.2, height = 5.6, dpi = 300, bg = "white")
print(m[order(-as.integer(cyt), set_lab), .(cytokine = cyt, set = set_lab, genes = size, NES = round(NES, 2), p = signif(pval, 2), leading_edge = n_lead, gene_ratio = round(gene_ratio, 2))])
