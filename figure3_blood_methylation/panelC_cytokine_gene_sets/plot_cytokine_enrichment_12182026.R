#!/usr/bin/env Rscript
# Dot plot of the IL-6 / IL-1β / IL-18 production gene sets (cytokine_gsea_12182026.R) in controls, all CHIP, DNMT3A and TET2. Run from ewas/.
# Colour = -log10 nominal p; size = share of the set's genes in the leading edge. + / - beside each dot = sign of NES.
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
SETS <- c(controls = "Controls", all = "All CHIP", dnmt3a = "DNMT3A", tet2 = "TET2"); CYT <- c("IL-6" = "IL-6", "IL-1" = "IL-1β", "IL-18" = "IL-18")
m <- fread("results_12182026/enrichment/cytokine_terms_gsea.tsv"); m[, set_lab := factor(SETS[set], SETS)][, cyt := factor(CYT[cytokine], rev(CYT))]
p <- ggplot(m, aes(set_lab, cyt)) + geom_point(aes(size = gene_ratio, fill = -log10(pval)), shape = 21, colour = "black", stroke = 0.4) +
  geom_text(aes(label = ifelse(NES > 0, "+", "\u2212")), size = 4, colour = "grey10", nudge_x = 0.3) +
  scale_fill_viridis_c(option = "viridis", direction = -1, name = expression(-log[10](italic(P))), limits = c(0, NA)) +
  scale_size_continuous(range = c(2.5, 9), name = "Gene ratio\n(LE/N)", breaks = c(0.2, 0.4)) +
  guides(size = guide_legend(order = 2, override.aes = list(fill = "grey80")), fill = guide_colourbar(order = 1, barheight = unit(3.2, "cm"), barwidth = unit(0.3, "cm"))) +
  labs(x = NULL, y = NULL, title = "GO Enrichment Analysis", caption = "+ / \u2212: promoters more / less methylated with metastasis") + scale_x_discrete(expand = expansion(add = 0.6)) + scale_y_discrete(expand = expansion(add = 0.6)) +
  theme_classic(base_size = 12) + theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.35), axis.text = element_text(colour = "black", size = 11.5), axis.line = element_line(linewidth = 0.5),
    plot.title = element_text(hjust = 0.5, size = 13), plot.caption = element_text(size = 8.5, colour = "grey30", hjust = 0.5), legend.title = element_text(size = 9.5), legend.text = element_text(size = 9.5))
W <- 5.6; H <- 3.5
ggsave("figures/cytokine_enrichment_dotplot_12182026.pdf", p, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))
ggsave("figures/cytokine_enrichment_dotplot_12182026.png", p, width = W, height = H, dpi = 300, bg = "white")
