#!/usr/bin/env Rscript
# Square scatter of the CpGs with p < 0.01 in both the DNMT3A and the TET2 EWAS (the CpGs in the overlap of the p < 0.01 Venn diagram):
# x = methylation difference (metastasis minus no metastasis, % points) in DNMT3A carriers, y = the same in TET2 carriers, coloured by the four
# direction groups. CpGs flagged by the hit screen in either set (results/hit_screen/shared_cpgs_screen.tsv) are drawn as open circles.
# Labels: in each group, the unflagged CpGs with a gene and the largest combined difference (|x| + |y|), one label per gene.
# Run from ewas/. Output: figures/shared_cpgs_scatter.pdf/.png, results/shared_cpgs_scatter_points.tsv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel)})
P <- 1e-2; NLAB <- c(3, 3, 3, 3); rd <- function(s) fread(sprintf("results/%s/genome.dml_all.tsv.gz", s), select = c("chr", "pos", "pval", "delta"))[!is.na(pval)]
m <- merge(rd("dnmt3a"), rd("tet2"), by = c("chr", "pos"), suffixes = c(".d", ".t"))[pval.d < P & pval.t < P]; m[, x := 100 * delta.d][, y := 100 * delta.t]
GR <- c("Hypo in both", "Hyper in both", "DNMT3A hyper, TET2 hypo", "DNMT3A hypo, TET2 hyper"); COL <- setNames(c("#3B7BB5", "#3E9E7A", "#D9A441", "#C8546B"), GR)
m[, grp := factor(fifelse(x < 0 & y < 0, GR[1], fifelse(x > 0 & y > 0, GR[2], fifelse(x > 0, GR[3], GR[4]))), GR)]
sc <- fread("results/hit_screen/shared_cpgs_screen.tsv")[, .(chr, pos, flagged)]; m <- merge(m, sc, by = c("chr", "pos"), all.x = TRUE); gn <- fread("results/enrichment/shared_cpgs_genes.tsv")[, .(gene = gene[1]), by = .(chr, pos)]; m <- merge(m, gn, by = c("chr", "pos"), all.x = TRUE)
m[, pmax2 := pmax(pval.d, pval.t)]; m[, eff := abs(x) + abs(y)]; lab <- m[flagged == FALSE & !is.na(gene)][order(-eff)][!duplicated(gene)][, head(.SD, NLAB[as.integer(.BY$grp)]), by = grp]; m[, label := fifelse(paste(chr, pos) %in% lab[, paste(chr, pos)], gene, "")]
fwrite(m[order(grp, pmax2), .(chr, pos, group = grp, gene, dnmt3a_delta_pct = round(x, 2), tet2_delta_pct = round(y, 2), dnmt3a_p = pval.d, tet2_p = pval.t, screen_flagged = flagged, labelled = label != "")], "results/shared_cpgs_scatter_points.tsv", sep = "\t")
n <- m[, .N, by = grp][order(grp)]; LEG <- setNames(sprintf("%s (n = %d)", n$grp, n$N), n$grp); print(n); print(m[, .N, by = .(grp, flagged)][order(grp, flagged)]); print(lab[, .(grp, gene, x = round(x, 1), y = round(y, 1), pmax2 = signif(pmax2, 2))])
pad <- function(v) range(v) + c(-1, 1) * 0.06 * diff(range(v)); xl <- pad(m$x); yl <- pad(m$y)
p <- ggplot(m, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey45", linewidth = 0.4) + geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.4) +
  geom_point(data = m[flagged == TRUE], aes(colour = grp), shape = 21, fill = "white", size = 1.9, stroke = 0.55, alpha = 0.9) + geom_point(data = m[flagged == FALSE], aes(fill = grp), shape = 21, colour = "white", size = 2.3, stroke = 0.3, alpha = 0.9) +
  geom_point(data = data.frame(x = NA_real_, y = NA_real_, k = "Flagged by the read-depth screen"), aes(shape = k), colour = "grey35", fill = "white", size = 1.9, stroke = 0.55, na.rm = TRUE) +
  geom_text_repel(aes(label = label), size = 3, fontface = "italic", colour = "black", min.segment.length = 0, segment.size = 0.3, segment.colour = "grey30", box.padding = 0.9, point.padding = 0.3, max.overlaps = Inf, force = 6, seed = 3) +
  scale_fill_manual(values = COL, labels = LEG, name = NULL, guide = guide_legend(order = 1, override.aes = list(size = 3, colour = "white"))) + scale_colour_manual(values = COL, guide = "none") + scale_shape_manual(values = c("Flagged by the read-depth screen" = 21), name = NULL, guide = guide_legend(order = 2)) +
  scale_x_continuous(limits = xl, breaks = seq(-15, 15, 5)) + scale_y_continuous(limits = yl, breaks = seq(-20, 20, 10)) +
  labs(title = "CpGs associated with metastasis in both DNMT3A and TET2 carriers", subtitle = sprintf("%d CpGs with P < 0.01 in both EWAS; difference = metastasis − no metastasis", nrow(m)), x = "DNMT3A: methylation difference (% points)", y = "TET2: methylation difference (% points)") +
  theme_bw(base_size = 11) + theme(aspect.ratio = 1, panel.border = element_rect(colour = "grey60", linewidth = 0.5), panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey93", linewidth = 0.35), axis.text = element_text(colour = "black"),
    plot.title = element_text(size = 11.5), plot.subtitle = element_text(size = 9.5, colour = "grey25"), legend.position = "inside", legend.position.inside = c(0.99, 0.01), legend.justification = c(1, 0), legend.background = element_rect(fill = scales::alpha("white", 0.85), colour = NA), legend.text = element_text(size = 8.5),
    legend.key.size = unit(0.38, "cm"), legend.spacing.y = unit(-4, "pt"), legend.margin = margin(2, 4, 2, 2))
ggsave("figures/shared_cpgs_scatter.pdf", p, width = 6.4, height = 6.9, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)); ggsave("figures/shared_cpgs_scatter.png", p, width = 6.4, height = 6.9, dpi = 300, bg = "white")
