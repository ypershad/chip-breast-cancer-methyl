#!/usr/bin/env Rscript
# Publication-style CpG volcano plots, one PDF per discovery set (all CHIP carriers, DNMT3A, TET2).
# Run from the ewas/ folder:  Rscript scripts/plot_volcano_styled.R
#
# x = methylation difference, women with metastasis minus women without (percentage points);
# y = -log10 DSS p. Every tested CpG is drawn (the grey cloud is rasterised, everything else is vector).
# Coloured = DSS hits: CpGs with p < 1e-5 (the suggestive list, genome.hits_cpg.tsv) or inside a DSS DMR
# (genome.dmr_all.tsv) with p < 1e-3, the per-CpG threshold used to call DMRs. Outlined = inside a DMR.
# Labels: one per gene (its lowest-p hit CpG): the lead CpG of every DMR, then the remaining top
# suggestive CpGs up to MAX_LABELS. Gene = DMR label from dmr_superset_annotation.tsv when the CpG is in a
# DMR; otherwise the overlapping protein-coding gene, else an overlapping named lncRNA, else
# "near <nearest protein-coding gene>" at any distance (GENCODE v48, hg38).
# Output: figures/volcano_styled_<set>.pdf / .png, results/volcano_styled_labels.tsv
# With BC_SCREENED=1 (after scripts/hit_screen_shared_and_volcano.R): hit CpGs flagged by the hit screen in that set (methylation that
# tracks read depth, discrete clusters of women, or low coverage; results/hit_screen/volcano_cpgs_screen.tsv) are left out of the plot,
# and the output is figures/volcano_styled_screened_<set>.pdf / .png, results/volcano_styled_screened_labels.tsv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel); library(ggrastr)})
GTF <- Sys.getenv("BC_GTF", path.expand("~/Downloads/gencode.v48.annotation.gtf.gz"))
SETS <- list(all = "ALL CHIP", dnmt3a = "DNMT3A", tet2 = "TET2")
MAX_LABELS <- 16; P_SUG <- 1e-5; P_DMR <- 1e-3
SCREENED <- Sys.getenv("BC_SCREENED") == "1"; TAG <- if (SCREENED) "volcano_styled_screened" else "volcano_styled"
scr <- if (SCREENED) fread("results/hit_screen/volcano_cpgs_screen.tsv")[flag != "no flag"] else NULL
COL <- c(up = "#E69F00", down = "#3B7BB5", ns = "grey72")

# ---- gene annotation ----
g <- fread(cmd = sprintf("gzcat '%s' | awk -F'\\t' '$3==\"gene\"'", GTF), header = FALSE, sep = "\t", select = c(1, 4, 5, 9), col.names = c("chr", "start", "end", "attr"))
g[, type := sub('.*gene_type "([^"]+)".*', "\\1", attr)][, name := sub('.*gene_name "([^"]+)".*', "\\1", attr)][, attr := NULL]
pc <- g[type == "protein_coding" & !grepl("^ENSG", name)]; lnc <- g[type == "lncRNA" & !grepl("^ENSG|^LINC0|^A[A-Z][0-9]{6}", name)]
setkey(pc, chr, start, end); setkey(lnc, chr, start, end)
gene_of <- function(chr_, pos_, maxd = Inf) {
  q <- data.table(chr = chr_, start = pos_, end = pos_, i = seq_along(pos_)); out <- rep(NA_character_, nrow(q))
  for (tab in list(lnc, pc)) { o <- foverlaps(q, tab, by.x = c("chr", "start", "end"), nomatch = NULL); o <- o[, .(name = name[which.min(end - start)]), by = i]; out[o$i] <- o$name }   # protein-coding wins
  for (k in which(is.na(out))) { s <- pc[chr == chr_[k]]; dist <- pmax(s$start - pos_[k], pos_[k] - s$end, 0); if (length(dist) && min(dist) <= maxd) out[k] <- paste("near", s$name[which.min(dist)]) }
  out
}
ann <- fread("results/dmr_superset/dmr_superset_annotation.tsv", select = c("region", "label"))
ann[, c("chr", "start", "end") := tstrsplit(region, "[:-]", type.convert = TRUE)]; setkey(ann, chr, start, end)
ph <- fread("pheno_analysis.tsv"); labs_out <- list()

for (s in names(SETS)) {
  d <- fread(sprintf("results/%s/genome.dml_all.tsv.gz", s), select = c("chr", "pos", "pval", "delta", "fdr"))[!is.na(pval) & !is.na(delta)]
  d[, x := 100 * delta][, y := -log10(pval)]
  if (SCREENED) { drop <- paste(d$chr, d$pos) %in% scr[set == s, paste(chr, pos)]; cat(sprintf("%s: %d flagged hit CpGs left out (%d with p < 1e-5)\n", s, sum(drop), sum(drop & d$pval < P_SUG))); d <- d[!drop] }
  dmr <- fread(sprintf("results/%s/genome.dmr_all.tsv", s))[, .(chr, start, end, dmr = paste0(chr, ":", start, "-", end))]; setkey(dmr, chr, start, end)
  cand <- d[pval < P_DMR][, `:=`(start = pos, end = pos)]
  o <- foverlaps(cand, dmr, by.x = c("chr", "start", "end"), nomatch = NULL)[, .(chr, pos, dmr)]; cand <- merge(cand, o, by = c("chr", "pos"), all.x = TRUE)
  hit <- cand[pval < P_SUG | !is.na(dmr)]; hit[, dir := ifelse(x > 0, "up", "down")]
  # gene names: DMR label first, then GENCODE
  oa <- foverlaps(hit[, .(chr, start, end, pos)], ann, by.x = c("chr", "start", "end"), nomatch = NULL)[, .(chr, pos, label)]; oa <- oa[!duplicated(paste(chr, pos))]
  hit <- merge(hit, oa, by = c("chr", "pos"), all.x = TRUE); hit[label == "intergenic", label := NA]
  hit[is.na(label) & is.na(dmr), label := gene_of(chr, pos)]
  hit[is.na(label) & !is.na(dmr), label := gene_of(chr, pos, Inf)]   # intergenic DMR: nearest protein-coding gene at any distance
  # one label per gene; DMR lead CpGs first, then top suggestive CpGs
  lab <- hit[!is.na(label)][order(pval)][!duplicated(label)]
  lab <- rbind(lab[!is.na(dmr)], head(lab[is.na(dmr) & pval < P_SUG], max(0, MAX_LABELS - sum(!is.na(lab$dmr)))))
  labs_out[[s]] <- lab[order(pval), .(set = s, chr, pos, gene = label, in_dmr = !is.na(dmr), delta_pct = round(x, 2), p = signif(pval, 3), fdr = signif(fdr, 3))]

  n <- sum(ph[[paste0("disc_", s)]]); k <- sum(ph$met_event[ph[[paste0("disc_", s)]]])
  xl <- ceiling(max(abs(d$x)) / 5) * 5; yl <- max(d$y) * 1.08
  fdr_p <- if (any(d$fdr < 0.05)) max(d$pval[d$fdr < 0.05]) else NA
  bg <- d[!paste(chr, pos) %in% paste(hit$chr, hit$pos)]
  p <- ggplot() +
    rasterise(geom_point(data = bg, aes(x, y), colour = COL[["ns"]], size = 0.35, alpha = 0.5, stroke = 0), dpi = 600, dev = "ragg_png") +
    geom_hline(yintercept = -log10(P_SUG), linetype = 2, colour = "grey40", linewidth = 0.35) +
    annotate("text", x = -xl, y = -log10(P_SUG), label = "p = 1e−5", hjust = 0, vjust = -0.5, size = 2.9, colour = "grey30") +
    geom_point(data = hit[is.na(dmr)], aes(x, y, fill = dir), shape = 21, colour = "transparent", size = 1.7, stroke = 0, alpha = 0.9) +
    geom_point(data = hit[!is.na(dmr)], aes(x, y, fill = dir, colour = "In a DMR"), shape = 21, size = 1.9, stroke = 0.35) +
    geom_text_repel(data = rbind(lab[, .(x, y, label)], hit[!paste(chr, pos) %in% paste(lab$chr, lab$pos), .(x, y, label = "")]), aes(x, y, label = label), size = 2.9, fontface = "italic", colour = "black", min.segment.length = 0, segment.size = 0.25, segment.colour = "grey35",
                    box.padding = 0.6, point.padding = 0.35, force_pull = 0.3, max.overlaps = Inf, max.time = 20, max.iter = 1e6, seed = 1, force = 8, ylim = c(-log10(P_DMR), NA)) +
    scale_fill_manual(values = COL, breaks = c("up", "down"), labels = c("Higher with metastasis", "Lower with metastasis"), name = NULL, guide = guide_legend(order = 1, override.aes = list(colour = "transparent", size = 2.6, alpha = 1))) +
    scale_colour_manual(values = c("In a DMR" = "black"), name = NULL, guide = guide_legend(order = 2, override.aes = list(fill = "white", size = 2.6))) +
    scale_x_continuous(limits = c(-xl, xl), expand = expansion(mult = 0.03)) +
    scale_y_continuous(limits = c(0, yl), expand = expansion(mult = c(0.01, 0.02))) +
    labs(title = SETS[[s]], subtitle = sprintf("%d carriers, %d with distant metastasis", n, k),
         x = "Methylation difference, metastasis − no metastasis (% points)", y = expression(-log[10] ~ italic(p))) +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.3), panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.5), axis.text = element_text(colour = "black"),
          plot.title = element_text(size = 12, hjust = 0), plot.subtitle = element_text(size = 9.5, colour = "grey25"), axis.title = element_text(size = 10.5), plot.margin = margin(6, 10, 6, 6),
          legend.position = "top", legend.justification = "left", legend.direction = "horizontal", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-3, 0, 1, -6), legend.box.spacing = unit(4, "pt"), legend.text = element_text(size = 9), legend.key.size = unit(0.4, "cm"), legend.spacing.x = unit(2, "pt"))
  f <- sprintf("figures/%s_%s", TAG, s); W <- 5.2; H <- 5.3
  ggsave(paste0(f, ".pdf"), p, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))
  ggsave(paste0(f, ".png"), p, width = W, height = H, dpi = 300, bg = "white")
  cat(sprintf("%s: %d CpGs | suggestive %d | hit CpGs coloured %d (in DMRs %d) | labels %d | FDR<0.05 %d\n", s, nrow(d), sum(d$pval < P_SUG), nrow(hit), sum(!is.na(hit$dmr)), nrow(lab), sum(d$fdr < 0.05)))
}
fwrite(rbindlist(labs_out), sprintf("results/%s_labels.tsv", TAG), sep = "\t")
