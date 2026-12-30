#!/usr/bin/env Rscript
# CpG volcano plots for the metastasis EWASes on the 12182026 objects: entire cohort, controls only, all CHIP, DNMT3A, TET2.
# Run from the ewas/ folder:  Rscript scripts/plot_volcano_12182026.R
# Same selection rules as plot_volcano_styled.R (coloured = p < 1e-5 or in a DSS DMR with p < 1e-3; outlined = in a DMR;
# one label per gene, DMR lead CpGs first, up to MAX_LABELS), drawn in the manuscript panel style: blue = lower and
# orange = higher methylation with metastasis, red = labelled CpGs outside DMRs, "hypomethylation" / "hypermethylation" tags.
# The hit screen has not been rerun on these results, so no CpG is screened out.
# Output: figures/volcano_12182026_<set>.pdf / .png, results_12182026/volcano_12182026_labels.tsv
MAIN_RUN_ID <- Sys.getenv("BC_MAIN_RUN_ID", "MAIN_RUN")  # label of the main sequencing run in the phenotype file (project column); set to your own
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel); library(ggrastr)})
GTF <- Sys.getenv("BC_GTF", path.expand("~/Downloads/gencode.v48.annotation.gtf.gz"))
SETS <- list(cohort = "ENTIRE COHORT", controls = "CONTROLS ONLY", all = "ALL CHIP", dnmt3a = "DNMT3A", tet2 = "TET2")
RES <- "results_12182026"
MAX_LABELS <- 16; P_SUG <- 1e-5; P_DMR <- 1e-3
TAG <- "volcano_12182026"
COL <- c(up = "#E69F00", down = "#3B7BB5", ns = "grey72", top = "#D6402B")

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
ph <- fread("pheno_analysis_12182026.tsv"); labs_out <- list()

for (s in names(SETS)) {
  d <- fread(sprintf("%s/%s/genome.dml_all.tsv.gz", RES, s), select = c("chr", "pos", "pval", "delta", "fdr"))[!is.na(pval) & !is.na(delta)]
  d[, x := 100 * delta][, y := -log10(pval)]
  dmr <- fread(sprintf("%s/%s/genome.dmr_all.tsv", RES, s))[, .(chr, start, end, dmr = paste0(chr, ":", start, "-", end))]; setkey(dmr, chr, start, end)
  cand <- d[pval < P_DMR][, `:=`(start = pos, end = pos)]
  o <- foverlaps(cand, dmr, by.x = c("chr", "start", "end"), nomatch = NULL)[, .(chr, pos, dmr)]; cand <- merge(cand, o, by = c("chr", "pos"), all.x = TRUE)
  hit <- cand[pval < P_SUG | !is.na(dmr)]; hit[, dir := ifelse(x > 0, "up", "down")]
  oa <- foverlaps(hit[, .(chr, start, end, pos)], ann, by.x = c("chr", "start", "end"), nomatch = NULL)[, .(chr, pos, label)]; oa <- oa[!duplicated(paste(chr, pos))]
  hit <- merge(hit, oa, by = c("chr", "pos"), all.x = TRUE); hit[label == "intergenic", label := NA]
  hit[is.na(label), label := gene_of(chr, pos)]
  hit[, label := sub("^near ", "", label)]
  lab <- hit[!is.na(label)][order(pval)][!duplicated(label)]
  lab <- rbind(lab[!is.na(dmr)][seq_len(min(.N, MAX_LABELS %/% 2))], head(lab[is.na(dmr) & pval < P_SUG], MAX_LABELS - min(sum(!is.na(lab$dmr)), MAX_LABELS %/% 2)))
  labs_out[[s]] <- lab[order(pval), .(set = s, chr, pos, gene = label, in_dmr = !is.na(dmr), delta_pct = round(x, 2), p = signif(pval, 3), fdr = signif(fdr, 3))]
  hit[, top := paste(chr, pos) %in% lab[is.na(dmr), paste(chr, pos)]]

  xl <- ceiling(max(abs(d$x)) * 1.05 / 5) * 5; yl <- max(d$y) * 1.12
  bg <- d[!paste(chr, pos) %in% paste(hit$chr, hit$pos)]
  tag <- function(x, lab, fill, hj) annotate("label", x = x, y = yl * 0.975, label = lab, hjust = hj, size = 3.1, fill = fill, colour = "black",
                                         label.r = unit(0.25, "lines"), label.padding = unit(0.25, "lines"), label.size = 0)
  p <- ggplot() +
    rasterise(geom_point(data = bg, aes(x, y), colour = COL[["ns"]], size = 0.35, alpha = 0.5, stroke = 0), dpi = 600, dev = "ragg_png") +
    geom_hline(yintercept = -log10(P_SUG), linetype = 2, colour = "grey40", linewidth = 0.35) +
    annotate("text", x = xl, y = -log10(P_SUG), label = "p = 1e-5", hjust = 1, vjust = -0.5, size = 3, colour = "grey20") +
    geom_point(data = hit[is.na(dmr) & !top], aes(x, y, colour = dir), size = 1.1, alpha = 0.95, show.legend = FALSE) +
    geom_point(data = hit[is.na(dmr) & top], aes(x, y), colour = COL[["top"]], size = 1.2, show.legend = FALSE) +
    geom_point(data = hit[!is.na(dmr)], aes(x, y, fill = dir), shape = 21, colour = "#1B2A49", size = 1.9, stroke = 0.6, show.legend = FALSE) +
    geom_text_repel(data = rbind(lab[, .(x, y, label)], hit[!paste(chr, pos) %in% paste(lab$chr, lab$pos), .(x, y, label = "")]), aes(x, y, label = label), size = 3, colour = "black", min.segment.length = 0, segment.size = 0.3, segment.colour = "black",
                    box.padding = 0.7, point.padding = 0.45, force_pull = 0.1, max.overlaps = Inf, max.time = 40, max.iter = 2e6, seed = 1, force = 25, bg.color = "white", bg.r = 0.12, ylim = c(-log10(P_DMR), yl * 0.92)) +
    tag(-xl, "hypomethylation", "#A9C7EA", 0) + tag(xl, "hypermethylation", "#F7D774", 1) +
    scale_fill_manual(values = COL) + scale_colour_manual(values = COL) +
    scale_x_continuous(limits = c(-xl, xl), expand = expansion(mult = 0.04)) +
    scale_y_continuous(limits = c(0, yl), expand = expansion(mult = c(0.005, 0.01))) +
    labs(title = SETS[[s]], x = "Methylation Difference in Metastasis (%)", y = expression(-log[10] * italic(p))) +
    theme_bw(base_size = 12) +
    theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.3), panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6), axis.text = element_text(colour = "black", size = 11),
          plot.title = element_text(size = 12, hjust = 0, margin = margin(b = 3)), axis.title = element_text(size = 12), plot.margin = margin(6, 10, 6, 6))
  f <- sprintf("figures/%s_%s", TAG, s); W <- 4.6; H <- 4.8
  ggsave(paste0(f, ".pdf"), p, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))
  ggsave(paste0(f, ".png"), p, width = W, height = H, dpi = 300, bg = "white")
  keep <- if (s %in% c("cohort", "controls")) ph[[paste0("disc_", s)]] else ph[[paste0("disc_", s)]] & ph$project == MAIN_RUN_ID; n <- sum(keep); k <- sum(ph$met_event[keep])
  cat(sprintf("%s: %d women, %d metastasis | %d CpGs | p<1e-5 %d | coloured %d (in DMRs %d) | labels %d | FDR<0.05 %d\n", s, n, k, nrow(d), sum(d$pval < P_SUG), nrow(hit), sum(!is.na(hit$dmr)), nrow(lab), sum(d$fdr < 0.05, na.rm = TRUE)))
}
fwrite(rbindlist(labs_out), sprintf("%s/%s_labels.tsv", RES, TAG), sep = "\t")
