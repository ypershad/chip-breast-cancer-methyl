#!/usr/bin/env Rscript
# Overlap of the DNMT3A-carrier and TET2-carrier EWAS (metastasis vs no metastasis) at three per-CpG
# p thresholds. Run from the ewas/ folder:  Rscript scripts/plot_overlap_dnmt3a_tet2.R
#
# CpGs: sites with p below the threshold in each EWAS, among the CpGs tested in both. Shared CpGs are
#   split by whether the direction of the methylation difference agrees. Expected overlap by chance =
#   n1 * n2 / N; p from a hypergeometric test.
# DMRs: DSS callDMR on each EWAS with that per-CpG p threshold (other settings as in dmr_from_parts.R,
#   which used 1e-3 for the main DMR list). Two DMRs are shared when they overlap by at least 1 bp.
# Output: figures/overlap_dnmt3a_tet2_venn.pdf/.png, results/overlap_dnmt3a_tet2_counts.tsv,
#         results/overlap_dnmt3a_tet2_shared_features.tsv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(data.table); library(DSS); library(ggplot2)})
THR <- c(1e-5, 1e-4, 1e-2); COL <- c(DNMT3A = "#3B7BB5", TET2 = "#E69F00")
rd <- function(s) fread(sprintf("results/%s/genome.dml_all.tsv.gz", s), select = c("chr", "pos", "stat", "pval", "delta"))[!is.na(pval)]
a <- rd("dnmt3a"); b <- rd("tet2"); m <- merge(a, b, by = c("chr", "pos"), suffixes = c(".d", ".t")); N <- nrow(m)
cat("tested in DNMT3A", nrow(a), "| TET2", nrow(b), "| both", N, "| genome-wide correlation of test statistics", round(cor(m$stat.d, m$stat.t), 4), "\n")

dmrs <- function(x, p) {
  x <- x[order(chr, pos)]; dml <- data.frame(chr = x$chr, pos = x$pos, stat = x$stat, pvals = x$pval, fdrs = p.adjust(x$pval, "BH")); class(dml) <- c("DMLtest.multiFactor", "data.frame")
  r <- suppressWarnings(callDMR(dml, p.threshold = p)); if (is.null(r)) data.table(chr = character(), start = integer(), end = integer(), nCG = integer(), areaStat = numeric()) else as.data.table(r)[, .(chr, start, end, nCG, areaStat)]
}
cnt <- list(); shared <- list()
for (p in THR) {
  hd <- m$pval.d < p; ht <- m$pval.t < p; both <- hd & ht; conc <- both & sign(m$delta.d) == sign(m$delta.t)
  cnt[[length(cnt) + 1]] <- data.table(feature = "CpGs", threshold = p, dnmt3a_total = sum(hd), tet2_total = sum(ht), shared = sum(both), shared_same_direction = sum(conc),
    expected_by_chance = sum(hd) * sum(ht) / N, hypergeom_p = phyper(sum(both) - 1, sum(hd), N - sum(hd), sum(ht), lower.tail = FALSE))
  if (sum(both)) shared[[length(shared) + 1]] <- m[both, .(feature = "CpG", threshold = p, chr, start = pos, end = pos, dnmt3a_p = pval.d, tet2_p = pval.t, dnmt3a_delta_pct = round(100 * delta.d, 2), tet2_delta_pct = round(100 * delta.t, 2))]
  dd <- dmrs(a, p); dt <- dmrs(b, p); setkey(dt, chr, start, end)
  o <- if (nrow(dd) && nrow(dt)) foverlaps(dd, dt, by.x = c("chr", "start", "end"), nomatch = NULL) else data.table()
  nd <- if (nrow(o)) uniqueN(o[, .(chr, i.start)]) else 0L; nt <- if (nrow(o)) uniqueN(o[, .(chr, start)]) else 0L
  cnt[[length(cnt) + 1]] <- data.table(feature = "DMRs", threshold = p, dnmt3a_total = nrow(dd), tet2_total = nrow(dt), shared = nd, shared_same_direction = if (nrow(o)) uniqueN(o[sign(areaStat) == sign(i.areaStat), .(chr, i.start)]) else 0L,
    expected_by_chance = NA_real_, hypergeom_p = NA_real_, tet2_dmrs_in_shared = nt)
  if (nrow(o)) shared[[length(shared) + 1]] <- o[, .(feature = "DMR", threshold = p, chr, start = pmin(start, i.start), end = pmax(end, i.end), dnmt3a_areaStat = round(i.areaStat, 1), tet2_areaStat = round(areaStat, 1))]
  cat(sprintf("p < %g done\n", p))
}
cnt <- rbindlist(cnt, fill = TRUE); print(cnt)
fwrite(cnt, "results/overlap_dnmt3a_tet2_counts.tsv", sep = "\t")
fwrite(rbindlist(shared, fill = TRUE), "results/overlap_dnmt3a_tet2_shared_features.tsv", sep = "\t")

# ---- Venn panels: fixed-size circles (counts differ by orders of magnitude, so areas are not to scale) ----
circ <- function(x0, r = 1, n = 200) { t <- seq(0, 2 * pi, length.out = n); data.frame(x = x0 + r * cos(t), y = r * sin(t)) }
fmt <- function(v) format(v, big.mark = ",", trim = TRUE)
pd <- cnt[, .(feature, threshold, d_only = dnmt3a_total - shared, t_only = tet2_total - fifelse(feature == "DMRs", tet2_dmrs_in_shared, shared), shared, same = shared_same_direction, exp = expected_by_chance, hp = hypergeom_p)]
pd[, col := factor(sprintf("p < %s", ifelse(threshold == 1e-2, "0.01", sub("e-0", "e−", format(threshold, scientific = TRUE)))), levels = sprintf("p < %s", c("1e−5", "1e−4", "0.01")))]
pd[, row := factor(feature, levels = c("CpGs", "DMRs"))]
pd[, note := fifelse(shared == 0, "", sprintf("%s of %s same direction", fmt(same), fmt(shared)))]
pd[feature == "CpGs", note := paste0(note, ifelse(note == "", "", "\n"), sprintf("expected by chance: %s", ifelse(exp < 10, formatC(exp, format = "g", digits = 2), fmt(round(exp)))))]
cd <- rbind(cbind(circ(-0.62), g = "DNMT3A"), cbind(circ(0.62), g = "TET2"))
p <- ggplot() +
  geom_polygon(data = cd, aes(x, y, fill = g, colour = g), alpha = 0.16, linewidth = 0.7) +
  geom_text(data = pd, aes(-1.05, 0, label = fmt(d_only)), size = 4) + geom_text(data = pd, aes(1.05, 0, label = fmt(t_only)), size = 4) +
  geom_text(data = pd, aes(0, 0, label = fmt(shared)), size = 4, fontface = "bold") +
  geom_text(data = pd, aes(0, -1.28, label = note), size = 2.9, colour = "grey20", vjust = 1, lineheight = 0.95) +
  annotate("text", x = -0.62, y = 1.16, label = "DNMT3A", colour = COL[["DNMT3A"]], size = 3.5, fontface = "italic") +
  annotate("text", x = 0.62, y = 1.16, label = "TET2", colour = COL[["TET2"]], size = 3.5, fontface = "italic") +
  scale_fill_manual(values = COL, guide = "none") + scale_colour_manual(values = COL, guide = "none") +
  facet_grid(row ~ col, switch = "y") + coord_equal(xlim = c(-1.75, 1.75), ylim = c(-1.95, 1.35), expand = FALSE) +
  labs(title = "DNMT3A vs TET2 EWAS", subtitle = sprintf("Metastasis vs no metastasis; %s CpGs tested in both", fmt(N)), x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.5),
        strip.background = element_rect(fill = "grey94", colour = "grey60", linewidth = 0.5), strip.text = element_text(size = 10.5), strip.placement = "outside",
        plot.title = element_text(size = 12), plot.subtitle = element_text(size = 9.5, colour = "grey25"), panel.spacing = unit(4, "pt"), plot.margin = margin(6, 8, 6, 6))
W <- 7.6; H <- 5.6
ggsave("figures/overlap_dnmt3a_tet2_venn.pdf", p, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))
ggsave("figures/overlap_dnmt3a_tet2_venn.png", p, width = W, height = H, dpi = 300, bg = "white")

# ---- p < 0.01, four groups: each EWAS split by direction (hypo = lower with metastasis, hyper = higher) ----
# Circles sit on a ring so that each DNMT3A group overlaps both TET2 groups; the two groups of one gene cannot overlap.
sg <- function(v) ifelse(v < 0, "hypo", "hyper")
cp <- m[, .(d = ifelse(pval.d < 1e-2, sg(delta.d), NA), t = ifelse(pval.t < 1e-2, sg(delta.t), NA))]
dm_d <- dd[, .(chr, start, end, d = sg(areaStat), id = .I)]; dm_t <- dt[, .(chr, start, end, t = sg(areaStat))]; setkey(dm_t, chr, start, end)
od <- foverlaps(dm_d, dm_t, by.x = c("chr", "start", "end"), nomatch = NULL)
four <- function(ft) {
  if (ft == "CpGs") { tot <- c(table(factor(paste("DNMT3A", cp$d[!is.na(cp$d)]), levels = c("DNMT3A hypo", "DNMT3A hyper"))), table(factor(paste("TET2", cp$t[!is.na(cp$t)]), levels = c("TET2 hypo", "TET2 hyper"))))
    ov <- cp[!is.na(d) & !is.na(t), .N, by = .(d, t)]; ovd <- ov; ovt <- ov
  } else { tot <- c(table(factor(paste("DNMT3A", dm_d$d), levels = c("DNMT3A hypo", "DNMT3A hyper"))), table(factor(paste("TET2", dm_t$t), levels = c("TET2 hypo", "TET2 hyper"))))
    ovd <- od[, .(N = uniqueN(id)), by = .(d, t)]; ovt <- od[, .(N = uniqueN(paste(chr, start))), by = .(d, t)] }
  g <- CJ(d = c("hypo", "hyper"), t = c("hypo", "hyper")); g <- merge(merge(g, ovd, all.x = TRUE), ovt[, .(d, t, Nt = N)], by = c("d", "t"), all.x = TRUE); g[is.na(N), N := 0L][is.na(Nt), Nt := 0L]
  list(tot = tot, ov = g, only = c("DNMT3A hypo" = tot[["DNMT3A hypo"]] - g[d == "hypo", sum(N)], "DNMT3A hyper" = tot[["DNMT3A hyper"]] - g[d == "hyper", sum(N)],
                                   "TET2 hypo" = tot[["TET2 hypo"]] - g[t == "hypo", sum(Nt)], "TET2 hyper" = tot[["TET2 hyper"]] - g[t == "hyper", sum(Nt)]))
}
pos <- data.table(g = c("DNMT3A hypo", "TET2 hypo", "DNMT3A hyper", "TET2 hyper"), x0 = c(-0.8, 0.8, 0.8, -0.8), y0 = c(0.8, 0.8, -0.8, -0.8), gene = c("DNMT3A", "TET2", "DNMT3A", "TET2"),
                  lab = c("DNMT3A\nhypomethylated", "TET2\nhypomethylated", "DNMT3A\nhypermethylated", "TET2\nhypermethylated"))
cd4 <- rbindlist(lapply(seq_len(nrow(pos)), function(i) { t <- seq(0, 2 * pi, length.out = 240); data.table(x = pos$x0[i] + cos(t), y = pos$y0[i] + sin(t), g = pos$g[i], gene = pos$gene[i]) }))
out4 <- list()
for (ft in c("CpGs", "DMRs")) {
  f4 <- four(ft); pos$only <- fmt(f4$only[pos$g]); pos$tot <- fmt(as.integer(f4$tot[pos$g]))
  lens <- data.table(x = c(0, 0.8, 0, -0.8), y = c(0.8, 0, -0.8, 0), d = c("hypo", "hyper", "hyper", "hypo"), t = c("hypo", "hypo", "hyper", "hyper")); lens <- merge(lens, f4$ov, by = c("d", "t"))
  g4 <- ggplot() + geom_polygon(data = cd4, aes(x, y, group = g, fill = gene, colour = gene), alpha = 0.16, linewidth = 0.8) +
    geom_text(data = pos, aes(x0 * 1.55, y0 * 1.55, label = only), size = 4.6) +
    geom_text(data = lens, aes(x, y, label = fmt(N)), size = 4.6, fontface = "bold") +
    geom_text(data = pos, aes(x0 * 2.45, y0 * 2.62, label = lab, colour = gene, hjust = ifelse(x0 < 0, 0, 1)), size = 3.7, lineheight = 0.9, fontface = "italic") +
    scale_fill_manual(values = COL, guide = "none") + scale_colour_manual(values = COL, guide = "none") +
    coord_equal(xlim = c(-2.05, 2.05), ylim = c(-2.4, 2.4), expand = FALSE) + labs(title = sprintf("%s, p < 0.01", ft)) + theme_void(base_size = 11) +
    theme(plot.title = element_text(size = 12, hjust = 0, margin = margin(b = 2)), plot.margin = margin(6, 6, 6, 6))
  f <- sprintf("figures/overlap_dnmt3a_tet2_venn4_p01_%s", tolower(ft))
  ggsave(paste0(f, ".pdf"), g4, width = 4.4, height = 5.1, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))
  ggsave(paste0(f, ".png"), g4, width = 4.4, height = 5.1, dpi = 300, bg = "white")
  out4[[ft]] <- rbind(data.table(feature = ft, group = names(f4$tot), other = "total", n = as.integer(f4$tot)), data.table(feature = ft, group = names(f4$only), other = "unique", n = as.integer(f4$only)),
                      f4$ov[, .(feature = ft, group = paste("DNMT3A", d), other = paste("TET2", t), n = N)])
}
fwrite(rbindlist(out4), "results/overlap_dnmt3a_tet2_four_groups_p01.tsv", sep = "\t"); print(dcast(rbindlist(out4), group + other ~ feature, value.var = "n"))
