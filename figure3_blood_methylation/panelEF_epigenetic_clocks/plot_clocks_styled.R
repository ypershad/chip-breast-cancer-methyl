#!/usr/bin/env Rscript
# Publication-style clock figures. Run from ewas/ after clocks_association.R and clocks_chemo_analysis.R.
#   figures/clocks_styled_distributions.pdf  GrimAge2 and DunedinPACE age acceleration by metastasis timing,
#                                            by chemotherapy before the draw, and by time since the last chemotherapy
#   figures/clocks_styled_forest.pdf         all seven clocks: case-control odds ratio and prospective hazard ratio (all CHIP carriers)
#   figures/clocks_styled_forest_chemo.pdf   GrimAge2 and DunedinPACE: the same associations adjusted for / restricted on chemotherapy
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(cowplot)})
qz <- function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)
save2 <- function(f, p, w, h) { ggsave(paste0(f, ".pdf"), p, width = w, height = h, device = qz); ggsave(paste0(f, ".png"), p, width = w, height = h, dpi = 300, bg = "white") }
THEME <- theme_bw(base_size = 11) + theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.3), panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.5), axis.text = element_text(colour = "black"), plot.title = element_text(size = 11.5), plot.margin = margin(6, 8, 4, 6))
GREY <- "grey45"; BLUE <- "#3B7BB5"; ORANGE <- "#E69F00"; MAG <- "#B2457A"

# ---- distributions ----
d <- fread("results/clocks/clock_chemo_sample_table.tsv"); x <- d[disc_all == TRUE]
x[, g1 := factor(met_timing, c("No metastasis", "Metastasis after draw", "Metastasis before draw"), c("No\nmetastasis", "Metastasis\nafter draw", "Metastasis\nbefore draw"))]
x[, g2 := factor(paste(ifelse(chemo == 1, "Chemo", "No chemo"), ifelse(met_event == 1, "Met", "No met")), c("No chemo No met", "No chemo Met", "Chemo No met", "Chemo Met"))]
d[, g3 := factor(chemo_time, c("None", "<1 y", "1−5 y", "≥5 y"))]
YL <- c(raw_GrimAge2 = "GrimAge2 acceleration (years)", raw_DunedinPACE = "DunedinPACE acceleration")
pw <- function(v, g, a, b) { p <- wilcox.test(v[g == a], v[g == b])$p.value; if (p < 0.001) sprintf("p = %.1e", p) else sprintf("p = %.3f", p) }
panel <- function(dat, yv, gv, cols, title, xlab = NULL, comps = list(), xlabs = NULL) {
  dat <- dat[!is.na(get(gv))]; n <- dat[, .N, by = gv][order(get(gv))]; lv <- levels(dat[[gv]]); lb <- if (is.null(xlabs)) lv else xlabs
  rng <- range(dat[[yv]]); step <- diff(rng) * 0.085; top <- rng[2]
  p <- ggplot(dat, aes(.data[[gv]], .data[[yv]], colour = .data[[gv]], fill = .data[[gv]])) + geom_hline(yintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.35) +
    geom_violin(alpha = 0.13, linewidth = 0.4, width = 0.85, scale = "width") + geom_jitter(width = 0.13, size = 0.55, alpha = 0.45, stroke = 0) +
    geom_boxplot(width = 0.2, outlier.shape = NA, fill = "white", alpha = 0.9, linewidth = 0.45) +
    scale_colour_manual(values = cols, guide = "none") + scale_fill_manual(values = cols, guide = "none") +
    scale_x_discrete(labels = paste0(lb, "\n(n=", n$N, ")")) + labs(title = title, x = xlab, y = YL[[yv]]) + THEME + theme(axis.text.x = element_text(size = 8.6, lineheight = 0.9))
  for (i in seq_along(comps)) { a <- comps[[i]][1]; b <- comps[[i]][2]; y <- top + step * i
    p <- p + annotate("segment", x = a, xend = b, y = y, yend = y, linewidth = 0.35) + annotate("text", x = (a + b) / 2, y = y + step * 0.38, label = pw(dat[[yv]], as.integer(dat[[gv]]), a, b), size = 2.8) }
  p + scale_y_continuous(expand = expansion(mult = c(0.04, 0.07)))
}
rows <- lapply(names(YL), function(yv) { first <- yv == "raw_GrimAge2"
  plot_grid(panel(x, yv, "g1", c(GREY, BLUE, ORANGE), if (first) "Timing of metastasis" else "", comps = list(c(1, 2), c(1, 3))),
            panel(x, yv, "g2", c(GREY, ORANGE, GREY, ORANGE), if (first) "Chemotherapy before draw" else "", comps = list(c(1, 2), c(3, 4)), xlabs = c("No chemo\nno met.", "No chemo\nmetastasis", "Chemo\nno met.", "Chemo\nmetastasis")),
            panel(d, yv, "g3", c(GREY, MAG, MAG, MAG), if (first) "Years since last chemotherapy" else "", comps = list(c(1, 2), c(1, 3), c(1, 4))), nrow = 1, align = "h", axis = "tb", rel_widths = c(0.9, 1.1, 1.1)) })
save2("figures/clocks_styled_distributions", plot_grid(plotlist = rows, ncol = 1), 10.2, 7.4)

# ---- forest helpers ----
forest <- function(r, title, xlab, ylev) {
  r <- copy(r); r[, lab := factor(lab, rev(ylev))][, sig := p < 0.05][, txt := sprintf("%.2f [%.2f−%.2f]", estimate, ci_lo, ci_hi)]; hi <- max(r$ci_hi); lo <- min(r$ci_lo, 0.8)
  ggplot(r, aes(estimate, lab)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.28, linewidth = 0.75) + geom_point(aes(colour = sig), size = 3.1) +
    geom_text(aes(x = ci_hi * 1.07, label = txt), hjust = 0, size = 3.1) + scale_colour_manual(values = c(`TRUE` = "#E41A1C", `FALSE` = "#2B4FD8"), guide = "none") +
    scale_x_log10(breaks = c(0.5, 0.8, 1, 1.5, 2, 3, 4), limits = c(lo * 0.95, hi * 2.1), expand = expansion(mult = 0.02)) + labs(title = title, x = xlab, y = NULL) +
    theme_minimal(base_size = 11.5) + theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"), axis.text = element_text(colour = "black", size = 10.5), axis.title.x = element_text(size = 10.5),
      plot.title = element_text(hjust = 0.5, size = 12), plot.margin = margin(8, 10, 6, 8))
}
a <- fread("results/clocks/clock_metastasis_association.tsv")[set == "all"]; a[, lab := clock]; lv <- c("GrimAge2", "DunedinPACE", "Hannum", "PhenoAge", "Horvath", "SkinBlood", "DNAmTL")
cc <- a[grepl("case-control", model)]; pr <- a[grepl("prospective", model)]
f1 <- plot_grid(forest(cc, sprintf("Metastasis, case-control (%d / %d)", cc$events[1], cc$n[1]), "Odds ratio per SD of age acceleration (95% CI)", lv),
                forest(pr, sprintf("Metastasis after draw (%d / %d)", pr$events[1], pr$n[1]), "Hazard ratio per SD of age acceleration (95% CI)", lv) + theme(axis.text.y = element_blank()), nrow = 1, rel_widths = c(1.22, 1), align = "h")
save2("figures/clocks_styled_forest", f1, 9.6, 4.3)

m <- fread("results/clocks/clock_chemo_models.tsv")[question != "acceleration by chemotherapy"]; m[, lab := sprintf("%s (%d / %d)", model, events, n)]
ps <- lapply(c("GrimAge2", "DunedinPACE"), function(k) lapply(c("case-control", "prospective"), function(q) { r <- m[clock == k & question == q]
  forest(r, sprintf("%s, %s", k, ifelse(q == "case-control", "case-control", "metastasis after draw")), ifelse(q == "case-control", "Odds ratio per SD (95% CI)", "Hazard ratio per SD (95% CI)"), r$lab) + theme(axis.text.y = element_text(size = 9.3), plot.title = element_text(size = 11.5)) }))
f2 <- plot_grid(plotlist = unlist(ps, recursive = FALSE), ncol = 2, align = "hv", axis = "lr", rel_heights = c(1, 1))
save2("figures/clocks_styled_forest_chemo", f2, 12.6, 6.4)
cat("done\n")
