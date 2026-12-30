#!/usr/bin/env Rscript
# Main-text clock figure: case-control odds ratio per SD of age acceleration, entire cohort and CHIP carriers as two points per clock.
# Full covariate model from clocks_association_12182026.R (age, stage, receptor, cell fractions, largest-clone VAF; project term in the entire cohort).
# Run from ewas/. Output: figures/clocks_12182026_main_case_control.pdf/.png
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid)})
MODEL <- "full"
r <- fread("results_12182026/clocks/clock_metastasis_by_group.tsv")[grepl("OR", design) & model == MODEL & set %in% c("cohort", "all")]
G <- list(list(lab = "Later-generation\nclocks (2nd/3rd)", clocks = c("GrimAge2", "PhenoAge", "DunedinPACE"), line = "#D98A2B", fill = "#F7EADB"),
          list(lab = "First-generation\nclocks", clocks = c("Hannum", "Horvath", "SkinBlood"), line = "#2F5FA8", fill = "#E6EDF6"),
          list(lab = "Other aging\nbiomarker", clocks = "DNAmTL", line = "#7A7A7A", fill = "#EDEDED"))
GAP <- 0.42; PAD <- 0.62; OFF <- 0.2; y <- 0; pos <- list(); box <- list()
for (g in G) { top <- y + PAD; for (k in g$clocks) { pos[[k]] <- y; y <- y - 1 }; bot <- y + 1 - PAD
  box[[length(box) + 1]] <- data.table(lab = g$lab, line = g$line, fill = g$fill, top = top, bot = bot); y <- y - GAP - 2 * PAD + 1 }
box <- rbindlist(box); r[, yc := unlist(pos)[clock] + ifelse(set == "cohort", OFF, -OFF)][, sig := p < 0.05]
r[, txt := sprintf("%.2f [%.2f\u2013%.2f]", estimate, ci_lo, ci_hi)]
XL <- log(0.6); XR <- log(3.2); B0 <- -2.25; B1 <- -1.42; NAMEX <- XL - 0.1; TX <- XR + 0.1; BR <- TX + 1.0
rr <- function(x0, x1, y0, y1, fill, col, lwd = 1.1) annotation_custom(roundrectGrob(r = unit(5, "pt"), gp = gpar(fill = fill, col = col, lwd = lwd)), xmin = x0, xmax = x1, ymin = y0, ymax = y1)
ticks <- c(0.8, 1, 1.5, 2, 3); ax <- min(box$bot) - 0.3; ytop <- max(box$top)
n <- unique(r[, .(set, n, events)]); nl <- function(s) sprintf("%d metastasis / %d", n[set == s]$events, n[set == s]$n)
p <- ggplot() + theme_void()
for (i in seq_len(nrow(box))) { b <- box[i]
  p <- p + rr(B0, BR, b$bot, b$top, "#FDFDFD", NA) + rr(B0, B1 + 0.2, b$bot, b$top, b$fill, NA) + annotate("rect", xmin = B1 - 0.15, xmax = B1, ymin = b$bot, ymax = b$top, fill = b$fill) +
    annotate("rect", xmin = B1, xmax = B1 + 0.25, ymin = b$bot + 0.02, ymax = b$top - 0.02, fill = "#FDFDFD") + rr(B0, BR, b$bot, b$top, NA, b$line, 1.3) +
    annotate("text", x = (B0 + B1) / 2, y = (b$bot + b$top) / 2, label = b$lab, size = 3.5, lineheight = 0.95) }
cl <- data.table(clock = names(pos), y = unlist(pos))
p <- p + geom_segment(data = cl, aes(x = XL, xend = XR, y = y, yend = y), colour = "grey90", linewidth = 0.3) +
  annotate("segment", x = 0, xend = 0, y = ax, yend = ytop, linetype = 2, colour = "grey40", linewidth = 0.4) +
  geom_text(data = cl, aes(x = NAMEX, y = y, label = clock), hjust = 1, size = 3.7) +
  geom_errorbarh(data = r, aes(xmin = log(ci_lo), xmax = log(ci_hi), y = yc), height = 0.16, linewidth = 0.55) +
  geom_point(data = r, aes(x = log(estimate), y = yc, fill = sig, shape = set), size = 2.9, colour = "black", stroke = 0.35) +
  geom_text(data = r, aes(x = TX, y = yc, label = txt), hjust = 0, size = 3.15) +
  scale_fill_manual(values = c(`TRUE` = "#D6402B", `FALSE` = "#2B55B3"), guide = "none") + scale_shape_manual(values = c(cohort = 21, all = 23), guide = "none") +
  annotate("segment", x = XL, xend = XR, y = ax, yend = ax, linewidth = 0.4) + annotate("segment", x = log(ticks), xend = log(ticks), y = ax, yend = ax - 0.12, linewidth = 0.4) +
  annotate("text", x = log(ticks), y = ax - 0.42, label = sprintf("%.1f", ticks), size = 3.2) +
  annotate("text", x = (XL + XR) / 2, y = ax - 0.95, label = "Odds ratio per SD of age acceleration (95% CI)", size = 3.4) +
  annotate("point", x = c(XL - 0.75, XL + 1.02), y = ytop + 0.5, shape = c(21, 23), size = 2.9, fill = "grey55", stroke = 0.35) +
  annotate("text", x = c(XL - 0.75, XL + 1.02) + 0.09, y = ytop + 0.5, label = c(paste0("Entire cohort (", nl("cohort"), ")"), paste0("CHIP (", nl("all"), ")")), hjust = 0, size = 3.15) +
  coord_cartesian(xlim = c(B0, BR), ylim = c(ax - 1.1, ytop + 0.75), expand = FALSE, clip = "off") + theme(plot.margin = margin(6, 6, 6, 6))
W <- 6.6; H <- 4.6
ggsave("figures/clocks_12182026_main_case_control.pdf", p, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))
ggsave("figures/clocks_12182026_main_case_control.png", p, width = W, height = H, dpi = 300, bg = "white")
print(r[, .(clock, set, n, events, txt, p = signif(p, 2))])
