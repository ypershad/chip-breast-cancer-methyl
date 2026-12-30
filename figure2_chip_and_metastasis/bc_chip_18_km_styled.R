#!/usr/bin/env Rscript
# bc_chip 18 — Publication-style Kaplan-Meier curves, one PDF per panel.
#
# Same analysis set and outcome definitions as notebook 02 (bc_chip_dmfs_analysis.rds; time from
# cancer diagnosis). Each grouping is drawn for both outcomes:
#   dmfs = distant metastasis or death; met = distant metastasis only, death censored.
# CHIP panels: clone size (all CHIP), and DNMT3A / TET2 by clone size under both carrier
# definitions (top = gene of the largest clone; any = any variant in that gene). Gene panels compare
# that gene's carriers with women without CHIP; carriers of other genes are left out.
# Also: stage and receptor status.
# Output: figures/km_styled/km_<outcome>_<panel>.pdf (+ .png preview) and results/table_km_styled_summary.csv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # so the minus sign in "2−10%" is not degraded to dots
suppressPackageStartupMessages({library(dplyr); library(survival); library(ggplot2); library(cowplot)})

OUT_DIR <- Sys.getenv("BC_OUT_DIR", path.expand("~/bc_chip_local/results"))
FIG_DIR <- file.path(Sys.getenv("BC_FIG_DIR", path.expand("~/bc_chip_local/figures")), "km_styled")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
XMAX <- 15; TIMES <- seq(0, XMAX, 3)
TIME_VAR <- "dmfs_time_years"; XLAB <- "Years since cancer diagnosis"   # script 19 overrides these for the draw-anchored version
PAL <- c("grey45", "#3B7BB5", "#E69F00", "#B2457A")
YLAB <- c(dmfs = "Distant metastasis free survival", met = "Freedom from distant metastasis")

d0 <- readRDS(file.path(OUT_DIR, "bc_chip_dmfs_analysis.rds")) %>%
  mutate(ev_dmfs = dmfs_event, ev_met = as.integer(dmfs_event_type %in% c("metastasis", "metastasis first")))

# Step-shaped data for one survfit, truncated at XMAX, with a point at time 0.
km_steps <- function(fit, levs) {
  s <- summary(fit, censored = TRUE); st <- sub("^[^=]*=", "", as.character(s$strata))
  x <- data.frame(g = st, time = s$time, surv = s$surv, lo = s$lower, hi = s$upper)
  x <- bind_rows(data.frame(g = levs, time = 0, surv = 1, lo = 1, hi = 1), x) %>% filter(time <= XMAX) %>% arrange(g, time)
  x <- x %>% group_by(g) %>% group_modify(~ {            # carry the last value to XMAX; duplicate points so ribbons are steps
    z <- bind_rows(.x, data.frame(time = XMAX, surv = tail(.x$surv, 1), lo = tail(.x$lo, 1), hi = tail(.x$hi, 1)))
    n <- nrow(z); data.frame(time = c(z$time[1], rep(z$time[-1], each = 2)), surv = c(rep(z$surv[-n], each = 2), z$surv[n]),
                             lo = c(rep(z$lo[-n], each = 2), z$lo[n]), hi = c(rep(z$hi[-n], each = 2), z$hi[n])) }) %>% ungroup()
  x$g <- factor(x$g, levels = levs); x
}

summary_rows <- list()
km_panel <- function(d, var, labels, title, outcome, file) {
  d <- d[!is.na(d[[var]]), ]; d$.g <- droplevels(factor(d[[var]])); levs <- levels(d$.g); stopifnot(length(levs) == length(labels))
  d$.e <- d[[paste0("ev_", outcome)]]; d$.t <- d[[TIME_VAR]]; cols <- setNames(PAL[seq_along(levs)], levs)
  fit <- survfit(Surv(.t, .e) ~ .g, data = d)
  lr <- survdiff(Surv(.t, .e) ~ .g, data = d); p <- pchisq(lr$chisq, length(levs) - 1, lower.tail = FALSE)
  ptxt <- if (p < 1e-4) "p < 0.0001" else paste0("p = ", formatC(p, format = "f", digits = if (p < 0.01) 4 else if (p < 0.1) 3 else 2))
  n <- as.integer(table(d$.g)); leg <- setNames(sprintf("%s (n=%d)", labels, n), levs)
  st <- km_steps(fit, levs)
  p1 <- ggplot(st, aes(time, surv, colour = g, fill = g)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.7) +
    annotate("text", x = XMAX * 0.985, y = 0.37, label = ptxt, hjust = 1, size = 3.6) +
    scale_colour_manual(values = cols, labels = leg, name = NULL) + scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = TIMES, limits = c(-0.9, XMAX + 0.9), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1.02), expand = expansion(mult = c(0.03, 0)), labels = function(x) sprintf("%.2f", x)) +
    labs(x = XLAB, y = YLAB[[outcome]], title = title) +
    theme_bw(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey93", linewidth = 0.3), panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.5), axis.text = element_text(colour = "black"),
          plot.title = element_text(size = 12, hjust = 0), plot.title.position = "panel",
          legend.position = c(0.03, 0.05), legend.justification = c(0, 0), legend.key.height = unit(0.42, "cm"), legend.key.width = unit(0.75, "cm"),
          legend.text = element_text(size = 9.5), legend.margin = margin(3, 6, 3, 5),
          legend.background = element_rect(fill = "white", colour = "grey55", linewidth = 0.4), plot.margin = margin(6, 10, 2, 6))
  sm <- summary(fit, times = TIMES, extend = TRUE)
  rt <- data.frame(g = factor(sub("^[^=]*=", "", as.character(sm$strata)), levels = levs), time = sm$time, n = sm$n.risk)
  rt$y <- length(levs) + 1 - as.integer(rt$g); bands <- data.frame(g = factor(levs, levels = levs), y = rev(seq_along(levs)))
  p2 <- ggplot(rt, aes(time, y)) +
    geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5, fill = g), alpha = 0.13, inherit.aes = FALSE) +
    geom_text(aes(label = n), size = 3.3) +
    annotate("text", x = -0.9, y = length(levs) + 1, label = "Number at risk", hjust = 0, size = 3.3) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = TIMES, limits = c(-0.9, XMAX + 0.9), expand = c(0, 0)) +
    scale_y_continuous(breaks = bands$y, labels = labels[match(bands$g, levs)], limits = c(0.5, length(levs) + 1.5), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_void(base_size = 11) +
    theme(plot.margin = margin(0, 10, 6, 6))
  p2 <- p2 + theme(axis.text.y = element_text(colour = unname(cols[levs]), size = 9.5, hjust = 1, margin = margin(r = 4)))
  g <- plot_grid(p1, p2, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 0.13 + 0.075 * length(levs)))
  W <- 6; H <- 4.9 + 0.12 * (length(levs) - 3)
  ggsave(file.path(FIG_DIR, paste0(file, ".pdf")), g, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))   # quartz: keeps the true minus sign
  ggsave(file.path(FIG_DIR, paste0(file, ".png")), g, width = W, height = H, dpi = 200, bg = "white")
  ev <- tapply(d$.e, d$.g, sum); s10 <- summary(fit, times = 10, extend = TRUE)
  summary_rows[[length(summary_rows) + 1]] <<- data.frame(file = file, outcome = outcome, panel = title, group = labels, n = n, events = as.integer(ev),
    surv_10y = round(s10$surv, 3), ci_lo = round(s10$lower, 3), ci_hi = round(s10$upper, 3), logrank_p = signif(p, 3))
  cat(sprintf("%-28s n=%d  events=%d  log-rank %s\n", file, nrow(d), sum(d$.e), ptxt))
}

VAF <- c("No CHIP", "VAF 2−10%", "VAF >10%")
run_all <- function(d0, tag = "") for (o in c("dmfs", "met")) {
  km_panel(d0, "vaf_cat",            VAF, "ALL CHIP", o, sprintf(paste0("km_", tag, "%s_all_chip"), o))
  km_panel(d0, "vaf_cat_dnmt3a",     VAF, "DNMT3A",   o, sprintf(paste0("km_", tag, "%s_dnmt3a_top_variant"), o))
  km_panel(d0, "vaf_cat_dnmt3a_any", VAF, "DNMT3A",   o, sprintf(paste0("km_", tag, "%s_dnmt3a_any_variant"), o))
  km_panel(d0, "vaf_cat_tet2",       VAF, "TET2",     o, sprintf(paste0("km_", tag, "%s_tet2_top_variant"), o))
  km_panel(d0, "vaf_cat_tet2_any",   VAF, "TET2",     o, sprintf(paste0("km_", tag, "%s_tet2_any_variant"), o))
  km_panel(d0, "stage",    c("Stage 0 (DCIS)", "Stage I", "Stage II", "Stage III"), "STAGE", o, sprintf(paste0("km_", tag, "%s_stage"), o))
  km_panel(d0, "receptor", c("HR+", "HER2+", "TNBC"), "RECEPTOR STATUS", o, sprintf(paste0("km_", tag, "%s_receptor"), o))
}
if (!exists("KM_LIB_ONLY")) {
  run_all(d0)
  write.csv(bind_rows(summary_rows), file.path(OUT_DIR, "table_km_styled_summary.csv"), row.names = FALSE)
  cat("wrote", length(summary_rows), "panels to", FIG_DIR, "\n")
}
