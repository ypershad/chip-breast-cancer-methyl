#!/usr/bin/env Rscript
# bc_chip 42 — Sensitivity analysis: CHIP and metastasis / DMFS stratified by age at blood draw (< 50 vs >= 50 years).
# Same set and model as script 21 (follow-up from the draw; Cox model adjusted for age at draw, years from diagnosis to draw, stage,
# receptor; reference = women without CHIP). Exposures: any CHIP; largest clone VAF > 10% (from the three-level model no CHIP / 2-10% /
# > 10%); DNMT3A (any DNMT3A variant vs no CHIP, other carriers dropped).
# Rows: overall, < 50, >= 50. Stratum estimates come from models fitted within each age group (age at draw still adjusted inside it).
# Interaction P: Wald test of exposure x age group in the whole cohort. Also reported in the table: interaction with age as a continuous
# variable (per 10 years), and the overall hazard ratio with age modelled as a 4-df natural spline instead of linearly.
# Output: results/table_forest_age_stratified.csv, figures/forest_age_stratified_<met|dmfs>.{pdf,png}
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(dplyr); library(survival); library(splines); library(ggplot2); library(data.table)})
OUT_DIR <- path.expand("~/bc_chip_local/results"); FIG_DIR <- path.expand("~/bc_chip_local/figures"); YEAR <- 365.25
draws <- fread(path.expand("~/bc_chip_local/data/sample_draw_dates.csv"), select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>% transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>% filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
d0 <- readRDS(file.path(OUT_DIR, "bc_chip_dmfs_analysis.rds")) %>% mutate(GRID = as.character(GRID)) %>% inner_join(draws, by = "GRID") %>%
  mutate(t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR, time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR, nochip = vaf_cat == "No CHIP", ev_dmfs = dmfs_event, ev_met = as.integer(dmfs_event_type %in% c("metastasis", "metastasis first"))) %>%
  filter(time_from_draw > 0, !is.na(stage), !is.na(receptor)) %>% mutate(old = as.integer(age_at_draw >= 50), age10 = age_at_draw / 10)
cat("vaf_cat levels:", paste(levels(factor(d0$vaf_cat)), collapse = " | "), "\n"); big <- grep(">", levels(factor(d0$vaf_cat)), value = TRUE); stopifnot(length(big) == 1)
cat("women:", nrow(d0), "| < 50:", sum(!d0$old), "| >= 50:", sum(d0$old), "\n")
# exposure coding: x = 0 no CHIP, 1 exposure of interest, 2 other carriers kept in the model as their own level (VAF 2-10%), NA dropped
EXPO <- list(`Any CHIP` = function(d) ifelse(d$nochip, 0, 1), `VAF >10%` = function(d) ifelse(d$nochip, 0, ifelse(d$vaf_cat == big, 1, 2)), DNMT3A = function(d) ifelse(d$nochip, 0, ifelse(coalesce(d$dnmt3a_any, 0L) == 1, 1, NA)))
COV <- "entry_years + stage + receptor"; OUTC <- c(met = "Distant Metastasis", dmfs = "Distant Metastasis-Free Survival"); R <- list()
hr <- function(f, d, term) { s <- summary(coxph(as.formula(f), d)); c(HR = s$conf.int[term, 1], lo = s$conf.int[term, 3], hi = s$conf.int[term, 4], p = s$coefficients[term, 5]) }
for (o in names(OUTC)) for (e in names(EXPO)) { d <- d0; d$ev <- d[[paste0("ev_", o)]]; d$x <- factor(EXPO[[e]](d)); d <- d[!is.na(d$x), ]
  base <- paste("Surv(time_from_draw, ev) ~ x + age_at_draw +", COV)
  pint  <- summary(coxph(as.formula(paste("Surv(time_from_draw, ev) ~ x * old + age_at_draw +", COV)), d))$coefficients["x1:old", 5]
  pcont <- summary(coxph(as.formula(paste("Surv(time_from_draw, ev) ~ x * age10 +", COV)), d))$coefficients["x1:age10", 5]
  spl <- hr(paste("Surv(time_from_draw, ev) ~ x + ns(age_at_draw, 4) +", COV), d, "x1")
  for (a in c("Overall", "< 50 years", "≥ 50 years")) { k <- if (a == "Overall") d else d[d$old == (a != "< 50 years"), ]; k <- droplevels(k); h <- tryCatch(hr(base, k, "x1"), error = function(z) c(HR = NA, lo = NA, hi = NA, p = NA))
    R[[length(R) + 1]] <- data.frame(outcome = o, exposure = e, age = a, n_exposed = sum(k$x == 1), events_exposed = sum(k$ev[k$x == 1]), n_ref = sum(k$x == 0), events_ref = sum(k$ev[k$x == 0]), t(h),
      p_int_age50 = if (a == "Overall") pint else NA, p_int_age_continuous = if (a == "Overall") pcont else NA, HR_spline_age = if (a == "Overall") spl[["HR"]] else NA, lo_spline = if (a == "Overall") spl[["lo"]] else NA, hi_spline = if (a == "Overall") spl[["hi"]] else NA) } }
R <- bind_rows(R); write.csv(R %>% mutate(across(where(is.double), ~ signif(.x, 3))), file.path(OUT_DIR, "table_forest_age_stratified.csv"), row.names = FALSE)
options(width = 220); print(R %>% mutate(across(c(HR, lo, hi, HR_spline_age, lo_spline, hi_spline), ~ round(.x, 2)), across(c(p, p_int_age50, p_int_age_continuous), ~ signif(.x, 2))), row.names = FALSE)

for (o in names(OUTC)) { r <- R %>% filter(outcome == o) %>% group_by(exposure) %>% mutate(pi = first(p_int_age50)) %>% ungroup() %>%
    mutate(sec = factor(sprintf("%s\nP int. = %s", exposure, formatC(signif(pi, 2), format = "g")), unique(sprintf("%s\nP int. = %s", exposure, formatC(signif(pi, 2), format = "g")))), row = factor(age, rev(c("Overall", "< 50 years", "≥ 50 years"))),
           sig = ifelse(p < 0.05, "yes", "no"), txt = sprintf("%.2f [%.2f−%.2f]", HR, lo, hi), cnt = sprintf("%d / %s", events_exposed, format(n_exposed, big.mark = ",")))
  XMIN <- 0.25; XMAX <- 16; TX <- XMAX * 1.25; CX <- XMAX * 9; RIGHT <- XMAX * 15
  hd <- data.frame(sec = factor(levels(r$sec)[1], levels(r$sec)), x = c(TX, CX), lab = c("HR [95% CI]", paste0(c(met = "metastases", dmfs = "events")[[o]], " / carriers")))
  p <- ggplot(r, aes(HR, row)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) + geom_errorbarh(aes(xmin = pmax(lo, XMIN), xmax = pmin(hi, XMAX)), height = 0.25, linewidth = 0.8, colour = "black") +
    geom_point(aes(colour = sig, shape = age == "Overall"), size = 3.5) + geom_text(aes(x = TX, label = txt, fontface = ifelse(sig == "yes", "bold", "plain")), hjust = 0, size = 3.3) + geom_text(aes(x = CX, label = cnt), hjust = 0.5, size = 3.3, colour = "grey20") +
    geom_text(data = hd, aes(x = x, y = Inf, label = lab, hjust = ifelse(x == TX, 0, 0.5)), vjust = -0.7, size = 3.3, fontface = "bold", inherit.aes = FALSE) +
    scale_colour_manual(values = c(yes = "#E41A1C", no = "#2B4FD8"), guide = "none") + scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") + scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8, 16), labels = as.character(c(0.25, 0.5, 1, 2, 4, 8, 16)), limits = c(XMIN, RIGHT), expand = expansion(mult = 0.02)) + coord_cartesian(clip = "off") +
    facet_grid(sec ~ ., scales = "free_y", space = "free_y", switch = "y") + labs(title = OUTC[[o]], subtitle = "By age at blood draw; reference = no CHIP in the same age group", x = "Adjusted hazard ratio (95% CI), log scale", y = NULL) + theme_minimal(base_size = 12) +
    theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"), axis.text = element_text(colour = "black", size = 11),
      axis.title.x = element_text(size = 11, hjust = 0.1), plot.title = element_text(hjust = 0.5, size = 13), plot.subtitle = element_text(hjust = 0.5, size = 10, colour = "grey25", margin = margin(b = 22)), plot.margin = margin(8, 12, 6, 8), strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 10, hjust = 1), panel.spacing.y = unit(10, "pt"))
  f <- file.path(FIG_DIR, paste0("forest_age_stratified_", o)); quartz(type = "pdf", file = paste0(f, ".pdf"), width = 9.2, height = 4.6); print(p); invisible(dev.off()); quartz(type = "png", file = paste0(f, ".png"), width = 9.2, height = 4.6, dpi = 300, bg = "white"); print(p); invisible(dev.off()) }
