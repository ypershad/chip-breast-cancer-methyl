#!/usr/bin/env Rscript
# bc_chip 17b — sensitivity analysis for notebook 17: CHIP by time since therapy with MUTUALLY EXCLUSIVE exposure groups.
# Reference = neither chemotherapy nor endocrine therapy before the draw. Three exposed groups, each compared with that reference only:
#   chemotherapy only  (clock: years from the LAST chemotherapy day to the draw)
#   endocrine only     (clock: years from the FIRST endocrine day to the draw)
#   both               (both clocks must be at least the lag)
# Everything else (analysis set, drug classes, lags, adjustment, minimum counts) is as in notebook 17; no adjustment for the other
# treatment is needed because the groups do not overlap. The setup block below is copied from notebook 17.
# Output: results/table_chip_by_time_chemo_endocrine_exclusive.csv, figures/chip_by_time_chemo_endocrine_exclusive.pdf/.png
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(data.table); library(splines); library(ggplot2); library(grid); library(gridExtra)})

DATA_DIR <- Sys.getenv("BC_DATA_DIR", path.expand("~/Downloads"))
OUT_DIR  <- Sys.getenv("BC_OUT_DIR", path.expand("~/bc_chip_local/results"))
FIG_DIR  <- Sys.getenv("BC_FIG_DIR", path.expand("~/bc_chip_local/figures"))
DRAW_CSV       <- Sys.getenv("BC_DRAW_CSV", file.path(DATA_DIR, "sample_draw_dates.csv"))
PERSON_EXP_RDS <- file.path(DATA_DIR, "bcchemo_person_exposure_yp_08262026.rds")

DDR_GENES <- c("PPM1D", "TP53", "CHEK2")
OUTCOMES  <- c(chip = "Any CHIP", dnmt3a = "DNMT3A", tet2 = "TET2", ddr_chip = "PPM1D / TP53 / CHEK2")
CYTOTOXIC <- c("Anthracycline", "Anthracenedione", "Alkylating agent", "Platinum", "Taxane", "Antimetabolite",
               "Topoisomerase II inhibitor", "Topoisomerase I inhibitor", "Vinca alkaloid", "Microtubule inhibitor (non-taxane)")
ENDOCRINE <- c("SERM", "Aromatase inhibitor", "SERD")
LAGS <- c(0, 1, 2, 5, 10); MIN_EXPOSED <- 20; MIN_CASES <- 5
ADJ <- "ns(age_at_draw, 4) + race_grp + stage + receptor"

# ---- analysis set (as notebook 15) ----
coh    <- readRDS(file.path(OUT_DIR, "bc_chip_cohort_full.rds"))
bridge <- readRDS(PERSON_EXP_RDS) %>% filter(!is.na(person_id)) %>% transmute(GRID, person_id = as.numeric(person_id))
draws  <- fread(DRAW_CSV, select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>%
  transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>%
  filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
variants  <- read.delim(file.path(OUT_DIR, "bc_chip_variants_reconciled.tsv"), na.strings = c("", "NA"))
ddr_grids <- unique(variants$GRID[variants$Gene %in% DDR_GENES])
a <- coh %>% filter(sequenced, !is.na(chip)) %>% inner_join(bridge, by = "GRID") %>% inner_join(draws, by = "GRID") %>%
  mutate(age_at_draw = as.numeric(draw_date - dob) / 365.25, ddr_chip = as.integer(GRID %in% ddr_grids),
         dnmt3a = as.integer(coalesce(dnmt3a_any, 0L) == 1), tet2 = as.integer(coalesce(tet2_any, 0L) == 1),
         stage = forcats::fct_na_value_to_level(factor(stage), "Unknown"),
         receptor = forcats::fct_na_value_to_level(factor(receptor), "Unknown"),
         race_grp = forcats::fct_na_value_to_level(factor(race_grp), "Unknown"))
cat("analysis set:", nrow(a), "| CHIP:", sum(a$chip), "| DNMT3A:", sum(a$dnmt3a), "| TET2:", sum(a$tet2), "| DDR:", sum(a$ddr_chip), "\n")

# ---- exposures before the draw ----
med <- readRDS(file.path(OUT_DIR, "bc_chip_med_ingredient_days.rds")) %>%
  mutate(tx = case_when(draft_class %in% CYTOTOXIC ~ "chemo", draft_class %in% ENDOCRINE ~ "endo")) %>%
  filter(!is.na(tx)) %>% distinct(GRID, tx, dt) %>%
  inner_join(a %>% select(GRID, draw_date), by = "GRID") %>% filter(dt <= draw_date) %>%
  group_by(GRID, tx) %>%
  summarise(first_to_draw = as.numeric(first(draw_date) - min(dt)) / 365.25,
            last_to_draw  = as.numeric(first(draw_date) - max(dt)) / 365.25, .groups = "drop") %>%
  pivot_wider(names_from = tx, values_from = c(first_to_draw, last_to_draw))
a <- a %>% left_join(med, by = "GRID") %>%
  mutate(chemo = as.integer(!is.na(last_to_draw_chemo)), endo = as.integer(!is.na(first_to_draw_endo)),
         clock_chemo = last_to_draw_chemo,      # years since the last chemotherapy day
         clock_endo  = first_to_draw_endo)      # years since the first endocrine day
cat("chemotherapy before draw:", sum(a$chemo), "| endocrine before draw:", sum(a$endo), "| both:", sum(a$chemo & a$endo), "\n")
cat("years from last chemo day to draw (exposed):\n"); print(round(quantile(a$clock_chemo, c(.1, .25, .5, .75, .9), na.rm = TRUE), 2))
cat("years from first endocrine day to draw (exposed):\n"); print(round(quantile(a$clock_endo, c(.1, .25, .5, .75, .9), na.rm = TRUE), 2))
cat("years from last endocrine day to draw (exposed), for reference:\n"); print(round(quantile(a$last_to_draw_endo, c(.1, .25, .5, .75, .9), na.rm = TRUE), 2))

# ---- exclusive groups and models ----
a$grp <- with(a, ifelse(chemo == 1 & endo == 1, "both", ifelse(chemo == 1, "chemo_only", ifelse(endo == 1, "endo_only", "neither"))))
a$clock <- with(a, ifelse(grp == "chemo_only", clock_chemo, ifelse(grp == "endo_only", clock_endo, ifelse(grp == "both", pmin(clock_chemo, clock_endo), NA))))
cat("groups:\n"); print(table(a$grp))
GROUPS <- c(chemo_only = "Chemotherapy only", endo_only = "Endocrine only", both = "Both")
out_data <- function(o) if (o == "chip") a else a[a$chip == 0 | a[[o]] == 1, ]   # gene carriers vs no CHIP
rows <- list()
for (o in names(OUTCOMES)) for (g in names(GROUPS)) for (L in LAGS) {
  d <- out_data(o); d <- d[d$grp == "neither" | (d$grp == g & d$clock >= L), ]; d$exposed <- as.integer(d$grp == g)
  n_exp <- sum(d$exposed); n_case <- sum(d[[o]][d$exposed == 1])
  if (n_exp < MIN_EXPOSED || n_case < MIN_CASES) next
  s <- summary(glm(as.formula(paste(o, "~ exposed +", ADJ)), binomial, d))$coefficients["exposed", ]
  rows[[length(rows) + 1]] <- data.frame(group = g, outcome = o, lag_yrs = L, n = nrow(d), n_exposed = n_exp, cases_exposed = n_case,
    pct_cases_exposed = 100 * n_case / n_exp, pct_cases_unexposed = 100 * mean(d[[o]][d$exposed == 0]),
    OR = exp(s[[1]]), CI_low = exp(s[[1]] - 1.96 * s[[2]]), CI_high = exp(s[[1]] + 1.96 * s[[2]]), p = s[[4]])
}
res <- bind_rows(rows)
write.csv(res, file.path(OUT_DIR, "table_chip_by_time_chemo_endocrine_exclusive.csv"), row.names = FALSE)
options(width = 200); print(res %>% transmute(group, outcome, lag_yrs, n_exposed, cases_exposed, OR = round(OR, 2), CI = sprintf("%.2f-%.2f", CI_low, CI_high), p = signif(p, 2)), row.names = FALSE)
# side by side with the main (overlapping, mutually adjusted) analysis
main <- read.csv(file.path(OUT_DIR, "table_chip_by_time_chemo_vs_endocrine.csv")) %>% transmute(group = ifelse(treatment == "chemo", "chemo_only", "endo_only"), outcome, lag_yrs, main = sprintf("%.2f (%.2f-%.2f)", OR, CI_low, CI_high))
cat("\nexclusive vs main analysis:\n"); print(res %>% filter(group != "both") %>% transmute(group, outcome, lag_yrs, exclusive = sprintf("%.2f (%.2f-%.2f)", OR, CI_low, CI_high)) %>% left_join(main, by = c("group", "outcome", "lag_yrs")), row.names = FALSE)

# ---- figure: one shaded band per group, one column per outcome ----
panel <- function(g, fill, top, bottom) {
  d <- res %>% filter(group == g) %>% mutate(outcome = factor(OUTCOMES[outcome], levels = OUTCOMES), lag = factor(lag_yrs, levels = LAGS), sig = CI_low > 1 | CI_high < 1, row = GROUPS[[g]])
  ggplot(d, aes(lag, OR)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey35") +
    geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.18, linewidth = 0.5) + geom_point(aes(fill = sig), shape = 22, size = 2.2) +
    geom_text(aes(y = CI_high, label = cases_exposed), vjust = -0.6, size = 2.5, colour = "grey30") +
    scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") + scale_x_discrete(drop = FALSE) +
    scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = function(x) sprintf("%.2f", x)) + coord_cartesian(ylim = c(0.15, 14)) +
    facet_grid(row ~ outcome, drop = FALSE) + labs(x = NULL, y = NULL) + theme_bw(base_size = 11) +
    theme(plot.background = element_rect(fill = fill, colour = NA), panel.grid.minor = element_blank(), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          strip.background = element_blank(), strip.text.y = element_text(size = 11), strip.text.x = if (top) element_text(size = 12) else element_blank(),
          axis.text = element_text(colour = "black"), axis.text.x = if (bottom) element_text(colour = "black") else element_blank(),
          axis.ticks.x = if (bottom) element_line() else element_blank(), plot.margin = margin(6, 6, 6, 6))
}
g <- arrangeGrob(panel("chemo_only", "#DCEEFB", TRUE, FALSE), panel("endo_only", "#FCE4EC", FALSE, FALSE), panel("both", "#EDE7F6", FALSE, TRUE),
  left = textGrob("Adjusted odds ratio (log scale)", rot = 90, gp = gpar(fontsize = 12)), textGrob("Years", gp = gpar(fontsize = 12)),
  textGrob(paste0("Mutually exclusive groups, each compared with women given neither therapy before the draw (n = ", sum(a$grp == "neither"), ").\n",
                  "Chemotherapy: minimum years from the last chemotherapy day to the draw. Endocrine: minimum years from the first endocrine dose. Both: both clocks.\n",
                  "0 y = any exposure before the draw. Numbers: exposed carriers. Filled square: 95% CI excludes 1."), gp = gpar(fontsize = 7.5, col = "grey25", lineheight = 1.1)),
  ncol = 1, heights = c(1.08, 1, 1.08, 0.09, 0.24))
nm <- file.path(FIG_DIR, "chip_by_time_chemo_endocrine_exclusive"); W <- 9.5; H <- 8.4
pdf(paste0(nm, ".pdf"), width = W, height = H); grid.draw(g); invisible(dev.off())
png(paste0(nm, ".png"), width = W, height = H, units = "in", res = 300); grid.draw(g); invisible(dev.off())
cat("wrote", nm, "\n")
