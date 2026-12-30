#!/usr/bin/env Rscript
# bc_chip 17 — CHIP by time since chemotherapy vs endocrine therapy.
#
# Same analysis set and adjustment as notebook 15 (sequenced, EHR-linked, exact draw date;
# CHIP ~ exposure + ns(age at draw, 4) + race + stage + receptor), with three changes:
#   - Endocrine therapy = SERM + aromatase inhibitor + SERD (GnRH agonists do not count).
#   - Clocks differ by row. Chemotherapy: years from the LAST chemotherapy day to the draw.
#     Endocrine therapy: years from the FIRST endocrine day to the draw (therapy runs for years,
#     so the last dose is usually at the draw).
#   - Mutual adjustment: the chemotherapy model adjusts for endocrine therapy before the draw
#     (yes/no) and the endocrine model for chemotherapy before the draw (yes/no).
# At each lag, women exposed more recently than the lag are dropped; the unexposed are unchanged.
#
# usage: Rscript bc_chip_17_chemo_vs_endocrine_by_time.R   (BC_DATA_DIR, BC_OUT_DIR, BC_FIG_DIR as in notebook 15)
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

# ---- models ----
out_data <- function(o) if (o == "chip") a else a[a$chip == 0 | a[[o]] == 1, ]   # gene carriers vs no CHIP
rows <- list()
for (o in names(OUTCOMES)) for (tx in c("chemo", "endo")) for (L in LAGS) {
  other <- setdiff(c("chemo", "endo"), tx); d <- out_data(o)
  d <- d[d[[tx]] == 0 | d[[paste0("clock_", tx)]] >= L, ]
  n_exp <- sum(d[[tx]]); n_case <- sum(d[[o]][d[[tx]] == 1])
  if (n_exp < MIN_EXPOSED || n_case < MIN_CASES) next
  s <- summary(glm(as.formula(paste(o, "~", tx, "+", other, "+", ADJ)), binomial, d))$coefficients[tx, ]
  rows[[length(rows) + 1]] <- data.frame(treatment = tx, outcome = o, lag_yrs = L, n = nrow(d), n_exposed = n_exp, cases_exposed = n_case,
    pct_cases_exposed = 100 * n_case / n_exp, pct_cases_unexposed = 100 * mean(d[[o]][d[[tx]] == 0]),
    OR = exp(s[[1]]), CI_low = exp(s[[1]] - 1.96 * s[[2]]), CI_high = exp(s[[1]] + 1.96 * s[[2]]), p = s[[4]])
}
res <- bind_rows(rows) %>% mutate(clock = ifelse(treatment == "chemo", "years since last chemotherapy day", "years since first endocrine day"),
                                  adjusted_for_other_treatment = TRUE)
write.csv(res, file.path(OUT_DIR, "table_chip_by_time_chemo_vs_endocrine.csv"), row.names = FALSE)
print(res %>% transmute(treatment, outcome, lag_yrs, n_exposed, cases_exposed, OR = round(OR, 2), CI = sprintf("%.2f-%.2f", CI_low, CI_high), p = signif(p, 2)), row.names = FALSE)

# ---- figure: one shaded band per treatment, one column per outcome ----
panel <- function(tx, label, fill, top) {
  d <- res %>% filter(treatment == tx) %>%
    mutate(outcome = factor(OUTCOMES[outcome], levels = OUTCOMES), lag = factor(lag_yrs, levels = LAGS), sig = CI_low > 1 | CI_high < 1, row = label)
  ggplot(d, aes(lag, OR)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey35") +
    geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.18, linewidth = 0.5) +
    geom_point(aes(fill = sig), shape = 22, size = 2.2) +
    geom_text(aes(y = CI_high, label = cases_exposed), vjust = -0.6, size = 2.5, colour = "grey30") +
    scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
    scale_x_discrete(drop = FALSE) +
    scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = function(x) sprintf("%.2f", x)) +
    coord_cartesian(ylim = c(0.15, 14)) +
    facet_grid(row ~ outcome, drop = FALSE) + labs(x = NULL, y = NULL) +
    theme_bw(base_size = 11) +
    theme(plot.background = element_rect(fill = fill, colour = NA), panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          strip.background = element_blank(), strip.text.y = element_text(size = 11),
          strip.text.x = if (top) element_text(size = 12) else element_blank(),
          axis.text = element_text(colour = "black"), axis.text.x = if (top) element_blank() else element_text(colour = "black"),
          axis.ticks.x = if (top) element_blank() else element_line(), plot.margin = margin(6, 6, 6, 6))
}
g <- arrangeGrob(panel("chemo", "Chemotherapy", "#DCEEFB", TRUE), panel("endo", "Endocrine Therapy", "#FCE4EC", FALSE), 
  left = textGrob("Adjusted odds ratio (log scale)", rot = 90, gp = gpar(fontsize = 12)),
  textGrob("Years", gp = gpar(fontsize = 12)),
    textGrob(paste0("Chemotherapy: minimum years from the last chemotherapy day to the blood draw. ",
                    "Endocrine therapy: minimum years from the first endocrine dose to the draw.\n",
                    "0 y = any exposure before the draw. Each model is adjusted for the other treatment. ",
                    "Numbers: exposed carriers. Filled square: 95% CI excludes 1."),
             gp = gpar(fontsize = 7.5, col = "grey25", lineheight = 1.1)),
  ncol = 1, heights = c(1.08, 1, 0.09, 0.16))
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE); nm <- file.path(FIG_DIR, "chip_by_time_chemo_vs_endocrine")
W <- 9.5; H <- 6
pdf(paste0(nm, ".pdf"), width = W, height = H); grid.draw(g); invisible(dev.off())
png(paste0(nm, ".png"), width = W, height = H, units = "in", res = 300); grid.draw(g); invisible(dev.off())
svglite::svglite(paste0(nm, ".svg"), width = W, height = H); grid.draw(g); invisible(dev.off())
cat("wrote", nm, "(.pdf/.png/.svg)\n")
