#!/usr/bin/env Rscript
# bc_chip 19 — Sensitivity analysis: follow-up starts at the blood draw instead of at diagnosis.
#
# Why: CHIP is measured at the draw, which for most women is after diagnosis. Counting follow-up from
# diagnosis credits carriers and non-carriers with event-free time they had to survive to be sampled.
# Set: the DMFS analysis set (notebook 02), restricted to women with an exact draw date (sample-date
# files) who were still event-free and under follow-up at the draw.
# Time zero: the draw, or diagnosis when the draw came first (no woman is at risk before diagnosis).
# Outcomes: dmfs = distant metastasis or death; met = distant metastasis only, death censored.
# Models (all adjusted for stage and receptor):
#   from_dx_all        time from diagnosis, whole DMFS set, age at diagnosis        (the main analysis)
#   from_dx_dated      same model, only the women in the draw-anchored set          (isolates the change of sample)
#   from_draw          time from draw, age at draw, years from diagnosis to draw    (this sensitivity analysis)
#   left_truncated     time from diagnosis with entry at the draw, age at diagnosis (same idea, diagnosis time scale)
# Output: results/table_survival_from_draw_cox.csv, results/table_km_from_draw_summary.csv,
#         figures/km_styled_from_draw/km_fromdraw_<outcome>_<panel>.pdf (+ png)
suppressPackageStartupMessages({library(dplyr); library(survival); library(data.table)})
KM_LIB_ONLY <- TRUE
source(file.path(path.expand("~/bc_chip_local/scripts"), "bc_chip_18_km_styled.R"))   # km_panel(), run_all(), d0, OUT_DIR

DATA_DIR <- Sys.getenv("BC_DATA_DIR", path.expand("~/Downloads"))
DRAW_CSV <- Sys.getenv("BC_DRAW_CSV", path.expand("~/bc_chip_local/data/sample_draw_dates.csv"))
YEAR <- 365.25
draws <- fread(DRAW_CSV, select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>%
  transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>%
  filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)

d0 <- d0 %>% mutate(GRID = as.character(GRID)) %>% left_join(draws, by = "GRID") %>%
  mutate(t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR,
         time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR,
         chip_any = factor(ifelse(vaf_cat == "No CHIP", "No CHIP", "CHIP"), c("No CHIP", "CHIP")))
for (v in c("vaf_cat_dnmt3a", "vaf_cat_dnmt3a_any", "vaf_cat_tet2", "vaf_cat_tet2_any"))
  d0[[sub("vaf_cat_", "bin_", v)]] <- factor(ifelse(is.na(d0[[v]]), NA, ifelse(d0[[v]] == "No CHIP", "No CHIP", "Carrier")), c("No CHIP", "Carrier"))

cat("DMFS analysis set:", nrow(d0), "\n  no exact draw date:", sum(is.na(d0$draw_date)),
    "\n  drawn before diagnosis (time zero = diagnosis):", sum(d0$draw_date < d0$dx_date, na.rm = TRUE),
    "\n  event or end of follow-up on or before the draw:", sum(!is.na(d0$draw_date) & d0$time_from_draw <= 0), "\n")
dd <- d0 %>% filter(!is.na(draw_date), time_from_draw > 0)
cat("Draw-anchored set:", nrow(dd), "| DMFS events", sum(dd$ev_dmfs), "| metastases", sum(dd$ev_met), "| CHIP", sum(dd$chip_any == "CHIP"), "\n")
cat("  of the DMFS set's events, excluded because they came before the draw: DMFS",
    sum(d0$ev_dmfs[!is.na(d0$draw_date) & d0$time_from_draw <= 0]), "| metastases", sum(d0$ev_met[!is.na(d0$draw_date) & d0$time_from_draw <= 0]), "\n")
cat("  years from diagnosis to time zero:\n"); print(round(quantile(dd$entry_years, c(0, .1, .25, .5, .75, .9, 1)), 2))
cat("  years of follow-up after time zero:\n"); print(round(quantile(dd$time_from_draw, c(.1, .25, .5, .75, .9, 1)), 2))

# ---- Cox models ----
EXPO <- c("Any CHIP" = "chip_any", "Clone size (all CHIP)" = "vaf_cat", "DNMT3A, top variant" = "bin_dnmt3a", "DNMT3A, any variant" = "bin_dnmt3a_any",
          "DNMT3A by clone size, top variant" = "vaf_cat_dnmt3a", "TET2, top variant" = "bin_tet2", "TET2, any variant" = "bin_tet2_any")
fit1 <- function(d, lhs, x, covars, model, outcome, label) {
  d <- d[complete.cases(d[, c(x, "stage", "receptor")]), ]; d[[x]] <- droplevels(d[[x]])
  f <- coxph(as.formula(paste(lhs, "~", x, "+", covars, "+ stage + receptor")), data = d); s <- summary(f)
  k <- grep(paste0("^", x), rownames(s$coefficients)); ev <- tapply(d$.ev, d[[x]], sum); n <- table(d[[x]])
  data.frame(outcome = outcome, model = model, exposure = label, level = sub(paste0("^", x), "", rownames(s$coefficients)[k]),
             n_total = nrow(d), events_total = sum(d$.ev), n_level = as.integer(n[-1]), events_level = as.integer(ev[-1]),
             HR = round(s$conf.int[k, 1], 2), CI_low = round(s$conf.int[k, 3], 2), CI_high = round(s$conf.int[k, 4], 2), p = signif(s$coefficients[k, 5], 3), row.names = NULL)
}
res <- list()
for (o in c("dmfs", "met")) for (lab in names(EXPO)) {
  x <- EXPO[[lab]]; a <- d0; a$.ev <- a[[paste0("ev_", o)]]; b <- dd; b$.ev <- b[[paste0("ev_", o)]]
  res[[length(res) + 1]] <- bind_rows(
    fit1(a, "Surv(dmfs_time_years, .ev)", x, "age_at_dx", "from_dx_all", o, lab),
    fit1(b, "Surv(dmfs_time_years, .ev)", x, "age_at_dx", "from_dx_dated", o, lab),
    fit1(b, "Surv(time_from_draw, .ev)", x, "age_at_draw + entry_years", "from_draw", o, lab),
    fit1(b, "Surv(entry_years, dmfs_time_years, .ev)", x, "age_at_dx", "left_truncated", o, lab))
}
res <- bind_rows(res); write.csv(res, file.path(OUT_DIR, "table_survival_from_draw_cox.csv"), row.names = FALSE)
cat("\nAdjusted hazard ratios (HR, 95% CI, p):\n")
print(res %>% mutate(est = sprintf("%.2f (%.2f-%.2f) p=%.2g [%d/%d]", HR, CI_low, CI_high, p, events_level, n_level)) %>%
        select(outcome, exposure, level, model, est) %>% tidyr::pivot_wider(names_from = model, values_from = est) %>% as.data.frame(), right = FALSE)

# ---- KM curves from the draw, same style as script 18 ----
FIG_DIR <- file.path(dirname(FIG_DIR), "km_styled_from_draw"); dir.create(FIG_DIR, showWarnings = FALSE)
XMAX <- 10; TIMES <- seq(0, XMAX, 2); TIME_VAR <- "time_from_draw"; XLAB <- "Years since blood draw"; summary_rows <- list()
run_all(dd, tag = "fromdraw_")
write.csv(bind_rows(summary_rows), file.path(OUT_DIR, "table_km_from_draw_summary.csv"), row.names = FALSE)
cat("wrote", length(summary_rows), "panels to", FIG_DIR, "\n")
