#!/usr/bin/env Rscript
# Epigenetic clocks, metastasis and chemotherapy before the blood draw.
# Run from the ewas/ folder after clocks_association.R:  Rscript scripts/clocks_chemo_analysis.R
#
# Sample: CHIP carriers with an exact draw date (age acceleration needs the true age at draw).
# Age acceleration = residual of the clock on age at draw (GrimAge2 in years; DunedinPACE in pace units),
# as in clocks_association.R; models use it per 1 SD.
# Chemotherapy before the draw = any cytotoxic agent on or before the draw date (class list of bc_chip 17);
# time since chemotherapy = years from the LAST chemotherapy day to the draw.
# Questions: (1) is acceleration higher after chemotherapy, and does it fade with time since the last dose?
# (2) does the clock-metastasis association survive adjusting for, or restricting on, chemotherapy before the draw?
# Output: results/clocks/clock_chemo_models.tsv, clock_chemo_sample_table.tsv
suppressPackageStartupMessages({library(data.table); library(survival)})
DRAW_CSV <- Sys.getenv("BC_DRAW_CSV", path.expand("~/bc_chip_local/data/sample_draw_dates.csv"))
MED <- path.expand("~/bc_chip_local/results/bc_chip_med_ingredient_days.rds")
CYTOTOXIC <- c("Anthracycline", "Anthracenedione", "Alkylating agent", "Platinum", "Taxane", "Antimetabolite", "Topoisomerase II inhibitor", "Topoisomerase I inhibitor", "Vinca alkaloid", "Microtubule inhibitor (non-taxane)")
CLOCKS <- c("GrimAge2", "DunedinPACE"); cells <- "Bcell + CD4T + CD8T + Eosinophil + Mono + NK"

d <- merge(fread("pheno_analysis.tsv"), fread("results/clocks/clock_values.tsv"), by = "meth_sample_id")[age_at_draw_source != "age at diagnosis (substituted)"]
for (k in CLOCKS) { d[[paste0("raw_", k)]] <- resid(lm(d[[k]] ~ d$age_at_draw)); d[[paste0("acc_", k)]] <- as.numeric(scale(d[[paste0("raw_", k)]])) }
dr <- fread(DRAW_CSV, select = c("GRID", "SHIFTED_SAMPLE_DATE"))[, .(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y"))][!is.na(draw_date)][!duplicated(GRID)]
med <- as.data.table(readRDS(MED))[draft_class %in% CYTOTOXIC, .(GRID = as.character(GRID), dt)]; med <- merge(med, dr, by = "GRID")[dt <= draw_date]
tc <- med[, .(yrs_since_chemo = as.numeric(draw_date[1] - max(dt)) / 365.25, yrs_since_first_chemo = as.numeric(draw_date[1] - min(dt)) / 365.25), by = GRID]
d <- merge(d, tc, by = "GRID", all.x = TRUE); d[, chemo := as.integer(pre_draw_any_cytotoxic_chemotherapy)]
stopifnot(all((d$chemo == 1) == !is.na(d$yrs_since_chemo)))
d[, chemo_time := factor(fifelse(chemo == 0, "None", fifelse(yrs_since_chemo < 1, "<1 y", fifelse(yrs_since_chemo < 5, "1−5 y", "≥5 y"))), levels = c("None", "<1 y", "1−5 y", "≥5 y"))]
d[, stage := factor(stage)][, receptor := factor(receptor)]
d[, met_timing := fifelse(met_event == 0, "No metastasis", fifelse(dmfs_at_risk_at_draw, "Metastasis after draw", "Metastasis before draw"))]
x <- d[disc_all == TRUE]
cat("clock sample (exact draw date):", nrow(d), "| in discovery/DMFS set:", nrow(x), "\n"); print(table(metastasis = x$met_timing, chemo_before_draw = x$chemo)); print(table(x$chemo_time, x$met_timing))
fwrite(d[, .(meth_sample_id, disc_all, cox_all, met_event, met_timing, chemo, chemo_time, yrs_since_chemo, yrs_dx_to_draw, age_at_draw, stage, receptor, raw_GrimAge2, raw_DunedinPACE, acc_GrimAge2, acc_DunedinPACE,
             dmfs_time_draw_years, met_event_draw, top_vaf, Bcell, CD4T, CD8T, Eosinophil, Mono, NK, stage_num)], "results/clocks/clock_chemo_sample_table.tsv", sep = "\t")

out <- list(); add <- function(clock, question, model, n, ev, est, lo, hi, p, type) out[[length(out) + 1]] <<- data.table(clock, question, model, n, events = ev, type, estimate = est, ci_lo = lo, ci_hi = hi, p)
for (k in CLOCKS) { a <- paste0("acc_", k)
  # (1) acceleration after chemotherapy (difference in SD units), all exact-date carriers
  f <- lm(as.formula(paste(a, "~ chemo + age_at_draw + stage + receptor +", cells, "+ top_vaf")), d); co <- summary(f)$coefficients["chemo", ]; ci <- confint(f)["chemo", ]
  add(k, "acceleration by chemotherapy", "Chemotherapy before draw vs none", nobs(f), sum(d$chemo), co[1], ci[1], ci[2], co[4], "SD difference")
  f <- lm(as.formula(paste(a, "~ chemo_time + age_at_draw + stage + receptor +", cells, "+ top_vaf")), d); cf <- summary(f)$coefficients; ci <- confint(f)
  for (l in levels(d$chemo_time)[-1]) { r <- paste0("chemo_time", l); add(k, "acceleration by chemotherapy", paste("Last chemotherapy", l, "before draw vs none"), nobs(f), sum(d$chemo_time == l), cf[r, 1], ci[r, 1], ci[r, 2], cf[r, 4], "SD difference") }
  # (2a) case-control
  lg <- function(dat, extra, lab) { f <- glm(as.formula(paste("met_event ~", a, "+ age_at_draw + stage + receptor +", cells, "+ top_vaf", extra)), data = dat, family = binomial); co <- summary(f)$coefficients[a, ]
    add(k, "case-control", lab, nobs(f), sum(dat$met_event), exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2]), co[4], "odds ratio per SD") }
  lg(x, "", "All (as reported)"); lg(x, "+ chemo", "Adjusted for chemotherapy before draw"); lg(x, "+ chemo_time", "Adjusted for time since chemotherapy")
  lg2 <- function(dat, lab) { dat <- copy(dat); f <- glm(as.formula(paste("met_event ~", a, "+ age_at_draw + stage_num +", cells, "+ top_vaf")), data = dat, family = binomial); co <- summary(f)$coefficients[a, ]
    add(k, "case-control", lab, nobs(f), sum(dat$met_event), exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2]), co[4], "odds ratio per SD") }
  lg2(x[chemo == 0], "No chemotherapy before draw"); lg2(x[chemo == 1], "Chemotherapy before draw"); lg2(x[met_timing != "Metastasis before draw"], "Drawn before metastasis only")
  # (2b) prospective Cox (metastasis after the draw), acceleration residualised on cell fractions as in clocks_association.R
  cx <- function(dat, extra, lab) { dat <- copy(dat); dat$ar <- as.numeric(scale(resid(lm(as.formula(paste(a, "~", cells)), data = dat))))
    f <- coxph(as.formula(paste("Surv(dmfs_time_draw_years, met_event_draw) ~ ar + age_at_draw + stage_num + top_vaf", extra)), data = dat); s <- summary(f)
    add(k, "prospective", lab, s$n, s$nevent, s$conf.int["ar", 1], s$conf.int["ar", 3], s$conf.int["ar", 4], s$coefficients["ar", 5], "hazard ratio per SD") }
  y <- d[cox_all == TRUE]; cx(y, "", "All (as reported)"); cx(y, "+ chemo", "Adjusted for chemotherapy before draw"); cx(y[chemo == 0], "", "No chemotherapy before draw"); cx(y[chemo == 1], "", "Chemotherapy before draw")
}
res <- rbindlist(out); fwrite(res, "results/clocks/clock_chemo_models.tsv", sep = "\t")
options(width = 220); print(res[, .(clock, question, model, n, events, est = round(estimate, 2), ci = sprintf("%.2f to %.2f", ci_lo, ci_hi), p = signif(p, 2))])
cat("\nMedian raw acceleration by group (GrimAge2 years / DunedinPACE):\n"); print(x[, .(n = .N, grim = round(median(raw_GrimAge2), 2), pace = round(median(raw_DunedinPACE), 3)), by = .(met_timing, chemo)][order(met_timing, chemo)])
print(d[, .(n = .N, grim = round(median(raw_GrimAge2), 2), pace = round(median(raw_DunedinPACE), 3)), by = chemo_time][order(chemo_time)])
