#!/usr/bin/env Rscript
# Kaplan-Meier curves by GrimAge2 age acceleration in the 12182026 cohort. Run from ewas/ after clocks_association_12182026.R.
# Set: women with blood drawn before any event and an exact draw date (carriers and DTS-confirmed non-carriers); follow-up from the blood draw.
# Faster / slower = above / at or below the median GrimAge2 acceleration of that set. Curves are unadjusted; p = log-rank test.
# Panels: entire cohort (2 groups), and faster/slower by CHIP yes/no (4 groups). Outcomes: met (death censored) and dmfs.
# Output: figures/clocks_km_12182026/, results_12182026/clocks/clock_km_summary.tsv
suppressPackageStartupMessages({library(data.table); library(dplyr); library(survival)})
KM_LIB_ONLY <- TRUE; source(path.expand("~/bc_chip_local/scripts/bc_chip_18_km_styled.R"))
d <- merge(fread("pheno_analysis_12182026.tsv"), fread("results_12182026/clocks/clock_age_acceleration.tsv")[, .(meth_sample_id, acc_GrimAge2)], by = "meth_sample_id")[cox_all == TRUE]
d <- as.data.frame(d); d$ev_met <- d$met_event_draw; d$ev_dmfs <- d$dmfs_event_draw; cat("women:", nrow(d), "| metastases:", sum(d$ev_met), "| DMFS events:", sum(d$ev_dmfs), "\n")
TIME_VAR <- "dmfs_time_draw_years"; XLAB <- "Years since blood draw"; XMAX <- 12; TIMES <- seq(0, XMAX, 3); summary_rows <- list()
FIG_DIR <- "figures/clocks_km_12182026"; dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
fast <- d$acc_GrimAge2 > median(d$acc_GrimAge2)
d$grp2 <- factor(as.integer(fast)); d$grp4 <- factor(2 * d$chip + as.integer(fast))
for (o in c("met", "dmfs")) {
  PAL <- c("#3B7BB5", "#C0392B"); km_panel(d, "grp2", c("Slower GrimAge2", "Faster GrimAge2"), "GrimAge2 age acceleration, entire cohort", o, sprintf("km_%s_grimage2_cohort", o))
  PAL <- c("#8FB8DE", "#E8A39B", "#1F5A99", "#B02A1C"); km_panel(d, "grp4", c("No CHIP, slower", "No CHIP, faster", "CHIP, slower", "CHIP, faster"), "GrimAge2 age acceleration by CHIP", o, sprintf("km_%s_grimage2_by_chip", o)) }
s <- bind_rows(summary_rows); fwrite(s, "results_12182026/clocks/clock_km_summary.tsv", sep = "\t"); print(s[, c("file", "group", "n", "events", "surv_10y", "ci_lo", "ci_hi", "logrank_p")], row.names = FALSE)
