#!/usr/bin/env Rscript
# Epigenetic clocks in the 12182026 cohort (carriers + DTS-confirmed non-carriers). Run from ewas/ after clocks_compute.R
# (BC_CLOCK_OUT=results_12182026/clocks). Bridge replicates are never analysed as women; they are used only in part 3.
#
# Age acceleration = residual of each clock on age at blood draw, per 1 SD, fitted in all women with an exact draw date.
# 1) Acceleration vs metastasis in five groups: entire cohort, controls only (no CHIP), all CHIP, DNMT3A, TET2.
#    Case-control (logistic, DMFS set, non-cases need >= 2 years of follow-up) and prospective (Cox from the draw, death censored).
#    "minimal" model: acceleration + age at draw. Fitted in every group, so groups can be compared.
#    "full" model: the model used before in carriers (case-control: + stage + receptor + cell fractions + largest-clone VAF;
#    Cox: acceleration residualised on cell fractions, + age + stage (0-3) + largest-clone VAF), plus a project term in the
#    entire cohort. Not fitted in controls (too few events).
#    Interaction: acceleration x CHIP in the entire cohort, minimal model.
# 2) Acceleration vs CHIP status: any CHIP, DNMT3A, TET2, other genes, each against non-carriers; with and without cell fractions.
# 3) Project shift in the clocks from the women sequenced in two projects (other project minus SC, same woman).
# Output: results_12182026/clocks/clock_metastasis_by_group.tsv, clock_metastasis_interaction.tsv, clock_vs_chip.tsv,
#         clock_project_shift_replicates.tsv, clock_age_acceleration.tsv
suppressPackageStartupMessages({library(data.table); library(survival)})
OD <- "results_12182026/clocks"
clocks <- c("GrimAge2", "PhenoAge", "DunedinPACE", "Hannum", "Horvath", "SkinBlood", "DNAmTL")
cells <- c("Bcell", "CD4T", "CD8T", "Eosinophil", "Mono", "NK")
all_d <- merge(fread("pheno_analysis_12182026.tsv"), fread(file.path(OD, "clock_values.tsv")), by = "meth_sample_id")
d <- all_d[is_replicate == FALSE & age_at_draw_source == "exact draw date"]
fits <- lapply(setNames(clocks, clocks), function(k) lm(d[[k]] ~ age_at_draw, data = d))
for (k in clocks) d[[paste0("acc_", k)]] <- as.numeric(scale(resid(fits[[k]])))
d[, stage := factor(stage)][, receptor := factor(receptor)]
d[, grp_other := chip == 1 & subset_dnmt3a == 0 & subset_tet2 == 0]
sets <- list(cohort = quote(TRUE), controls = quote(chip == 0), all = quote(chip == 1), dnmt3a = quote(chip == 1 & subset_dnmt3a == 1), tet2 = quote(chip == 1 & subset_tet2 == 1))
SETLAB <- c(cohort = "Entire cohort", controls = "Controls only", all = "All CHIP", dnmt3a = "DNMT3A", tet2 = "TET2")
row <- function(set, k, design, model, n, ev, est, lo, hi, p) data.table(set = set, group = SETLAB[[set]], clock = k, design = design, model = model, n = n, events = ev, estimate = est, ci_lo = lo, ci_hi = hi, p = p)
quiet <- function(e) tryCatch(e, warning = function(w) NULL, error = function(e) NULL)
out <- list()
for (s in names(sets)) for (k in clocks) { a <- paste0("acc_", k)
  x <- d[disc_all == TRUE & eval(sets[[s]])]; y <- d[cox_all == TRUE & eval(sets[[s]])]
  # --- case-control ---
  f <- quiet(glm(as.formula(paste("met_event ~", a, "+ age_at_draw")), data = x, family = binomial))
  if (!is.null(f)) { co <- summary(f)$coefficients[a, ]; out[[length(out) + 1]] <- row(s, k, "case-control (OR)", "minimal", nrow(x), sum(x$met_event), exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2]), co[4]) }
  if (s != "controls") { rhs <- paste(a, "+ age_at_draw + stage + receptor +", paste(cells, collapse = " + "), "+ top_vaf", if (s == "cohort") "+ other_project" else "")
    f <- quiet(glm(as.formula(paste("met_event ~", rhs)), data = x, family = binomial))
    if (!is.null(f)) { co <- summary(f)$coefficients[a, ]; out[[length(out) + 1]] <- row(s, k, "case-control (OR)", "full", nrow(x), sum(x$met_event), exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2]), co[4]) } }
  # --- prospective ---
  if (sum(y$met_event_draw) >= 3) { f <- quiet(coxph(as.formula(paste("Surv(dmfs_time_draw_years, met_event_draw) ~", a, "+ age_at_draw")), data = y))
    if (!is.null(f)) { ci <- summary(f)$conf.int[a, ]; out[[length(out) + 1]] <- row(s, k, "prospective (HR)", "minimal", nrow(y), sum(y$met_event_draw), ci[1], ci[3], ci[4], summary(f)$coefficients[a, 5]) } }
  if (s != "controls" && sum(y$met_event_draw) >= 10) { y$ar <- as.numeric(scale(resid(lm(as.formula(paste(a, "~", paste(cells, collapse = " + "))), data = y))))
    f <- quiet(coxph(as.formula(paste("Surv(dmfs_time_draw_years, met_event_draw) ~ ar + age_at_draw + stage_num + top_vaf", if (s == "cohort") "+ other_project" else "")), data = y))
    if (!is.null(f)) { ci <- summary(f)$conf.int["ar", ]; out[[length(out) + 1]] <- row(s, k, "prospective (HR)", "full", sum(!is.na(y$stage_num)), sum(y$met_event_draw[!is.na(y$stage_num)]), ci[1], ci[3], ci[4], summary(f)$coefficients["ar", 5]) } }
}
res <- rbindlist(out); fwrite(res, file.path(OD, "clock_metastasis_by_group.tsv"), sep = "\t")

# interaction: does the association differ between carriers and non-carriers?
int <- rbindlist(lapply(clocks, function(k) { a <- paste0("acc_", k); x <- d[disc_all == TRUE]; y <- d[cox_all == TRUE]
  f1 <- quiet(glm(as.formula(paste("met_event ~", a, "* chip + age_at_draw")), data = x, family = binomial))
  f2 <- quiet(coxph(as.formula(paste("Surv(dmfs_time_draw_years, met_event_draw) ~", a, "* chip + age_at_draw")), data = y)); tm <- paste0(a, ":chip")
  rbind(if (!is.null(f1)) data.table(clock = k, design = "case-control", ratio_chip_vs_controls = exp(coef(f1)[tm]), p_interaction = summary(f1)$coefficients[tm, 4]),
        if (!is.null(f2)) data.table(clock = k, design = "prospective", ratio_chip_vs_controls = exp(coef(f2)[tm]), p_interaction = summary(f2)$coefficients[tm, 5])) }))
fwrite(int, file.path(OD, "clock_metastasis_interaction.tsv"), sep = "\t")

# ---- 2) acceleration vs CHIP status ----
cmp <- list("Any CHIP" = quote(chip == 1), "DNMT3A" = quote(chip == 1 & subset_dnmt3a == 1), "TET2" = quote(chip == 1 & subset_tet2 == 1), "Other genes" = quote(grp_other))
vc <- rbindlist(lapply(names(cmp), function(g) rbindlist(lapply(clocks, function(k) { a <- paste0("acc_", k); x <- d[chip == 0 | eval(cmp[[g]])]; x[, car := as.integer(chip == 1)]
  rbindlist(lapply(c("age only", "age + cell fractions"), function(m) { f <- lm(as.formula(paste(a, "~ car + age_at_draw", if (m != "age only") paste("+", paste(cells, collapse = " + ")) else "")), data = x); co <- summary(f)$coefficients["car", ]
    data.table(comparison = g, clock = k, adjustment = m, n_carriers = sum(x$car), n_noncarriers = sum(1 - x$car), diff_sd = co[1], ci_lo = co[1] - 1.96 * co[2], ci_hi = co[1] + 1.96 * co[2], p = co[4]) })) }))))
fwrite(vc, file.path(OD, "clock_vs_chip.tsv"), sep = "\t")

# ---- 3) project shift from replicates (acceleration scale of the main analysis) ----
r <- all_d[is_replicate == TRUE]; sc <- all_d[match(r$replicate_of, meth_sample_id)]
ps <- rbindlist(lapply(clocks, function(k) { sdv <- sd(resid(fits[[k]])); dd <- (r[[k]] - sc[[k]]) / sdv; tt <- t.test(dd)
  data.table(clock = k, pairs = length(dd), shift_sd = mean(dd), ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2], p = tt$p.value, r_between_projects = cor(r[[k]], sc[[k]])) }))
fwrite(ps, file.path(OD, "clock_project_shift_replicates.tsv"), sep = "\t")
fwrite(d[, c("meth_sample_id", "chip", "project", clocks, paste0("acc_", clocks)), with = FALSE], file.path(OD, "clock_age_acceleration.tsv"), sep = "\t")

options(width = 220); fmt <- function(e, l, h) sprintf("%.2f (%.2f-%.2f)", e, l, h)
cat("women analysed (exact draw age, no replicates):", nrow(d), " carriers", sum(d$chip), " non-carriers", sum(1 - d$chip), "\n\n")
for (ds in unique(res$design)) for (m in c("minimal", "full")) { z <- res[design == ds & model == m]; if (!nrow(z)) next
  cat("==", ds, "|", m, "model ==\n"); z[, cell := sprintf("%s%s", fmt(estimate, ci_lo, ci_hi), ifelse(p < 0.05, "*", ""))]
  w <- dcast(z, clock ~ group, value.var = "cell"); print(w[match(clocks, clock), c("clock", intersect(SETLAB, names(w))), with = FALSE]); print(unique(z[, .(group, n, events)])); cat("\n") }
cat("== interaction (acceleration x CHIP), minimal model ==\n"); print(int[, .(clock, design, ratio = round(ratio_chip_vs_controls, 2), p = signif(p_interaction, 2))])
cat("\n== acceleration vs CHIP (SD units, carriers minus non-carriers) ==\n"); vc[, cell := sprintf("%+.2f (%+.2f to %+.2f)%s", diff_sd, ci_lo, ci_hi, ifelse(p < 0.05, "*", ""))]
for (m in unique(vc$adjustment)) { cat(m, "\n"); w <- dcast(vc[adjustment == m], clock ~ comparison, value.var = "cell"); print(w[match(clocks, clock), c("clock", names(cmp)), with = FALSE]) }
print(unique(vc[, .(comparison, n_carriers, n_noncarriers)]))
cat("\n== project shift from replicate pairs (other project minus SC, in SD of acceleration) ==\n"); print(ps[, .(clock, pairs, shift_sd = round(shift_sd, 2), ci = sprintf("%.2f to %.2f", ci_lo, ci_hi), p = signif(p, 2), r = round(r_between_projects, 2))])
