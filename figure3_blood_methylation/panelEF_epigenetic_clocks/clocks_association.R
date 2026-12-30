#!/usr/bin/env Rscript
# Epigenetic age acceleration vs metastasis. Run from ewas/ after clocks_compute.R.
# Age acceleration = residual of each clock on age at blood draw (women whose age at draw was substituted by age at diagnosis are excluded), per 1 SD.
# (1) Case-control, DMFS set: logistic model, metastasis ~ acceleration + age + stage + receptor + cell fractions + largest-clone VAF.
# (2) Prospective, blood drawn before any event: Cox model for metastasis after the draw (death censored); acceleration is first
#     residualised on cell fractions, then adjusted for age, stage (0-3) and largest-clone VAF.
suppressPackageStartupMessages({library(data.table); library(survival)})
d <- merge(fread("pheno_analysis.tsv"), fread("results/clocks/clock_values.tsv"), by = "meth_sample_id")
d <- d[age_at_draw_source != "age at diagnosis (substituted)"]; clocks <- c("Horvath", "SkinBlood", "Hannum", "PhenoAge", "GrimAge2", "DunedinPACE", "DNAmTL")
for (k in clocks) d[[paste0("acc_", k)]] <- as.numeric(scale(resid(lm(d[[k]] ~ d$age_at_draw))))
cells <- "Bcell + CD4T + CD8T + Eosinophil + Mono + NK"; out <- list()
for (s in c("all", "dnmt3a", "tet2")) for (k in clocks) { a <- paste0("acc_", k)
  x <- d[as.logical(get(paste0("disc_", s)))]; x[, stage := factor(stage)]; x[, receptor := factor(receptor)]
  f <- tryCatch(glm(as.formula(paste("met_event ~", a, "+ age_at_draw + stage + receptor +", cells, "+ top_vaf")), data = x, family = binomial), warning = function(w) NULL, error = function(e) NULL)
  if (!is.null(f)) { co <- summary(f)$coefficients[a, ]; out[[length(out) + 1]] <- data.table(set = s, clock = k, model = "case-control (odds ratio)", n = nrow(x), events = sum(x$met_event), estimate = exp(co[1]), ci_lo = exp(co[1] - 1.96 * co[2]), ci_hi = exp(co[1] + 1.96 * co[2]), p = co[4]) }
  y <- d[as.logical(get(paste0("cox_", s)))]
  if (sum(y$met_event_draw) >= 10) { y$ar <- as.numeric(scale(resid(lm(as.formula(paste(a, "~", cells)), data = y))))
    f <- coxph(Surv(dmfs_time_draw_years, met_event_draw) ~ ar + age_at_draw + stage_num + top_vaf, data = y); ci <- summary(f)$conf.int["ar", ]
    out[[length(out) + 1]] <- data.table(set = s, clock = k, model = "prospective (hazard ratio)", n = nrow(y), events = sum(y$met_event_draw), estimate = ci[1], ci_lo = ci[3], ci_hi = ci[4], p = summary(f)$coefficients["ar", 5]) } }
res <- rbindlist(out); fwrite(res, "results/clocks/clock_metastasis_association.tsv", sep = "\t"); fwrite(d[, c("meth_sample_id", clocks, paste0("acc_", clocks)), with = FALSE], "results/clocks/clock_age_acceleration.tsv", sep = "\t")
options(width = 200); cat("women with usable age at draw:", nrow(d), "\n"); print(res[, .(set, clock, model, n, events, est = round(estimate, 2), ci = sprintf("%.2f-%.2f", ci_lo, ci_hi), p = signif(p, 2))])
cat("\nRaw mean acceleration (SD units) by metastasis, DMFS set:\n"); x <- d[disc_all == TRUE]; print(x[, lapply(.SD, function(v) round(mean(v), 2)), by = met_event, .SDcols = paste0("acc_", clocks)])
cat("\nAcceleration vs largest-clone VAF (Spearman):\n"); print(round(sapply(clocks, function(k) cor(d[[paste0("acc_", k)]], d$top_vaf, method = "spearman")), 2))
