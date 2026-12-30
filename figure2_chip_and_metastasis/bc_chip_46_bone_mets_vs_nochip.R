#!/usr/bin/env Rscript
# bc_chip 46 — Bone metastasis by CHIP status, driver gene and clone size, with women WITHOUT CHIP as the reference (extends script 45).
# Difficulty: the metastasis site is recorded more often for carriers with metastasis than for non-carriers.
# A. PATTERN: women with distant metastasis and a recorded site. Logistic regression, bone involvement ~ group + age at diagnosis + HR+
#    + stage III. Valid if, within a group, whether the site was recorded does not depend on whether it was bone.
# B. RISK: survival set of script 21 (follow-up from the draw); cause-specific Cox model, event = distant metastasis involving bone,
#    adjusted for age at draw, years from diagnosis to draw, stage and receptor. Three ways of handling metastases with no recorded site:
#      imputed  (main): bone status multiply imputed (M = 50) from a logistic model fitted to metastases with a site
#                       (bone ~ CHIP + age at diagnosis + HR+ + stage III), coefficients drawn from their sampling distribution; Rubin's rules.
#                       Assumes the site is missing at random given those variables.
#      naive          : women whose metastasis has no site are dropped. Biased towards CHIP, because non-carrier bone events are mostly lost.
#      all metastasis : any distant metastasis as the event, for comparison (no site information needed).
# Groups, each against no CHIP: any CHIP; VAF 2-10% and > 10% (one model); DNMT3A (any variant); TET2 (any variant); 2 or more variants.
# Output: results/table_bone_mets_vs_nochip.csv, figures/forest_bone_mets_vs_nochip.{pdf,png}
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(dplyr); library(survival); library(ggplot2); library(data.table)}); set.seed(20261226)
OUT <- path.expand("~/bc_chip_local/results"); FIG <- path.expand("~/bc_chip_local/figures"); YEAR <- 365.25; M <- 50
d0 <- readRDS(file.path(OUT, "bc_chip_dmfs_analysis.rds")) %>% mutate(GRID = as.character(GRID), chip01 = as.integer(vaf_cat != "No CHIP"), has_site = !is.na(met_site) & met_site != "", bone = as.integer(has_site & grepl("bone(?! marrow)", tolower(met_site), perl = TRUE)),
  D3 = coalesce(dnmt3a_any, 0L) == 1, T2 = coalesce(tet2_any, 0L) == 1, bigvaf = grepl(">", vaf_cat), multi = coalesce(n_chip, 0) >= 2, hrpos = as.integer(receptor == "HR+"), stage3 = as.integer(stage == "III"))
# group coding: 0 = no CHIP, 1 = group of interest, NA = dropped; VAF is one three-level model
GR <- list("Any CHIP" = function(d) d$chip01, "VAF 2–10%" = function(d) ifelse(d$chip01 == 0, 0, ifelse(d$bigvaf, 2, 1)), "VAF >10%" = function(d) ifelse(d$chip01 == 0, 0, ifelse(d$bigvaf, 1, 2)),
           DNMT3A = function(d) ifelse(d$chip01 == 0, 0, ifelse(d$D3, 1, NA)), TET2 = function(d) ifelse(d$chip01 == 0, 0, ifelse(d$T2, 1, NA)), "≥2 variants" = function(d) ifelse(d$chip01 == 0, 0, ifelse(d$multi, 1, 2)))
R <- list()

# ---- A ----
a <- d0 %>% filter(met_flag == 1, has_site, !is.na(hrpos), !is.na(stage3), !is.na(age_at_dx)); cat("A. women with metastasis and a recorded site:", nrow(a), "| no CHIP:", sum(!a$chip01), "| CHIP:", sum(a$chip01), "\n")
for (g in names(GR)) { a$x <- factor(GR[[g]](a)); k <- a[!is.na(a$x), ]; s <- summary(glm(bone ~ x + age_at_dx + hrpos + stage3, binomial, k))$coefficients["x1", ]
  R[[length(R) + 1]] <- data.frame(analysis = "A. Bone involvement among women with metastasis (OR)", method = "recorded sites", group = g, counts = sprintf("%d / %d", sum(k$bone[k$x == 1]), sum(k$x == 1)), est = exp(s[[1]]), lo = exp(s[[1]] - 1.96 * s[[2]]), hi = exp(s[[1]] + 1.96 * s[[2]]), p = s[[4]]) }
refA <- sprintf("%d / %d", sum(a$bone[a$chip01 == 0]), sum(a$chip01 == 0))

# ---- B ----
draws <- fread(path.expand("~/bc_chip_local/data/sample_draw_dates.csv"), select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>% transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>% filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
b <- d0 %>% inner_join(draws, by = "GRID") %>% mutate(t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR, time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR,
    ev_met = as.integer(dmfs_event_type %in% c("metastasis", "metastasis first"))) %>% filter(time_from_draw > 0, !is.na(stage), !is.na(receptor))
unk <- b$ev_met == 1 & !b$has_site
cat("\nB. survival set:", nrow(b), "| metastases, no CHIP / CHIP:", sum(b$ev_met & !b$chip01), "/", sum(b$ev_met & b$chip01), "| with a recorded site:", sum(b$ev_met & b$has_site & !b$chip01), "/", sum(b$ev_met & b$has_site & b$chip01),
    "| bone among recorded:", sum(b$ev_met & b$bone & !b$chip01), "/", sum(b$ev_met & b$bone & b$chip01), "\n")
imp <- glm(bone ~ chip01 + age_at_dx + hrpos + stage3, binomial, a); cat("imputation model (fitted on", nrow(a), "metastases with a site):\n"); print(round(summary(imp)$coefficients, 3))
B <- MASS::mvrnorm(M, coef(imp), vcov(imp)); X <- model.matrix(~ chip01 + age_at_dx + hrpos + stage3, b[unk, ])
bone_imp <- lapply(1:M, function(m) { y <- b$bone * b$ev_met; y[unk] <- rbinom(sum(unk), 1, plogis(X %*% B[m, ])); y })
cat("imputed bone events per data set, no CHIP / CHIP (mean):", round(mean(sapply(bone_imp, function(y) sum(y[b$chip01 == 0]))), 1), "/", round(mean(sapply(bone_imp, function(y) sum(y[b$chip01 == 1]))), 1), "\n")
COV <- "age_at_draw + entry_years + stage + receptor"
fit1 <- function(k) { s <- summary(coxph(as.formula(paste("Surv(time_from_draw, ev) ~ x +", COV)), k))$coefficients["x1", ]; c(s[[1]], s[[3]]) }
for (g in names(GR)) { b$x <- factor(GR[[g]](b)); keep <- !is.na(b$x)
  est <- t(sapply(bone_imp, function(y) { b$ev <- y; fit1(b[keep, ]) })); q <- mean(est[, 1]); W <- mean(est[, 2]^2); Bv <- var(est[, 1]); se <- sqrt(W + (1 + 1 / M) * Bv); nev <- mean(sapply(bone_imp, function(y) sum(y[keep & b$x == 1], na.rm = TRUE)))
  R[[length(R) + 1]] <- data.frame(analysis = "B. Time to bone metastasis (HR)", method = "imputed", group = g, counts = sprintf("%.1f / %d", nev, sum(b$x == 1, na.rm = TRUE)), est = exp(q), lo = exp(q - 1.96 * se), hi = exp(q + 1.96 * se), p = 2 * pnorm(-abs(q / se)))
  k <- b[keep & !unk, ]; k$ev <- k$ev_met * k$bone; s <- fit1(k); R[[length(R) + 1]] <- data.frame(analysis = "B. Time to bone metastasis (HR)", method = "naive (unknown sites dropped)", group = g, counts = sprintf("%d / %d", sum(k$ev[k$x == 1]), sum(k$x == 1)), est = exp(s[1]), lo = exp(s[1] - 1.96 * s[2]), hi = exp(s[1] + 1.96 * s[2]), p = 2 * pnorm(-abs(s[1] / s[2])))
  k <- b[keep, ]; k$ev <- k$ev_met; s <- fit1(k); R[[length(R) + 1]] <- data.frame(analysis = "C. Time to any distant metastasis (HR), for comparison", method = "all metastasis", group = g, counts = sprintf("%d / %d", sum(k$ev[k$x == 1]), sum(k$x == 1)), est = exp(s[1]), lo = exp(s[1] - 1.96 * s[2]), hi = exp(s[1] + 1.96 * s[2]), p = 2 * pnorm(-abs(s[1] / s[2]))) }
refB <- sprintf("%.1f / %d", mean(sapply(bone_imp, function(y) sum(y[b$chip01 == 0]))), sum(b$chip01 == 0)); refC <- sprintf("%d / %d", sum(b$ev_met[b$chip01 == 0]), sum(b$chip01 == 0))
R <- bind_rows(R); write.csv(R %>% mutate(across(where(is.double), ~ signif(.x, 3))), file.path(OUT, "table_bone_mets_vs_nochip.csv"), row.names = FALSE)
options(width = 200); print(R %>% arrange(analysis, method) %>% mutate(across(c(est, lo, hi), ~ round(.x, 2)), p = signif(p, 2)), row.names = FALSE)

# ---- forest: A, B (imputed), C ----
r <- R %>% filter(method != "naive (unknown sites dropped)") %>% bind_rows(data.frame(analysis = unique(R$analysis), group = "No CHIP (reference)", counts = c(refA, refB, refC), est = 1, lo = NA, hi = NA, p = NA)) %>%
  mutate(analysis = factor(analysis, unique(R$analysis)), row = factor(group, rev(c("No CHIP (reference)", names(GR)))), sig = ifelse(is.na(p), "ref", ifelse(p < 0.05, "yes", "no")), txt = ifelse(is.na(p), "1.00 (reference)", sprintf("%.2f [%.2f\u2212%.2f]", est, lo, hi)))
XMIN <- 0.25; XMAX <- 16; TX <- XMAX * 1.3; CX <- XMAX * 13; RIGHT <- XMAX * 40; hd <- data.frame(analysis = factor(levels(r$analysis)[1], levels(r$analysis)), x = c(TX, CX), lab = c("Estimate [95% CI]", "events / n"))
g <- ggplot(r, aes(est, row)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) + geom_errorbarh(aes(xmin = pmax(lo, XMIN), xmax = pmin(hi, XMAX)), height = 0.25, linewidth = 0.8, na.rm = TRUE) + geom_point(aes(colour = sig, shape = sig), size = 3.3) +
  geom_text(aes(x = TX, label = txt, fontface = ifelse(sig == "yes", "bold", "plain")), hjust = 0, size = 3.2) + geom_text(aes(x = CX, label = counts), hjust = 0, size = 3.2, colour = "grey20") + geom_text(data = hd, aes(x = x, y = Inf, label = lab), hjust = 0, vjust = -0.7, size = 3.2, fontface = "bold", inherit.aes = FALSE) +
  scale_colour_manual(values = c(yes = "#E41A1C", no = "#2B4FD8", ref = "grey35"), guide = "none") + scale_shape_manual(values = c(yes = 16, no = 16, ref = 18), guide = "none") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8, 16), labels = c("0.25", "0.5", "1", "2", "4", "8", "16"), limits = c(XMIN, RIGHT), expand = expansion(mult = 0.02)) + coord_cartesian(clip = "off") + facet_wrap(~ analysis, ncol = 1) +
  labs(title = "Bone metastasis by CHIP status, reference = no CHIP", x = "Adjusted odds ratio (A) or hazard ratio (B, C), log scale", y = NULL,
       caption = "A: women with a recorded metastasis site; adjusted for age at diagnosis, HR+ status and stage III. B, C: follow-up from the blood draw; adjusted for age, years from diagnosis\nto draw, stage and receptor. B: bone status of metastases with no recorded site multiply imputed (50 data sets), so event counts are averages.") + theme_minimal(base_size = 12) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"), axis.text = element_text(colour = "black"),
    axis.title.x = element_text(size = 10.5, hjust = 0.1), strip.text = element_text(face = "bold", hjust = 0, size = 11, margin = margin(b = 18)), plot.title = element_text(face = "bold", size = 12.5), plot.caption = element_text(size = 8, colour = "grey25", hjust = 0), plot.caption.position = "plot", panel.spacing.y = unit(16, "pt"), plot.margin = margin(8, 12, 6, 8))
f <- file.path(FIG, "forest_bone_mets_vs_nochip"); quartz(type = "pdf", file = paste0(f, ".pdf"), width = 10, height = 9); print(g); invisible(dev.off()); quartz(type = "png", file = paste0(f, ".png"), width = 10, height = 9, dpi = 300, bg = "white"); print(g); invisible(dev.off())
