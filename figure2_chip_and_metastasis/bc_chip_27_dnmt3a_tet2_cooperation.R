#!/usr/bin/env Rscript
# bc_chip 27 — Is the DNMT3A + TET2 combination special, or is it what any two CHIP variants do?
# Set and model of script 26 (follow-up from the draw; adjusted for age at draw, years from diagnosis to draw, stage, receptor).
# A) Gene make-up of women with >= 2 variants (variant-level table), each combination vs women without CHIP.
# B) Among women with >= 2 variants: DNMT3A + TET2 vs every other combination (direct comparison).
# C) Interaction: DNMT3A (any) x TET2 (any) in all women, alone and after adjusting for number of variants (1 vs >= 2) and for a large clone (VAF > 10%).
# Rows with fewer than 3 events are not estimated.
# Output: results/table_dnmt3a_tet2_cooperation.csv, figures/forest_dnmt3a_tet2_cooperation_<met|dmfs>.{pdf,png}
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(dplyr); library(survival); library(data.table); library(ggplot2)}); OUT_DIR <- path.expand("~/bc_chip_local/results"); YEAR <- 365.25
draws <- fread(path.expand("~/bc_chip_local/data/sample_draw_dates.csv"), select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>% transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>% filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
v <- fread(file.path(OUT_DIR, "bc_chip_variants_reconciled.tsv"))[CHIP == 1 | CHIP == TRUE]; v[, GRID := as.character(GRID)]
pg <- v[, .(nv = .N, nD = sum(Gene == "DNMT3A"), nT = sum(Gene == "TET2"), nO = sum(!Gene %in% c("DNMT3A", "TET2"))), by = GRID]
d <- readRDS(file.path(OUT_DIR, "bc_chip_dmfs_analysis.rds")) %>% mutate(GRID = as.character(GRID)) %>% inner_join(draws, by = "GRID") %>%
  mutate(t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR, time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR) %>% filter(time_from_draw > 0, !is.na(stage), !is.na(receptor)) %>% left_join(pg, by = "GRID")
cat("women:", nrow(d), "| n_chip agrees with variant table:", sum(d$n_chip == coalesce(d$nv, 0L)), "of", nrow(d), "\n"); for (k in c("nD", "nT", "nO")) d[[k]][is.na(d[[k]])] <- 0
n <- d$n_chip; D <- d$dnmt3a_any == 1; Tt <- d$tet2_any == 1; multi <- n >= 2
d$combo <- ifelse(!multi, NA, ifelse(D & Tt, "DNMT3A + TET2", ifelse(D & d$nO > 0, "DNMT3A + other gene", ifelse(D, "DNMT3A x2 or more", ifelse(Tt & d$nO > 0, "TET2 + other gene", ifelse(Tt, "TET2 x2 or more", "other genes only"))))))
COV <- "age_at_draw + entry_years + stage + receptor"; R <- list(); add <- function(...) R[[length(R) + 1]] <<- data.frame(...)
hr <- function(x, term, f) { s <- summary(suppressWarnings(coxph(as.formula(f), x))); c(s$conf.int[term, c(1, 3, 4)], s$coefficients[term, 5]) }
for (o in c("met", "dmfs")) { d$ev <- if (o == "dmfs") d$dmfs_event else as.integer(d$dmfs_event_type %in% c("metastasis", "metastasis first"))
  G <- c(list("Exactly 1 variant" = n == 1, "2 or more variants, all" = multi, "2 or more variants, not DNMT3A + TET2" = multi & !(D & Tt), "2 or more variants, no DNMT3A at all" = multi & !D, "2 or more variants, no TET2 at all" = multi & !Tt), lapply(split(seq_len(nrow(d)), d$combo), function(i) seq_len(nrow(d)) %in% i))
  for (g in names(G)) { k <- n == 0 | G[[g]]; x <- d[k, ]; x$grp <- as.integer(G[[g]][k]); e <- sum(x$ev[x$grp == 1]); h <- if (e >= 3) hr(x, "grp", paste("Surv(time_from_draw, ev) ~ grp +", COV)) else rep(NA, 4)
    add(outcome = o, analysis = "A: vs no CHIP", row = g, n = sum(x$grp), events = e, HR = h[1], lo = h[2], hi = h[3], p = h[4]) }
  x <- d[multi, ]; x$dt <- as.integer(x$dnmt3a_any == 1 & x$tet2_any == 1); h <- hr(x, "dt", "Surv(time_from_draw, ev) ~ dt + age_at_draw + entry_years + stage"); add(outcome = o, analysis = "B: among women with 2 or more variants", row = "DNMT3A + TET2 vs other combinations (adj. age, time to draw, stage)", n = sum(x$dt), events = sum(x$ev[x$dt == 1]), HR = h[1], lo = h[2], hi = h[3], p = h[4])
  d$Dn <- as.integer(D); d$Tn <- as.integer(Tt); d$multi <- as.integer(multi); d$big <- as.integer(d$vaf_cat == "VAF >10%")
  for (m in list(c("C: DNMT3A x TET2 interaction", ""), c("C: interaction, adjusted for 2 or more variants", "+ multi"), c("C: interaction, adjusted for 2 or more variants and VAF >10%", "+ multi + big"))) { h <- hr(d, "Dn:Tn", paste("Surv(time_from_draw, ev) ~ Dn * Tn +", COV, m[2])); add(outcome = o, analysis = m[1], row = "DNMT3A:TET2 interaction term", n = sum(D & Tt), events = sum(d$ev[D & Tt]), HR = h[1], lo = h[2], hi = h[3], p = h[4]) }
  h <- hr(d[n >= 1, ], "multi", paste("Surv(time_from_draw, ev) ~ multi +", COV)); add(outcome = o, analysis = "D: among CHIP carriers", row = "2 or more variants vs exactly 1", n = sum(multi), events = sum(d$ev[multi]), HR = h[1], lo = h[2], hi = h[3], p = h[4]) }
R <- bind_rows(R); write.csv(R %>% mutate(across(c(HR, lo, hi, p), ~ signif(.x, 3))), file.path(OUT_DIR, "table_dnmt3a_tet2_cooperation.csv"), row.names = FALSE); options(width = 220); print(R %>% mutate(across(c(HR, lo, hi), ~ round(.x, 2)), p = signif(p, 2)), row.names = FALSE)
cat("\nexpected DNMT3A+TET2 co-occurrence if independent among all women:", round(sum(D) * sum(Tt) / nrow(d), 1), "observed:", sum(D & Tt), "\n")

# ---- figure: the argument in three steps ----
FIG_DIR <- path.expand("~/bc_chip_local/figures"); S <- c("Each group vs\nwomen without CHIP", "Among women with\n≥2 variants", "DNMT3A × TET2\ninteraction term")
pick <- function(an, rw, sec, lab) R %>% filter(grepl(an, analysis, fixed = TRUE), row == rw | rw == "") %>% mutate(sec = sec, lab = lab)
P <- bind_rows(pick("A:", "Exactly 1 variant", S[1], "Exactly 1 variant"), pick("A:", "2 or more variants, not DNMT3A + TET2", S[1], "≥2 variants, other combinations"), pick("A:", "DNMT3A + TET2", S[1], "DNMT3A + TET2"),
  pick("B:", "", S[2], "DNMT3A + TET2 vs other combinations"), R %>% filter(analysis == "C: DNMT3A x TET2 interaction") %>% mutate(sec = S[3], lab = "Unadjusted"), pick("C: interaction, adjusted for 2 or more variants", "", S[3], "") %>% mutate(lab = ifelse(grepl("VAF", analysis), "+ adjusted for a clone >10%", "Adjusted for ≥2 variants")))
OUTC <- c(met = "Distant Metastasis", dmfs = "Distant Metastasis-Free Survival")
for (o in names(OUTC)) { r <- P %>% filter(outcome == o) %>% mutate(sig = ifelse(p < 0.05, "yes", "no"), txt = sprintf("%.2f [%.2f−%.2f]", HR, lo, hi), cnt = sprintf("%d / %d", events, n), sec = factor(sec, S), row = factor(lab, rev(unique(lab))))
  XMIN <- min(0.35, min(r$lo) * 0.9); XMAX <- max(r$hi) * 1.05; TX <- XMAX * 1.12; CX <- XMAX * 6.4; RIGHT <- XMAX * 10.5; brk <- c(0.25, 0.5, 1, 2, 4, 8, 16); brk <- brk[brk >= XMIN & brk <= XMAX]
  hd <- data.frame(sec = factor(S[1], S), x = c(TX, CX), lab = c("HR [95% CI]", paste0(c(met = "metastases", dmfs = "events")[[o]], " / n")))
  g <- ggplot(r, aes(HR, row)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.8) + geom_point(aes(colour = sig), size = 3.4) +
    geom_text(aes(x = TX, label = txt, fontface = ifelse(sig == "yes", "bold", "plain")), hjust = 0, size = 3.2) + geom_text(aes(x = CX, label = cnt), hjust = 0.5, size = 3.2, colour = "grey20") + geom_text(data = hd, aes(x = x, y = Inf, label = lab, hjust = ifelse(x == TX, 0, 0.5)), vjust = -0.7, size = 3.2, fontface = "bold", inherit.aes = FALSE) +
    scale_colour_manual(values = c(yes = "#E41A1C", no = "#2B4FD8"), guide = "none") + scale_x_log10(breaks = brk, labels = as.character(brk), limits = c(XMIN, RIGHT), expand = expansion(mult = 0.02)) + coord_cartesian(clip = "off") + facet_grid(sec ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = OUTC[[o]], subtitle = "Is DNMT3A + TET2 different from any two CHIP variants?", x = "Adjusted hazard ratio (95% CI), log scale", y = NULL) + theme_minimal(base_size = 12) +
    theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"), axis.text = element_text(colour = "black", size = 10.5),
      axis.title.x = element_text(size = 11, hjust = 0.1), plot.title = element_text(hjust = 0.5, size = 13), plot.subtitle = element_text(hjust = 0.5, size = 10, colour = "grey25", margin = margin(b = 22)), plot.margin = margin(8, 12, 6, 8), strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 9.5, colour = "grey20", hjust = 1), panel.spacing.y = unit(0.9, "lines"))
  f <- file.path(FIG_DIR, paste0("forest_dnmt3a_tet2_cooperation_", o)); ggsave(paste0(f, ".pdf"), g, width = 10, height = 4.6, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)); ggsave(paste0(f, ".png"), g, width = 10, height = 4.6, dpi = 300, bg = "white") }
