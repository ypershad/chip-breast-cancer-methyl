#!/usr/bin/env Rscript
# bc_chip 26 — Metastasis and DMFS by CHIP mutation pattern, follow-up from the blood draw (set and model of scripts 19/21:
# Cox model adjusted for age at draw, years from diagnosis to draw, stage and receptor).
# Each row is its own model: women in that group against women without CHIP (other carriers left out). Rows overlap:
# women with both a DNMT3A and a TET2 variant are also counted in the ">= 2 variants" row.
# Groups: any CHIP; exactly one variant, in DNMT3A / in TET2 / in another gene; DNMT3A and TET2 variants in the same woman; two or more variants in any genes.
# Output: results/table_forest_mutation_pattern.csv, figures/forest_mutation_pattern_<met|dmfs>.{pdf,png}
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(dplyr); library(survival); library(ggplot2); library(data.table)})
OUT_DIR <- path.expand("~/bc_chip_local/results"); FIG_DIR <- path.expand("~/bc_chip_local/figures"); YEAR <- 365.25
draws <- fread(path.expand("~/bc_chip_local/data/sample_draw_dates.csv"), select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>% transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>% filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
d <- readRDS(file.path(OUT_DIR, "bc_chip_dmfs_analysis.rds")) %>% mutate(GRID = as.character(GRID)) %>% inner_join(draws, by = "GRID") %>%
  mutate(t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR, time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR) %>% filter(time_from_draw > 0, !is.na(stage), !is.na(receptor))
D <- d$dnmt3a_any == 1; Tt <- d$tet2_any == 1; n <- d$n_chip; cat("women:", nrow(d), "\n")
G <- list("Any CHIP" = n >= 1, "Single variant, DNMT3A" = n == 1 & D, "Single variant, TET2" = n == 1 & Tt, "Single variant, other gene" = n == 1 & !D & !Tt, "DNMT3A + TET2 co-occurring" = D & Tt, "≥2 variants (any genes)" = n >= 2)
OUTC <- c(met = "Distant Metastasis", dmfs = "Distant Metastasis-Free Survival"); R <- list()
for (o in names(OUTC)) { d$ev <- if (o == "dmfs") d$dmfs_event else as.integer(d$dmfs_event_type %in% c("metastasis", "metastasis first")); ref <- n == 0
  R[[length(R) + 1]] <- data.frame(outcome = o, group = "No CHIP (reference)", n = sum(ref), events = sum(d$ev[ref]), HR = 1, lo = NA, hi = NA, p = NA)
  for (g in names(G)) { x <- d[ref | G[[g]], ]; x$grp <- as.integer(G[[g]][ref | G[[g]]]); s <- summary(coxph(Surv(time_from_draw, ev) ~ grp + age_at_draw + entry_years + stage + receptor, data = x))
    R[[length(R) + 1]] <- data.frame(outcome = o, group = g, n = sum(x$grp), events = sum(x$ev[x$grp == 1]), HR = s$conf.int["grp", 1], lo = s$conf.int["grp", 3], hi = s$conf.int["grp", 4], p = s$coefficients["grp", 5]) } }
R <- bind_rows(R); write.csv(R %>% mutate(across(c(HR, lo, hi, p), ~ signif(.x, 3))), file.path(OUT_DIR, "table_forest_mutation_pattern.csv"), row.names = FALSE); print(R %>% mutate(across(c(HR, lo, hi), ~ round(.x, 2)), p = signif(p, 2)), row.names = FALSE)
for (o in names(OUTC)) { r <- R %>% filter(outcome == o) %>% mutate(is_ref = is.na(p), sig = ifelse(is_ref, "ref", ifelse(p < 0.05, "yes", "no")), txt = ifelse(is_ref, "1.00 (reference)", sprintf("%.2f [%.2f−%.2f]", HR, lo, hi)), cnt = sprintf("%d / %s", events, format(n, big.mark = ",")), row = factor(group, rev(group)))
  XMIN <- min(0.5, min(r$lo, na.rm = TRUE) * 0.9); XMAX <- max(r$hi, na.rm = TRUE) * 1.05; TX <- XMAX * 1.12; CX <- XMAX * 6.2; RIGHT <- XMAX * 10.5; brk <- c(0.25, 0.5, 1, 2, 4, 8, 16); brk <- brk[brk >= XMIN & brk <= XMAX]
  hd <- data.frame(x = c(TX, CX), lab = c("HR [95% CI]", paste0(c(met = "metastases", dmfs = "events")[[o]], " / n")))
  p <- ggplot(r, aes(HR, row)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.8, colour = "black", na.rm = TRUE) + geom_point(aes(colour = sig, shape = sig), size = 3.5) +
    geom_text(aes(x = TX, label = txt, fontface = ifelse(sig == "yes", "bold", "plain")), hjust = 0, size = 3.3) + geom_text(aes(x = CX, label = cnt), hjust = 0.5, size = 3.3, colour = "grey20") + geom_text(data = hd, aes(x = x, y = Inf, label = lab, hjust = ifelse(x == TX, 0, 0.5)), vjust = -0.7, size = 3.3, fontface = "bold", inherit.aes = FALSE) +
    scale_colour_manual(values = c(yes = "#E41A1C", no = "#2B4FD8", ref = "grey35"), guide = "none") + scale_shape_manual(values = c(yes = 16, no = 16, ref = 18), guide = "none") +
    scale_x_log10(breaks = brk, labels = as.character(brk), limits = c(XMIN, RIGHT), expand = expansion(mult = 0.02)) + coord_cartesian(clip = "off") + labs(title = OUTC[[o]], subtitle = "By CHIP mutation pattern; each group vs women without CHIP", x = "Adjusted hazard ratio (95% CI), log scale", y = NULL) + theme_minimal(base_size = 12) +
    theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"), axis.text = element_text(colour = "black", size = 11),
      axis.title.x = element_text(size = 11, hjust = 0.1), plot.title = element_text(hjust = 0.5, size = 13), plot.subtitle = element_text(hjust = 0.5, size = 10, colour = "grey25", margin = margin(b = 22)), plot.margin = margin(8, 12, 6, 8))
  f <- file.path(FIG_DIR, paste0("forest_mutation_pattern_", o)); ggsave(paste0(f, ".pdf"), p, width = 9.2, height = 3.9, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)); ggsave(paste0(f, ".png"), p, width = 9.2, height = 3.9, dpi = 300, bg = "white") }
