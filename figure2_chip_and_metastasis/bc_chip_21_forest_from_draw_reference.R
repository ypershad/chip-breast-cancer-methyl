#!/usr/bin/env Rscript
# bc_chip 21 — Driver-gene forest plots with the reference group shown; follow-up from the blood draw; ANY-variant gene definition.
# Same set and model as script 20: DMFS analysis set, exact draw date, event-free at the draw; time zero = draw (or diagnosis if later);
# Surv(time from draw, event) ~ exposure + age at draw + years from diagnosis to draw + stage + receptor. Reference = women without CHIP.
# Both outcomes: dmfs (metastasis or death) and met (metastasis only, death censored).
# Main plot rows:     CHIP | VAF 2-10%, > 10% (largest clone; one model) | DNMT3A, TET2 (any variant in the gene; one model each),
#                     Other genes (carriers with no DNMT3A or TET2 variant).
# Detailed plot adds: DNMT3A and TET2 by that gene's largest VAF (2-10%, > 10%); DNMT3A R882 vs other DNMT3A; TET2 predicted loss of
#                     function (frameshift, stop-gain, splice site) vs other TET2 (missense / in-frame).
# Variant class comes from results/bc_chip_variants_reconciled.tsv: a carrier is R882 / pLoF if ANY of her variants in the gene is;
# "other" needs every variant in the gene to be annotated. Variants from prior sequencing have no protein annotation, so those
# carriers are left out of the variant-class rows only (counts printed).
# Output: figures/forest_<outcome>_from_draw_any_variant_ref.{pdf,png}, ..._detailed.{pdf,png}, results/table_forest_<outcome>_from_draw_any_variant_detailed.csv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(dplyr); library(survival); library(ggplot2); library(data.table)})
OUT_DIR <- path.expand("~/bc_chip_local/results"); FIG_DIR <- path.expand("~/bc_chip_local/figures"); YEAR <- 365.25
DRAW_CSV <- Sys.getenv("BC_DRAW_CSV", path.expand("~/bc_chip_local/data/sample_draw_dates.csv"))
draws <- fread(DRAW_CSV, select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>% transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>% filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
v <- fread(file.path(OUT_DIR, "bc_chip_variants_reconciled.tsv"))[CHIP == 1 & Gene %in% c("DNMT3A", "TET2")]; v[, GRID := as.character(GRID)]
v[, annotated := !is.na(Func)][, r882 := annotated & grepl("p\\.R882", AAChange)][, plof := annotated & (Func == "splicing" | grepl("fs|p\\.[A-Z][0-9]+X|\\*", AAChange))]
cls <- v[, .(annotated = all(annotated), r882 = any(r882), plof = any(plof)), by = .(GRID, Gene)]
d3 <- cls[Gene == "DNMT3A", .(GRID, d3_class = fifelse(r882, "R882", fifelse(annotated, "other", NA_character_)))]; t2 <- cls[Gene == "TET2", .(GRID, t2_class = fifelse(plof, "pLoF", fifelse(annotated, "other", NA_character_)))]
d0 <- readRDS(file.path(OUT_DIR, "bc_chip_dmfs_analysis.rds")) %>% mutate(GRID = as.character(GRID)) %>% inner_join(draws, by = "GRID") %>% left_join(d3, by = "GRID") %>% left_join(t2, by = "GRID") %>%
  mutate(t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR, time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR, nochip = vaf_cat == "No CHIP") %>%
  filter(time_from_draw > 0, !is.na(stage), !is.na(receptor))
cat("DNMT3A carriers by class:\n"); print(table(d0$d3_class[d0$dnmt3a_any == 1], useNA = "a")); cat("TET2 carriers by class:\n"); print(table(d0$t2_class[d0$tet2_any == 1], useNA = "a"))
# one Cox model: reference = No CHIP, exposure groups given as a named list of logical vectors (mutually exclusive)
fit <- function(d, groups, section) { g <- rep(NA_character_, nrow(d)); g[d$nochip] <- "ref"; for (k in names(groups)) g[groups[[k]] & !d$nochip] <- k
  x <- d[!is.na(g), ]; x$g <- factor(g[!is.na(g)], c("ref", names(groups))); s <- summary(coxph(Surv(time_from_draw, ev) ~ g + age_at_draw + entry_years + stage + receptor, data = x)); i <- paste0("g", names(groups))
  data.frame(section, label = names(groups), n = as.integer(table(x$g)[-1]), events = as.integer(tapply(x$ev, x$g, sum)[-1]), HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, 5], row.names = NULL) }
run <- function(OUTCOME) { d <- d0 %>% mutate(ev = if (OUTCOME == "dmfs") dmfs_event else as.integer(dmfs_event_type %in% c("metastasis", "metastasis first")))
  ref <- data.frame(section = "ref", label = "No CHIP (reference)", n = sum(d$nochip), events = sum(d$ev[d$nochip]), HR = 1, lo = NA, hi = NA, p = NA)
  other <- d$dnmt3a_any == 0 & d$tet2_any == 0
  r <- bind_rows(ref, fit(d, list(CHIP = !d$nochip), "CHIP"), fit(d, list(`CHIP, VAF 2−10%` = d$vaf_cat == "VAF 2-10%", `CHIP, VAF >10%` = d$vaf_cat == "VAF >10%"), "CHIP"),
    fit(d, list(DNMT3A = d$dnmt3a_any == 1), "Driver gene"), fit(d, list(TET2 = d$tet2_any == 1), "Driver gene"), fit(d, list(`Other genes` = other), "Driver gene"),
    fit(d, list(`DNMT3A, VAF 2−10%` = d$vaf_cat_dnmt3a_any %in% "DNMT3A 2-10%", `DNMT3A, VAF >10%` = d$vaf_cat_dnmt3a_any %in% "DNMT3A >10%"), "DNMT3A"),
    fit(d, list(`DNMT3A R882` = d$d3_class %in% "R882", `DNMT3A non-R882` = d$d3_class %in% "other"), "DNMT3A"),
    fit(d, list(`TET2, VAF 2−10%` = d$vaf_cat_tet2_any %in% "TET2 2-10%", `TET2, VAF >10%` = d$vaf_cat_tet2_any %in% "TET2 >10%"), "TET2"),
    fit(d, list(`TET2 pLoF` = d$t2_class %in% "pLoF", `TET2 non-pLoF` = d$t2_class %in% "other"), "TET2")) %>% mutate(outcome = OUTCOME)
  print(r %>% transmute(section, label, n, events, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2)), row.names = FALSE)
  write.csv(r %>% transmute(outcome, section, label, n, events, HR = round(HR, 3), CI_low = round(lo, 3), CI_high = round(hi, 3), p = signif(p, 3)), file.path(OUT_DIR, sprintf("table_forest_%s_from_draw_any_variant_detailed.csv", OUTCOME)), row.names = FALSE)
  TITLE <- c(dmfs = "Distant Metastasis-Free Survival", met = "Distant Metastasis")[[OUTCOME]]; EV <- c(dmfs = "events", met = "metastases")[[OUTCOME]]
  draw <- function(r, file, W, H, faceted) { r <- r %>% mutate(is_ref = section == "ref", sig = ifelse(is_ref, "ref", ifelse(p < 0.05, "yes", "no")), txt = ifelse(is_ref, "1.00 (reference)", sprintf("%.2f [%.2f−%.2f]", HR, lo, hi)),
      cnt = sprintf("%d / %s", events, format(n, big.mark = ",")), label = factor(label, rev(unique(label))), section = factor(ifelse(is_ref, " ", section), unique(ifelse(is_ref, " ", section))))
    XMIN <- min(0.5, min(r$lo, na.rm = TRUE) * 0.9); XMAX <- max(r$hi, na.rm = TRUE) * 1.05; TX <- XMAX * 1.12; CX <- XMAX * 4.6; RIGHT <- XMAX * 9; brk <- c(0.25, 0.5, 1, 2, 4, 8, 16); brk <- brk[brk >= XMIN & brk <= XMAX]
    hd <- data.frame(section = factor(levels(r$section)[1], levels(r$section)), x = c(TX, CX), lab = c("HR [95% CI]", paste0(EV, " / n")))
    p <- ggplot(r, aes(HR, label)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.28, linewidth = 0.8, colour = "black", na.rm = TRUE) +
      geom_point(aes(colour = sig, shape = sig), size = 3.4) + geom_text(aes(x = TX, label = txt, fontface = ifelse(sig == "yes", "bold", "plain")), hjust = 0, size = 3.2) + geom_text(aes(x = CX, label = cnt), hjust = 0.5, size = 3.2, colour = "grey20") +
      geom_text(data = hd, aes(x = x, y = Inf, label = lab, hjust = ifelse(x == TX, 0, 0.5)), vjust = -0.7, size = 3.2, fontface = "bold", inherit.aes = FALSE) +
      scale_colour_manual(values = c(yes = "#E41A1C", no = "#2B4FD8", ref = "grey35"), guide = "none") + scale_shape_manual(values = c(yes = 16, no = 16, ref = 18), guide = "none") +
      scale_x_log10(breaks = brk, labels = as.character(brk), limits = c(XMIN, RIGHT), expand = expansion(mult = 0.02)) + coord_cartesian(clip = "off") +
      facet_grid(section ~ ., scales = "free_y", space = "free_y", switch = "y") + labs(title = TITLE, x = "Adjusted hazard ratio (95% CI), log scale", y = NULL) + theme_minimal(base_size = 12) +
      theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"),
            axis.text = element_text(colour = "black", size = 11), axis.title.x = element_text(size = 11.5, hjust = 0.2), plot.title = element_text(hjust = 0.5, size = 13, margin = margin(b = 22)), plot.margin = margin(8, 12, 6, 8),
            strip.placement = "outside", strip.text.y.left = if (faceted) element_text(angle = 90, face = "bold", size = 9.5, colour = "grey25") else element_blank(), panel.spacing.y = unit(if (faceted) 0.7 else 0.15, "lines"))
    ggsave(paste0(file, ".pdf"), p, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)); ggsave(paste0(file, ".png"), p, width = W, height = H, dpi = 300, bg = "white"); cat("wrote", file, "\n") }
  draw(r %>% filter(section %in% c("ref", "CHIP", "Driver gene")), file.path(FIG_DIR, sprintf("forest_%s_from_draw_any_variant_ref", OUTCOME)), 7.6, 4.3, FALSE)
  draw(r, file.path(FIG_DIR, sprintf("forest_%s_from_draw_any_variant_detailed", OUTCOME)), 8.4, 7.2, TRUE) }
for (o in c("dmfs", "met")) { cat("\n=====", o, "\n"); run(o) }
