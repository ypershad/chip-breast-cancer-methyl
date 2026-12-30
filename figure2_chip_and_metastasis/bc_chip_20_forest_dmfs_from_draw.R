#!/usr/bin/env Rscript
# bc_chip 20 — Forest plot (panel D): adjusted hazard ratios for CHIP, follow-up from the blood draw.
#
# Same set and model as script 19's "from_draw" analysis: DMFS analysis set, exact draw date, event-free
# at the draw; time zero = draw (or diagnosis if the draw came first);
# Surv(time from draw, event) ~ exposure + age at draw + years from diagnosis to draw + stage + receptor.
# Three models, each against women without CHIP: any CHIP; clone size (VAF 2-10%, >10%);
# gene of the largest clone (DNMT3A, TET2, other genes).
# BC_OUTCOME = dmfs (default; metastasis or death) or met (metastasis only, death censored).
# Output: figures/forest_<outcome>_from_draw.{pdf,png,svg}, results/table_forest_<outcome>_from_draw.csv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({library(dplyr); library(survival); library(ggplot2); library(data.table)})
OUT_DIR <- Sys.getenv("BC_OUT_DIR", path.expand("~/bc_chip_local/results"))
FIG_DIR <- Sys.getenv("BC_FIG_DIR", path.expand("~/bc_chip_local/figures"))
DATA_DIR <- Sys.getenv("BC_DATA_DIR", path.expand("~/Downloads"))
DRAW_CSV <- Sys.getenv("BC_DRAW_CSV", path.expand("~/bc_chip_local/data/sample_draw_dates.csv"))
OUTCOME <- Sys.getenv("BC_OUTCOME", "dmfs"); stopifnot(OUTCOME %in% c("dmfs", "met"))
# BC_GENE_DEF = top (gene of the largest clone; one model, each carrier in one row) or any (any variant in the gene;
# one model per gene against women without CHIP, a carrier of both DNMT3A and TET2 counts in both rows;
# "Other Genes" = carriers with no DNMT3A or TET2 variant).
GENE_DEF <- Sys.getenv("BC_GENE_DEF", "top"); stopifnot(GENE_DEF %in% c("top", "any"))
SUFFIX <- if (GENE_DEF == "any") "_any_variant" else ""
TITLE <- c(dmfs = "Distant Metastasis-Free Survival", met = "Distant Metastasis")[[OUTCOME]]
YEAR <- 365.25

draws <- fread(DRAW_CSV, select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>%
  transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>%
  filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
d <- readRDS(file.path(OUT_DIR, "bc_chip_dmfs_analysis.rds")) %>% mutate(GRID = as.character(GRID)) %>% inner_join(draws, by = "GRID") %>%
  mutate(ev = if (OUTCOME == "dmfs") dmfs_event else as.integer(dmfs_event_type %in% c("metastasis", "metastasis first")),
         t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR,
         time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR,
         chip_any = factor(ifelse(vaf_cat == "No CHIP", "No CHIP", "CHIP"), c("No CHIP", "CHIP"))) %>%
  filter(time_from_draw > 0, !is.na(stage), !is.na(receptor))
cat("outcome:", OUTCOME, "| gene definition:", GENE_DEF, "| n =", nrow(d), "| events =", sum(d$ev), "\n")

rows <- function(x, labels, d = get("d", envir = globalenv())) {
  f <- coxph(as.formula(paste("Surv(time_from_draw, ev) ~", x, "+ age_at_draw + entry_years + stage + receptor")), data = d); s <- summary(f)
  k <- grep(paste0("^", x), rownames(s$coefficients)); n <- table(d[[x]])[-1]; e <- tapply(d$ev, d[[x]], sum)[-1]
  data.frame(label = labels, n = as.integer(n), events = as.integer(e), HR = s$conf.int[k, 1], lo = s$conf.int[k, 3], hi = s$conf.int[k, 4], p = s$coefficients[k, 5], row.names = NULL)
}
GENE_ANY <- list(DNMT3A = d$dnmt3a_any == 1, TET2 = d$tet2_any == 1, "Other Genes" = d$vaf_cat != "No CHIP" & d$dnmt3a_any == 0 & d$tet2_any == 0)
r <- bind_rows(rows("chip_any", "CHIP"), rows("vaf_cat", c("VAF 2−10%", "VAF >10%")), if (GENE_DEF == "top") rows("gene_grp", c("DNMT3A", "TET2", "Other Genes")) else bind_rows(lapply(names(GENE_ANY), function(g) {
                 dg <- d[d$vaf_cat == "No CHIP" | GENE_ANY[[g]], ]; dg$carrier <- factor(ifelse(dg$vaf_cat == "No CHIP", "No CHIP", "Carrier"), c("No CHIP", "Carrier")); rows("carrier", g, dg) }))) %>%
  mutate(n_ref = sum(d$chip_any == "No CHIP"), events_ref = sum(d$ev[d$chip_any == "No CHIP"]),
         sig = p < 0.05, txt = sprintf("%.2f [%.2f−%.2f]", HR, lo, hi), label = factor(label, levels = rev(label)))
print(r %>% transmute(label, n, events, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2)), row.names = FALSE)
write.csv(r %>% transmute(outcome = OUTCOME, gene_definition = GENE_DEF, label, n, events, n_ref, events_ref, HR = round(HR, 3), CI_low = round(lo, 3), CI_high = round(hi, 3), p = signif(p, 3)),
          file.path(OUT_DIR, sprintf("table_forest_%s_from_draw%s.csv", OUTCOME, SUFFIX)), row.names = FALSE)

# The estimate label sits just right of each interval.
XMIN <- min(0.8, r$lo * 0.95); XMAX <- max(r$hi) * 1.08; RIGHT <- XMAX * 1.9
r <- r %>% mutate(tx = hi * 1.06, hj = 0)
brk <- c(0.8, 1, 2, 4, 8); brk <- brk[brk <= RIGHT]
p <- ggplot(r, aes(HR, label)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.28, linewidth = 0.8, colour = "black") +
  geom_point(aes(colour = sig), size = 3.4) +
  geom_text(aes(x = tx, label = txt, hjust = hj), size = 3.3) +
  scale_colour_manual(values = c(`TRUE` = "#E41A1C", `FALSE` = "#2B4FD8"), guide = "none") +
  scale_x_log10(breaks = brk, labels = sprintf("%.1f", brk), limits = c(XMIN, RIGHT), expand = expansion(mult = 0.02)) +
  labs(title = TITLE, x = "Adjusted hazard ratio (95% CI), log scale", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"),
        axis.text = element_text(colour = "black", size = 11.5), axis.title.x = element_text(size = 11.5),
        plot.title = element_text(hjust = 0.5, size = 13), plot.margin = margin(8, 12, 6, 8))
nm <- file.path(FIG_DIR, sprintf("forest_%s_from_draw%s", OUTCOME, SUFFIX)); W <- 5.6; H <- 4.2
ggsave(paste0(nm, ".pdf"), p, width = W, height = H, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height))
ggsave(paste0(nm, ".png"), p, width = W, height = H, dpi = 300, bg = "white")
ggsave(paste0(nm, ".svg"), p, width = W, height = H)
cat("wrote", nm, "\n")
