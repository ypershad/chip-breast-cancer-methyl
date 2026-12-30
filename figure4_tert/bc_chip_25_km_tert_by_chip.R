#!/usr/bin/env Rscript
# bc_chip 25 — Kaplan-Meier curves for TERT chr5:1287079 (G/G vs A carrier) by CHIP, follow-up from the blood draw.
# Same women and genotypes as script 23 (VCF genotypes plus the pileup genotypes of women from earlier sequencing projects); unadjusted curves.
# Four groups: no CHIP G/G, no CHIP A carrier, CHIP G/G, CHIP A carrier; also DNMT3A and TET2 carriers (any variant in the gene) against women without CHIP.
# The p-value on each panel is the log-rank test across all groups shown.
# Output: figures/km_germline/km_fromdraw_<outcome>_tert_by_<chip|dnmt3a|tet2>.pdf (+ png), results/table_km_tert_by_chip_summary.csv
suppressPackageStartupMessages({library(dplyr); library(survival); library(data.table)})
KM_LIB_ONLY <- TRUE; source(path.expand("~/bc_chip_local/scripts/bc_chip_18_km_styled.R"))   # km_panel(), d0, OUT_DIR
YEAR <- 365.25; DL <- path.expand("~/Downloads")
draws <- fread(path.expand("~/bc_chip_local/data/sample_draw_dates.csv"), select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>% transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>% filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
g <- rbind(fread(file.path(DL, "bcchip_germline_genotypes_wide_12152026.tsv")), fread(file.path(DL, "bcchip_pileup_genotypes_wide_12152026.tsv")), fill = TRUE); setnames(g, "sample", "sample_id")
pmap <- fread(file.path(OUT_DIR, "prior_run_sample_map.tsv"), colClasses = "character")[, .(GRID, prior_sample = sample_id)]
d0 <- d0 %>% mutate(GRID = as.character(GRID)) %>% left_join(pmap, by = "GRID") %>% mutate(sample_id = coalesce(as.character(sample_id), prior_sample)) %>% inner_join(draws, by = "GRID") %>%
  mutate(t0 = pmax(draw_date, dx_date), time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, chipb = as.integer(vaf_cat != "No CHIP")) %>% filter(time_from_draw > 0) %>% inner_join(g, by = "sample_id") %>% filter(!is.na(TERT_5_1287079)) %>%
  mutate(car = TERT_5_1287079 > 0, grp4 = factor(paste(ifelse(chipb == 1, "CHIP", "No CHIP"), ifelse(car, "A", "G")), c("No CHIP G", "No CHIP A", "CHIP G", "CHIP A")))
cat("women:", nrow(d0), "\n")
TIME_VAR <- "time_from_draw"; XLAB <- "Years since blood draw"; XMAX <- 12; TIMES <- seq(0, XMAX, 3); PAL <- c("grey45", "grey72", "#C0392B", "#3B7BB5")
FIG_DIR <- path.expand("~/bc_chip_local/figures/km_germline"); dir.create(FIG_DIR, showWarnings = FALSE)
lab <- function(x) c("No CHIP, G/G", "No CHIP, A carrier", paste0(x, ", G/G"), paste0(x, ", A carrier"))
for (o in c("met", "dmfs")) { km_panel(d0, "grp4", lab("CHIP"), "TERT chr5:1287079 by CHIP", o, sprintf("km_fromdraw_%s_tert_by_chip", o))
  for (gene in c("dnmt3a", "tet2")) { x <- d0[d0$chipb == 0 | d0[[paste0(gene, "_any")]] == 1, ]; km_panel(x, "grp4", lab(toupper(gene)), paste("TERT chr5:1287079 by", toupper(gene), "CHIP"), o, sprintf("km_fromdraw_%s_tert_by_%s", o, gene)) } }
write.csv(bind_rows(summary_rows), file.path(OUT_DIR, "table_km_tert_by_chip_summary.csv"), row.names = FALSE); print(bind_rows(summary_rows)[, c("file", "group", "n", "events", "surv_10y", "ci_lo", "ci_hi", "logrank_p")], row.names = FALSE)
