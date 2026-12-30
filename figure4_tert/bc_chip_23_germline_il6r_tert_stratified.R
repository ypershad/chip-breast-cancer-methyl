#!/usr/bin/env Rscript
# bc_chip 23 — IL6R Asp358Ala (rs2228145) and TERT chr5:1287079, each coded as carrier of the alt allele vs not (0 vs any copy), and the risk of
# metastasis / DMFS across CHIP groups. Same set and model as script 22 (follow-up from the draw; adjusted for age at draw, years from diagnosis
# to draw, stage, receptor and race group; women genotyped in the main sequencing run). MSI2 is kept in the tables with the same coding but not plotted.
# Every row is a hazard ratio against one common reference: women without CHIP who do not carry the allele.
#   No CHIP and CHIP rows: one model in all women (4 groups).   VAF 2-10% and > 10% (largest clone): one model in all women (6 groups).
#   DNMT3A, TET2 (any variant in the gene): one model each, in women without CHIP plus carriers of that gene.
# P interaction = likelihood-ratio test of carrier x CHIP group in the same women (for the two VAF groups: each vs no CHIP, other VAF group left out).
# Rows with fewer than 3 events are not estimated.
# Output: results/table_germline_il6r_tert_stratified.csv, figures/forest_germline_<IL6R|TERT>_stratified_<met|dmfs>.{pdf,png}
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(dplyr); library(survival); library(ggplot2); library(data.table)})
OUT_DIR <- path.expand("~/bc_chip_local/results"); FIG_DIR <- path.expand("~/bc_chip_local/figures"); YEAR <- 365.25
DRAW_CSV <- Sys.getenv("BC_DRAW_CSV", path.expand("~/bc_chip_local/data/sample_draw_dates.csv")); GENO <- Sys.getenv("BC_GENO", path.expand("~/Downloads/bcchip_germline_genotypes_wide_12152026.tsv"))
VAR <- data.frame(key = c("IL6R", "TERT", "MSI2"), col = c("IL6R_rs2228145_D358A", "TERT_5_1287079", "MSI2_17_57420875"), title = c("IL6R Asp358Ala (rs2228145)", "TERT chr5:1287079 G>A", "MSI2 chr17:57420875 C>T"),
  non = c("Asp/Asp", "G/G", "C/C"), car = c("Ala carrier", "A carrier", "T carrier"), plot = c(TRUE, TRUE, FALSE))
draws <- fread(DRAW_CSV, select = c("GRID", "SHIFTED_SAMPLE_DATE")) %>% transmute(GRID = as.character(GRID), draw_date = as.Date(SHIFTED_SAMPLE_DATE, "%m/%d/%Y")) %>% filter(!is.na(draw_date)) %>% distinct(GRID, .keep_all = TRUE)
g <- fread(GENO); setnames(g, "sample", "sample_id"); g$geno_source <- "VCF"
# women sequenced in earlier projects (two earlier sequencing projects): genotypes by BAM pileup (pileup script in the private workspace repository). BC_PRIOR=0 leaves them out.
PILEUP <- Sys.getenv("BC_PILEUP", path.expand("~/Downloads/bcchip_pileup_genotypes_wide_12152026.tsv")); PMAP <- path.expand("~/bc_chip_local/results/prior_run_sample_map.tsv"); pmap <- data.table(GRID = character(), prior_sample = character())
if (Sys.getenv("BC_PRIOR", "1") == "1" && file.exists(PILEUP)) { gp <- fread(PILEUP); setnames(gp, "sample", "sample_id"); gp$geno_source <- "pileup"; g <- rbind(g, gp, fill = TRUE); pmap <- fread(PMAP, colClasses = "character")[, .(GRID, prior_sample = sample_id)] }
d0 <- readRDS(file.path(OUT_DIR, "bc_chip_dmfs_analysis.rds")) %>% mutate(GRID = as.character(GRID)) %>% left_join(pmap, by = "GRID") %>% mutate(sample_id = dplyr::coalesce(as.character(sample_id), prior_sample)) %>% inner_join(draws, by = "GRID") %>%
  mutate(t0 = pmax(draw_date, dx_date), entry_years = as.numeric(t0 - dx_date) / YEAR, time_from_draw = as.numeric(dmfs_end_date - t0) / YEAR, age_at_draw = as.numeric(t0 - dob) / YEAR, chipb = as.integer(vaf_cat != "No CHIP")) %>%
  filter(time_from_draw > 0, !is.na(stage), !is.na(receptor)) %>% inner_join(g, by = "sample_id") %>% mutate(race_grp = droplevels(factor(race_grp)))
COV <- "age_at_draw + entry_years + stage + receptor + race_grp"; OUTC <- c(met = "Distant Metastasis", dmfs = "Distant Metastasis-Free Survival"); MINEV <- 3
# one model: 'grp' = character vector of CHIP group per woman ("No CHIP" or a group name; NA = left out); returns one row per group x genotype
fit <- function(d, grp, groups) { x <- d[!is.na(grp), ]; x$grp <- grp[!is.na(grp)]; lv <- as.vector(t(outer(c("No CHIP", groups), c("non", "car"), paste, sep = "|"))); x$cell <- factor(paste(x$grp, ifelse(x$car == 1, "car", "non"), sep = "|"), lv)
  ne <- tapply(x$ev, x$cell, sum); ne[is.na(ne)] <- 0; nn <- table(x$cell); keep <- names(ne)[ne >= MINEV | names(ne) == lv[1]]; y <- x[x$cell %in% keep, ]; y$cell <- factor(y$cell, keep)
  s <- summary(suppressWarnings(coxph(as.formula(paste("Surv(time_from_draw, ev) ~ cell +", COV)), data = y))); out <- data.frame(group = sub("\\|.*", "", lv), carrier = sub(".*\\|", "", lv), n = as.integer(nn[lv]), events = as.integer(ne[lv]), HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
  for (k in keep[-1]) { i <- match(k, lv); r <- paste0("cell", k); out[i, c("HR", "lo", "hi", "p")] <- c(s$conf.int[r, c(1, 3, 4)], s$coefficients[r, 5]) }; out$HR[1] <- 1
  out$p_int <- NA_real_; for (gname in groups) { z <- x[x$grp %in% c("No CHIP", gname), ]; z$gi <- as.integer(z$grp == gname); m0 <- coxph(as.formula(paste("Surv(time_from_draw, ev) ~ car + gi +", COV)), z); m1 <- suppressWarnings(coxph(as.formula(paste("Surv(time_from_draw, ev) ~ car * gi +", COV)), z))
    out$p_int[out$group == gname] <- anova(m0, m1)[2, 4]; out$int_HR[out$group == gname] <- unname(exp(coef(m1)["car:gi"])) }
  out }
cat("women in models:", nrow(d0), "\n"); print(table(source = d0$geno_source, CHIP = d0$chipb)); SFX <- if (any(d0$geno_source == "pileup")) "" else "_vcf_only"
R <- list()
for (i in seq_len(nrow(VAR))) for (o in names(OUTC)) { d <- d0 %>% mutate(ev = if (o == "dmfs") dmfs_event else as.integer(dmfs_event_type %in% c("metastasis", "metastasis first"))); d$car <- as.integer(d[[VAR$col[i]]] > 0); d <- d[!is.na(d$car), ]; no <- d$chipb == 0
  a <- fit(d, ifelse(no, "No CHIP", "CHIP"), "CHIP"); b <- fit(d, ifelse(no, "No CHIP", ifelse(d$vaf_cat == "VAF 2-10%", "CHIP, VAF 2−10%", "CHIP, VAF >10%")), c("CHIP, VAF 2−10%", "CHIP, VAF >10%"))
  c1 <- fit(d, ifelse(no, "No CHIP", ifelse(d$dnmt3a_any == 1, "DNMT3A", NA)), "DNMT3A"); c2 <- fit(d, ifelse(no, "No CHIP", ifelse(d$tet2_any == 1, "TET2", NA)), "TET2")
  R[[length(R) + 1]] <- cbind(variant = VAR$key[i], outcome = o, bind_rows(a, b[b$group != "No CHIP", ], c1[c1$group != "No CHIP", ], c2[c2$group != "No CHIP", ])) }
R <- bind_rows(R); R$genotype <- ifelse(R$carrier == "car", VAR$car[match(R$variant, VAR$key)], VAR$non[match(R$variant, VAR$key)])
write.csv(R %>% transmute(variant, outcome, group, genotype, n, events, HR = signif(HR, 3), CI_low = signif(lo, 3), CI_high = signif(hi, 3), p = signif(p, 3), interaction_HR = signif(int_HR, 3), p_interaction = signif(p_int, 3)), file.path(OUT_DIR, paste0("table_germline_il6r_tert_stratified", SFX, ".csv")), row.names = FALSE)
options(width = 200); print(R %>% transmute(variant, outcome, group, genotype, n, events, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2), int_HR = round(int_HR, 2), p_int = signif(p_int, 2)), row.names = FALSE)
pf <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p)))
for (i in which(VAR$plot)) for (o in names(OUTC)) { r <- R %>% filter(variant == VAR$key[i], outcome == o) %>% mutate(is_ref = group == "No CHIP" & carrier == "non", sig = ifelse(is_ref, "ref", ifelse(!is.na(p) & p < 0.05, "yes", "no")),
    txt = ifelse(is_ref, "1.00 (reference)", ifelse(is.na(HR), "too few events", sprintf("%.2f [%.2f−%.2f]", HR, lo, hi))), cnt = sprintf("%d / %s", events, format(n, big.mark = ",")),
    panel = ifelse(group == "No CHIP", "No CHIP", sprintf("%s\nP int. = %s", group, pf(p_int))), panel = factor(panel, unique(panel)), row = factor(paste0(genotype, "|", group), rev(unique(paste0(genotype, "|", group)))))
  XMIN <- min(0.5, min(r$lo, na.rm = TRUE) * 0.9); XMAX <- max(r$hi, na.rm = TRUE) * 1.05; TX <- XMAX * 1.12; CX <- XMAX * 5.6; RIGHT <- XMAX * 11; brk <- c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16, 32); brk <- brk[brk >= XMIN & brk <= XMAX]
  hd <- data.frame(panel = factor(levels(r$panel)[1], levels(r$panel)), x = c(TX, CX), lab = c("HR [95% CI]", paste0(c(met = "metastases", dmfs = "events")[[o]], " / n")))
  p <- ggplot(r, aes(HR, row)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.5) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.28, linewidth = 0.8, colour = "black", na.rm = TRUE) + geom_point(aes(colour = sig, shape = sig), size = 3.3, na.rm = TRUE) +
    geom_text(aes(x = TX, label = txt, fontface = ifelse(sig == "yes", "bold", "plain")), hjust = 0, size = 3.1) + geom_text(aes(x = CX, label = cnt), hjust = 0.5, size = 3.1, colour = "grey20") + geom_text(data = hd, aes(x = x, y = Inf, label = lab, hjust = ifelse(x == TX, 0, 0.5)), vjust = -0.7, size = 3.1, fontface = "bold", inherit.aes = FALSE) +
    scale_colour_manual(values = c(yes = "#E41A1C", no = "#2B4FD8", ref = "grey35"), guide = "none") + scale_shape_manual(values = c(yes = 16, no = 16, ref = 18), guide = "none") + scale_y_discrete(labels = function(v) sub("\\|.*$", "", v)) +
    scale_x_log10(breaks = brk, labels = as.character(brk), limits = c(XMIN, RIGHT), expand = expansion(mult = 0.02)) + coord_cartesian(clip = "off") + facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = OUTC[[o]], subtitle = paste0(VAR$title[i], "; reference = no CHIP, ", VAR$non[i]), x = "Adjusted hazard ratio (95% CI), log scale", y = NULL) + theme_minimal(base_size = 12) +
    theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.4), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), axis.line.x = element_line(colour = "black", linewidth = 0.5), axis.ticks.x = element_line(colour = "black"),
      axis.text = element_text(colour = "black", size = 10.5), axis.title.x = element_text(size = 11, hjust = 0.15), plot.title = element_text(hjust = 0.5, size = 13), plot.subtitle = element_text(hjust = 0.5, size = 10, colour = "grey25", margin = margin(b = 22)), plot.margin = margin(8, 12, 6, 8),
      strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", size = 9.5, colour = "grey20", hjust = 1), panel.spacing.y = unit(0.6, "lines"))
  f <- file.path(FIG_DIR, sprintf("forest_germline_%s_stratified_%s%s", VAR$key[i], o, SFX)); ggsave(paste0(f, ".pdf"), p, width = 8.8, height = 6.4, device = function(filename, width, height, ...) quartz(type = "pdf", file = filename, width = width, height = height)); ggsave(paste0(f, ".png"), p, width = 8.8, height = 6.4, dpi = 300, bg = "white"); cat("wrote", f, "\n") }
