#!/usr/bin/env Rscript
# bc_chip 44 — Sites of distant metastasis in CHIP carriers and non-carriers (descriptive).
# Source: free-text met_site in results/bc_chip_dmfs_analysis.rds, recorded for only a minority of women with distant metastasis.
# Coverage is uneven (more complete in carriers than in non-carriers), so percentages are among women WITH a recorded site and the comparison
# between groups is descriptive only. A woman can have several sites; the field does not say which came first.
# Bars: % of women with that site, Wilson 95% CI; P from Fisher's exact test (unadjusted, no multiplicity correction).
# Output: results/table_met_sites_by_chip.csv, figures/met_sites_by_chip.{pdf,png}
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
OUT <- path.expand("~/bc_chip_local/results"); FIG <- path.expand("~/bc_chip_local/figures")
d <- readRDS(file.path(OUT, "bc_chip_dmfs_analysis.rds")) %>% filter(met_flag == 1) %>% mutate(grp = factor(ifelse(vaf_cat == "No CHIP", "No CHIP", "CHIP"), c("No CHIP", "CHIP")), has_site = !is.na(met_site) & met_site != "", x = tolower(met_site))
cat("women with distant metastasis:", nrow(d), "| site recorded, by group:\n"); print(table(d$grp, site_recorded = d$has_site))
PAT <- c(Bone = "bone(?! marrow)", Lung = "lung", Liver = "liver", Brain = "brain", Skin = "skin"); s <- d %>% filter(has_site)
for (k in names(PAT)) s[[k]] <- grepl(PAT[[k]], s$x, perl = TRUE)
s$`≥2 sites` <- lengths(strsplit(gsub("\\.", ",", s$x), ",")) >= 2
wil <- function(k, n) { p <- prop.test(k, n, correct = FALSE)$conf.int; c(100 * p[1], 100 * p[2]) }
R <- bind_rows(lapply(c(names(PAT), "≥2 sites"), function(k) { tb <- table(s$grp, factor(s[[k]], c(FALSE, TRUE))); p <- fisher.test(tb)$p.value
  bind_rows(lapply(levels(s$grp), function(g) { n <- sum(s$grp == g); y <- sum(s[[k]][s$grp == g]); ci <- wil(y, n); data.frame(site = k, group = g, k = y, n = n, pct = 100 * y / n, lo = ci[1], hi = ci[2], p_fisher = p) })) }))
write.csv(R %>% mutate(across(where(is.double), ~ signif(.x, 3))), file.path(OUT, "table_met_sites_by_chip.csv"), row.names = FALSE); print(R %>% mutate(across(c(pct, lo, hi), ~ round(.x, 1)), p_fisher = signif(p_fisher, 2)), row.names = FALSE)
R <- R %>% mutate(site = factor(site, c(names(PAT), "≥2 sites")), group = factor(group, c("No CHIP", "CHIP")), lab = sprintf("%d/%d", k, n))
pl <- R %>% group_by(site) %>% summarise(y = max(hi) + 13, lab = sprintf("P = %s", formatC(signif(first(p_fisher), 2), format = "g")), .groups = "drop")
g <- ggplot(R, aes(site, pct, fill = group)) + geom_col(position = position_dodge(0.8), width = 0.72, colour = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.22, linewidth = 0.6) + geom_text(aes(y = hi + 3, label = lab), position = position_dodge(0.8), size = 2.9, colour = "grey20") +
  geom_text(data = pl, aes(site, y, label = lab), inherit.aes = FALSE, size = 3, colour = "grey20") + geom_vline(xintercept = 5.5, linetype = 3, colour = "grey50") +
  scale_fill_manual(values = c(`No CHIP` = "grey70", CHIP = "#C0392B"), name = NULL) + scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Women with metastasis at site (%)", title = "Sites of distant metastasis by CHIP status",
       caption = sprintf("Women with a recorded site: %d of %d non-carriers and %d of %d carriers with distant metastasis. A woman can have several sites.\nBars: percentage with 95%% CI (Wilson); numbers: women with site / women with a recorded site; P: Fisher's exact test, unadjusted.",
                         sum(s$grp == "No CHIP"), sum(d$grp == "No CHIP"), sum(s$grp == "CHIP"), sum(d$grp == "CHIP"))) +
  theme_bw(base_size = 12) + theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), axis.text = element_text(colour = "black"), legend.position = c(0.9, 0.9), legend.background = element_blank(),
    plot.title = element_text(size = 12.5, face = "bold"), plot.caption = element_text(size = 8, colour = "grey25", hjust = 0), plot.caption.position = "plot")
f <- file.path(FIG, "met_sites_by_chip"); quartz(type = "pdf", file = paste0(f, ".pdf"), width = 7.6, height = 4.8); print(g); invisible(dev.off()); quartz(type = "png", file = paste0(f, ".png"), width = 7.6, height = 4.8, dpi = 300, bg = "white"); print(g); invisible(dev.off())
