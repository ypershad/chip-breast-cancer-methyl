#!/usr/bin/env Rscript
# bc_chip 41 — CPTAC look at TERT rs2853677 genotype and tumour-infiltrating CH (TI-CH), from model outputs sent by a collaborator
# (cptac_validation/*_rs2853677.txt). Summary statistics only; nothing is refitted. Same variant as BioVU (chr5:1287079, G>A).
# His coding is additive, counting A alleles (0 = G/G, 1 = G/A, 2 = A/A). The BioVU finding is about G/G, so the plots are turned round to
# count G alleles with A/A as the reference (OR per G allele = 1 / OR per A allele); the table keeps both orientations.
#   Plot 1: TI-CH among CH carriers, adjusted for age, sex, cancer type, blood clone size and immune infiltrate. G/A = exp(-b), G/G = exp(-2b).
#   Plot 2: metastasis (stage 4 vs 1-3, GBM excluded), odds ratio per G allele within CH strata, back-calculated from the interaction models.
# Also printed: crude G/G vs A-carrier comparisons from the genotype counts (the BioVU model is recessive, the collaborator's is additive), and a
# side-by-side with the earlier rs7705526 run (files with a "[n]" suffix).
# Output: figures/cptac_validation/cptac_tert_tich_rs2853677.pdf/.png, cptac_tert_metastasis_rs2853677.pdf/.png, results/table_cptac_tert_validation_rs2853677.csv,
#         results/table_cptac_tert_crude_recessive_rs2853677.csv
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")); suppressPackageStartupMessages({library(data.table); library(ggplot2)})
D <- path.expand("~/bc_chip_local/cptac_validation"); FD <- "figures/cptac_validation"
rd <- function(stem, snp = "rs2853677") { f <- if (snp == "rs2853677") file.path(D, sprintf("%s_rs2853677.txt", stem)) else list.files(D, paste0("^", stem, "\\[.*\\.txt$"), full.names = TRUE)
  x <- fread(f); for (v in c("estimate", "std.error", "p.value", "or", "ci_lower", "ci_upper")) set(x, j = v, value = suppressWarnings(as.numeric(x[[v]]))); x }
pcA <- rd("cptac_pancancer_tert_chstatus"); mm <- rd("cptac_metastasis_tert_chstatus")
pc <- pcA[model == "CH-Tum ~ TERT, CH+ Participants" & term == "tert_genotype"]; b <- -pc$estimate; se <- pc$std.error   # sign flipped: per G allele
cn <- function(x, k) sprintf("%d/%d", x[[paste0("n_events_tert_", k)]], x[[paste0("n_tert_", k)]])
t1 <- data.table(label = c(sprintf("A/A (reference; %s)", cn(pc, 2)), sprintf("G/A (%s)", cn(pc, 1)), sprintf("G/G (%s)", cn(pc, 0))), k = 0:2)[, `:=`(or = exp(k * b), lo = exp(k * (b - 1.96 * se)), hi = exp(k * (b + 1.96 * se)), p = pc$p.value, plot = "TI-CH among CH carriers", n = pc$n)]
gt <- function(md, tm, col = "estimate") mm[model == md & term == tm][[col]]
# Per-allele odds ratio for metastasis within each CH stratum. Stratum slope = main + interaction coefficient. Its standard error needs
# cov(main, interaction), which was not sent; in a reference-coded interaction model that covariance is close to -var(main) (each stratum's
# slope is estimated from that stratum's people), so SE(stratum) ~ sqrt(se_int^2 - se_main^2). Approximate; exact needs the model covariance.
st <- function(md, int) { b <- gt(md, "tert_genotype") + gt(md, int); se <- sqrt(gt(md, int, "std.error")^2 - gt(md, "tert_genotype", "std.error")^2); c(b, se) }
M3 <- "Metastasis ~ TERT x CH-Tum status"; M2 <- "Metastasis ~ TERT x CH status"
r <- rbind(c(gt("Metastasis ~ TERT", "tert_genotype"), gt("Metastasis ~ TERT", "tert_genotype", "std.error")), c(gt(M3, "tert_genotype"), gt(M3, "tert_genotype", "std.error")), st(M2, "tert_genotype:chip_statuschip"),
           st(M3, "tert_genotype:chip_tumourno_chip_tum"), st(M3, "tert_genotype:chip_tumourchip_tum"))
t2 <- data.table(label = c("All participants", "No CH", "Any CH", "   Blood-only CH", "   Tumour-infiltrating CH"), est = -r[, 1], se = r[, 2])[, `:=`(or = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se)), plot = "Metastasis, per G allele", n = mm$n[1])]
pint <- c(gt(M2, "tert_genotype:chip_statuschip", "p.value"), gt(M3, "tert_genotype:chip_tumourchip_tum", "p.value"))
dz <- (r[5, 1] - r[4, 1]) / sqrt(r[5, 2]^2 + r[4, 2]^2); cat(sprintf("TI-CH vs blood-only CH slope difference (per G allele): ratio %.2f, p %.2f\n", exp(-(r[5, 1] - r[4, 1])), 2 * pnorm(-abs(dz))))
out <- rbind(t1[, .(plot, label, n, or, lo, hi, p)], t2[, .(plot, label, n, or, lo, hi, p)])[, `:=`(or_per_A = 1 / or, lo_per_A = 1 / hi, hi_per_A = 1 / lo)]
fwrite(out, "results/table_cptac_tert_validation_rs2853677.csv"); print(out[, .(plot, label, or = round(or, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))])

# ---- exploration 1: crude G/G vs A carrier (recessive, as in BioVU) from the genotype counts; unadjusted, Fisher exact ----
m1 <- mm[1]; ch <- pcA[model == "CH ~ TERT, All Participants"][1]
crude <- rbindlist(lapply(list(list("Blood CH, all participants", ch), list("TI-CH, CH carriers", pc), list("Metastasis, all participants", m1)), function(z) { x <- z[[2]]
  e <- c(x$n_events_tert_0, x$n_events_tert_1 + x$n_events_tert_2); n <- c(x$n_tert_0, x$n_tert_1 + x$n_tert_2); ft <- fisher.test(rbind(e, n - e))
  data.table(outcome = z[[1]], GG = cn(x, 0), GA = cn(x, 1), AA = cn(x, 2), pct_GG = 100 * e[1] / n[1], pct_GA = 100 * x$n_events_tert_1 / x$n_tert_1, pct_AA = 100 * x$n_events_tert_2 / x$n_tert_2,
             or_GG_vs_Acarrier = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value) }))
fwrite(crude, "results/table_cptac_tert_crude_recessive_rs2853677.csv"); cat("\nCrude G/G vs A carrier (unadjusted):\n"); print(crude[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
# ---- exploration 2: per cancer type, TI-CH per G allele (models that converged) ----
ct <- rd("cptac_cancertype_tert_chstatus")[term == "tert_genotype" & std.error < 10]
cat("\nBy cancer type, per G allele:\n"); print(ct[, .(cancer_type, model = sub(",.*", "", model), n, n_events, GG = paste(n_events_tert_0, n_tert_0, sep = "/"), GA = paste(n_events_tert_1, n_tert_1, sep = "/"), AA = paste(n_events_tert_2, n_tert_2, sep = "/"), or_per_G = round(exp(-estimate), 2), p = signif(p.value, 2))])
# ---- exploration 3: the same terms in the rs7705526 run ----
cmp <- function(stem) { a <- rd(stem)[grepl("tert_genotype", term)]; o <- rd(stem, "rs7705526")[grepl("tert_genotype", term)]
  merge(a[, .(model, term, n_2853677 = n, events_2853677 = n_events, orA_2853677 = round(exp(estimate), 2), p_2853677 = signif(p.value, 2))], o[, .(model, term, n_7705526 = n, events_7705526 = n_events, orA_7705526 = round(exp(estimate), 2), p_7705526 = signif(p.value, 2))], by = c("model", "term"), sort = FALSE) }
cat("\nrs2853677 vs rs7705526, odds ratio per A allele of each SNP:\n"); print(rbind(cmp("cptac_pancancer_tert_chstatus"), cmp("cptac_metastasis_tert_chstatus")))

fp <- function(y, title, xlab, brk, lim, tx, cap, file, W, H) { y <- copy(y); y[, ref := grepl("reference", label)][, label := factor(label, rev(label))]; if (!"se" %in% names(y)) y[, se := NA_real_]
  y[, txt := fifelse(ref, "1.00 (reference)", fifelse(is.na(lo), sprintf("%.2f", or), sprintf("%.2f [%.2f\u2212%.2f]", or, lo, hi)))][, col := fifelse(ref, "ref", fifelse(!is.na(lo) & (lo > 1 | hi < 1), "sig", "ns"))]
  g <- ggplot(y, aes(or, label)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40", linewidth = 0.35) + geom_errorbarh(data = y[!ref & !is.na(lo)], aes(xmin = pmax(lo, lim[1]), xmax = pmin(hi, lim[2]), colour = col), height = 0, linewidth = 0.7) +
    geom_point(aes(colour = col, shape = is.na(lo) & !ref), size = 3.2, stroke = 1.1) + geom_text(aes(x = tx, label = txt), hjust = 0, size = 3.3) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") + scale_y_discrete(limits = levels(y$label)) +
    scale_colour_manual(values = c(ref = "grey35", sig = "#C0392B", ns = "#3B7BB5"), guide = "none") + scale_x_log10(breaks = brk, labels = as.character(brk)) + coord_cartesian(xlim = c(lim[1], tx * 12), clip = "off") +
    labs(title = title, x = xlab, y = NULL, caption = cap) + theme_bw(base_size = 11) + theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"), plot.title = element_text(face = "bold", size = 11.5), plot.title.position = "plot",
      plot.caption = element_text(size = 8, colour = "grey25", hjust = 0), plot.caption.position = "plot", axis.title.x = element_text(hjust = 0.25, size = 10))
  quartz(type = "pdf", file = file.path(FD, paste0(file, ".pdf")), width = W, height = H); print(g); invisible(dev.off()); quartz(type = "png", file = file.path(FD, paste0(file, ".png")), width = W, height = H, dpi = 300, bg = "white"); print(g); invisible(dev.off()) }
fp(t1, sprintf("Tumour-infiltrating CH by TERT rs2853677 genotype, CH carriers (n = %d)", pc$n), "Odds ratio for tumour-infiltrating CH", c(0.03, 0.1, 0.25, 0.5, 1), c(0.025, 1.5), 2.2,
   sprintf("CPTAC pan-cancer. In brackets: with tumour-infiltrating CH / CH carriers. Additive model, P = %.3f per allele.\nAdjusted for age, sex, cancer type, blood clone size (VAF \u2265 10%%) and tumour immune infiltrate.", pc$p.value), "cptac_tert_tich_rs2853677", 7.2, 2.9)
t2p <- t2[label %in% c("All participants", "No CH", "   Tumour-infiltrating CH")][, label := trimws(label)][label == "All participants", label := sprintf("All participants (%d/%d)", m1$n_events, m1$n)]   # plotted rows; the table keeps all strata
fp(t2p, sprintf("Metastasis per TERT rs2853677 G allele, by CH status (n = %d)", mm$n[1]), "Odds ratio for metastasis per G allele (stage 4 vs 1\u20133)", c(0.03, 0.125, 0.5, 1, 2), c(0.012, 2.5), 3.5,
   sprintf("CPTAC pan-cancer, GBM excluded; additive models adjusted for age, sex and cancer type. Interaction P, TERT \u00d7 TI-CH: %.2f.\nStage 4 / participants by genotype: G/G %s, G/A %s, A/A %s; counts within CH strata were not provided.\nThe tumour-infiltrating CH interval is back-calculated from the interaction model and is approximate.", pint[2], cn(m1, 0), cn(m1, 1), cn(m1, 2)), "cptac_tert_metastasis_rs2853677", 7.4, 3.1)
