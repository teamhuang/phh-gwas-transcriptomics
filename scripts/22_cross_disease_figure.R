#!/usr/bin/env Rscript
# Fig S4: no-evidence-of-sharing result with regional association diagnostics.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- "H:/脑积水11-13"
cd <- fread(file.path(ROOT, "results/16_cross_disease/cross_disease_power_table.csv"))
pr <- fread(file.path(ROOT, "results/16_cross_disease/cross_disease_prior_sensitivity.csv"))
labels <- c(I9_SAH = "SAH", I9_ICH = "ICH", G6_HYDROCEPH = "HC",
            G6_HCCOMM = "Comm HC", G6_HCOBSTR = "Obstr HC")
pair_levels <- unique(mapply(function(a, b, l) paste0(l, ": ", labels[[a]], " x ", labels[[b]]),
                             cd$outcome1, cd$outcome2, cd$locus))
cd$pair <- factor(mapply(function(a, b, l) paste0(l, ": ", labels[[a]], " x ", labels[[b]]),
                         cd$outcome1, cd$outcome2, cd$locus), levels = pair_levels)
pr$pair <- factor(mapply(function(a, b, l) paste0(l, ": ", labels[[a]], " x ", labels[[b]]),
                         pr$outcome1, pr$outcome2, pr$locus), levels = pair_levels)
main_idx <- abs(pr$p1 - 1e-4) < 1e-12 & abs(pr$p12 - 1e-5) < 1e-12
alt_idx <- !main_idx
stopifnot(all(table(pr$pair) == 5L), sum(main_idx) == 8L,
          !anyNA(pr$pair), !anyNA(cd$pair))
main_long <- melt(cd, id.vars = "pair", measure.vars = c("PP1", "PP3", "PP4"),
                  variable.name = "hypothesis", value.name = "posterior")
main_long[, hypothesis := factor(hypothesis, levels = c("PP1", "PP3", "PP4"))]
p1 <- ggplot(main_long, aes(pair, posterior, fill = hypothesis)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_fill_manual(values = c(PP1 = "#2C6E8F", PP3 = "grey65", PP4 = "#B31B1B")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "Cross-disease colocalization: no evidence of shared variants",
       subtitle = "Main prior; low PP4 is not proof of absence",
       x = NULL, y = "Posterior probability", fill = NULL) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7), legend.position = "top")
p2 <- ggplot(cd, aes(pair, -log10(min_p_outcome2_recalculated))) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey55") +
  geom_point(color = "#B31B1B", size = 2) +
  geom_text(aes(label = sprintf("P=%.1g", min_p_outcome2_recalculated)),
            vjust = -0.8, size = 2.2) +
  labs(title = "Second phenotype: no Bonferroni-significant regional association",
       subtitle = "Regional lead statistics are diagnostics, not a formal power calculation",
       x = NULL, y = expression(-log[10](P[min]))) +
  coord_cartesian(ylim = c(0, 5.4)) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7))
p3 <- ggplot(pr[alt_idx], aes(pair, PP4, group = 1)) +
  geom_line(color = "grey65") +
  geom_point(data = pr[main_idx], color = "#B31B1B", size = 1.7) +
  scale_y_log10() +
  labs(title = "Prior sensitivity: PP4 remains below 0.16",
       subtitle = "Red = main prior; lines = five alternative prior settings",
       x = NULL, y = expression(PP[4]~"(log scale)")) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7))
p <- p1 / p2 / p3 + plot_layout(heights = c(1.15, 1, 1)) +
  plot_annotation(tag_levels = "A")
fig_dir <- file.path(ROOT, "results/99_JTM_manuscript/figures")
ggsave(file.path(fig_dir, "FigureS4_cross_disease.pdf"), p,
       width = 190 / 25.4, height = 210 / 25.4, device = cairo_pdf)
ggsave(file.path(fig_dir, "FigureS4_cross_disease.tiff"), p,
       width = 190 / 25.4, height = 210 / 25.4, dpi = 300,
       device = grDevices::tiff, compression = "lzw")
stopifnot(nrow(cd) == 8L, max(cd$PP4) < 0.02,
          all(cd$n_bonferroni_significant_outcome2 == 0L),
          max(pr$PP4) < 0.16, nrow(pr) == 40L)
