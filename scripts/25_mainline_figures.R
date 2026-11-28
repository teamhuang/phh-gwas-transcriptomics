#!/usr/bin/env Rscript
# ============================================================
# 25_mainline_figures.R — v7 补强图（2026-11-28）
#   A. Fig 5a 重建：CFDP1 分组织层 meta 森林图（choroid plexus / vascular wall /
#      peripheral blood + overall），保留其余候选基因 overall 森林
#   B. 新增 Fig 2b：全部 815 次 cis-MR 检验总览（效应-P 分布，标注 FDR 显著 5 对
#      + TRIOBP 2-IV FDR=0.065）
# 数据源：results/13_transcriptomic_meta/transcriptomics_meta.csv
#         results/10_genetic_QC/WP1_MR_reanalysis.csv
# 输出：results/99_JTM_manuscript/figures/
#   Figure5a_CFDP1_tissue_meta.pdf/.tiff
#   Figure2b_MR_overview_815.pdf/.tiff
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel)
})
set.seed(42)

ROOT <- "H:/脑积水11-13"
fig_dir <- file.path(ROOT, "results", "99_JTM_manuscript", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) message(sprintf("[fig-mainline] %s", paste0(...)))

save_fig <- function(p, name, w = 180, h = 120) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p,
         width = w / 25.4, height = h / 25.4, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".tiff")), p,
         width = w / 25.4, height = h / 25.4, dpi = 300,
         device = grDevices::tiff, compression = "lzw")
  log_msg(name, " saved")
}
COL_MAIN <- "#2C6E8F"; COL_ACC <- "#B31B1B"
theme_jtm <- theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7))

# ============================================================
# A. Figure 5a — CFDP1 tissue-layer meta forest
# ============================================================
meta <- fread(file.path(ROOT, "results/13_transcriptomic_meta/transcriptomics_meta.csv"))
cfd <- meta[gene == "CFDP1"]
layer_lab <- c(choroid_plexus = "Choroid plexus (GSE110226)",
               vascular_wall  = "Vascular wall (GSE13353/54083/122897)",
               peripheral_blood = "Peripheral blood (GSE36791)",
               all = "Overall meta (fixed, all layers)")
cfd <- cfd[tissue_layer %in% names(layer_lab)]
cfd[, layer_f := factor(tissue_layer,
     levels = c("choroid_plexus", "vascular_wall", "peripheral_blood", "all"),
     labels = layer_lab[names(layer_lab)[match(tissue_layer, names(layer_lab))]])]
# explicit level order
cfd[, layer_f := factor(layer_f, levels = unname(layer_lab[c("choroid_plexus","vascular_wall","peripheral_blood","all")]))]
cfd[, n_ds := k]
cfd[, layer_short := c("Choroid plexus\n(k=1)", "Vascular wall\n(k=3)",
                       "Peripheral blood\n(k=1)", "Overall\n(k=5)")[layer_f]]
p5a <- ggplot(cfd, aes(logFC_fixed, layer_short)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_errorbarh(aes(xmin = ci_lo_fixed, xmax = ci_hi_fixed), height = 0.08,
                 linewidth = 0.55, color = COL_MAIN) +
  geom_point(aes(size = k), color = COL_MAIN) +
  geom_text(aes(label = sprintf("I\u00b2=%.2f", I2)), hjust = -0.12, vjust = -1.0,
            size = 2.4, color = "grey30") +
  scale_size(range = c(2.2, 3.4), guide = "none") +
  labs(title = "CFDP1 cross-tissue transcriptomic meta by layer",
       subtitle = "limma logFC, inverse-variance fixed effects; 95% CI; k = datasets per layer",
       x = "log2 fold change (case vs control, 95% CI)", y = NULL) +
  coord_cartesian(xlim = c(-0.42, 0.32)) +
  theme_jtm
save_fig(p5a, "Figure5a_CFDP1_tissue_meta", w = 150, h = 95)

# ============================================================
# B. Figure 2b — 815-test MR overview (effect vs -log10 P)
# ============================================================
mr <- fread(file.path(ROOT, "results/10_genetic_QC/WP1_MR_reanalysis.csv"))
mr[, logp := -log10(pval)]
mr[, fdr_lab := fcase(
  fdr < 0.05 & nsnp >= 4, "FDR<0.05, multi-IV (tier 1)",
  fdr < 0.05 & nsnp >= 2, "FDR<0.05, 2-3 IV (tier 2)",
  fdr < 0.05 & nsnp == 1, "FDR<0.05, single IV (tier 3, exploratory)",
  fdr < 0.10,             "FDR 0.05-0.10 (not claimed)",
  default = "ns")]
mr[, is_triobp := gene_u == "TRIOBP" & outcome_set == "hydrocephalus"]
mr[, lab := fifelse(fdr < 0.05 | is_triobp,
                    paste0(gene_u, "\u2192", outcome_set), NA_character_)]
lev <- c("FDR<0.05, multi-IV (tier 1)", "FDR<0.05, 2-3 IV (tier 2)",
         "FDR<0.05, single IV (tier 3, exploratory)",
         "FDR 0.05-0.10 (not claimed)", "ns")
mr[, fdr_lab := factor(fdr_lab, levels = lev)]
pal <- c("FDR<0.05, multi-IV (tier 1)" = COL_ACC,
         "FDR<0.05, 2-3 IV (tier 2)" = "#E58A32",
         "FDR<0.05, single IV (tier 3, exploratory)" = COL_MAIN,
         "FDR 0.05-0.10 (not claimed)" = "grey55",
         "ns" = "grey82")
p2b <- ggplot(mr, aes(logp, b, color = fdr_lab)) +
  geom_point(size = 0.9, alpha = 0.85) +
  geom_hline(yintercept = 0, linetype = "solid", color = "grey75", linewidth = 0.3) +
  geom_vline(xintercept = -log10(815), linetype = "dashed", color = "grey60", linewidth = 0.35) +
  annotate("text", x = -log10(815), y = max(mr$b, na.rm = TRUE) * 0.96,
           label = "Bonferroni (0.05/815)", hjust = -0.08, size = 2.4, color = "grey45") +
  ggrepel::geom_text_repel(aes(label = lab), size = 2.3, seed = 42,
                           max.overlaps = 25, box.padding = 0.45,
                           point.padding = 0.2, show.legend = FALSE,
                           segment.color = "grey60", color = "grey10") +
  scale_color_manual(values = pal, name = NULL, drop = FALSE) +
  labs(title = "Forward cis-MR overview: all 815 gene\u00d7outcome tests",
       subtitle = "IVW or Wald (eQTLGen Z-derived exposure scale) vs FinnGen R12
5 pairs FDR<0.05; TRIOBP (2 IV, FDR=0.065) not claimed",
       x = expression(-log[10](P)), y = "MR effect estimate (log OR scale)") +
  theme_jtm + theme(legend.position = "bottom", legend.text = element_text(size = 6.6))
save_fig(p2b, "Figure2b_MR_overview_815", w = 170, h = 115)

log_msg("done")
