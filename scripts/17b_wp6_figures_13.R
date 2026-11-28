#!/usr/bin/env Rscript
# ============================================================
# 17b_wp6_figures_13.R — WP6a: Figure 1（研究设计流程图）
#   + Figure 3（精细定位组合：复用位点图 + drop-CS 汇总面板）
# 输出 results/99_JTM_manuscript/figures/Figure1..3 (PDF+TIFF)
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})
set.seed(42)

ROOT <- "H:/脑积水11-13"
fig_dir <- file.path(ROOT, "results", "99_JTM_manuscript", "figures")
log_msg <- function(...) message(sprintf("[WP6-fig13] %s", paste0(...)))

save_fig <- function(p, name, w = 180, h = 120) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p,
         width = w / 25.4, height = h / 25.4, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".tiff")), p,
         width = w / 25.4, height = h / 25.4, dpi = 300,
         device = grDevices::tiff, compression = "lzw")
  log_msg(name, " saved")
}
COL_MAIN <- "#2C6E8F"; COL_ACC <- "#B31B1B"; COL_BG <- "#EEF4F8"

# ============================================================
# Figure 1 — 研究设计流程图（ggplot 版式：三层证据链 + 稳健性带）
# ============================================================
boxes <- data.table(
  id = 1:14,
  layer = c(1, 1, 1, 2, 2, 2, 3, 3, 4, 4, 4, 4, 5, 5),
  x = c(2.5, 12.5, 22.5,   # 层1 数据
        7.5, 17.5, 27.5,   # 层2 三证据链
        7.5, 22.5,         # 层3 整合
        5, 12.5, 20, 27.5, # 层4 稳健性
        12.5, 22.5),       # 层5 结论
  y = c(9, 9, 9,
        6.4, 6.4, 6.4,
        3.8, 3.8,
        1.4, 1.4, 1.4, 1.4,
        -1.2, -1.2),
  w = c(4.6, 4.6, 4.6, 4.6, 4.6, 4.6, 6.5, 6.5, 4.2, 4.2, 4.2, 4.2, 6.2, 6.2),
  label = c(
    "GWAS: FinnGen R12\n(5 outcomes, 2897 HC cases)",
    "eQTL: eQTLGen blood (n=31,684)\n+ GTEx v10 13 brain regions",
    "Transcriptomes: 5 GEO datasets\n+ scRNA: GSE168704 + GSE272062",
    "cis-MR (163 genes x 5 outcomes)\n+ uniform palindrome QC (815 tests)",
    "Regional coloc.abf + HEIDI\nSuSiE CS not validated (WP2)",
    "Independent GWAS replication\n(UKB+BBJ / BBJ / ICH meta) (WP3)",
    "Candidate prioritization\ntiers A/B/C",
    "Therapeutic target evidence\n(T1-T4) (WP5)",
    "IV QC (F, LD, palindrome)",
    "Confounder scan (17 traits)",
    "GRCh37/38 offset audit",
    "Sensitivity: priors/windows/LOO",
    "Locus-level regulatory\nhypothesis prioritization",
    "No cross-disease causal claim;\nhypothesis-generating"),
  fill = c(COL_BG, COL_BG, COL_BG,
           "#D9E7F0", "#D9E7F0", "#D9E7F0",
           "#F5E6D3", "#F5E6D3",
           "grey92", "grey92", "grey92", "grey92",
           "#E8D5D5", "#E8D5D5"))

p1 <- ggplot(boxes, aes(x, y)) +
  geom_tile(aes(width = w, height = 1.5, fill = fill), color = "grey35", linewidth = 0.35) +
  geom_text(aes(label = label), size = 2.35, lineheight = 0.85) +
  # 层间箭头
  annotate("segment", x = c(2.5, 12.5, 22.5), xend = c(7.5, 17.5, 27.5),
           y = c(8.2, 8.2, 8.2), yend = c(7.2, 7.2, 7.2),
           arrow = arrow(length = unit(2, "mm")), color = "grey40", linewidth = 0.3) +
  annotate("segment", x = c(7.5, 22.5), xend = c(10, 20),
           y = c(5.6, 5.6), yend = c(4.6, 4.6),
           arrow = arrow(length = unit(2, "mm")), color = "grey40", linewidth = 0.3) +
  annotate("segment", x = c(12.5, 20), xend = c(15.6, 20),
           y = c(3.0, 3.0), yend = c(-0.4, -0.4),
           arrow = arrow(length = unit(2, "mm")), color = "grey40", linewidth = 0.3) +
  annotate("segment", x = 20, xend = 12.5, y = 2.2, yend = 2.2,
           arrow = arrow(length = unit(2, "mm")), color = "grey40", linewidth = 0.3) +
  scale_fill_identity() +
  xlim(0, 30) + ylim(-2.3, 10) +
  labs(title = "Study design: three evidence lines with robustness modules") +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5))
save_fig(p1, "Figure1_study_design", w = 190, h = 110)

# ============================================================
# Figure 3 — regional association + coloc.abf/HEIDI juxtaposition
# Original CS and drop-CS are not used: unsigned-Z signal sets and LD mismatch.
# ============================================================
reg <- fread(file.path(ROOT, "results/11_finemapping/validated_rerun/aligned_regional_association_data.csv"))
reg <- reg[gene %in% c("RP11-252K23.2", "TRIOBP")]
reg[, position := fifelse(side == "GWAS", pos38, pos37) / 1e6]
reg[, panel := paste0(locus, " | ", side, " | ", gene)]
p3a <- ggplot(reg, aes(position, -log10p, color = side)) +
  geom_point(size = 0.45, alpha = 0.45) +
  facet_wrap(~panel, scales = "free", nrow = 2) +
  scale_color_manual(values = c(GWAS = COL_MAIN, eQTL = COL_ACC)) +
  labs(title = "Regional association at chr16 and chr22; no validated signal count",
       subtitle = "GWAS = GRCh38, eQTL = GRCh37; ±1 Mb cis window; rsID-matched variants only",
       x = "Position (Mb; genome build differs by row)", y = expression(-log[10](P)), color = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "none", strip.text = element_text(size = 7.5),
        plot.title = element_text(face = "bold", size = 10))

coloc <- fread(file.path(ROOT, "results/11_finemapping/wp2_alignment_convergence_diagnostics.csv"))
heidi <- fread(file.path(ROOT, "results/06_coloc_smr/smr_heidi_summary.csv"))
heidi[, outcome_code := fcase(outcome == "sah", "I9_SAH",
                              outcome == "hydrocephalus", "G6_HYDROCEPH",
                              default = outcome)]
ev <- merge(coloc[, .(locus, gene, outcome, PP4)],
            heidi[, .(gene = gene_symbol, outcome, p_HEIDI)],
            by = c("gene", "outcome"), all.x = TRUE)
ev[, gene_locus := paste0(gene, " (", locus, ")")]
p3b <- ggplot(ev, aes(gene_locus, PP4, fill = locus)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("PP4 = %.3g", PP4)), hjust = -0.1, size = 2.4) +
  coord_flip(ylim = c(0, 1.13)) +
  scale_fill_manual(values = c(chr16 = COL_MAIN, chr22 = COL_ACC)) +
  labs(title = "Single-causal-variant coloc.abf with unfiltered eQTL statistics",
       x = NULL, y = expression(PP[4])) +
  theme_bw(base_size = 9) + theme(legend.position = "none")
p3c <- ggplot(ev, aes(gene_locus, -log10(p_HEIDI), fill = locus)) +
  geom_col(width = 0.62) +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "grey45") +
  geom_text(aes(label = sprintf("P = %.3g", p_HEIDI)), hjust = -0.1, size = 2.4) +
  coord_flip(ylim = c(0, 6.3)) +
  scale_fill_manual(values = c(chr16 = COL_MAIN, chr22 = COL_ACC)) +
  labs(title = "HEIDI: discordance retained, not adjudicated by coloc.abf",
       subtitle = "dashed = P=0.01; low P is compatible with LD-driven heterogeneity",
       x = NULL, y = expression(-log[10](HEIDI~P))) +
  theme_bw(base_size = 9) + theme(legend.position = "none")
p3 <- p3a / (p3b | p3c) + plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(1.5, 1))
save_fig(p3, "Figure3_regional_colocalization_audit", w = 190, h = 190)
log_msg("Fig1/Fig3 完成")
