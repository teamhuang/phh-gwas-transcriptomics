#!/usr/bin/env Rscript
# ============================================================
# 17_wp6_figures.R — WP6a: JTM 六张主图
# 输出 results/99_JTM_manuscript/figures/Figure1..6 (PDF+TIFF 300dpi)
# 数据源全部为已有结果 CSV，不重算分析。
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(ggrepel)
})
set.seed(42)

ROOT <- "H:/脑积水11-13"
fig_dir <- file.path(ROOT, "results", "99_JTM_manuscript", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) message(sprintf("[WP6-fig] %s", paste0(...)))

save_fig <- function(p, name, w = 180, h = 120) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p,
         width = w / 25.4, height = h / 25.4, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".tiff")), p,
         width = w / 25.4, height = h / 25.4, dpi = 300,
         device = grDevices::tiff, compression = "lzw")
  log_msg(name, " saved")
}
COL_MAIN <- "#2C6E8F"; COL_ACC <- "#B31B1B"; COL_GREY <- "grey40"
theme_jtm <- theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7))

# ============================================================
# Figure 2 — 正向 MR（森林图 + tier 分层）
# ============================================================
mr <- fread(file.path(ROOT, "results/10_genetic_QC/global_mr_qc/mr_results_main_fdr_strict_qc.csv"))
sig <- mr[mr_sig == TRUE][order(fdr)]
sig[, outcome_label := fcase(
  outcome_set == "sah", "SAH",
  outcome_set == "ich", "ICH",
  outcome_set == "hydrocephalus", "Hydrocephalus",
  default = outcome_set)]

sig[, gene_label := paste0(gene, " → ", outcome_label)][, y_pos := seq_len(.N)]
sig[, tier := fcase(n_iv >= 4, "Tier 1 (multi-IV)",
                    n_iv >= 2, "Tier 2 (2-3 IV)",
                    default = "Tier 3 (single IV, exploratory)")]
p2 <- ggplot(sig, aes(OR, y_pos, color = tier)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55") +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi), height = 0.18, linewidth = 0.5) +
  geom_point(size = 2.6) +
  scale_y_continuous(breaks = sig$y_pos, labels = sig$gene_label,
                     trans = "reverse") +
  scale_color_manual(values = c("Tier 1 (multi-IV)" = COL_MAIN,
                                "Tier 3 (single IV, exploratory)" = "grey55")) +
  scale_x_log10() +
  labs(title = "Forward cis-MR: FDR-significant gene-outcome pairs",
       x = "OR per eQTLGen Z-statistic-derived expression unit (log scale, 95% CI)",
       y = NULL, color = NULL) +
  annotate("text", x = 1.62, y = 5.0, label = paste0("FDR = ", signif(sig$fdr[5], 2)),
           size = 2.6, color = COL_GREY) +
  theme_jtm + theme(legend.position = "bottom")
save_fig(p2, "Figure2_MR", w = 150, h = 110)

# ============================================================
# Figure 4 — 独立验证（方向复制 + 跨源 coloc）
# ============================================================
dir <- fread(file.path(ROOT, "results/12_independent_validation/wp3_direction_replication.csv"))
dir <- dir[!is.na(same_direction)]
dir[, source_label := fcase(
  source == "SAH_UKB_BBJ", "UKB+BBJ SAH (partial indep.)",
  source == "SAH_BBJ", "BBJ SAH (no FinnGen)",
  source == "ICH_LARSSON", "ICH meta (contains FinnGen)")]
dir[, beta_aligned := ifelse(grepl("flipped", ea_alignment), -indep_beta, indep_beta)]
dir[, source_f := factor(source_label, levels = c("ICH meta (contains FinnGen)",
                                                  "BBJ SAH (no FinnGen)",
                                                  "UKB+BBJ SAH (partial indep.)"))]
p4a <- ggplot(dir, aes(fin_beta, beta_aligned, color = source_f)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = fin_beta - 2 * fin_se, xmax = fin_beta + 2 * fin_se),
                 height = 0, color = "grey70", linewidth = 0.3) +
  geom_errorbar(aes(ymin = beta_aligned - 2 * indep_se, ymax = beta_aligned + 2 * indep_se),
                width = 0, linewidth = 0.3) +
  geom_point(size = 2.2) +
  geom_text_repel(aes(label = snp), size = 2.3, max.overlaps = 14, seed = 42,
                  show.legend = FALSE,
                  data = dir[source != "ICH_LARSSON" | snp == "rs2738814"]) +
  scale_color_manual(values = c(COL_MAIN, "#E07B39", COL_ACC)) +
  coord_equal(xlim = c(-0.22, 0.06), ylim = c(-0.22, 0.06)) +
  labs(title = "External effect-direction consistency at chr16 (3 sources; only BBJ non-overlapping)",
       x = "FinnGen SAH beta (per effect allele)",
       y = "Independent GWAS beta (EA-aligned)", color = NULL) +
  theme_jtm + theme(legend.position = "bottom")

colo <- data.table(
  analysis = c("FinnGen SAH (main)", "UKB+BBJ SAH (indep.)"),
  pp4 = c(0.9927, 0.4820), pp4_lo = c(NA, NA), pp4_hi = c(NA, NA),
  n_case = c(4180, 1693))
p4b <- ggplot(colo, aes(analysis, pp4, fill = analysis)) +
  geom_col(width = 0.55) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = COL_ACC) +
  annotate("text", x = 2.45, y = 0.83, label = "PP4 = 0.8", size = 2.5, color = COL_ACC) +
  geom_text(aes(label = sprintf("%.3f", pp4)), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c(COL_MAIN, "grey70")) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = expression(bold("RP11-252K23.2 eQTL colocalization across GWAS sources") *
                            "  (BCAR1 control: PP4 = 0.0002)"),
       x = NULL, y = expression(PP[4]), fill = NULL) +
  theme_jtm + theme(legend.position = "none",
                    axis.text.x = element_text(size = 7.5))

p4 <- p4b / p4a + plot_layout(heights = c(1, 2))
save_fig(p4, "Figure4_independent_validation", w = 170, h = 190)

# ============================================================
# Figure 5 — 跨组织转录组 meta + PHH 模型单细胞
# ============================================================
cons <- fread(file.path(ROOT, "results/13_transcriptomic_meta/DEG_consensus.csv"))
core <- c("GCAT", "CFDP1", "MICALL1", "TOMM22", "TRIOBP",
          "CTSS", "CD1C", "SERPINA3", "AQP1", "CLDN5")
cons_c <- cons[gene %in% core][order(logFC_fixed)]
cons_c[, sig := p_fixed < 0.05][, y_pos := seq_len(.N)]
p5a <- ggplot(cons_c, aes(logFC_fixed, y_pos, color = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_errorbarh(aes(xmin = ci_lo_fixed, xmax = ci_hi_fixed), height = 0.16, linewidth = 0.5) +
  geom_point(size = 2.4) +
  scale_y_continuous(breaks = cons_c$y_pos, labels = cons_c$gene, trans = "reverse") +
  scale_color_manual(values = c(`TRUE` = COL_ACC, `FALSE` = "grey55"),
                     labels = c(`TRUE` = "P<0.05", `FALSE` = "ns")) +
  labs(title = "Cross-tissue transcriptomic meta (fixed effects, all layers)",
       x = "meta log2FC (95% CI)", y = NULL, color = NULL) +
  theme_jtm + theme(legend.position = "bottom")

phh <- fread(file.path(ROOT, "results/14_disease_singlecell/refit/candidate_gene_phh_LPA_vs_vehicle.csv"))
phh[, logFC_LPA_vs_vehicle := logFC]  # Explicit refit: LPA minus vehicle; coefficient groupLPA.
phh[, gene_cap := paste0(toupper(substr(gene, 1, 1)), substr(gene, 2, nchar(gene)))]
phh_map <- data.table(old = c("Micall1","Triobp","Ctss","Cfdp1","Cldn5","Tomm22",
                              "Gcat","Aqp1","Serpina3","Cd1c"),
                      new = c("MICALL1","TRIOBP","CTSS","CFDP1","CLDN5","TOMM22",
                              "GCAT","AQP1","SERPINA3","CD1C"))
phh[, gene_label := phh_map$new[match(gene_cap, phh_map$old)]]
phh[, gene_label := fifelse(is.na(gene_label), gene_cap, gene_label)]
phh[, sig_cat := fcase(FDR < 0.05, "FDR<0.05",
                       FDR < 0.1, "0.05-0.1",
                       FDR < 0.3, "0.1-0.3",
                       default = "ns")]
p5b <- ggplot(phh[FDR < 0.3],
              aes(celltype, gene_label, fill = logFC_LPA_vs_vehicle)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", logFC_LPA_vs_vehicle)), size = 2.3) +
  scale_fill_gradient2(low = COL_MAIN, mid = "white", high = COL_ACC, midpoint = 0) +
  labs(title = expression(bold("PHH model (GSE272062, LPA vs vehicle)") *
                            "  — candidate genes: no FDR<0.05"),
       subtitle = "pseudobulk DEG, animal as unit (n=3/group); LPA minus vehicle logFC",
       x = NULL, y = NULL, fill = "LPA vs\nvehicle") +
  theme_jtm + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7))

p5 <- (p5a | p5b) + plot_annotation(tag_levels = "A")
save_fig(p5, "Figure5_transcriptome_singlecell", w = 190, h = 110)

# ============================================================
# Figure 6 — 双维度转化框架（遗传证据 × 转化定位）
# ============================================================
tg <- fread(file.path(ROOT, "results/15_translational_target/targetability_summary.csv"))
tg[, genetic_strength := fcase(
  gene %in% c("CFDP1", "GCAT"), 3,
  gene == "TRIOBP", 2,
  gene %in% c("RP11-252K23.2", "MICALL1", "TOMM22"), 1,
  default = 0)]
tg[, translational_priority := fcase(
  gene == "CFDP1", 3.0,
  gene == "RP11-252K23.2", 2.7,
  gene == "TRIOBP", 2.4,
  gene == "GCAT", 2.1,
  gene == "CTSS", 1.5,
  gene == "SERPINA3", 0.6,
  default = 0.3)]
tg[, priority_label := fcase(
  gene == "CFDP1", "vascular-wall functional validation",
  gene == "RP11-252K23.2", "chr16 locus dissection",
  gene == "TRIOBP", "chr22 mechanism study",
  gene == "GCAT", "genetic re-validation",
  gene == "CTSS", "pharmacology exploration only",
  default = "mechanistic context")]
tg[, tier_short := fcase(
  evidence_tier == "T2_clinical_candidate", "T2: clinical candidate",
  evidence_tier == "T2_withdrawn_or_suspended", "T2: withdrawn drug only",
  evidence_tier == "T3_ot_association_support", "T3: OT support, no drug",
  default = "T4: computational only")]
p6 <- ggplot(tg, aes(genetic_strength, translational_priority)) +
  geom_jitter(aes(color = ot_score_top, size = 2.6), width = 0.06, height = 0.02, show.legend = FALSE) +
  ggrepel::geom_text_repel(aes(label = paste0(gene, "\n", priority_label)),
                           size = 2.2, max.overlaps = 30, seed = 42,
                           box.padding = 0.35, point.padding = 0.25,
                           segment.color = "grey65", color = "grey15") +
  scale_color_gradient(low = "grey75", high = COL_ACC, na.value = "grey85",
                       name = "OT score") +
  scale_x_continuous(breaks = c(0, 1, 2, 3),
                     labels = c("auxiliary", "single-IV\nexploratory", "2-3 IV\nlimited sensitivity", "≥4 IV\nfull sensitivity"),
                     limits = c(-0.4, 3.4)) +
  scale_y_continuous(limits = c(0, 3.4)) +
  labs(title = "Translational positioning by genetic evidence and research priority",
       subtitle = "x = MR instrument strength (TRIOBP: 2 IV, FDR=0.065); y = research-priority assignment",
       x = "Genetic evidence (MR instrument strength)",
       y = "Translational research priority", color = "OT\nscore") +
  theme_jtm + theme(legend.position = "right")
save_fig(p6, "Figure6_target_prioritization", w = 165, h = 125)

# ============================================================
# Figure 1 / 3 说明
# ============================================================
# Fig1（研究设计流程图）与 Fig3（精细定位）分别由
#   fine_mapping_chr16/22.pdf（12c 已产出，Fig3 直接引用其位点图 + drop-CS 表）
#   与流程图脚本 17b 生成——Fig1 需要版式设计，单独脚本处理。
log_msg("Figure 2/4/5/6 完成; Fig1(流程图)/Fig3(精细定位组合) 见 17b")
