#!/usr/bin/env Rscript
# ============================================================
# 26_fig1_fig6_v7.R — v7 主线重构图（2026-11-28）
#   Figure 1: 双主线中心设计（GCAT→hydrocephalus / CFDP1→SAH 为中心，
#             五证据层环绕，稳健性审计为支撑带）
#   Figure 6: 研究优先级框架（基因型证据强度 × 研究优先级，
#             标注实验行动；药物事实分离）
# 数据源：全部为已固化结果（不重算）
# 输出：results/99_JTM_manuscript/figures/Figure1_study_design / Figure6_target_prioritization
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel)
})
set.seed(42)

ROOT <- "H:/脑积水11-13"
fig_dir <- file.path(ROOT, "results", "99_JTM_manuscript", "figures")
log_msg <- function(...) message(sprintf("[fig16-v7] %s", paste0(...)))

save_fig <- function(p, name, w = 180, h = 120) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p,
         width = w / 25.4, height = h / 25.4, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".tiff")), p,
         width = w / 25.4, height = h / 25.4, dpi = 300,
         device = grDevices::tiff, compression = "lzw")
  log_msg(name, " saved")
}
COL_MAIN <- "#2C6E8F"; COL_ACC <- "#B31B1B"
COL_H <- "#B31B1B"   # hydrocephalus mainline
COL_S <- "#2C6E8F"   # SAH mainline
COL_BG <- "#EEF4F8"; COL_SUP <- "grey92"
theme_jtm <- theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 7.5),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7))

# ============================================================
# Figure 1 — 双主线研究设计（17 框，向量严格对齐）
# ============================================================
n <- 17L
bx <- data.table(
  id = seq_len(n),
  x = c(5, 15, 25,
        rep(10, 5), rep(20, 5),
        7.5, 15, 22.5,
        15),
  y = c(rep(9.2, 3),
        6.9, 5.7, 4.5, 3.3, 2.1,
        6.9, 5.7, 4.5, 3.3, 2.1,
        rep(0.2, 3),
        -1.6),
  w = c(rep(5.2, 3),
        rep(5.6, 5), rep(5.6, 5),
        rep(4.6, 3),
        9.2),
  label = c(
    "GWAS: FinnGen R12
(5 outcomes; 2,897 HC cases)",
    "Exposure: eQTLGen blood
cis-eQTL (n=31,684, unfiltered)",
    "Expression: 5 GEO datasets;
scRNA: ChP atlas + PHH model",
    "cis-MR: 4 non-palindromic IVs
OR 1.94 [1.48–2.56]
Q/Egger/PRESSO all ns",
    "coloc PP4 = 1.2e-5 (unfiltered)
→ no local-coloc support;
needs independent GWAS",
    "GTEx brain validation (new):
spinal-cord cis-eQTL IV
OR 1.28 [1.13–1.43], P=4.6e-5",
    "Transcriptome: ns (I²=0.22);
PHH model: ns
— untested, not contradicted",
    "PRIORITY: independent
hydrocephalus GWAS +
chr22 regulatory dissection",
    "cis-MR: 4 IVs
OR 1.49 [1.21–1.82]
Q_p=0.741",
    "Independent SAH MR (new):
UKB+BBJ IVW OR 1.46 [1.14–1.86]
BBJ-only Wald OR 1.61 [1.13–2.31]",
    "coloc PP4 (RP11, locus) = 0.993;
CFDP1 = gene-level hypothesis
(chr16 effector unresolved)",
    "Transcriptome meta: most stable
(I²=0.25, 3/3 layers, LOO-robust)
vascular-wall → ECM link",
    "PRIORITY: vascular-wall
functional validation;
allele-specific expression",
    "Palindrome QC (815 tests);
LD/offset/confounder audits
— no primary estimate changed",
    "SuSiE & conditional coloc
not validated → withdrawn
(reported in full, S5/S16)",
    "Cross-disease coloc: PP4<0.02
(8 pairs) — disease-specific,
not shared",
    "Disease-specific regulatory-loci prioritization:
GCAT for hydrocephalus · CFDP1 for SAH
(hypothesis-generating; no effector-gene claim)"),
  fill = c(rep(COL_BG, 3),
           rep("#F6E3E3", 5),
           rep("#E1EDF5", 5),
           rep(COL_SUP, 3),
           "#EDE6D8"))
stopifnot(nrow(bx) == n, !anyNA(bx))

hdr <- data.table(
  x = c(10, 20, 15),
  y = c(7.9, 7.9, 1.35),
  lab = c("MAINLINE 1 — GCAT → Hydrocephalus",
          "MAINLINE 2 — CFDP1 → SAH",
          "Post hoc robustness audit (supporting)"),
  col = c(COL_H, COL_S, "grey35"))
p1 <- ggplot(bx, aes(x, y)) +
  geom_tile(aes(width = w, height = 1.05, fill = fill), color = "grey35", linewidth = 0.32) +
  geom_text(aes(label = label), size = 2.0, lineheight = 0.88) +
  geom_text(data = hdr, aes(x, y, label = lab), size = 2.7, fontface = "bold", color = hdr$col) +
  annotate("segment", x = c(8.2, 21.8), xend = c(10, 20), y = 8.6, yend = 7.5,
           arrow = arrow(length = unit(2, "mm")), color = "grey40", linewidth = 0.3) +
  annotate("segment", x = 10, xend = 10, y = 6.35, yend = 6.5,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_H, linewidth = 0.28) +
  annotate("segment", x = 10, xend = 10, y = 5.15, yend = 5.3,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_H, linewidth = 0.28) +
  annotate("segment", x = 10, xend = 10, y = 3.95, yend = 4.1,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_H, linewidth = 0.28) +
  annotate("segment", x = 10, xend = 10, y = 2.75, yend = 2.9,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_H, linewidth = 0.28) +
  annotate("segment", x = 20, xend = 20, y = 6.35, yend = 6.5,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_S, linewidth = 0.28) +
  annotate("segment", x = 20, xend = 20, y = 5.15, yend = 5.3,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_S, linewidth = 0.28) +
  annotate("segment", x = 20, xend = 20, y = 3.95, yend = 4.1,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_S, linewidth = 0.28) +
  annotate("segment", x = 20, xend = 20, y = 2.75, yend = 2.9,
           arrow = arrow(length = unit(1.6, "mm")), color = COL_S, linewidth = 0.28) +
  annotate("segment", x = c(10, 20), xend = c(13.2, 16.8), y = 1.5, yend = -1.0,
           arrow = arrow(length = unit(2, "mm")),
           color = c(COL_H, COL_S), linewidth = 0.35) +
  scale_fill_identity() +
  xlim(0, 30) + ylim(-2.4, 10) +
  labs(title = "Study design: two disease-specific prioritization mainlines with systematic robustness auditing",
       x = NULL, y = NULL) +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0.5))
save_fig(p1, "Figure1_study_design", w = 190, h = 150)

# ============================================================
# Figure 6 — 研究优先级框架（基因型证据 × 优先级；实验行动标注）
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
tg[, action := fcase(
  gene == "CFDP1", "vascular-wall functional\nvalidation (top priority)",
  gene == "RP11-252K23.2", "chr16 locus dissection\n(lncRNA marker, no protein)",
  gene == "TRIOBP", "chr22 dissection\n(2 IV, FDR=0.065)",
  gene == "GCAT", "independent hydrocephalus\nGWAS re-validation",
  gene == "MICALL1", "exploratory\n(single IV)",
  gene == "TOMM22", "exploratory\n(single IV)",
  gene == "CTSS", "drug-at-target fact only\n(phase 2, non-CNS indication)",
  gene == "SERPINA3", "withdrawn drug record\n(no available therapy)",
  default = "mechanistic context")]
tg[, drug_fact := fcase(
  evidence_tier == "T2_clinical_candidate", "T2: clinical candidate (non-CNS)",
  evidence_tier == "T2_withdrawn_or_suspended", "T2: withdrawn drug only",
  evidence_tier == "T3_ot_association_support", "T3: OT support, no drug",
  default = "T4: computational only")]
p6 <- ggplot(tg, aes(genetic_strength, translational_priority)) +
  geom_point(aes(color = ot_score_top), size = 3.1, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = paste0(gene, "\n", action)),
                           size = 2.25, max.overlaps = 30, seed = 42,
                           box.padding = 0.4, point.padding = 0.28,
                           segment.color = "grey65", color = "grey12",
                           show.legend = FALSE) +
  scale_color_gradient(low = "grey75", high = COL_ACC, na.value = "grey85",
                       name = "OT score") +
  scale_x_continuous(breaks = c(0, 1, 2, 3),
                     labels = c("auxiliary", "single-IV\nexploratory", "2-3 IV\nlimited sensitivity", "\u22654 IV\nfull sensitivity"),
                     limits = c(-0.4, 3.4)) +
  scale_y_continuous(limits = c(0, 3.4)) +
  labs(title = "Research-priority framework: genetic evidence vs next experimental action",
       subtitle = "x = MR instrument strength (TRIOBP: 2 IV, FDR=0.065 \u2014 not claimed); y = assigned research priority\ndrug-at-target facts (right column labels) are reported separately from genetic-causality evidence",
       x = "Genetic evidence (MR instrument strength)",
       y = "Research priority", color = "OT\nscore") +
  theme_jtm + theme(legend.position = "right")
save_fig(p6, "Figure6_target_prioritization", w = 175, h = 135)
log_msg("done")
