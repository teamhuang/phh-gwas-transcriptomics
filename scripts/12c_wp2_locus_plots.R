#!/usr/bin/env Rscript
# ============================================================
# 12c_wp2_locus_plots.R — WP2 收尾: fine_mapping_chr16/chr22.pdf 区域图
#
# 每个位点两面板（上 GWAS / 下 eQTL）：
#   x = GRCh38 位置（GWAS 侧）/ GRCh37 位置（eQTL 侧，注明差 ~0.2-2.9Mb）
#   y = -log10(P)；点按与 lead 的 LD r² 着色（1000G EUR）
#   SuSiE 95% CS 的 lead SNP 菱形标注；recomb 条省略（无本地重组率图），
#   改为底轴 LD 热条（lead r²）
# 数据：
#   GWAS = finngen_R12_{I9_SAH,G6_HYDROCEPH}.tsv 区域提取（GRCh38）
#   eQTL = eqtlgen_full_targets.tsv（GRCh37）
#   CS/PIP = credible_sets.csv / pip_summary.csv（12 产出）
#   LD = 1000G EUR 基因型相关
# ============================================================

source("H:/脑积水11-13/scripts/00_ld.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(ggrepel)
})
set.seed(42)

ROOT <- "H:/脑积水11-13"
fm_dir <- file.path(ROOT, "results", "11_finemapping")
LD_STATE$prefix <- file.path(ROOT, "results", "01_data", "g1000_eur", "g1000_eur")
ld_init(LD_STATE$prefix)

LOCI <- list(
  chr16 = list(lead = "rs2738814", chr = "16", lead_pos38 = 75482384L, lead_pos37 = 75516282L,
               genes = c("RP11-252K23.2", "BCAR1"), outcome = "sah",
               finngen = "I9_SAH", half_mb = 0.5),
  chr22 = list(lead = "rs4820308", chr = "22", lead_pos38 = 37780209L, lead_pos37 = 38176216L,
               genes = c("TRIOBP", "GCAT", "H1F0"), outcome = "hydrocephalus",
               finngen = "G6_HYDROCEPH", half_mb = 0.5))

cs <- fread(file.path(fm_dir, "credible_sets.csv"))
pip <- fread(file.path(fm_dir, "pip_summary.csv"))

LD_COLORS <- c("1.0" = "#B31B1B", "0.8" = "#D1495B", "0.6" = "#EDAE49",
               "0.4" = "#F9DC5C", "0.2" = "#66A182", "0" = "#43699E")

# LD r²：lead 与窗口内 SNP（先按 P 预筛至 ≤20k，避免 O(n²) 相关矩阵爆内存）
ld_r2_to_lead <- function(snps, lead_snp, pvals = NULL, max_n = 20000L) {
  if (!is.null(pvals) && length(snps) > max_n) {
    ord <- order(pvals)
    keep_snps <- snps[ord[seq_len(max_n)]]
    keep_idx <- match(keep_snps, snps)
  } else {
    keep_snps <- snps; keep_idx <- seq_along(snps)
  }
  idx <- match(union(lead_snp, keep_snps), LD_STATE$snp)
  present <- !is.na(idx)
  G <- matrix(LD_STATE$bm[, idx[present]], ncol = sum(present))
  R <- suppressWarnings(stats::cor(G, use = "pairwise.complete.obs"))
  r2 <- R[1, -1]^2
  out <- rep(NA_real_, length(snps))
  named <- keep_snps[present[-1]]
  r2 <- r2[seq_along(named)]          # 防 present[-1] 与 keep_snps 长度差导致的错位
  ok_idx <- match(named, snps)
  ok_idx <- ok_idx[!is.na(ok_idx)]
  out[ok_idx] <- r2[seq_along(ok_idx)]
  out
}

ld_bin <- function(r2) {
  out <- rep("0", length(r2))
  out[!is.na(r2) & r2 >= 0.2] <- "0.2"; out[!is.na(r2) & r2 >= 0.4] <- "0.4"
  out[!is.na(r2) & r2 >= 0.6] <- "0.6"; out[!is.na(r2) & r2 >= 0.8] <- "0.8"
  out[!is.na(r2) & r2 >= 0.99] <- "1.0"
  factor(out, levels = names(LD_COLORS))
}

plots <- list()
for (ln in names(LOCI)) {
  L <- LOCI[[ln]]
  # GWAS 侧
  gdt <- fread(file.path(ROOT, "results", "01_data", paste0("finngen_R12_", L$finngen, ".tsv")),
               sep = "\t", showProgress = FALSE,
               select = c("snp", "pos", "pval", "beta"))
  gdt <- gdt[gdt$pos >= L$lead_pos38 - L$half_mb * 1e6 & gdt$pos <= L$lead_pos38 + L$half_mb * 1e6]
  gdt <- gdt[!duplicated(gdt$snp)]
  gdt$r2 <- ld_r2_to_lead(gdt$snp, L$lead, pvals = gdt$pval)
  gdt$ld_bin <- ld_bin(gdt$r2)
  cs_g <- cs[cs$locus == ln & cs$side == "GWAS" & cs$gene == L$genes[1]]
  gdt$is_cs_lead <- gdt$snp %in% unique(cs_g$cs_lead)
  p_gw <- ggplot(gdt, aes(pos / 1e6, -log10(pmax(pval, 1e-300)), color = ld_bin)) +
    geom_point(size = 0.9, alpha = 0.85) +
    scale_color_manual(values = LD_COLORS, drop = FALSE,
                       name = expression(r^2), guide = guide_legend(override.aes = list(size = 2.6))) +
    geom_point(data = gdt[is_cs_lead == TRUE], shape = 18, size = 3.4, color = "black") +
    ggrepel::geom_text_repel(
      data = gdt[is_cs_lead == TRUE],
      aes(label = snp), size = 2.9, color = "black", max.overlaps = 12,
      segment.color = "grey55", seed = 42) +
    labs(title = paste0("chr", L$chr, " — GWAS: FinnGen ", L$finngen),
         subtitle = paste0("lead ", L$lead, " | SuSiE CS leads: ",
                           paste(unique(cs_g$cs_lead), collapse = ", ")),
         x = paste0("chr", L$chr, " position (Mb, GRCh38)"),
         y = expression(-log[10](P))) +
    theme_bw(base_size = 10) +
    theme(legend.position = "right", plot.title = element_text(face = "bold", size = 11))

  # eQTL 侧（每基因一色 panel；简化为首个基因 + 其余 lead 竖线）
  eq <- fread(file.path(ROOT, "results", "01_data", "eqtlcat_brain", "eqtlgen_full_targets.tsv"),
              sep = "\t", showProgress = FALSE,
              select = c("SNP", "Chr", "BP", "p", "b", "SE", "sym"))
  eq_all <- data.table()
  for (g in L$genes) {
    e <- eq[eq$sym == g]
    e <- e[e$BP >= L$lead_pos37 - L$half_mb * 1e6 & e$BP <= L$lead_pos37 + L$half_mb * 1e6]
    if (!nrow(e)) next
    e$gene_sym <- g
    eq_all <- rbind(eq_all, e)
  }
  eq_all <- unique(eq_all, by = c("gene_sym", "SNP"))
  # LD 用 eQTL 侧同窗口（按 GRCh37 lead；rsID 匹配）
  eq_all$r2 <- ld_r2_to_lead(eq_all$SNP, L$lead, pvals = eq_all$p)
  eq_all$ld_bin <- ld_bin(eq_all$r2)
  cs_e <- cs[cs$locus == ln & cs$side == "eQTL"]
  eq_all$is_cs_lead <- paste0(eq_all$gene_sym, "|", eq_all$SNP) %in%
    paste0(cs_e$gene, "|", cs_e$cs_lead)
  p_eq <- ggplot(eq_all, aes(BP / 1e6, -log10(pmax(p, 1e-300)), color = ld_bin)) +
    geom_point(size = 0.9, alpha = 0.85) +
    scale_color_manual(values = LD_COLORS, drop = FALSE,
                       name = expression(r^2), guide = "none") +
    geom_point(data = eq_all[is_cs_lead == TRUE], shape = 18, size = 3.4, color = "black") +
    facet_wrap(~ gene_sym, ncol = 1, scales = "free_y") +
    labs(title = "eQTL: eQTLGen whole blood (full, unfiltered)",
         subtitle = "diamond = SuSiE eQTL CS lead; x in GRCh37 (offset vs GRCh38 ≤ ~0.2 Mb here)",
         x = paste0("chr", L$chr, " position (Mb, GRCh37)"),
         y = expression(-log[10](P))) +
    theme_bw(base_size = 10) +
    theme(legend.position = "none", strip.background = element_rect(fill = "grey90"))

  plots[[ln]] <- p_gw / p_eq + patchwork::plot_annotation(
    title = paste0("Locus ", ln, " (", L$lead, ") — ", L$outcome),
    theme = theme(plot.title = element_text(face = "bold", size = 13)))
}

# 导出
pdf(file.path(fm_dir, "fine_mapping_chr16.pdf"), width = 9, height = 10.5)
print(plots$chr16)
dev.off()
pdf(file.path(fm_dir, "fine_mapping_chr22.pdf"), width = 9, height = 12)
print(plots$chr22)
dev.off()
message("[WP2-plot] fine_mapping_chr16.pdf / fine_mapping_chr22.pdf written")
