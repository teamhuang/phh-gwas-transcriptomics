#!/usr/bin/env Rscript
# ============================================================
# 13c_wp3_coloc.R — WP3 收尾: RP11-252K23.2 eQTL × 独立 SAH GWAS 跨源共定位
#
# 目的：主分析 chr16 coloc 基线 PP4=0.993（eQTLGen × FinnGen SAH）。
#   用 GCST90018923（SAH, UKB+BBJ meta, 1,693 EU cases）独立复核——
#   若 PP4 保持 → 共定位跨数据源复现；若归零 → FinnGen 特异。
#
# 数据流：
#   1) Sakaue 窗口文件（chr pos other_allele EA EAF beta se p；variant_id 全 NA）
#   2) bim 桥梁：chr+pos+alleles → rsID（1000G GRCh37；窗口 19,049 SNP）
#   3) eQTLGen RP11-252K23.2 全量 cis 记录（eqtlgen_full_targets.tsv）
#   4) rsID 交集 → 等位对齐（eQTLGen A1 vs Sakaue EA，互补链处理）→
#      LD 面板筛（present 掩码同步作用于全部平行向量）→ coloc.abf
#   5) BCAR1 同流程作对照（预期 PP4≈0，与 12b 基线一致）
#
# 教训（此前 12b/13b 踩过的坑，全部规避）：
#   - data.table 的 [ 里局部变量被同名列遮蔽 → 一律用 dt$col 访问
#   - LD 筛后必须用同一 present 掩码同步子集化 SNP 名与全部平行向量
#   - coloc.abf 的 beta/varbeta 必须是真实值（pvalues 不参与）
# ============================================================

source("H:/脑积水11-13/scripts/00_ld.R")
suppressPackageStartupMessages({ library(data.table); library(coloc) })
set.seed(42)

ROOT <- "H:/脑积水11-13"
gwas_dir <- file.path(ROOT, "results", "01_data", "independent_gwas")
val_dir <- file.path(ROOT, "results", "12_independent_validation")
LD_STATE$prefix <- file.path(ROOT, "results", "01_data", "g1000_eur", "g1000_eur")
ld_init(LD_STATE$prefix)

# ---- 1. Sakaue 窗口 + bim 桥梁 ----
sakaue <- fread(file.path(gwas_dir, "tmp_SAH_UKB_BBJ_chr16.tsv"), header = FALSE,
                col.names = c("chr", "pos", "NEA", "EA", "EAF", "Beta", "StdErr", "Pvalue", "variant_id"))
sakaue[, chr := as.character(chr)]
bim <- fread(file.path(gwas_dir, "g1000_eur_chr16_22.bim"), header = FALSE, sep = "\t",
             col.names = c("bchr", "rsid", "bpos", "ba1", "ba2"))
# 桥接键：chr+pos+无序等位对（Sakaue 的 EA/NEA 与 bim a1/a2 方向可能不同）
sakaue[, allele_key := paste0(chr, ":", pos, ":",
                              pmin(toupper(EA), toupper(NEA)), "/",
                              pmax(toupper(EA), toupper(NEA)))]
bim[, allele_key := paste0(bchr, ":", bpos, ":",
                           pmin(toupper(ba1), toupper(ba2)), "/",
                           pmax(toupper(ba1), toupper(ba2)))]
sakaue[, rsid := bim$rsid[match(allele_key, bim$allele_key)]]
n_bridged <- sum(!is.na(sakaue$rsid) & !duplicated(sakaue$rsid))
log_msg <- function(...) message(sprintf("[WP3-coloc] %s", paste0(...)))
log_msg("Sakaue 窗口 ", nrow(sakaue), " 行 → bim 桥接唯一 rsID ", n_bridged,
        "（覆盖率 ", sprintf("%.1f%%", 100 * n_bridged / length(unique(sakaue$allele_key))), "）")
sakaue <- sakaue[!is.na(rsid) & !duplicated(rsid)]

# ---- 2. eQTLGen 侧 ----
eq <- fread(file.path(ROOT, "results", "01_data", "eqtlcat_brain", "eqtlgen_full_targets.tsv"),
            sep = "\t", showProgress = FALSE)

run_coloc_gene <- function(gene) {
  e <- eq[eq$sym == gene]
  if (!nrow(e)) return(NULL)
  ctr37 <- median(e$Probe_bp)
  e <- e[e$BP >= ctr37 - 1e6 & e$BP <= ctr37 + 1e6]
  m <- merge(e, sakaue, by.x = "SNP", by.y = "rsid")
  log_msg(gene, ": eQTL 窗口 ", nrow(e), " 行 × Sakaue 桥接 ", nrow(sakaue),
          " → rsID 交集 ", nrow(m))
  if (nrow(m) < 200) return(NULL)
  # 等位对齐：eQTLGen b 对应 A1；Sakaue Beta 对应 EA。归一到 Sakaue EA 方向。
  a1 <- toupper(m$A1); ea_s <- toupper(m$EA); nea_s <- toupper(m$NEA)
  compLUT <- setNames(c("T", "A", "G", "C"), c("A", "T", "C", "G"))
  direct <- a1 == ea_s
  flip <- a1 == nea_s
  comp <- a1 == unname(compLUT[ea_s]) & !direct & !flip
  b_eq <- ifelse(direct, m$b, ifelse(flip | comp, -m$b, NA))
  keep_al <- !is.na(b_eq)
  n_drop <- sum(!keep_al)
  log_msg(gene, ": 对齐 direct ", sum(direct), " / flip ", sum(flip), " / comp ", sum(comp),
          " / 剔除 ", n_drop)
  m <- m[keep_al]; b_eq <- b_eq[keep_al]
  if (nrow(m) < 200) return(NULL)
  # 有效行筛
  ok <- !is.na(m$p) & !is.na(m$SE) & m$SE > 0 & !is.na(m$Pvalue) & m$StdErr > 0 &
        !is.na(m$Freq) & m$Freq > 0 & m$Freq < 1 & !is.na(m$EAF) & m$EAF > 0 & m$EAF < 1
  m <- m[ok]; b_eq <- b_eq[ok]
  # LD 面板筛（present 掩码同步全部平行向量）
  ld_idx <- match(m$SNP, LD_STATE$snp)
  pres <- !is.na(ld_idx)
  m <- m[pres]; b_eq <- b_eq[pres]
  log_msg(gene, ": 有效 + LD 覆盖 ", nrow(m), " SNP")
  if (nrow(m) < 200) return(NULL)
  d1 <- list(snp = m$SNP, pvalues = m$p, beta = b_eq, varbeta = m$SE^2,
             MAF = pmin(m$Freq, 1 - m$Freq), N = 31684L, type = "quant")
  d2 <- list(snp = m$SNP, pvalues = m$Pvalue, beta = m$Beta, varbeta = m$StdErr^2,
             MAF = pmin(m$EAF, 1 - m$EAF), N = 471566L, type = "quant")
  r <- suppressWarnings(coloc::coloc.abf(d1, d2))
  data.table(gene = gene, n_snps = nrow(m),
             PP.H0.abf = r$summary[["PP.H0.abf"]], PP.H1.abf = r$summary[["PP.H1.abf"]],
             PP.H3.abf = r$summary[["PP.H3.abf"]], PP.H4.abf = r$summary[["PP.H4.abf"]])
}

res <- rbindlist(lapply(c("RP11-252K23.2", "BCAR1"), run_coloc_gene), fill = TRUE)
fwrite(res, file.path(val_dir, "wp3_independent_coloc.csv"))
log_msg("产出 wp3_independent_coloc.csv:")
print(res)
log_msg("对照（12b 基线，eQTLGen × FinnGen SAH）: RP11 PP4=0.9927 / BCAR1 PP4≈5.8e-10")
