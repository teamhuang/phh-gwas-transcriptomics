#!/usr/bin/env Rscript
# ============================================================
# 06c_gtex_brain_validation.R
# 脑组织 eQTL 独立验证（GTEx v10 脑区，全量未筛选汇总统计）
#
# 目的（对应 README Limitations #11 与开放项 #2）：
#   本研究全部 eQTL 证据（MR 暴露、反向 MR 结局、共定位、SMR）
#   都来自 eQTLGen 全血（Phase I, n=31,684）。
#   PHH 的病理部位是脉络丛/室管膜/脑室系统 → 脑组织 eQTL 是更贴近的暴露来源。
#   本脚本用 GTEx v10 的 13 个脑区 eQTL 独立复核关键基因。
#
# ★★ 为什么必须用 eQTL Catalogue 的 *.all.parquet ★★
#   本地 GTEx_V8_cis_eqtl_summary_lite BESD 的 .besd 内**只含显著位点**
#   （实测 Brain_Cortex 导出 710,612 行，p 值上界 = 9.99993e-06，
#     即该组织 nominal 显著性阈值；无一行的 p>0.05）。
#   GTEx Portal API 同样只返回显著位点（实测 TRIOBP 10,120 条，最大 p=5.31e-05）。
#   用它们做共定位 = 按结局显著性预筛 → 条件化偏倚（collider / selection bias），
#   与 eQTLGen 文本文件是同一个陷阱。
#   eQTL Catalogue 的 *.all.parquet 是未按显著性筛选的全量统计
#   （实测 cortex 提取结果：91.3% 的行 p>0.05，中位 p=0.466）。
#   → 数据由 scripts/06c_extract_eqtlcat_brain.py 预先提取到
#     results/01_data/eqtlcat_brain/<QTD>.csv
#
# 两个层面的验证：
#   (A) 方向性复制：eQTLGen 的疾病 IV 在脑组织中是否仍是该基因的 cis-eQTL，
#       且（等位基因对齐后）效应方向是否一致 → 「全血信号 → 脑组织信号」的跨组织复制。
#   (B) 共定位复核：把 eQTL 侧换成脑组织 eQTL 重跑 coloc.abf，
#       看两条强共定位（RP11-252K23.2→SAH, TRIOBP→脑积水）
#       在脑组织 eQTL 下是否仍然成立。
#
# ⚠ 已知限制：GTEx 脑区 eQTL 样本量（n=180–298）仍远小于 eQTLGen 全血
#   （n=31,684），脑区 eQTL 检出力低 → 「脑区中检不出」≠「脑区中无信号」，
#   阴性结果只能作为「检出力不足」的说明，不能作为否证。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({ library(data.table); library(coloc) })

set_seed()
out_dir <- ensure_dir(ROOT, CFG$paths$coloc)
update_state("06c_gtex_brain_validation", "START")

numify <- function(x) {
  if (is.character(x)) {
    v <- suppressWarnings(as.numeric(x))
    if (!is.na(v)) return(v)
  }
  x
}
cs_cfg <- CFG$coloc_smr
cs_cfg$coloc$p1      <- numify(cs_cfg$coloc$p1)
cs_cfg$coloc$p2      <- numify(cs_cfg$coloc$p2)
cs_cfg$coloc$p12     <- numify(cs_cfg$coloc$p12)
cs_cfg$coloc$eqtl_p  <- numify(cs_cfg$coloc$eqtl_p)

# ------------------------------------------------------------
# 0. 输入
# ------------------------------------------------------------
eqtlcat_dir <- file.path(ROOT, CFG$paths$data, "eqtlcat_brain")
if (!dir.exists(eqtlcat_dir)) stop("缺少目录: ", eqtlcat_dir)

# 脑区数据集（QTD ID → 组织标签 / 样本量）
brain_meta <- data.table(
  qtd = c("QTD000146", "QTD000151", "QTD000156", "QTD000161", "QTD000166",
          "QTD000171", "QTD000176", "QTD000181", "QTD000186", "QTD000191",
          "QTD000196", "QTD000201", "QTD000206"),
  tissue = c("amygdala", "anterior_cingulate_cortex", "caudate_basal_ganglia",
             "cerebellum", "cerebellum_hemisphere", "cortex",
             "dorsolateral_prefrontal_cortex", "hippocampus", "hypothalamus",
             "nucleus_accumbens", "putamen_basal_ganglia", "spinal_cord",
             "substantia_nigra"),
  n_eqtl = c(180, 233, 298, 276, 263, 268, 268, 254, 256, 284, 253, 203, 183))
brain_meta[, file := file.path(eqtlcat_dir, paste0(qtd, ".csv"))]
brain_meta <- brain_meta[file.exists(file)]
if (!nrow(brain_meta)) stop("没有已提取的脑区数据，先运行 06c_extract_eqtlcat_brain.py")
log_msg("脑区数据集（eQTL Catalogue GTEx v10，已提取）: ", nrow(brain_meta), " 个")

# 目标基因：MR 显著 ∪ 反向 MR 显著 ∪ coloc 强/提示性
target_genes <- character(0)
mr_f <- file.path(ROOT, CFG$paths$mr, "mr_results_main_fdr.csv")
if (file.exists(mr_f)) {
  m <- fread(mr_f)
  if ("mr_sig" %in% names(m)) target_genes <- unique(c(target_genes, toupper(m[mr_sig == TRUE]$gene)))
}
rv_f <- file.path(ROOT, CFG$paths$mr, "reverse_mr_results.csv")
if (file.exists(rv_f)) {
  r <- fread(rv_f)
  if ("mr_sig" %in% names(r)) target_genes <- unique(c(target_genes, toupper(r[mr_sig == TRUE]$gene)))
}
co_f <- file.path(ROOT, CFG$paths$coloc, "coloc_results.csv")
if (file.exists(co_f)) {
  c1 <- fread(co_f)
  if ("verdict" %in% names(c1))
    target_genes <- unique(c(target_genes, toupper(c1[verdict %in% c("strong", "suggestive")]$gene)))
}
target_genes <- sort(unique(target_genes))
log_msg("目标基因: ", length(target_genes), " -> ", paste(target_genes, collapse = ", "))

# ------------------------------------------------------------
# 1. 读取并整理各脑区 eQTL（全量，未筛选）
# ------------------------------------------------------------
read_brain <- function(f) {
  d <- fread(f, showProgress = FALSE)
  d[, SNP := rsid]
  d[, b := as.numeric(beta)]
  d[, SE := as.numeric(se)]
  d[, p := as.numeric(pvalue)]
  d[, maf := as.numeric(maf)]
  d[, position := as.numeric(position)]
  d[, chrom := as.character(chromosome)]
  d <- d[!is.na(b) & !is.na(SE) & !is.na(p) & !is.na(SNP) & SNP != ""]
  d[, gene := toupper(gene_symbol)]
  d
}

# ------------------------------------------------------------
# 2. 疾病 IV 及其在 eQTLGen 中的效应量
# ------------------------------------------------------------
iv_eff_f <- file.path(ROOT, CFG$paths$data, "rev_mr_iv_eqtl_effects_full.csv")
if (!file.exists(iv_eff_f)) stop("缺少 rev_mr_iv_eqtl_effects_full.csv")
probe_map_f <- file.path(ROOT, CFG$paths$data, "eQTLGen_probe_symbol_map.csv")
pm <- fread(probe_map_f)

iv_eff <- fread(iv_eff_f)
iv_eff <- merge(iv_eff, pm[, .(Probe = probeID, gene = toupper(gene_symbol))],
                by = "Probe", all.x = TRUE)
iv_eff <- iv_eff[!is.na(gene) & gene != ""]
iv_eff <- iv_eff[!duplicated(iv_eff, by = c("gene", "SNP"))]
iv_eff <- iv_eff[gene %in% target_genes]
log_msg("IV-eQTL 记录（目标基因）: ", nrow(iv_eff), " 行 / ", uniqueN(iv_eff$gene), " 基因")

# ★ 等位基因对齐 ★
# eQTLGen 的 b 对应其 A1（AssessedAllele）；eQTL Catalogue 的 b 对应其 alt。
# 两者若 (A1,A2) 与 (alt,ref) 顺序相反 → 脑区 b 需要取反才能比较方向。
# 另：eQTLGen 基于 GRCh37，eQTL Catalogue 基于 GRCh38，
# 同一 rsID 的 REF/ALT 在不同链上可能互为互补（A<->T, C<->G），
# 此时也需取反（并交换 ref/alt 的角色）。
comp <- c(A = "T", T = "A", C = "G", G = "C")
harmonise_b <- function(b_eq, a1_eq, a2_eq, b_gt, alt_gt, ref_gt) {
  out <- rep(NA_real_, length(b_eq))
  n <- length(b_eq)
  if (n == 0) return(out)
  a1_eq <- toupper(a1_eq); a2_eq <- toupper(a2_eq)
  alt_gt <- toupper(alt_gt); ref_gt <- toupper(ref_gt)
  c_alt <- unname(comp[alt_gt]); c_ref <- unname(comp[ref_gt])
  # 直接同向
  same <- (a1_eq == alt_gt) & (a2_eq == ref_gt)
  # 直接反向
  flip <- (a1_eq == ref_gt) & (a2_eq == alt_gt)
  # 互补链：eQTLGen A1 == comp(catalogue alt)
  same_c <- (a1_eq == c_alt) & (a2_eq == c_ref)
  flip_c <- (a1_eq == c_ref) & (a2_eq == c_alt)
  out[same] <- b_gt[same]
  out[flip] <- -b_gt[flip]
  out[same_c] <- b_gt[same_c]
  out[flip_c] <- -b_gt[flip_c]
  out
}

# ------------------------------------------------------------
# 3. (A) 方向性复制
# ------------------------------------------------------------
log_msg("=== (A) 脑区 eQTL 方向性复制 ===")
repl_rows <- list(); rr <- 0L
for (i in seq_len(nrow(brain_meta))) {
  eq <- read_brain(brain_meta$file[i])
  tname <- brain_meta$tissue[i]
  tn <- brain_meta$n_eqtl[i]

  # 该基因在脑区的主 eQTL（最强 cis-eQTL）
  top <- eq[order(p), .(brain_top_snp = SNP[1], brain_top_p = p[1],
                        brain_top_b = b[1], brain_top_se = SE[1],
                        n_brain_eqtl = .N), by = gene]

  for (k in seq_len(nrow(iv_eff))) {
    g <- iv_eff$gene[k]; s <- iv_eff$SNP[k]
    row <- eq[gene == g & SNP == s]
    tp <- top[gene == g]
    if (!nrow(row)) {
      rr <- rr + 1L
      repl_rows[[rr]] <- data.table(
        gene = g, tissue = tname, tissue_n = tn, iv_snp = s,
        found_in_brain = FALSE, brain_b = NA_real_, brain_se = NA_real_,
        brain_p = NA_real_, eqtlgen_b = iv_eff$b[k], eqtlgen_p = iv_eff$p[k],
        allele_aligned = NA, dir_concordant = NA,
        brain_top_snp = if (nrow(tp)) tp$brain_top_snp[1] else NA_character_,
        brain_top_p = if (nrow(tp)) tp$brain_top_p[1] else NA_real_,
        brain_top_b = if (nrow(tp)) tp$brain_top_b[1] else NA_real_,
        brain_top_se = if (nrow(tp)) tp$brain_top_se[1] else NA_real_,
        n_brain_eqtl = if (nrow(tp)) tp$n_brain_eqtl[1] else NA_integer_)
      next
    }
    r1 <- row[1]
    bh <- harmonise_b(iv_eff$b[k], iv_eff$A1[k], iv_eff$A2[k],
                      r1$b, r1$alt, r1$ref)
    aligned <- !is.na(bh)
    # 方向判定：脑区中显著（p<0.05）且等位基因可对齐时才判方向
    dir_conc <- if (aligned && !is.na(r1$p) && r1$p < 0.05)
      sign(bh) == sign(iv_eff$b[k]) else NA
    rr <- rr + 1L
    repl_rows[[rr]] <- data.table(
      gene = g, tissue = tname, tissue_n = tn, iv_snp = s,
      found_in_brain = TRUE, brain_b = bh, brain_se = r1$SE, brain_p = r1$p,
      eqtlgen_b = iv_eff$b[k], eqtlgen_p = iv_eff$p[k],
      allele_aligned = aligned, dir_concordant = dir_conc,
      brain_top_snp = if (nrow(tp)) tp$brain_top_snp[1] else NA_character_,
      brain_top_p = if (nrow(tp)) tp$brain_top_p[1] else NA_real_,
      brain_top_b = if (nrow(tp)) tp$brain_top_b[1] else NA_real_,
      brain_top_se = if (nrow(tp)) tp$brain_top_se[1] else NA_real_,
      n_brain_eqtl = if (nrow(tp)) tp$n_brain_eqtl[1] else NA_integer_)
  }
  rm(eq); invisible(gc())
  log_msg("  ", tname, " 完成")
}
repl <- if (length(repl_rows)) rbindlist(repl_rows, fill = TRUE) else data.table()
if (nrow(repl)) {
  fwrite(repl, file.path(out_dir, "gtex_brain_direction_replication.csv"))
  log_msg("方向性复制: ", nrow(repl), " 个 gene×tissue 组合 / ", uniqueN(repl$gene), " 基因; ",
          "脑区中可检出该 IV 的组合 ", sum(repl$found_in_brain),
          "; 脑区显著(P<0.05) ", sum(repl$found_in_brain & repl$brain_p < 0.05, na.rm = TRUE),
          "; 方向一致 ", sum(repl$dir_concordant %in% TRUE, na.rm = TRUE),
          "; 方向相反 ", sum(repl$dir_concordant %in% FALSE, na.rm = TRUE))
}

# ------------------------------------------------------------
# 4. (B) 共定位复核（eQTL 侧换成脑组织）
# ------------------------------------------------------------
endpoints <- c(hydrocephalus = "G6_HYDROCEPH", sah = "I9_SAH")
gwas_files <- file.path(ROOT, CFG$paths$data, paste0("finngen_R12_", endpoints, ".tsv"))
keep <- file.exists(gwas_files)
gwas_files <- gwas_files[keep]
endpoints <- endpoints[keep]
if (!length(gwas_files)) stop("缺少 FinnGen 原始 .tsv")
# 结局标签用 FinnGen 表名（G6_HYDROCEPH / I9_SAH），
# 不能用 names(gwas_files)（那是完整路径，names() 返回 NULL → outcome 列缺失）
gwas_names <- sub("^finngen_R12_", "", sub("\\.tsv$", "", basename(gwas_files)))

# ★ 统一共定位函数 ★
# 脑区 eQTL 与「全血 · 未筛选」基线必须走**完全相同**的流程，
# 否则两个 PP4 不在同一尺度上，无法判断「脑组织是否支持同一结论」。
# 输入统一为 data.table(SNP, position, p, b, SE, maf) + 样本量。
#
# ★★ 位点级注释 ★★
# 每个共定位窗口内实际含有一个 FinnGen 全基因组显著信号，而该信号周围
# 往往有**多个**目标基因（如 chr16:75.3 Mb 同时含 BCAR1 / RP11-252K23.2 /
# CFDP1 / RP11-77K12.3；chr22:37.6 Mb 同时含 TRIOBP / GCAT / H1F0 / ...）。
# 因此「PP4 高」不等于「该基因是因果基因」——必须同时记录：
#   - 窗口内最强 GWAS 信号（rsID / P）——共定位的驱动信号
#   - 窗口内最小 GWAS P
#   - 该窗口被多少个目标基因共享（n_genes_in_window）
# 只有 n_genes_in_window == 1 时，PP4 才能归因到单一基因。
run_coloc_one <- function(e_all, gwas_dt, tissue_name, tissue_n, outcome_name) {
  out <- list(); oo <- 0L
  for (g in target_genes) {
    e_g <- e_all[e_all$gene == g]
    if (!nrow(e_g)) next
    # 区域定义：与 06 一致用「该基因显著 eQTL 的中位位置 ±500kb」。
    # 但脑区 eQTL 样本量仅 180–298，全基因组显著性阈值(5e-8)几乎无位点可达，
    # 因此若无显著 eQTL，则回退到该基因全部 eQTL（cis 窗口）的中位位置，
    # 否则这些基因会被整体跳过、coloc 复核变成空跑。
    e_sig <- e_g[e_g$p < cs_cfg$coloc$eqtl_p]
    ctr <- if (nrow(e_sig)) median(e_sig$position) else median(e_g$position)
    snps <- e_g$SNP[abs(e_g$position - ctr) <= cs_cfg$coloc$region_half_window_bp]
    if (length(snps) < cs_cfg$coloc$min_common_snps) next

    e <- e_g[SNP %in% snps]
    e <- e[order(e$p), .SD[1], by = SNP]
    gdt <- gwas_dt[snp %in% e$SNP]
    if (!nrow(gdt)) next
    gdt <- gdt[!duplicated(gdt$snp)]
    common <- intersect(e$SNP, gdt$snp)
    if (length(common) < cs_cfg$coloc$min_common_snps) next
    e <- e[match(common, e$SNP)]; gdt <- gdt[match(common, gdt$snp)]
    if (nrow(e) != nrow(gdt)) next

    maf_e <- pmin(e$maf, 1 - e$maf)
    maf_g <- pmin(gdt$af_alt, 1 - gdt$af_alt)
    ok <- !is.na(maf_e) & maf_e > 0 & maf_e < 1 & !is.na(maf_g) & maf_g > 0 & maf_g < 1 &
      !is.na(e$p) & !is.na(e$b) & !is.na(e$SE) & e$SE > 0 &
      !is.na(gdt$pval) & !is.na(gdt$beta) & !is.na(gdt$sebeta) & gdt$sebeta > 0
    if (sum(ok) < cs_cfg$coloc$min_common_snps) next
    e <- e[ok]; gdt <- gdt[ok]; maf_e <- maf_e[ok]; maf_g <- maf_g[ok]

    # 位点级注释：窗口内最强 GWAS 信号
    gbest <- gdt[which.min(pval)]
    d1 <- list(snp = e$SNP, pvalues = e$p, beta = e$b, varbeta = e$SE^2,
               MAF = maf_e, N = tissue_n, type = "quant")
    d2 <- list(snp = gdt$snp, pvalues = gdt$pval, beta = gdt$beta,
               varbeta = gdt$sebeta^2, MAF = maf_g, N = 468823, type = "quant")
    res <- tryCatch(suppressWarnings(coloc::coloc.abf(
                     d1, d2, p1 = cs_cfg$coloc$p1, p2 = cs_cfg$coloc$p2,
                     p12 = cs_cfg$coloc$p12)),
                    error = function(e) NULL)
    if (is.null(res) || is.null(res$summary)) next
    sm <- res$summary
    pp <- function(nm) { v <- sm[[nm]]; if (is.null(v)) NA_real_ else as.numeric(v[1]) }
    pp4 <- pp("PP.H4.abf")
    oo <- oo + 1L
    out[[oo]] <- data.table(
      gene = g, tissue = tissue_name, tissue_n = tissue_n, outcome = outcome_name,
      n_snps = length(e$SNP), PP4 = pp4,
      region_chr = as.character(e$chrom[1]), region_ctr = ctr,
      n_genes_in_window = NA_integer_,
      driver_snp = gbest$snp, driver_gwas_p = gbest$pval,
      gwas_min_p_in_window = min(gdt$pval, na.rm = TRUE),
      verdict = if (!is.na(pp4) && pp4 > cs_cfg$coloc$pp_h4_strong) "strong"
                else if (!is.na(pp4) && pp4 > cs_cfg$coloc$pp_h4_suggestive) "suggestive"
                else "none")
  }
  if (length(out)) rbindlist(out, fill = TRUE) else data.table()
}

log_msg("=== (B) 脑区 eQTL 共定位复核 ===")
bc <- list(); bb <- 0L
for (i in seq_along(gwas_files)) {
  gdt <- fread(gwas_files[i], sep = "\t", showProgress = FALSE)
  for (k in seq_len(nrow(brain_meta))) {
    eq <- read_brain(brain_meta$file[k])
    r <- run_coloc_one(eq, gdt, brain_meta$tissue[k], brain_meta$n_eqtl[k],
                       gwas_names[i])
    if (nrow(r)) { bb <- bb + 1L; bc[[bb]] <- r }
    rm(eq); invisible(gc())
  }
  rm(gdt); invisible(gc())
  log_msg("  结局 ", gwas_names[i], " 完成")
}
bc_dt <- if (length(bc)) rbindlist(bc, fill = TRUE) else data.table()
if (nrow(bc_dt)) {
  fwrite(bc_dt, file.path(out_dir, "gtex_brain_coloc.csv"))
  log_msg("脑区共定位: ", nrow(bc_dt), " 个 gene×tissue×outcome 组合 / ",
          uniqueN(bc_dt$gene), " 基因; PP4>", cs_cfg$coloc$pp_h4_strong, ": ",
          sum(bc_dt$verdict == "strong", na.rm = TRUE),
          "; 提示性: ", sum(bc_dt$verdict == "suggestive", na.rm = TRUE))
}

# ------------------------------------------------------------
# 4c. 全血「未筛选」基线 —— 与脑区同一尺度的参照系
# ------------------------------------------------------------
# 主分析 06_coloc_smr.R 的 eQTL 侧用 eQTLGen_cis_significant.txt.gz（仅显著位点），
# 该 PP4 与脑区「未筛选」PP4 不可直接比较。此处用全量 eQTLGen 统计
# （06c_extract_eqtlgen_targets.R 抽取）按**完全相同**的流程重跑，
# 得到「全血 · 未筛选」基线，然后脑区 PP4 才能与它直接对比。
blood_f <- file.path(eqtlcat_dir, "eqtlgen_full_targets.tsv")
if (file.exists(blood_f)) {
  bl <- fread(blood_f, sep = "\t", showProgress = FALSE)
  bl[, gene := toupper(sym)]
  bl[, position := BP]
  bl[, chrom := as.character(Chr)]
  bl[, SNP := as.character(SNP)]
  bl[, maf := Freq]
  log_msg("=== (B2) 全血「未筛选」基线共定位 ===  (", format(nrow(bl), big.mark = ","),
          " 行 / ", uniqueN(bl$gene), " 基因)")
  bb2 <- list(); b2 <- 0L
  for (i in seq_along(gwas_files)) {
    gdt <- fread(gwas_files[i], sep = "\t", showProgress = FALSE)
    r <- run_coloc_one(bl, gdt, "whole_blood_unfiltered", 31684L, gwas_names[i])
    if (nrow(r)) { b2 <- b2 + 1L; bb2[[b2]] <- r }
    rm(gdt); invisible(gc())
    log_msg("  结局 ", gwas_names[i], " 完成")
  }
  bdt <- if (length(bb2)) rbindlist(bb2, fill = TRUE) else data.table()
  if (nrow(bdt)) {
    fwrite(bdt, file.path(out_dir, "eqtlgen_blood_unfiltered_coloc.csv"))
    log_msg("全血未筛选基线: ", nrow(bdt), " 组合; PP4>",
            cs_cfg$coloc$pp_h4_strong, ": ", sum(bdt$verdict == "strong", na.rm = TRUE),
            "; 提示性: ", sum(bdt$verdict == "suggestive", na.rm = TRUE))
  }
} else {
  log_warn("缺少 ", basename(blood_f), "，跳过全血未筛选基线")
}

# ------------------------------------------------------------
# 5c. 位点级汇总：一个共定位位点 = 一个 driver_snp，列出共享该位点的基因
# ------------------------------------------------------------
if (nrow(bc_dt)) {
  locus <- bc_dt[verdict %in% c("strong", "suggestive"),
                 .(n_tissues_with_signal = uniqueN(tissue),
                   brain_max_PP4 = max(PP4),
                   brain_med_PP4 = median(PP4),
                   region_chr = region_chr[1],
                   driver_gwas_p = driver_gwas_p[1]),
                 by = .(gene, outcome, driver_snp)]
  if (nrow(locus)) {
    share <- locus[, .(genes_sharing_locus = paste(sort(unique(gene)), collapse = " + "),
                       n_genes_in_locus = uniqueN(gene)),
                   by = .(outcome, driver_snp)]
    locus <- merge(locus, share, by = c("outcome", "driver_snp"), all.x = TRUE)
    locus[, attribution := ifelse(n_genes_in_locus == 1, "single_gene_locus",
                            ifelse(n_genes_in_locus <= 3, "shared_2_3_genes",
                                   "shared_4plus_genes"))]
    setorder(locus, -brain_max_PP4)
    fwrite(locus, file.path(out_dir, "gtex_brain_coloc_locus_summary.csv"))
    log_msg("位点级汇总: ", nrow(locus), " 个 (基因, 结局, driver_snp) 组合")
    print(locus[, .(gene, outcome, region_chr, brain_max_PP4, driver_snp,
                    driver_gwas_p, n_genes_in_locus, genes_sharing_locus,
                    attribution)])
  }
}


# 位点共享计数：同一 (outcome, driver_snp) 被多少个目标基因使用。
# >1 说明该位点的共定位无法归因到单一基因。
# 注意：不能用「窗口中心」做键 —— 不同脑区的 eQTL 显著位点中位位置不同，
# 会把同一个位点拆成多行；driver_snp（窗口内最强 GWAS 信号）才是稳定的位点标识。
add_window_sharing <- function(dt) {
  if (!nrow(dt)) return(dt)
  dt[, n_genes_in_window := NA_integer_]
  dt[, locus_key := paste(outcome, driver_snp, sep = "_")]
  n <- dt[, .(n_genes_in_window = uniqueN(gene)), by = locus_key]
  dt <- merge(dt, n, by = "locus_key", all.x = TRUE, suffixes = c("", "_n"))
  dt[, n_genes_in_window := ifelse(is.na(n_genes_in_window_n), n_genes_in_window,
                                   n_genes_in_window_n)]
  dt[, c("locus_key", "n_genes_in_window_n") := NULL]
  dt[]
}
if (nrow(bc_dt)) {
  bc_dt <- add_window_sharing(bc_dt)
  fwrite(bc_dt, file.path(out_dir, "gtex_brain_coloc.csv"))
}
if (exists("bdt") && nrow(bdt)) {
  bdt <- add_window_sharing(bdt)
  fwrite(bdt, file.path(out_dir, "eqtlgen_blood_unfiltered_coloc.csv"))
}


if (nrow(repl)) {
  per_gene <- repl[found_in_brain == TRUE,
                   .(n_tissues = uniqueN(tissue),
                     n_tissues_sig = uniqueN(tissue[brain_p < 0.05]),
                     n_concordant = sum(dir_concordant %in% TRUE, na.rm = TRUE),
                     n_discordant = sum(dir_concordant %in% FALSE, na.rm = TRUE)),
                   by = gene]
  per_gene[, total_brain_tissues := nrow(brain_meta)]
  fwrite(per_gene, file.path(out_dir, "gtex_brain_replication_summary.csv"))
  print(per_gene)
}

# ------------------------------------------------------------
# 5b. 脑区 vs 全血（同一尺度）PP4 对照表
# ------------------------------------------------------------
if (exists("bdt") && nrow(bdt) && nrow(bc_dt)) {
  cmp <- merge(
    bc_dt[, .(gene, tissue, outcome, PP4_brain = PP4, n_snps_brain = n_snps)],
    bdt[, .(gene, outcome, PP4_blood = PP4, n_snps_blood = n_snps)],
    by = c("gene", "outcome"))
  cmp[, PP4_ratio_brain_over_blood := PP4_brain / PP4_blood]
  cmp[, brain_supports := ifelse(PP4_brain > cs_cfg$coloc$pp_h4_suggestive, "yes",
                           ifelse(PP4_brain > cs_cfg$coloc$pp_h4_strong * 0.25, "partial",
                                  "no"))]
  setorder(cmp, -PP4_brain)
  fwrite(cmp, file.path(out_dir, "brain_vs_blood_coloc_comparison.csv"))
  log_msg("脑区 vs 全血 PP4 对照: ", nrow(cmp), " 个 gene×outcome 组合")
  print(cmp[gene %in% c("RP11-252K23.2", "TRIOBP", "TOMM22", "GCAT", "CFDP1", "MICALL1")])
}

log_msg("=== 06c_gtex_brain_validation 完成 ===")
update_state("06c_gtex_brain_validation", "DONE",
             paste0(nrow(repl), " 复制组合 / ", nrow(bc_dt), " 共定位组合"))
