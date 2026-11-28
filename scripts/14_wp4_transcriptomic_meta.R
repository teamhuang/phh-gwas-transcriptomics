#!/usr/bin/env Rscript
# ============================================================
# 14_wp4_transcriptomic_meta.R — WP4a: 转录组分层 meta（效应量为主）
#
# 设计（审稿人质疑：单一 Fisher 合并 P ≠ 跨组织 meta；方向+效应量才是证据）：
#   1) 每数据集已有 limma topTable（logFC/t/P）→ SE = logFC/t（t≠0）；
#   2) 分组织层合并（tissue_layer）：
#        choroid_plexus = GSE110226
#        vascular_wall  = GSE13353 + GSE54083 + GSE122897（动脉瘤壁/血管组织）
#        peripheral_blood = GSE36791
#      层内 fixed（逆方差加权）+ random（DerSimonian-Laird）；层间再合并（全层）
#   3) 每层报告：k 数据集数、logFC_meta、SE_meta、z、p_fixed、p_random、
#      I²、Q、Q_p（层内）；全层同理
#   4) leave-one-dataset-out：核心基因在剔除任一数据集后 logFC_meta 方向是否翻转
#   5) 核心基因集：Tier A/B/C + 辅助候选 + 方向一致基因（direction_consistency.csv）
#   6) 输出：
#      transcriptomics_meta.csv   基因 × 层 meta 全表
#      DEG_consensus.csv          核心基因汇总（方向一致 + meta 显著 + LOO 稳健）
#      transcriptomics_loo.csv    LOO 稳健性
# 说明：使用 02 的 Combat 校正后 topTable（各数据集独立 limma，无跨库批次混杂）。
# ============================================================

suppressPackageStartupMessages({ library(data.table) })

ROOT <- "H:/脑积水11-13"
tx_dir <- file.path(ROOT, "results", "02_transcriptomics")
out_dir <- file.path(ROOT, "results", "13_transcriptomic_meta")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) message(sprintf("[WP4-meta] %s", paste0(...)))

DATASETS <- data.table(
  dataset = c("GSE110226", "GSE13353", "GSE54083", "GSE122897", "GSE36791"),
  tissue_layer = c("choroid_plexus", "vascular_wall", "vascular_wall",
                   "vascular_wall", "peripheral_blood"),
  tissue_label = c("choroid plexus (AD/FTD/HD vs normal)",
                   "aneurysm wall (ruptured vs unruptured)",
                   "aneurysm wall (ruptured vs unruptured/STA)",
                   "aneurysm wall RNA-seq (ruptured vs control artery)",
                   "peripheral blood (ruptured IA vs controls)"))

# ---- 读入各数据集 topTable ----
stats <- list()
for (i in seq_len(nrow(DATASETS))) {
  d <- fread(file.path(tx_dir, paste0(DATASETS$dataset[i], "_full_topTable.csv")))
  d <- d[, .(gene, logFC, t, P.Value)]
  d[, se := ifelse(abs(t) > 1e-12, logFC / t, NA_real_)]
  d <- d[!is.na(se) & is.finite(se) & se > 0]
  d[, dataset := DATASETS$dataset[i]]
  d[, tissue_layer := DATASETS$tissue_layer[i]]
  stats[[i]] <- d
  log_msg(DATASETS$dataset[i], ": ", nrow(d), " 基因有效（SE>0）")
}
all_st <- rbindlist(stats)
common_genes <- Reduce(intersect, lapply(stats, function(d) d$gene))
log_msg("五数据集共同基因: ", length(common_genes))
all_st <- all_st[gene %in% common_genes]

# ---- meta 函数（fixed + DL random + I² + Q）----
meta_layer <- function(d) {
  # d: gene, logFC, se, dataset
  out <- d[, {
    w <- 1 / se^2
    logFC_f <- sum(w * logFC) / sum(w)
    se_f <- sqrt(1 / sum(w))
    z_f <- logFC_f / se_f
    p_f <- 2 * pnorm(-abs(z_f))
    q <- sum(w * (logFC - logFC_f)^2)
    df <- .N - 1
    q_p <- if (df > 0) pchisq(q, df, lower.tail = FALSE) else NA_real_
    i2 <- if (df > 0 && q > 0) max(0, (q - df) / q) else 0
    tau2 <- if (df > 0 && q > df) (q - df) / sum(w - w^2 / sum(w)) else 0
    w_r <- 1 / (se^2 + tau2)
    logFC_r <- sum(w_r * logFC) / sum(w_r)
    se_r <- sqrt(1 / sum(w_r))
    z_r <- logFC_r / se_r
    p_r <- 2 * pnorm(-abs(z_r))
    n_dir_same <- sum(sign(logFC) == sign(logFC_f))
    .(k = .N, logFC_fixed = logFC_f, se_fixed = se_f, p_fixed = p_f,
      Q = q, Q_df = df, Q_p = q_p, I2 = i2,
      logFC_random = logFC_r, se_random = se_r, p_random = p_r,
      n_direction_same = n_dir_same)
  }, by = gene]
  out
}

# ---- 分层 meta ----
res_list <- list(); k <- 0L
for (ly in unique(DATASETS$tissue_layer)) {
  sub <- all_st[tissue_layer == ly]
  m <- meta_layer(sub)
  m[, tissue_layer := ly]
  k <- k + 1L; res_list[[k]] <- m
}
# 全层（5 数据集）
m_all <- meta_layer(all_st)
m_all[, tissue_layer := "all"]
k <- k + 1L; res_list[[k]] <- m_all
meta_dt <- rbindlist(res_list, use.names = TRUE, fill = TRUE)
meta_dt[, `:=`(
  ci_lo_fixed = logFC_fixed - 1.96 * se_fixed,
  ci_hi_fixed = logFC_fixed + 1.96 * se_fixed,
  ci_lo_random = logFC_random - 1.96 * se_random,
  ci_hi_random = logFC_random + 1.96 * se_random)]
fwrite(meta_dt, file.path(out_dir, "transcriptomics_meta.csv"))
log_msg("meta 表: ", nrow(meta_dt), " 行（基因 × 层）")

# ---- 核心基因集 ----
core <- c("GCAT", "CFDP1", "MICALL1", "TOMM22", "TRIOBP", "RP11-252K23.2",
          "CTSS", "CD1C", "SERPINA3", "AQP1", "CLDN5")
dc_file <- file.path(tx_dir, "direction_consistency.csv")
if (file.exists(dc_file)) {
  dc <- fread(dc_file)
  dn_col <- intersect(c("gene", "symbol"), names(dc))[1]
  extra <- setdiff(dc[[dn_col]], core)
  log_msg("方向一致基因并入核心集: +", length(extra))
  core <- union(core, extra)
}
core_in <- intersect(core, common_genes)
log_msg("核心基因在共同基因内: ", length(core_in), "/", length(core))

# ---- leave-one-dataset-out ----
loo_rows <- list(); kk <- 0L
for (g in core_in) {
  for (i in seq_len(nrow(DATASETS))) {
    sub <- all_st[gene == g & dataset != DATASETS$dataset[i]]
    if (uniqueN(sub$dataset) < 2) next
    m <- meta_layer(sub[, .(gene, logFC, se, dataset)])
    if (!nrow(m)) next
    kk <- kk + 1L
    loo_rows[[kk]] <- data.table(
      gene = g, excluded = DATASETS$dataset[i],
      n_datasets = m$k,
      logFC_meta = m$logFC_fixed[1],
      direction_stable = sign(m$logFC_fixed[1]) == sign(
        meta_dt[gene == g & tissue_layer == "all"]$logFC_fixed[1]))
  }
}
loo_dt <- rbindlist(loo_rows, fill = TRUE)
fwrite(loo_dt, file.path(out_dir, "transcriptomics_loo.csv"))
log_msg("LOO 表: ", nrow(loo_dt), " 行; 方向翻转 ",
        sum(loo_dt$direction_stable == FALSE, na.rm = TRUE), "/", nrow(loo_dt))

# ---- DEG_consensus ----
cons <- meta_dt[gene %in% core_in & tissue_layer == "all"][order(-abs(logFC_fixed))]
lay <- meta_dt[gene %in% core_in & tissue_layer != "all",
               .(n_layers = .N, n_layers_same = sum(n_direction_same == k)), by = gene]
cons <- merge(cons, lay, by = "gene", all.x = TRUE)
cons[, loo_robust := gene %in% loo_dt[direction_stable == TRUE]$gene]
cons[order(-abs(cons$logFC_fixed))]
fwrite(cons, file.path(out_dir, "DEG_consensus.csv"))
log_msg("DEG_consensus: ", nrow(cons), " 核心基因")
print(cons[, .(gene, logFC_fixed = round(logFC_fixed, 3),
               p_fixed = signif(p_fixed, 2), I2 = round(I2, 2),
               n_layers_same, n_layers, loo_robust)])
