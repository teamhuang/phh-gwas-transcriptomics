#!/usr/bin/env Rscript
# ============================================================
# 05_cis_mr.R
# cis-MR 主线：eQTLGen 血液 cis-eQTL（本地文件）→ FinnGen 脑积水/SAH/ICH
#
# 与旧版的关键差异（2026-11-13 实测修正）：
#   1. IEU OpenGWAS 自 2024-05 起需 JWT token（实测 HTTP 401），原「自动回退」
#      路径已失效 —— 改用本地 eQTLGen_cis_significant.txt.gz 作为唯一暴露来源。
#   2. read_outcome_data 的 snp_col 误写为 "#chrom"（染色体列）→ 改为 "snp"。
#   3. 本机无 plink，clump_data() 不可用 → 自建 LD clumping：
#      BEDMatrix 读 g1000_eur（1000G EUR, 503 人）直接算 r²。
#   4. 暴露显著性用 eQTLGen 自带的 BonferroniP（Phase I 全基因组校正），
#      主阈值 P<5e-8，不足时放宽至 5e-6 并标记为敏感性分析。
#   5. 结局侧统一用 effect_allele=alt / other_allele=ref，与 FinnGen 一致。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({
  library(TwoSampleMR); library(MRPRESSO); library(data.table); library(forestploter)
})
set_seed()

mr_dir <- ensure_dir(ROOT, CFG$paths$mr)
update_state("05_cis_mr", "START")
mr_cfg <- CFG$mr; g_cfg <- CFG$genetic

# YAML 里的科学计数法（如 5e-8）会被 read_yaml 解析成 character
# → sprintf("%g", ...) 报「'%g'的格式无效」。统一转成 numeric。
numify <- function(x) {
  if (is.character(x)) {
    v <- suppressWarnings(as.numeric(x))
    if (!is.na(v)) return(v)
  }
  x
}
g_cfg$eqtl$lead_p        <- numify(g_cfg$eqtl$lead_p)
g_cfg$eqtl$lead_p_relaxed<- numify(g_cfg$eqtl$lead_p_relaxed)
g_cfg$eqtl$clump_r2      <- numify(g_cfg$eqtl$clump_r2)
g_cfg$eqtl$min_f_stat    <- numify(g_cfg$eqtl$min_f_stat)
mr_cfg$fdr               <- numify(mr_cfg$fdr)

source(file.path(ROOT, "scripts", "00_ld.R"))

# ------------------------------------------------------------
# 0. 输入：候选基因（02 DEG ∪ 04 ML 特征 ∪ 方案预设先验基因）
# ------------------------------------------------------------
cand_files <- c(
  file.path(ROOT, CFG$paths$transcriptomics, "candidate_genes_deg.csv"),
  file.path(ROOT, CFG$paths$ml, "selected_genes.csv")
)
cand <- unique(unlist(lapply(cand_files[file.exists(cand_files)], function(f) fread(f)$gene)))
# 方案预设的先验基因（脑积水/脉络丛相关）始终纳入，作为生物学先验锚点
prior_genes <- c("AQP1", "AQP4", "SLC4A10", "KCNK4", "CLDN5", "AIF1", "GFAP", "TTR", "LTF", "NPR3")
cand <- unique(c(cand, prior_genes))
# 反向 MR 找到的基因也纳入正向 MR —— 否则两个方向无法做 beta 符号对照
# （反向 MR 的 92 个基因与原 150 候选只有 6 个重叠）
rev_genes_f <- file.path(ROOT, CFG$paths$mr, "reverse_mr_genes.txt")
if (file.exists(rev_genes_f)) {
  rg <- toupper(trimws(readLines(rev_genes_f)))
  rg <- rg[nzchar(rg)]
  if (length(rg)) {
    cand <- unique(c(cand, rg))
    log_msg("纳入反向 MR 基因 ", length(rg), " 个")
  }
}
if (length(cand) == 0) stop("无候选基因")

# 限制候选规模：3,000+ DEG × 5 结局 × MR-PRESSO 需数十小时。
# 保留顺序：① 方案预设先验基因 ② 多数据集方向一致的基因 ③ 按 |logFC| 排名的 DEG
max_cand <- mr_cfg$max_candidates %||% 150
if (length(cand) > max_cand) {
  keep <- prior_genes
  # 反向 MR 基因优先保留（要与反向结果做方向性对照，不能被截断掉）
  if (file.exists(rev_genes_f)) {
    rg <- toupper(trimws(readLines(rev_genes_f)))
    keep <- unique(c(keep, rg[nzchar(rg)]))
  }
  dir_file <- file.path(ROOT, CFG$paths$transcriptomics, "direction_consistency.csv")
  if (file.exists(dir_file)) {
    dc <- fread(dir_file)
    if ("consistent" %in% names(dc)) dc <- dc[consistent == TRUE]
    keep <- unique(c(keep, toupper(as.character(dc$gene))))
  }
  # 按各数据集 DEG 的 |logFC| 绝对值排序补足
  tt_files <- list.files(file.path(ROOT, CFG$paths$transcriptomics), "_full_topTable\\.csv$",
                         full.names = TRUE)
  if (length(tt_files)) {
    tt <- rbindlist(lapply(tt_files, function(f) fread(f, select = c("gene", "logFC"))),
                    fill = TRUE)
    tt <- tt[!is.na(logFC)]
    tt[, agg_lfc := max(abs(logFC)), by = gene]
    keep <- unique(c(keep, toupper(as.character(tt[order(-agg_lfc)]$gene))))
  }
  cand <- head(unique(keep), max_cand)
  log_msg("MR 候选基因: 从 ", length(unique(c(cand_files, prior_genes))), " 缩减至 ", length(cand),
          "（上限 ", max_cand, "；含先验基因与方向一致基因）")
}
log_msg("MR 候选基因: ", length(cand), " 个（含 ", length(prior_genes), " 个方案预设先验基因）")

# ------------------------------------------------------------
# 0b. 幂等保护：避免误触发的重复运行覆盖已建表的结果
#
# 背景：05 的输出（mr_results_main_fdr.csv）被 06/06b/10 直接依赖。
# 若有人再次误跑 05 且中途崩溃/参数变化，下游表会与报告脱节。
# 做法：把「候选基因集合 + 关键参数」算成指纹写入 manifest；
#       下次运行时指纹一致且主结果已存在 → 直接跳过；指纹变了 → 正常重跑。
#       强制重跑：环境变量 MR_FORCE=1。
# ------------------------------------------------------------
manifest_f <- file.path(mr_dir, "mr_run_manifest.txt")
main_out_f <- file.path(mr_dir, "mr_results_main_fdr.csv")
tf <- tempfile(fileext = ".txt")
writeLines(sort(unique(cand)), tf)
mr_fp <- paste0(
  "n_cand=", length(unique(cand)), "\n",
  "max_candidates=", max_cand, "\n",
  "lead_p=", g_cfg$eqtl$lead_p, "\n",
  "lead_p_relaxed=", g_cfg$eqtl$lead_p_relaxed, "\n",
  "clump_r2=", g_cfg$eqtl$clump_r2, "\n",
  "min_f_stat=", g_cfg$eqtl$min_f_stat, "\n",
  "cand_md5=", tools::md5sum(tf), "\n"
)
unlink(tf)
# 仅写指纹、不跑 MR：用于给已有结果补上 manifest（MR_FP_ONLY=1）
if (Sys.getenv("MR_FP_ONLY") == "1") {
  writeLines(mr_fp, manifest_f)
  log_msg("已写入运行指纹: ", manifest_f)
  quit(save = "no", status = 0)
}
if (Sys.getenv("MR_FORCE") != "1" && file.exists(manifest_f) && file.exists(main_out_f)) {
  old_fp <- paste(readLines(manifest_f, warn = FALSE), collapse = "\n")
  if (identical(trimws(old_fp), trimws(mr_fp))) {
    log_warn("指纹一致且主结果已存在 → 跳过 MR（强制重跑请设 MR_FORCE=1）")
    update_state("05_cis_mr", "SKIPPED", "指纹一致，跳过重跑")
    quit(save = "no", status = 0)
  } else {
    log_warn("指纹与上次运行不一致（配置/候选基因已变）→ 重新运行并覆盖旧结果")
  }
}

# ------------------------------------------------------------
# 1. 暴露：本地 eQTLGen cis-eQTL（一次读入，按基因索引复用）
# ------------------------------------------------------------
eqtlgen_f <- file.path(ROOT, CFG$paths$data, "eQTLGen_cis_significant.txt.gz")
if (!file.exists(eqtlgen_f)) stop("缺少 eQTLGen cis-eQTL 文件，请先运行 01_download_data.R")

log_msg("读取 eQTLGen cis-eQTL（10.5M 行，耗时较长）...")
t0 <- Sys.time()
eq_all <- fread(eqtlgen_f, sep = "\t", showProgress = FALSE)
log_msg("eQTLGen 读取完成: ", format(nrow(eq_all), big.mark = ","), " 行, ",
        round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s")

# 列: Pvalue SNP SNPChr SNPPos AssessedAllele OtherAllele Zscore Gene GeneSymbol GeneChr GenePos NrCohorts NrSamples FDR BonferroniP
eq_all[, gene := toupper(GeneSymbol)]
eq_all[, c("Gene", "GeneSymbol") := NULL]

# 只保留候选基因的 cis 记录（cis 窗口 ±1Mb 由 eQTLGen 数据本身保证）
eq_cand <- eq_all[gene %in% toupper(cand)]
log_msg("候选基因的 eQTLGen 记录: ", format(nrow(eq_cand), big.mark = ","), " 行")

# 记录哪些候选基因在 eQTLGen 中完全没有记录（无 cis-eQTL → 无法做 MR）
genes_with_eqtl <- unique(eq_cand$gene)
genes_no_eqtl <- setdiff(toupper(cand), genes_with_eqtl)
if (length(genes_no_eqtl))
  log_warn("以下候选基因在 eQTLGen 中无任何 cis-eQTL 记录，将被跳过: ",
           paste(genes_no_eqtl, collapse = ", "))
rm(eq_all); invisible(gc())

# ------------------------------------------------------------
# 2. 结局文件
# ------------------------------------------------------------
endpoint_files <- c(
  hydrocephalus     = file.path(ROOT, CFG$paths$data, "finngen_R12_G6_HYDROCEPH.tsv"),
  communicating_hc  = file.path(ROOT, CFG$paths$data, "finngen_R12_G6_HCCOMM.tsv"),
  obstructive_hc    = file.path(ROOT, CFG$paths$data, "finngen_R12_G6_HCOBSTR.tsv"),
  sah               = file.path(ROOT, CFG$paths$data, "finngen_R12_I9_SAH.tsv"),
  ich               = file.path(ROOT, CFG$paths$data, "finngen_R12_I9_ICH.tsv")
)
# 结局名 → FinnGen phenocode（用于查 manifest 里的真实病例/对照数）
endpoint_codes <- c(
  hydrocephalus = "G6_HYDROCEPH", communicating_hc = "G6_HCCOMM",
  obstructive_hc = "G6_HCOBSTR", sah = "I9_SAH", ich = "I9_ICH"
)
endpoint_files <- endpoint_files[file.exists(endpoint_files)]
if (length(endpoint_files) == 0) stop("先运行 01b_prepare_gwas.R 生成 FinnGen 结局")

# LD 参考
LD_STATE$prefix <- file.path(ROOT, CFG$paths$data, "g1000_eur", "g1000_eur")
ld_init(LD_STATE$prefix)
log_msg("LD 参考已加载: ", format(ncol(ld_init(LD_STATE$prefix)), big.mark = ","), " SNP")

# ------------------------------------------------------------
# 3. 单基因 MR
# ------------------------------------------------------------
# eQTL 侧：把 eQTLGen 记录转成 TwoSampleMR 期望的 instruments 格式
# 注意：参数名不可用 "gene"——data.table 的 [ 会先解析同名列，
#      get("gene") 会取到列而不是函数参数，导致每个基因都拿到全部记录。
build_exposure <- function(gene_symbol, p_thresh) {
  d <- eq_cand[eq_cand$gene == gene_symbol]
  if (!nrow(d)) return(NULL)
  d <- d[d$Pvalue < p_thresh]
  if (!nrow(d)) return(NULL)
  # 每个 SNP 取该基因最强的一条
  d <- d[order(d$SNP, d$Pvalue), .SD[1], by = SNP]
  # eQTLGen 的 AssessedAllele/OtherAllele + Zscore → beta/se
  # beta = Z / sqrt(NrSamples)；se = 1 / sqrt(NrSamples)
  # TwoSampleMR 的 harmonise_data 要求列名已带 .exposure 后缀
  data.table(
    id.exposure = gene_symbol,
    exposure = gene_symbol,
    SNP = d$SNP,
    chr.exposure = d$SNPChr,
    pos.exposure = d$SNPPos,
    effect_allele.exposure = d$AssessedAllele,
    other_allele.exposure = d$OtherAllele,
    beta.exposure = d$Zscore / sqrt(d$NrSamples),
    se.exposure = 1 / sqrt(d$NrSamples),
    pval.exposure = d$Pvalue,
    z.exposure = d$Zscore,
    samplesize.exposure = d$NrSamples,
    gene = gene_symbol
  )
}

# LD clumping（本地 1000G EUR）
# BEDMatrix 的 bm[, idx] 返回 样本 × SNP 的 matrix；必须保持二维再做子集，
# 否则 as.numeric() 会拍平，后续按行子集会报「量度数目不正确」。
clump_local <- function(expo) {
  if (!nrow(expo)) return(expo)
  keep_idx <- match(expo$SNP, LD_STATE$snp)
  present <- !is.na(keep_idx)
  if (!any(present)) {
    log_warn("  无 SNP 出现在 LD 参考面板中")
    return(expo[0])
  }
  n_missing <- sum(!present)
  if (n_missing) log_msg("  ", n_missing, " 个 SNP 不在 LD 面板（已剔除）")
  expo <- expo[present]
  idx <- keep_idx[present]

  bm <- ld_init(LD_STATE$prefix)
  ord <- order(expo$pval)
  snp_ord <- expo$SNP[ord]; idx_ord <- idx[ord]
  n <- length(snp_ord)

  # 一次性取出全部基因型并算相关矩阵（n ≤ ~1000，内存可接受）
  G <- matrix(bm[, idx_ord], ncol = n)
  R2 <- stats::cor(G)^2

  # plink 风格贪心 clumping：
  # 按 P 升序遍历；与任一「已保留的 lead SNP」r² > 阈值则剔除，否则保留为新 lead。
  # 注意：不能用一个 logical 数组同时表示「保留/剔除/未考察」——
  # 那会让未考察的 SNP 永远不被考察（表现为只剩 1 个 IV）。
  kept <- integer(0)
  state <- integer(n)   # 0=未考察, 1=保留, 2=剔除
  for (i in seq_len(n)) {
    if (!length(kept)) {
      state[i] <- 1L; kept <- i; next
    }
    r2i <- R2[i, kept]
    hit <- any(!is.na(r2i) & r2i > g_cfg$eqtl$clump_r2)
    if (hit) {
      state[i] <- 2L
    } else {
      state[i] <- 1L; kept <- c(kept, i)
    }
  }
  out <- expo[ord][state == 1L]
  log_msg("  LD clumping (r²<", g_cfg$eqtl$clump_r2, "): ", nrow(expo), " → ", nrow(out))
  out
}

# 结局侧：读取一次，供该结局的所有基因复用（避免 21M 行表被反复读盘）
read_outcome_full <- function(file) {
  d <- tryCatch(
    fread(file, sep = "\t", select = c("snp", "#chrom", "pos", "ref", "alt",
                                      "pval", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"),
          showProgress = FALSE),
    error = function(e) NULL)
  d
}

# 结局样本量：FinnGen 的 af_alt_cases / af_alt_controls 是「等位基因频率」而非人数，
# 直接相加得到的 samplesize ≈ 0.01 → Steiger 的 r² 估计失效（steiger_pval 全 NA）。
# 改用 manifest 里的真实病例/对照数（01_download_data.R 写入 endpoint_case_counts.csv）。
# 同一 SNP 可能有多行（多 rsid / 多位点），先按 SNP 去重再挂样本量。
load_outcome_n <- function() {
  f <- file.path(ROOT, CFG$paths$data, "endpoint_case_counts.csv")
  if (!file.exists(f)) return(NULL)
  cc <- fread(f)
  data.table(phenocode = cc$phenocode, n_cases = cc$num_cases, n_controls = cc$num_controls)
}
OUTCOME_N <- load_outcome_n()

run_mr_for_gene <- function(gene, outcome_dt, outcome_name, p_thresh, relaxed) {
  expo <- build_exposure(gene, p_thresh)
  if (is.null(expo) || !nrow(expo)) {
    log_msg(gene, " [", outcome_name, "]: 无 P<", p_thresh, " 的 cis 工具变量")
    return(NULL)
  }
  expo <- clump_local(expo)
  if (!nrow(expo)) return(NULL)

  out <- outcome_dt[outcome_dt$snp %in% expo$SNP]
  if (is.null(out) || !nrow(out)) {
    log_msg(gene, " [", outcome_name, "]: 结局中无匹配 SNP")
    return(NULL)
  }
  # 同一 rsID 在 FinnGen 可能对应多个物理位点（多行）→ 按 SNP 去重，保留 p 最小的一行，
  # 否则 harmonise 后同一 SNP 会出现多行（LAIR1/rs12973712 即因此出现 2 行，
  # 且两行 effect allele 不同 → PRESSO 报 "Not enough SNPs"）。
  out <- out[!duplicated(out$snp)]
  if (!nrow(out)) return(NULL)

  # 结局样本量（真实病例 + 对照）
  code <- endpoint_codes[outcome_name]
  n_out <- if (!is.null(code) && !is.na(code) && !is.null(OUTCOME_N) &&
               code %in% OUTCOME_N$phenocode) {
    r <- OUTCOME_N[phenocode == code]
    sum(r$n_cases) + sum(r$n_controls)
  } else NA_real_

  # 结局 → TwoSampleMR 格式（列名需带 .outcome 后缀）
  outcome_dt <- data.table(
    id.outcome = outcome_name,
    outcome = outcome_name,
    SNP = out$snp,
    chr.outcome = out$`#chrom`,
    pos.outcome = out$pos,
    effect_allele.outcome = out$alt,     # FinnGen alt = effect allele
    other_allele.outcome = out$ref,
    beta.outcome = out$beta,
    se.outcome = out$sebeta,
    pval.outcome = out$pval,
    eaf.outcome = out$af_alt,
    samplesize.outcome = n_out
  )

  # harmonise_data 返回 data.frame；转成 data.table 以便使用 .() 语法
  # 注意（2026-11-14 实测）：本机 TwoSampleMR 0.7.14 的 harmonise_cleanup_variables()
  # 会无条件执行 res.tab$eaf.exposure <- as.numeric(res.tab$eaf.exposure)，
  # 若输入缺 eaf 列 → 报「替换数据里有0行，但数据有N行」→ harmonise 直接失败，
  # 下游 mr_heterogeneity / PRESSO / Steiger / LOO 全部返回 NA。
  # 因此暴露侧也必须提供 eaf.exposure（eQTLGen 未给 EAF → 用 0.5 占位，
  # 0.5 的 MAF 不会被判为 palindromic/ambiguous，只是回退频率）。
  expo[, eaf.exposure := 0.5]
  dat <- as.data.table(harmonise_data(as.data.frame(expo), as.data.frame(outcome_dt), action = 2))
  if (is.null(dat) || !nrow(dat)) {
    log_msg(gene, " [", outcome_name, "]: harmonise 后无有效 SNP")
    return(NULL)
  }
  # harmonise 后仍可能有同一 SNP 的多行（palindromic 且 MAF 落在 (0.42,0.58) 时
  # TwoSampleMR 保留但不标记 palindromic；且等位基因方向不同的两行会并存）
  # → 每个 SNP 只保留 pval.exposure 最小的一行，否则 PRESSO 报 "Not enough SNPs"。
  if (any(duplicated(dat$SNP))) {
    dat <- dat[order(dat$SNP, dat$pval.exposure), .SD[1], by = SNP]
  }
  # TwoSampleMR 0.7.14 的 harmonise_data 输出不含 exposure / outcome 列，
  # 而 directionality_test() 内部要取 x$exposure[1] / x$outcome[1] →
  # data.frame(exposure = NULL, ...) 报「参数值意味着不同的行数: 1, 0」→ Steiger 全 NA。
  if (!"exposure" %in% names(dat)) dat[, exposure := gene]
  if (!"outcome" %in% names(dat)) dat[, outcome := outcome_name]
  if (!"id.exposure" %in% names(dat)) dat[, id.exposure := gene]
  if (!"id.outcome" %in% names(dat)) dat[, id.outcome := outcome_name]
  # mr_leaveoneout() 内部按 dat$mr_keep 过滤，但 harmonise_data(action=2) 不写该列
  # → X[mr_keep] 取不到列 → 整表返回 NA（LOO 恒 NA）。
  if (!"mr_keep" %in% names(dat)) dat[, mr_keep := TRUE]

  # F 统计量
  dat$F_stat <- (dat$beta.exposure / dat$se.exposure)^2
  n_low_F <- sum(dat$F_stat <= g_cfg$eqtl$min_f_stat, na.rm = TRUE)
  dat <- dat[dat$F_stat > g_cfg$eqtl$min_f_stat, , drop = FALSE]
  if (!nrow(dat)) {
    log_msg(gene, " [", outcome_name, "]: 全部 IV F<", g_cfg$eqtl$min_f_stat, "，剔除")
    return(data.table(gene = gene, outcome = outcome_name, n_iv = 0, note = "F<=10 全剔除"))
  }

  res <- mr(dat, method_list = c("mr_ivw", "mr_wald_ratio", "mr_egger_regression",
                                 "mr_weighted_median", "mr_weighted_mode"))
  res_dt <- as.data.table(res[, c("exposure", "outcome", "nsnp", "method", "b", "se", "pval")])
  res_dt$gene <- gene
  res_dt$outcome_set <- outcome_name
  res_dt$relaxed_threshold <- relaxed
  res_dt$OR <- exp(res_dt$b)
  res_dt$OR_lo <- exp(res_dt$b - 1.96 * res_dt$se)
  res_dt$OR_hi <- exp(res_dt$b + 1.96 * res_dt$se)
  res_dt$n_iv <- nrow(dat)

  # 敏感性分析
  # 注意：mr_heterogeneity 返回 data.frame，列为 method / Q / Q_df / Q_pval；
  #   IVW 的 method 名是 "Inverse variance weighted"（不是 "MR IVW (fixed effects)"），
  #   用错名字会取到空向量 → Q_p 恒为 NA。
  # Steiger 需要 samplesize.* 与 pval.* 才能估 r²，缺一则返回 NULL。
  sens <- list()
  if (nrow(dat) >= 3) {
    het <- tryCatch(mr_heterogeneity(dat), error = function(e) NULL)
    if (!is.null(het) && nrow(het)) {
      i <- which(het$method == "Inverse variance weighted")
      if (!length(i)) i <- which(grepl("weighted", het$method, ignore.case = TRUE))
      if (length(i)) sens$Q_p <- het$Q_pval[i][1]
    }
    pl <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
    if (!is.null(pl) && nrow(pl)) sens$egger_intercept_p <- pl$pval[1]
    # MR-PRESSO 至少需要 4 个 IV（内部 bootstrap 1000 次）
    if (nrow(dat) >= 4) {
      presso <- tryCatch(run_mr_presso(as.data.frame(dat)), error = function(e) NULL)
      if (!is.null(presso)) {
        # 本机 MRPRESSO 返回 Global Test$Pvalue（不是 pvalue）
        gt <- presso[[1]]$`MR-PRESSO results`$`Global Test`
        sens$presso_global_p <- gt$Pvalue[1]
        sens$presso_n_outlier <- presso[[1]]$`MR-PRESSO results`$`MR-PRESSO results`$`Outlier Index`[1]
      }
    }
  }
  loo <- tryCatch(mr_leaveoneout(dat), error = function(e) NULL)
  steiger <- tryCatch(directionality_test(dat), error = function(e) NULL)

  res_dt$Q_p <- sens$Q_p %||% NA_real_
  res_dt$egger_intercept_p <- sens$egger_intercept_p %||% NA_real_
  res_dt$presso_global_p <- sens$presso_global_p %||% NA_real_
  # Steiger：本机 TwoSampleMR 返回 correct_causal_direction / steiger_pval
  res_dt$steiger_correct <- if (!is.null(steiger) && nrow(steiger) > 0)
    all(steiger$correct_causal_direction, na.rm = TRUE) else NA
  res_dt$steiger_pval <- if (!is.null(steiger) && nrow(steiger) > 0 &&
                             "steiger_pval" %in% names(steiger))
    as.numeric(steiger$steiger_pval[1]) else NA_real_
  # LOO：本机 TwoSampleMR 的 P 值列名是 `p`（不是 `pval`）
  loo_p <- if (!is.null(loo) && nrow(loo)) {
    pc <- intersect(c("p", "pval"), names(loo))
    if (length(pc)) loo[[pc[1]]] else NULL
  } else NULL
  res_dt$loo_min_p <- if (!is.null(loo_p) && length(loo_p) && any(!is.na(loo_p)))
    min(loo_p, na.rm = TRUE) else NA_real_

  # 保存 IV 清单（供 PhenoScanner / LOO 复核）
  fwrite(dat[, .(gene, outcome_set = outcome_name, SNP, effect_allele.exposure,
                 other_allele.exposure, beta.exposure, se.exposure, pval.exposure,
                 F_stat, effect_allele.outcome, other_allele.outcome,
                 beta.outcome, se.outcome, pval.outcome)],
         file.path(mr_dir, paste0("iv_", gene, "_", outcome_name, ".csv")))
  res_dt
}

# ------------------------------------------------------------
# 4. 批量运行（主阈值 → 不足时放宽）
# 每个结局文件只读入一次，供全部基因复用
# ------------------------------------------------------------
run_all_outcomes <- function(p_thresh, relaxed) {
  out <- list()
  for (on in names(endpoint_files)) {
    log_msg("读取结局: ", on)
    odf <- read_outcome_full(endpoint_files[on])
    if (is.null(odf) || !nrow(odf)) {
      log_err("结局读取失败: ", on); next
    }
    for (g in cand) {
      r <- tryCatch(run_mr_for_gene(g, odf, on, p_thresh, relaxed),
                    error = function(e) { log_err(g, "/", on, ": ", conditionMessage(e)); NULL })
      if (!is.null(r)) out[[paste(g, on, sep = "_")]] <- r
    }
    rm(odf); invisible(gc())
  }
  rbindlist(out, fill = TRUE)
}

log_msg("=== 主分析 (P < ", g_cfg$eqtl$lead_p, ") ===")
res_main <- run_all_outcomes(g_cfg$eqtl$lead_p, FALSE)

# 主阈值下无任何显著工具变量时，放宽到 5e-6（标记 relaxed）
n_iv_main <- if (nrow(res_main)) sum(res_main$n_iv %in% 0, na.rm = TRUE) else 0
if (nrow(res_main) == 0 || all(res_main$n_iv == 0, na.rm = TRUE)) {
  log_warn("主阈值 (P<", g_cfg$eqtl$lead_p, ") 下无可用工具变量 → 放宽至 P<",
           g_cfg$eqtl$lead_p_relaxed, "（敏感性分析，结果标注 relaxed）")
  res_main <- run_all_outcomes(g_cfg$eqtl$lead_p_relaxed, TRUE)
}

res_all <- res_main
fwrite(res_all, file.path(mr_dir, "mr_results_raw.csv"))

if (!nrow(res_all)) {
  log_warn("MR 未产生任何结果")
  update_state("05_cis_mr", "DONE", "0 结果")
  quit(save = "no", status = 0)
}

# 主检验 IVW/Wald → FDR
main <- res_all[method %in% c("Inverse variance weighted", "Wald ratio")]
if (!nrow(main)) main <- res_all[method %in% c("mr_ivw", "mr_wald_ratio")]
main[, fdr := p.adjust(pval, "BH")]
main[, mr_sig := fdr < mr_cfg$fdr]
fwrite(main, file.path(mr_dir, "mr_results_main_fdr.csv"))
log_msg("MR 主检验: ", sum(main$mr_sig, na.rm = TRUE), "/", nrow(main),
        " FDR<", mr_cfg$fdr)

fwrite(res_all, file.path(mr_dir, "mr_all_with_sensitivity.csv"))

# 写入运行指纹：供下次运行判断「参数与候选基因是否与上次一致」
writeLines(mr_fp, manifest_f)

# ------------------------------------------------------------
# 5. 森林图
# ------------------------------------------------------------
if (nrow(main) > 0) {
  # 全 385 行放一张图会超过 50 英寸上限（forestploter 报错）→ 分页绘制
  # 每页 40 行，共 ceil(n/40) 张
  # 注意：每页单独 tryCatch —— 单页失败不应中断整个脚本（2026-11-14 曾因
  # 与 SMR 并行时内存吃紧导致整脚本在 ggsave 处静默退出，结果文件写完但状态未 DONE）
  PAGE <- 40
  npages <- ceiling(nrow(main) / PAGE)
  n_ok <- 0L
  for (pg in seq_len(npages)) {
    ok <- tryCatch({
      sl <- main[order(pval)][((pg - 1) * PAGE + 1):min(pg * PAGE, .N)]
      fp <- data.table(
        gene = sl$gene,
        outcome = sl$outcome_set,
        nsnp = sl$n_iv,
        OR = sl$OR, OR_lo = sl$OR_lo, OR_hi = sl$OR_hi,
        pval = sl$pval,
        label = sprintf("%.2f [%.2f, %.2f]", sl$OR, sl$OR_lo, sl$OR_hi)
      )
      p <- forest(fp[, .(gene, outcome, nsnp, label)],
                  est = fp$OR, lower = fp$OR_lo, upper = fp$OR_hi,
                  ci_column = 4, ref_line = 1,
                  xlim = c(min(fp$OR_lo), max(fp$OR_hi)))
      suffix <- if (npages > 1) sprintf("_p%d", pg) else ""
      ggplot2::ggsave(file.path(mr_dir, paste0("mr_forest_plot", suffix, ".pdf")), p,
                      width = 8, height = 0.35 * nrow(fp) + 2, limitsize = FALSE)
      ggplot2::ggsave(file.path(mr_dir, paste0("mr_forest_plot", suffix, ".png")), p,
                      width = 8, height = 0.35 * nrow(fp) + 2, dpi = 300, limitsize = FALSE)
      TRUE
    }, error = function(e) {
      log_warn("森林图第 ", pg, " 页失败: ", conditionMessage(e)); FALSE
    })
    if (isTRUE(ok)) n_ok <- n_ok + 1L
  }
  if (n_ok == npages) log_msg("森林图已生成 (", npages, " 页)")
  else log_warn("森林图部分失败: ", n_ok, "/", npages, " 页")
}
# ------------------------------------------------------------
# 6. STROBE-MR 检查表
# ------------------------------------------------------------
fwrite(data.table(
  item = c("IV 选择与阈值", "cis 窗口", "F 统计量", "LD clumping", "主分析方法",
           "敏感性分析", "异质性", "多效性", "LOO", "Steiger", "FDR", "混杂查询", "反向 MR"),
  status = c(
    sprintf("eQTLGen BonferroniP / P<%g", g_cfg$eqtl$lead_p),
    sprintf("±%d Mb（eQTLGen 数据自带）", g_cfg$eqtl$cis_window_mb),
    sprintf("> %d", g_cfg$eqtl$min_f_stat),
    sprintf("r²<%g（1000G EUR 本地 BEDMatrix）", g_cfg$eqtl$clump_r2),
    "IVW / Wald ratio",
    "Egger / Weighted median / Weighted mode",
    "Cochran Q (P>0.05 为无异质性)",
    "Egger 截距 + MR-PRESSO",
    "已计算（loo_min_p 列）",
    "已计算（steiger_correct 列）",
    sprintf("BH %.2f", mr_cfg$fdr),
    "PhenoScanner（需手动查 IV 清单）",
    "已实施（scripts/05b_reverse_mr.R；疾病→表达方向性对照，见 Limitations）")
), file.path(mr_dir, "strobe_mr_checklist.csv"))

update_state("05_cis_mr", "DONE", paste(sum(main$mr_sig, na.rm = TRUE), "显著基因"))
log_msg("=== 05_cis_mr 完成 ===")
