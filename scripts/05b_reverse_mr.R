#!/usr/bin/env Rscript
# ============================================================
# 05b_reverse_mr.R
# 反向 MR（反向方向性分析）：疾病 → 基因表达
#
# 目的（对应 05 的 STROBE「反向 MR」项与 Limitations #1）：
#   正向 MR 回答「eQTL 升高是否导致脑积水？」；
#   反向 MR 回答「脑积水/SAH 的遗传风险是否改变该基因的表达？」
#   二者方向性一致才支持因果方向。
#
# 设计要点（2026-11-15 实测）：
#   1. 暴露 = FinnGen 疾病全基因组显著 SNP（G6_HYDROCEPH / I9_SAH）。
#      病例数达标（2897 / 4180），无需放宽阈值。
#   2. 结局 = eQTLGen 全量 cis-eQTL。
#      ⚠ 关键：本地 eQTLGen_cis_significant.txt.gz 是「仅显著位点」的预筛文件
#         （实测首 200 万行最大 P = 6.8e-49），用它做结局侧会构成
#         「按结局显著性筛选」的条件化偏倚。
#         因此改用 SMR --beqtl-summary <prefix> --query 1.0 从本地 BESD
#         提取全量汇总统计（127,337,391 行），再筛出疾病 IV 位点的记录。
#         实测提取结果中 71% 的行 P>0.05 → 无条件化偏倚。
#   3. 只有在疾病 IV 位点上存在 cis-eQTL 的基因才能做反向 MR
#      （实测：脑积水 97 个基因、SAH 32 个）。
#   4. 反向 MR 的工具变量是「该基因在疾病 IV 位点上的 cis-eQTL」。
#      一个基因可能有多个 IV 位点；需先按 F>10 过滤，再按 LD clumping 去相关。
#   5. 结局侧是「基因表达」→ 效应量是 beta（标准化），不能取 OR。
#      故用 TwoSampleMR 的 mr() 但只取 b/se，不做 exp()。
#   6. Steiger 方向性在反向 MR 中尤为关键：检验「疾病 → 表达」是否比
#      「表达 → 疾病」更可能。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({
  library(TwoSampleMR); library(MRPRESSO); library(data.table)
})
set_seed()

mr_dir <- ensure_dir(ROOT, CFG$paths$mr)
update_state("05b_reverse_mr", "START")
mr_cfg <- CFG$mr; g_cfg <- CFG$genetic

numify <- function(x) {
  if (is.character(x)) {
    v <- suppressWarnings(as.numeric(x))
    if (!is.na(v)) return(v)
  }
  x
}
g_cfg$eqtl$min_f_stat <- numify(g_cfg$eqtl$min_f_stat)
g_cfg$eqtl$clump_r2   <- numify(g_cfg$eqtl$clump_r2)
mr_cfg$fdr            <- numify(mr_cfg$fdr)

source(file.path(ROOT, "scripts", "00_ld.R"))

# ------------------------------------------------------------
# 0. 输入
# ------------------------------------------------------------
# 疾病 IV 清单（由 01b 生成或本脚本现算）：全基因组显著 SNP
disease_ep <- c(hydrocephalus = "G6_HYDROCEPH", sah = "I9_SAH")
disease_ep <- disease_ep[disease_ep %in% unlist(g_cfg$outcome$endpoints)]
if (!length(disease_ep)) stop("无可用疾病终点")

# 疾病 IV → 结局侧 eQTL 记录（从全量 BESD 提取，无显著性筛选）
iv_eqtl_f <- file.path(ROOT, CFG$paths$data, "rev_mr_iv_eqtl_effects_full.csv")
if (!file.exists(iv_eqtl_f)) {
  stop("缺少 rev_mr_iv_eqtl_effects_full.csv —— 请先运行 05b_prepare_reverse.R")
}
iv_eqtl <- fread(iv_eqtl_f)
iv_eqtl[, p := as.numeric(p)]
iv_eqtl[, b := as.numeric(b)]
iv_eqtl[, SE := as.numeric(SE)]
iv_eqtl <- iv_eqtl[!is.na(p) & !is.na(b) & !is.na(SE)]

# probe → symbol 映射：BESD 的 Gene 列是 ENSG probe ID，不是基因符号
probe_map_f <- file.path(ROOT, CFG$paths$data, "eQTLGen_probe_symbol_map.csv")
if (!file.exists(probe_map_f)) stop("缺少 eQTLGen_probe_symbol_map.csv")
mp <- fread(probe_map_f)
iv_eqtl <- merge(iv_eqtl, mp, by.x = "Probe", by.y = "probeID", all.x = TRUE)
iv_eqtl[, gene := toupper(gene_symbol)]
# ⚠ 必须删掉 gene_symbol 列：下游函数的形参也叫 gene_symbol，
#   data.table 的 [ 会优先解析同名列 → iv_eqtl[iv_eqtl$gene == gene_symbol]
#   恒为 TRUE → 每个基因都拿到全部记录 → 所有基因的估计值完全相同。
iv_eqtl[, gene_symbol := NULL]
iv_eqtl <- iv_eqtl[!is.na(gene) & gene != ""]
log_msg("IV 位点处的 eQTL 记录: ", format(nrow(iv_eqtl), big.mark = ","),
        " 行 / ", uniqueN(iv_eqtl$gene), " 个基因")

# LD 参考
LD_STATE$prefix <- file.path(ROOT, CFG$paths$data, "g1000_eur", "g1000_eur")
ld_init(LD_STATE$prefix)
log_msg("LD 参考已加载")

# 结局样本量（真实病例 + 对照），用于 Steiger 的 r² 估计
load_outcome_n <- function() {
  f <- file.path(ROOT, CFG$paths$data, "endpoint_case_counts.csv")
  if (!file.exists(f)) return(NULL)
  cc <- fread(f)
  data.table(phenocode = cc$phenocode, n_cases = cc$num_cases, n_controls = cc$num_controls)
}
OUTCOME_N <- load_outcome_n()

# ------------------------------------------------------------
# 1. 工具变量构建：某基因在疾病 IV 位点上的 cis-eQTL
# ------------------------------------------------------------
# 与 05 的 clump_local 同一套三态贪心 clumping（不能用单一 logical 表示
# 「保留/剔除/未考察」，否则未考察的 SNP 永远不会被考察）。
clump_local <- function(expo) {
  if (!nrow(expo)) return(expo)
  keep_idx <- match(expo$SNP, LD_STATE$snp)
  present <- !is.na(keep_idx)
  if (!any(present)) return(expo[0])
  expo <- expo[present]; idx <- keep_idx[present]

  bm <- ld_init(LD_STATE$prefix)
  ord <- order(expo$pval)
  snp_ord <- expo$SNP[ord]; idx_ord <- idx[ord]
  n <- length(snp_ord)
  G <- matrix(bm[, idx_ord], ncol = n)
  R2 <- stats::cor(G)^2

  kept <- integer(0)
  state <- integer(n)   # 0=未考察, 1=保留, 2=剔除
  for (i in seq_len(n)) {
    if (!length(kept)) { state[i] <- 1L; kept <- i; next }
    r2i <- R2[i, kept]
    if (any(!is.na(r2i) & r2i > g_cfg$eqtl$clump_r2)) {
      state[i] <- 2L
    } else {
      state[i] <- 1L; kept <- c(kept, i)
    }
  }
  expo[ord][state == 1L]
}

# 疾病侧暴露： FinnGen 全基因组显著 SNP（beta/se/p/af）
read_disease_exposure <- function(phenocode) {
  f <- file.path(ROOT, CFG$paths$data, paste0("finngen_R12_", phenocode, ".tsv"))
  if (!file.exists(f)) return(NULL)
  d <- fread(f, sep = "\t",
             select = c("snp", "#chrom", "pos", "ref", "alt",
                        "pval", "beta", "sebeta", "af_alt"),
             showProgress = FALSE)
  d <- d[!is.na(pval) & !is.na(beta) & !is.na(sebeta) & sebeta > 0]
  d <- d[pval < 5e-8]
  if (!nrow(d)) return(NULL)
  d <- d[!duplicated(d$snp)]
  # A1/A2 对齐：FinnGen alt = effect allele，ref = other
  data.table(
    id.exposure = phenocode, exposure = phenocode,
    SNP = d$snp, chr.exposure = d$`#chrom`, pos.exposure = d$pos,
    effect_allele.exposure = d$alt, other_allele.exposure = d$ref,
    beta.exposure = d$beta, se.exposure = d$sebeta,
    pval.exposure = d$pval, eaf.exposure = d$af_alt
  )
}

# 结局侧：基因表达（eQTLGen）
build_outcome <- function(gene_symbol, snps) {
  d <- iv_eqtl[iv_eqtl$gene == gene_symbol & iv_eqtl$SNP %in% snps]
  if (!nrow(d)) return(NULL)
  d <- d[!duplicated(d$SNP)]
  if (!nrow(d)) return(NULL)
  # eQTLGen beta 是标准化效应（Z/SE），A1=AssessedAllele
  data.table(
    id.outcome = gene_symbol, outcome = gene_symbol,
    SNP = d$SNP, chr.outcome = d$Chr, pos.outcome = d$BP,
    effect_allele.outcome = d$A1, other_allele.outcome = d$A2,
    beta.outcome = d$b, se.outcome = d$SE, pval.outcome = d$p,
    eaf.outcome = d$Freq, samplesize.outcome = 31684
  )
}

run_reverse_mr <- function(gene_symbol, expo_dt, outcome_name) {
  out_dt <- build_outcome(gene_symbol, expo_dt$SNP)
  if (is.null(out_dt) || !nrow(out_dt)) return(NULL)

  # 只保留疾病侧全基因组显著且在 LD 面板中的 SNP
  keep_idx <- match(expo_dt$SNP, LD_STATE$snp)
  expo_dt <- expo_dt[!is.na(keep_idx)]
  if (!nrow(expo_dt)) return(NULL)

  # eQTL 侧工具变量的强度：F = (beta/se)²
  expo_dt[, F_stat := (beta.exposure / se.exposure)^2]
  n_low <- sum(expo_dt$F_stat <= g_cfg$eqtl$min_f_stat, na.rm = TRUE)
  expo_dt <- expo_dt[F_stat > g_cfg$eqtl$min_f_stat]
  if (!nrow(expo_dt)) {
    log_msg(gene_symbol, " [", outcome_name, "]: 全部 IV F<", g_cfg$eqtl$min_f_stat, "，剔除")
    return(NULL)
  }
  # clumping：疾病 IV 之间若高度相关，只保留最强的一个
  expo_dt <- clump_local(expo_dt)
  if (!nrow(expo_dt)) return(NULL)

  # 重新对齐结局侧（clumping 后 SNP 集合可能变小）
  out_dt <- out_dt[match(expo_dt$SNP, out_dt$SNP)]
  out_dt <- out_dt[!is.na(out_dt$SNP)]
  expo_dt <- expo_dt[match(out_dt$SNP, expo_dt$SNP)]
  if (!nrow(expo_dt) || !nrow(out_dt)) return(NULL)
  if (nrow(expo_dt) != nrow(out_dt)) return(NULL)

  # 疾病侧样本量（真实病例 + 对照）
  # ⚠ 必须用 phenocode（G6_HYDROCEPH）查表，不能用 outcome_name（hydrocephalus）——
  #   后者在 OUTCOME_N$phenocode 里不存在 → 恒为 NA → get_r_from_lor 返回 NA → Steiger 全 NA。
  n_out <- NA_real_; n_case <- NA_real_; n_ctrl <- NA_real_
  code <- disease_ep[outcome_name]
  if (!is.null(OUTCOME_N) && !is.na(code) && code %in% OUTCOME_N$phenocode) {
    r <- OUTCOME_N[phenocode == code]
    n_case <- sum(r$n_cases); n_ctrl <- sum(r$n_controls)
    n_out <- n_case + n_ctrl
  }
  expo_dt[, samplesize.exposure := n_out]
  # eQTL 侧样本量：eQTLGen Phase I（反向 MR 中 eQTL 是结局）
  out_dt[, samplesize.outcome := 31684]
  # eQTL 侧频率占位（eQTLGen 结局侧用 BESD 的 Freq）
  expo_dt[, eaf.exposure := fifelse(is.na(eaf.exposure), 0.5, eaf.exposure)]

  dat <- tryCatch(as.data.table(harmonise_data(as.data.frame(expo_dt),
                                               as.data.frame(out_dt), action = 2)),
                  error = function(e) { log_warn("harmonise 失败 ", gene_symbol, ": ", conditionMessage(e)); NULL })
  if (is.null(dat) || !nrow(dat)) return(NULL)
  if (any(duplicated(dat$SNP)))
    dat <- dat[order(dat$SNP, dat$pval.exposure), .SD[1], by = SNP]
  if (!"exposure" %in% names(dat)) dat[, exposure := outcome_name]
  if (!"outcome" %in% names(dat)) dat[, outcome := gene_symbol]
  if (!"id.exposure" %in% names(dat)) dat[, id.exposure := outcome_name]
  if (!"id.outcome" %in% names(dat)) dat[, id.outcome := gene_symbol]
  if (!"mr_keep" %in% names(dat)) dat[, mr_keep := TRUE]
  # fwrite(dat[, .(gene, ...)]) 需要 gene 列（harmonise 不产生）
  # ⚠ 用 local() 包裹：dat 里若已有同名列，dat[, gene := gene_symbol] 会解析到列而非形参
  if (!"gene" %in% names(dat)) dat[, "gene" := local({ gsym <- gene_symbol; gsym })]
  if (!nrow(dat)) return(NULL)

  # MR（结局是表达 → 效应量是 beta，不是 OR）
  res <- tryCatch(mr(dat, method_list = c("mr_ivw", "mr_wald_ratio",
                                          "mr_egger_regression", "mr_weighted_median",
                                          "mr_weighted_mode")),
                  error = function(e) { log_warn("mr 失败 ", gene_symbol, ": ", conditionMessage(e)); NULL })
  if (is.null(res) || !nrow(res)) return(NULL)
  res_dt <- as.data.table(res[, c("exposure", "outcome", "nsnp", "method", "b", "se", "pval")])
  res_dt[, "gene" := local({ gsym <- gene_symbol; gsym })]
  res_dt[, outcome_set := outcome_name]
  res_dt[, n_iv := nrow(dat)]
  res_dt[, beta := res_dt$b]
  res_dt[, beta_lo := res_dt$b - 1.96 * res_dt$se]
  res_dt[, beta_hi := res_dt$b + 1.96 * res_dt$se]

  # 敏感性分析（与 05 相同的取值口径）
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
    if (nrow(dat) >= 4) {
      presso <- tryCatch(run_mr_presso(as.data.frame(dat)), error = function(e) NULL)
      if (!is.null(presso)) {
        gt <- presso[[1]]$`MR-PRESSO results`$`Global Test`
        sens$presso_global_p <- gt$Pvalue[1]
      }
    }
  }
  loo <- tryCatch(mr_leaveoneout(dat), error = function(e) NULL)

  # Steiger 方向性：疾病是二分类性状，必须用 get_r_from_lor 计算 r，
  # 否则 TwoSampleMR 会退回「按定量性状近似」→ 对二分类暴露的 r² 估计有偏。
  # 患病率按 1%（脑积水/SAH 在 FinnGen 中均为低患病率人群终点）。
  prevalence <- 0.01
  dat[, r.exposure := get_r_from_lor(beta.exposure, eaf.exposure,
                                     ncase = n_case, ncontrol = n_ctrl,
                                     prevalence = prevalence)]
  # eQTL 侧为定量性状 → 可用 P 值与样本量近似
  dat[, r.outcome := get_r_from_pn(pval.outcome, samplesize.outcome)]
  steiger <- tryCatch(directionality_test(dat), error = function(e) NULL)

  res_dt$Q_p <- sens$Q_p %||% NA_real_
  res_dt$egger_intercept_p <- sens$egger_intercept_p %||% NA_real_
  res_dt$presso_global_p <- sens$presso_global_p %||% NA_real_
  res_dt$steiger_correct <- if (!is.null(steiger) && nrow(steiger) > 0)
    all(steiger$correct_causal_direction, na.rm = TRUE) else NA
  res_dt$steiger_pval <- if (!is.null(steiger) && nrow(steiger) > 0 &&
                             "steiger_pval" %in% names(steiger))
    as.numeric(steiger$steiger_pval[1]) else NA_real_
  loo_p <- if (!is.null(loo) && nrow(loo)) {
    pc <- intersect(c("p", "pval"), names(loo))
    if (length(pc)) loo[[pc[1]]] else NULL
  } else NULL
  res_dt$loo_min_p <- if (!is.null(loo_p) && length(loo_p) && any(!is.na(loo_p)))
    min(loo_p, na.rm = TRUE) else NA_real_

  # 保存 IV 清单
  fwrite(dat[, .(gene, outcome_set = outcome_name, SNP, effect_allele.exposure,
                 other_allele.exposure, beta.exposure, se.exposure, pval.exposure,
                 effect_allele.outcome, other_allele.outcome,
                 beta.outcome, se.outcome, pval.outcome)],
         file.path(mr_dir, paste0("rev_iv_", gene_symbol, "_", outcome_name, ".csv")))
  res_dt
}

# ------------------------------------------------------------
# 2. 批量运行
# ------------------------------------------------------------
all_res <- list(); k <- 0L
for (ep in names(disease_ep)) {
  code <- disease_ep[ep]
  log_msg("=== 反向 MR 疾病暴露: ", ep, " (", code, ") ===")
  expo_dt <- read_disease_exposure(code)
  if (is.null(expo_dt) || !nrow(expo_dt)) {
    log_warn(ep, ": 无全基因组显著 SNP，跳过")
    next
  }
  log_msg(ep, ": 全基因组显著 IV ", nrow(expo_dt), " 个")

  # 只有在疾病 IV 位点上有 cis-eQTL 的基因才进入反向 MR
  sub <- iv_eqtl[iv_eqtl$SNP %in% expo_dt$SNP]
  genes <- unique(sub$gene)
  log_msg(ep, ": ", length(genes), " 个基因在 IV 位点有 cis-eQTL")

  for (g in genes) {
    r <- tryCatch(run_reverse_mr(g, expo_dt, ep),
                  error = function(e) { log_warn(g, "/", ep, ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) { k <- k + 1L; all_res[[k]] <- r }
  }
}

rev_dt <- if (length(all_res)) rbindlist(all_res, fill = TRUE) else data.table()
if (!nrow(rev_dt)) {
  log_warn("反向 MR 未产生结果")
  update_state("05b_reverse_mr", "DONE", "0 结果")
  quit(save = "no", status = 0)
}

# 主检验（IVW / Wald ratio）→ FDR
rmain <- rev_dt[method %in% c("Inverse variance weighted", "Wald ratio")]
if (!nrow(rmain)) rmain <- rev_dt[method %in% c("mr_ivw", "mr_wald_ratio")]
rmain[, fdr := p.adjust(pval, "BH")]
rmain[, mr_sig := fdr < mr_cfg$fdr]
fwrite(rmain, file.path(mr_dir, "reverse_mr_results.csv"))
log_msg("反向 MR 主检验: ", nrow(rmain), " 行 / ", uniqueN(rmain$gene), " 基因; FDR<",
        mr_cfg$fdr, " 显著 ", sum(rmain$mr_sig, na.rm = TRUE))

# 导出反向 MR 的基因清单 —— 05 的正向 MR 会读取它，
# 否则两个方向没有共同基因 → 无法比较 beta 符号（方向性对照）。
writeLines(unique(rmain$gene), file.path(mr_dir, "reverse_mr_genes.txt"))

fwrite(rev_dt, file.path(mr_dir, "reverse_mr_all_with_sensitivity.csv"))

# ------------------------------------------------------------
# 3. 与正向 MR 的对照（双向性判定）
# ------------------------------------------------------------
# ⚠ 必须按 (gene, outcome_set) 匹配，不能只按 gene：
#   只按 gene 会把「反向 SAH 的结果」与「正向 hydrocephalus 的结果」配对，
#   两者是不同结局，beta 符号没有可比性 → 产生虚假的「方向一致/不一致」计数。
#
# ⚠ 不能用「正反向 beta 符号相反」作为方向一致性判据：
#   正向 beta = Cov(表达, 疾病)/Var(暴露IV)，反向 beta = Cov(表达, 疾病)/Var(暴露IV)，
#   两者是**同一协方差**在两个回归方向上的斜率 → 符号在代数上必然相同，
#   符号比较不含任何信息（不是「方向一致」的证据）。
#   正确的方向性诊断是 Steiger 方向性检验（反向 MR 已计算 steiger_correct）
#   以及「单向显著 vs 双向显著」的格局。
fwd_f <- file.path(mr_dir, "mr_results_main_fdr.csv")
if (file.exists(fwd_f)) {
  fwd <- fread(fwd_f)
  fwd[, gene := toupper(gene)]
  fwd[, fwd_beta := as.numeric(b)]
  cmp <- merge(rmain[, .(gene, outcome_set, n_iv, beta, beta_lo, beta_hi, pval, fdr, mr_sig,
                         steiger_correct, steiger_pval)],
               fwd[, .(gene, outcome_set, fwd_beta,
                       fwd_pval = pval, fwd_fdr = fdr, fwd_sig = mr_sig)],
               by = c("gene", "outcome_set"), all.x = TRUE)
  cmp[, both_sig := mr_sig %in% TRUE & fwd_sig %in% TRUE]
  cmp[, fwd_only_sig := fwd_sig %in% TRUE & !(mr_sig %in% TRUE)]
  cmp[, rev_only_sig := mr_sig %in% TRUE & !(fwd_sig %in% TRUE)]
  # 方向性判据：Steiger 判定反向方向更可能（TRUE）→ 提示反向因果成立
  cmp[, steiger_supports_reverse := steiger_correct %in% TRUE]
  fwrite(cmp, file.path(mr_dir, "reverse_vs_forward_mr.csv"))
  log_msg("双向对照 (按 gene+outcome 匹配): ", nrow(cmp), " 行 / ", uniqueN(cmp$gene),
          " 个基因; 有正向结果可比 ", sum(!is.na(cmp$fwd_beta)), " 行; ",
          "双向均显著 ", sum(cmp$both_sig %in% TRUE, na.rm = TRUE),
          "; 仅正向显著 ", sum(cmp$fwd_only_sig %in% TRUE, na.rm = TRUE),
          "; 仅反向显著 ", sum(cmp$rev_only_sig %in% TRUE, na.rm = TRUE),
          "; Steiger 支持反向 ", sum(cmp$steiger_supports_reverse %in% TRUE, na.rm = TRUE))
}

# ------------------------------------------------------------
# 4. IV 位点是否即该基因自身的最强 cis-eQTL？（区分「基因级信号」与「位点级信号」）
# ------------------------------------------------------------
# 若 IV 位点上的 eQTL 不是该基因自身最强的 cis-eQTL，说明反向 MR 的信号
# 来自「疾病 IV 位点恰好落在某邻近基因的 eQTL 上」，属位点级多效，
# 不能解读为该基因特异的反向因果路径。
eq_sig_f <- file.path(ROOT, CFG$paths$data, "eQTLGen_cis_significant.txt.gz")
if (file.exists(eq_sig_f)) {
  eq <- fread(eq_sig_f, sep = "\t",
              select = c("SNP", "SNPPos", "Pvalue", "GeneSymbol"), showProgress = FALSE)
  eq[, gene := toupper(GeneSymbol)]
  eq[, Pvalue := as.numeric(Pvalue)]
  eq <- eq[gene %in% rmain$gene]
  if (nrow(eq)) {
    top_snp <- eq[order(Pvalue), .(top_snp = SNP[1], top_p = Pvalue[1]), by = gene]
    iv_files <- list.files(mr_dir, pattern = "^rev_iv_.*\\.csv$", full.names = TRUE)
    ivs <- rbindlist(lapply(iv_files, function(f) {
      d <- fread(f)
      if (!nrow(d)) return(NULL)
      d[, .(gene, outcome_set, SNP)]
    }), fill = TRUE)
    cmp2 <- merge(rmain[, .(gene, outcome_set, n_iv, beta, pval, fdr, mr_sig)],
                  ivs, by = c("gene", "outcome_set"), all.x = TRUE)
    cmp2 <- merge(cmp2, top_snp, by = "gene", all.x = TRUE)
    cmp2[, iv_is_top_eqtl := SNP == top_snp]
    fwrite(cmp2, file.path(mr_dir, "reverse_mr_top_eqtl_check.csv"))
    n_top <- sum(cmp2$iv_is_top_eqtl, na.rm = TRUE)
    log_msg("IV 位点即为该基因自身最强 cis-eQTL 的行数: ", n_top, " / ", nrow(cmp2),
            "（FDR 显著行中为 ", sum(cmp2$mr_sig %in% TRUE & cmp2$iv_is_top_eqtl %in% TRUE, na.rm = TRUE),
            "）")
    # IV 在该基因自身 eQTL 列表中的强度排名（中位排名越靠后 → 越像「位点级」而非「基因级」）
    eq_p <- eq[, .(SNP, Pvalue, gene)]
    ranks <- list()
    for (i in seq_len(nrow(cmp2))) {
      g <- cmp2$gene[i]; s <- cmp2$SNP[i]
      if (is.na(g) || is.na(s)) next
      d <- eq_p[eq_p$gene == g]
      if (!nrow(d)) next
      d <- d[order(Pvalue)]
      r <- which(d$SNP == s)
      if (!length(r)) next
      ranks[[length(ranks) + 1L]] <- data.table(
        gene = g, outcome_set = cmp2$outcome_set[i], IV = s,
        rank = r, n_eQTL = nrow(d), iv_P = d$Pvalue[r],
        best_P = d$Pvalue[1], best_SNP = d$SNP[1],
        P_ratio = d$Pvalue[r] / d$Pvalue[1])
    }
    if (length(ranks)) {
      rk <- rbindlist(ranks, fill = TRUE)
      rk[, rank_pct := rank / n_eQTL]
      fwrite(rk, file.path(mr_dir, "reverse_mr_iv_eqtl_rank.csv"))
      log_msg("IV 在基因自身 eQTL 列表中的排名: 中位 ", median(rk$rank),
              "（共 ", median(rk$n_eQTL), " 个 eQTL）; 排在前 5% 的仅 ",
              sum(rk$rank_pct < 0.05), " / ", nrow(rk),
              "; IV 的 P / 最强 eQTL 的 P 中位比值 ",
              format(median(rk$P_ratio, na.rm = TRUE), scientific = TRUE))
    }
    # IV 聚集度
    if (!is.null(ivs) && nrow(ivs)) {
      snp_tab <- sort(table(ivs$SNP), decreasing = TRUE)
      fwrite(data.table(SNP = names(snp_tab), n_genes = as.integer(snp_tab)),
             file.path(mr_dir, "reverse_mr_iv_clustering.csv"))
      log_msg("IV 聚集: 前 6 位位点 = ",
              paste(sprintf("%s(%d 基因)", names(snp_tab)[1:min(6, length(snp_tab))],
                            as.integer(snp_tab)[1:min(6, length(snp_tab))]), collapse = ", "))
    }
  }
  rm(eq); invisible(gc())
}

update_state("05b_reverse_mr", "DONE", paste(nrow(rmain), "主检验行"))
log_msg("=== 05b_reverse_mr 完成 ===")
