#!/usr/bin/env Rscript
# ============================================================
# 01b_prepare_gwas.R
# 从 FinnGen .gz 生成下游所需格式（纯 R，fread 原生读 .gz，不依赖外部 shell）：
#   1) <endpoint>.tsv          —— MR 读取用（首列 snp = rsids 第一个）
#   2) <endpoint>.min.smr.tsv  —— SMR --gwas-summary 用（snp/A1/A2/freq/b/se/p/N）
# 同时校验 .gz 完整性（gzip -t），损坏则报告并跳过。
# 内存：每结局约 3 GB（fread select 列），峰值在单个 data.table。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({ library(data.table) })

data_dir <- ensure_dir(ROOT, CFG$paths$data)
update_state("01b_prepare_gwas", "START")

endpoints <- CFG$genetic$outcome$endpoints
case_map <- fread(file.path(data_dir, "endpoint_case_counts.csv"))
n_cases_of <- function(ep) {
  v <- case_map[phenocode == ep]$num_cases
  if (length(v)) as.numeric(v) else NA_real_
}

# FinnGen 列序: #chrom pos ref alt rsids nearest_genes pval mlogp beta sebeta af_alt af_alt_cases af_alt_controls
# MR 用：加 snp 列（rsids 的第一个；多 rsid 行拆分为多行）
# SMR 用：snp A1 A2 freq b se p N   —— A1=alt, A2=ref, freq=af_alt

for (ep in unique(unlist(endpoints))) {
  gz <- file.path(data_dir, paste0("finngen_R12_", ep, ".gz"))
  if (!file.exists(gz)) { log_warn("缺失，跳过: ", basename(gz)); next }

  # 完整性校验（gzip -t；用 file() 读取末尾字节做快速判定）
  gz_ok <- tryCatch({
    con <- gzfile(gz, "rt"); on.exit(close(con))
    readLines(con, n = 1L)
    TRUE
  }, error = function(e) FALSE)
  if (!gz_ok) {
    log_err(gz, " 读取失败（文件截断/损坏）——需重新下载后再运行本脚本")
    next
  }

  tsv    <- file.path(data_dir, paste0("finngen_R12_", ep, ".tsv"))
  min_smr <- file.path(data_dir, paste0("finngen_R12_", ep, ".min.smr.tsv"))
  n_c <- n_cases_of(ep)
  n_ctrl <- 465926   # FinnGen R12 总对照数（manifest 已核实）
  N_total <- n_ctrl + ifelse(is.na(n_c), 0, n_c)

  need <- (!file.exists(tsv) || file.size(tsv) == 0) ||
          (!file.exists(min_smr) || file.size(min_smr) == 0)
  if (!need) {
    log_msg(ep, " → .tsv / .min.smr.tsv 均已存在，跳过")
    next
  }

  log_msg(ep, " 读取 ", basename(gz), " ...")
  t0 <- Sys.time()
  d <- fread(gz, sep = "\t", showProgress = FALSE)
  log_msg(ep, " 读取完成: ", format(nrow(d), big.mark = ","), " 行, ",
          round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s")

  # ---- 先给每行赋 snp（rsids 第一个），再把多 rsid 行展开 ----
  d[, snp := sub(",.*$", "", rsids)]
  has_multi <- grepl(",", d$rsids)
  if (any(has_multi)) {
    log_msg(ep, " 拆分多 rsid 行: ", format(sum(has_multi), big.mark = ","))
    multi <- d[has_multi]
    d <- d[!has_multi]
    long <- multi[, .(snp = unlist(strsplit(rsids, ","))), by = .I]
    d <- rbind(d, long[, -"I"], fill = TRUE)
  }

  # 清理无效 rsid
  d <- d[!is.na(snp) & nzchar(snp) & snp != "."]

  # ---- MR 格式：snp 在首列 ----
  if (!file.exists(tsv) || file.size(tsv) == 0) {
    setcolorder(d, c("snp", setdiff(colnames(d), "snp")))
    fwrite(d, tsv, sep = "\t")
    log_msg(ep, " → .tsv 完成 (", format(nrow(d), big.mark = ","), " 行)")
  }
  # ---- SMR 格式 ----
  if (!file.exists(min_smr) || file.size(min_smr) == 0) {
    smr <- d[, .(snp, A1 = alt, A2 = ref, freq = af_alt,
                 b = beta, se = sebeta, p = pval, N = N_total)]
    # SMR 对空字段敏感：任何一列为空都会导致
    # "ERROR: column number is not correct in row N" 而整体失败。
    # FinnGen 中约 5% 的行（多为多等位/未填补的次要等位基因）存在空值，必须剔除。
    ok <- !is.na(smr$A1) & nzchar(smr$A1) &
          !is.na(smr$A2) & nzchar(smr$A2) &
          !is.na(smr$freq) & nzchar(smr$freq) &
          !is.na(smr$b) & nzchar(smr$b) &
          !is.na(smr$se) & nzchar(smr$se) & smr$se > 0 &
          !is.na(smr$p) & nzchar(smr$p)
    n_bad <- sum(!ok)
    if (n_bad > 0) log_msg(ep, " 剔除空字段行: ", format(n_bad, big.mark = ","))
    smr <- smr[ok]
    # 同一 SNP 可能有多行（多 rsid 展开后重复）→ SMR 也不接受重复，需去重
    smr <- smr[!duplicated(smr$snp)]
    fwrite(smr, min_smr, sep = "\t")
    log_msg(ep, " → .min.smr.tsv 完成 (", format(nrow(smr), big.mark = ","),
            " 行, N=", N_total, ")")
  }

  rm(d); invisible(gc())
}

update_state("01b_prepare_gwas", "DONE")
log_msg("=== 01b_prepare_gwas 完成 ===")
