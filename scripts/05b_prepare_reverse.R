#!/usr/bin/env Rscript
# ============================================================
# 05b_prepare_reverse.R
# 反向 MR 的数据准备（可脱离 05b 单独重跑）
#
# 产出：
#   1. rev_mr_iv_<phenocode>.txt            —— 疾病全基因组显著 SNP 清单
#   2. eQTLGen_full_eqtl_summary.tsv        —— 从本地 BESD 提取的全量 eQTL 汇总统计
#   3. rev_mr_iv_eqtl_effects_full.csv      —— 疾病 IV 位点处的 eQTL 效应量
#   4. eQTLGen_probe_symbol_map.csv          —— probeID → gene_symbol 映射
#
# 关于 4：这个映射表被 05b_reverse_mr / 06b / 06c_fetch_gtex_gene_anchors /
#         06c_extract_eqtlcat_brain / 06c_gtex_brain_validation 四处使用，
#         但此前没有任何脚本生产它（在会话中手工生成）→ 干净环境下这些脚本
#         全部报「缺少 eQTLGen_probe_symbol_map.csv」。故在此从 eQTLGen 文本
#         文件（本就在本地）生成，一个 probe 一行 symbol。
#
# 为什么不用本地 eQTLGen_cis_significant.txt.gz 作为反向 MR 的结局侧：
#   该文件是「仅显著位点」的预筛版（实测首 200 万行最大 P = 6.8e-49，
#   10,507,664 行全部为显著记录）。用它做结局侧 = 按结局显著性筛选，
#   构成条件化偏倚（collider / selection bias），反向 MR 的效应量会被系统性高估。
#   因此改从本地 BESD（全量，19,250 probes × 8,932,843 SNPs）提取：
#     smr --beqtl-summary <prefix> --query 1.0  →  127,337,391 行全量汇总统计
#   实测提取结果中 71% 的行 P>0.05 → 无条件化偏倚。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages(library(data.table))
set_seed()

data_dir <- ensure_dir(ROOT, CFG$paths$data)
update_state("05b_prepare_reverse", "START")

# ------------------------------------------------------------
# 0. probe → symbol 映射（幂等；缺失则由 eQTLGen 文本文件生成）
# ------------------------------------------------------------
map_f <- file.path(ROOT, CFG$paths$data, "eQTLGen_probe_symbol_map.csv")
if (file.exists(map_f) && nrow(fread(map_f, showProgress = FALSE)) > 0) {
  log_msg("probe→symbol 映射已存在，跳过生成")
} else {
  eq_txt <- file.path(ROOT, CFG$paths$data, "eQTLGen_cis_significant.txt.gz")
  if (!file.exists(eq_txt)) stop("缺少 ", eq_txt, " —— 无法生成 probe→symbol 映射")
  log_msg("从 eQTLGen 文本生成 probe→symbol 映射...")
  mp <- fread(eq_txt, select = c("Gene", "GeneSymbol"), showProgress = FALSE)
  # 一个 probe 可能在多行出现（多个 SNP），按 (probe, symbol) 去重即可；
  # probe 对应多个不同 symbol 的情况取第一个（eQTLGen 本身如此）。
  mp <- unique(mp[!is.na(Gene) & nzchar(Gene) & !is.na(GeneSymbol) & nzchar(GeneSymbol)])
  mp <- mp[, .(probeID = Gene, gene_symbol = GeneSymbol)][!duplicated(probeID)]
  fwrite(mp, map_f)
  log_msg("probe→symbol 映射: ", nrow(mp), " 条 → ", basename(map_f))
  rm(mp); invisible(gc())
}
smr_exe <- file.path(ROOT, "external", "smr-1.3.1-win-x86_64", "smr-1.3.1-win.exe")
besd_prefix <- file.path(ROOT, CFG$paths$data, "eQTLGen_BESD",
                         "cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense")

# ------------------------------------------------------------
# 1. 疾病全基因组显著 IV 清单
# ------------------------------------------------------------
# 反向 MR 的暴露必须达到全基因组显著性才有资格做 MR。
# 实测（2026-11-15）：G6_HYDROCEPH 216 个 / I9_SAH 398 个；
# G6_HCCOMM、G6_HCOBSTR、I9_ICH 全基因组显著 SNP 为 0 或 1 个 → 不做。
disease_ep <- c(hydrocephalus = "G6_HYDROCEPH", sah = "I9_SAH")
disease_ep <- disease_ep[disease_ep %in% unlist(CFG$genetic$outcome$endpoints)]

iv_files <- list()
for (ep in names(disease_ep)) {
  code <- disease_ep[ep]
  f <- file.path(ROOT, CFG$paths$data, paste0("finngen_R12_", code, ".min.smr.tsv"))
  if (!file.exists(f)) { log_warn(code, ": 缺少汇总统计，跳过"); next }
  d <- fread(f, select = c("snp", "p"), showProgress = FALSE)
  sig <- unique(d[!is.na(p) & p < 5e-8]$snp)
  outf <- file.path(data_dir, paste0("rev_mr_iv_", code, ".txt"))
  writeLines(sig, outf)
  iv_files[[ep]] <- outf
  log_msg(code, " [", ep, "]: 全基因组显著 IV ", length(sig), " 个 → ", basename(outf))
  rm(d); invisible(gc())
}
if (!length(iv_files)) stop("无可用疾病 IV")

# ------------------------------------------------------------
# 2. 从 BESD 提取全量 eQTL 汇总统计
# ------------------------------------------------------------
full_tsv <- file.path(data_dir, "eQTLGen_full_eqtl_summary.tsv")
if (file.exists(full_tsv) && file.info(full_tsv)$size > 1e10) {
  log_msg("全量 eQTL 汇总统计已存在（", round(file.info(full_tsv)$size / 1e9, 1),
          " GB），跳过提取")
} else {
  if (!file.exists(smr_exe)) stop("缺少 SMR 可执行文件")
  if (!file.exists(paste0(besd_prefix, ".besd"))) stop("缺少本地 BESD")
  log_msg("从 BESD 提取全量 eQTL 汇总统计（--query 1.0，约 20 分钟）...")
  cmd <- sprintf('"%s" --beqtl-summary "%s" --query 1.0 --out "%s"',
                 smr_exe, besd_prefix, file.path(data_dir, "_tmp_full_eqtl"))
  rc <- system(cmd)
  if (rc != 0) stop("SMR --query 失败 rc=", rc)
  src <- file.path(data_dir, "_tmp_full_eqtl.txt")
  if (!file.exists(src)) stop("SMR 未生成提取文件")
  file.rename(src, full_tsv)
  log_msg("全量 eQTL 汇总统计: ", round(file.info(full_tsv)$size / 1e9, 1), " GB")
}

# ------------------------------------------------------------
# 3. 提取疾病 IV 位点处的 eQTL 记录
# ------------------------------------------------------------
out_csv <- file.path(data_dir, "rev_mr_iv_eqtl_effects_full.csv")
if (file.exists(out_csv)) {
  log_msg("IV 位点 eQTL 记录已存在，跳过")
} else {
  iv_snps <- unique(unlist(lapply(iv_files, readLines)))
  log_msg("疾病 IV 合计 ", length(iv_snps), " 个")

  out <- list(); k <- 0L
  skip <- 0L
  repeat {
    d <- fread(full_tsv, sep = "\t", skip = skip, nrows = 5000000L,
               showProgress = FALSE, colClasses = "character")
    if (!nrow(d)) break
    names(d) <- c("SNP", "Chr", "BP", "A1", "A2", "Freq", "Probe", "Probe_Chr",
                  "Probe_bp", "Gene", "Orientation", "b", "SE", "p")
    hit <- d[SNP %in% iv_snps]
    if (nrow(hit)) { k <- k + 1L; out[[k]] <- hit }
    skip <- skip + 5000000L
    if (skip %% 25000000L == 0) log_msg("  已扫描 ", skip / 1e6, "M 行")
  }
  h <- rbindlist(out, fill = TRUE)
  if (!nrow(h)) stop("未找到任何 IV 位点的 eQTL 记录")
  log_msg("命中记录 ", format(nrow(h), big.mark = ","), " 行 / ",
          uniqueN(h$Probe), " 个 probe / ", uniqueN(h$SNP), " 个 SNP")
  # 附上 probe → symbol（GeneSymbol 来自 eQTLGen 文本映射表）
  map_f <- file.path(ROOT, CFG$paths$data, "eQTLGen_probe_symbol_map.csv")
  if (file.exists(map_f)) {
    mp <- fread(map_f)
    h <- merge(h, mp, by.x = "Probe", by.y = "probeID", all.x = TRUE)
  }
  fwrite(h, out_csv)
  log_msg("已写出 ", basename(out_csv))
}

update_state("05b_prepare_reverse", "DONE")
log_msg("=== 05b_prepare_reverse 完成 ===")
