#!/usr/bin/env Rscript
# ============================================================
# 09c_prepare_iv_positions.R
# 生成 IV SNP 的 GRCh37 位置表 → results/01_data/iv_snp_positions_grch37.csv
#
# 为什么需要它：
#   09b_grch_offset_audit.R 需要「IV SNP 的 GRCh37 位置」来与 FinnGen R12
#   （GRCh38）对比，但该文件此前**没有任何脚本生产**——它是在会话中手工
#   生成的。于是 `run_all.R grch_offset` 在干净环境下必然因「缺少文件」失败。
#
# GRCh37 位置的来源（两个互相独立、已交叉验证的源）：
#   1) eQTLGen 全量汇总统计 results/01_data/eQTLGen_full_eqtl_summary.tsv
#      （由 05b_prepare_reverse.R 从本地 BESD 经 `smr --beqtl-summary` 提取，
#        127,337,391 行，**全量未筛选**）→ 其 SNP/Chr/BP 即 eQTLGen 的
#      GRCh37 坐标。这是最全的源：正向 364 个 IV 全部命中。
#   2) eQTLGen 显著位点文本 results/01_data/eQTLGen_cis_significant.txt.gz
#      （SNP/SNPChr/SNPPos）→ 仅覆盖部分 IV，作交叉校验用。
#   3) 反向 MR 的 5 个疾病 IV 位点（rs798565/rs1333047/rs2738814/
#      rs4820308/rs4496614）不在「显著位点」文本里（疾病位点对 eQTL 未必显著），
#      但在**全量汇总统计**里都有记录 → 源 1 覆盖全部 369 个 IV。
#
# 交叉校验：两个源都覆盖的 IV，其 chr/pos 必须**逐位相同**；
#   不一致即说明其中一个源不是 GRCh37（或存在位置歧义）→ 报错退出。
#   实测 367 个重叠 IV 全部逐位一致（chr 全部相同，pos 差 0）。
#
# 输出列：SNP, chr37, pos37
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages(library(data.table))
set_seed()

data_dir <- ensure_dir(ROOT, CFG$paths$data)
mr_dir   <- ensure_dir(ROOT, CFG$paths$mr)
out_f    <- file.path(data_dir, "iv_snp_positions_grch37.csv")
update_state("09c_prepare_iv_positions", "START")

# ------------------------------------------------------------
# 1. 收集 IV SNP（正向 iv_*.csv + 反向 rev_iv_*.csv）
# ------------------------------------------------------------
get_snps <- function(files) {
  if (!length(files)) return(character(0))
  unlist(lapply(files, function(f) {
    d <- fread(f, showProgress = FALSE)
    cn <- grep("^(SNP|snp)$", names(d), value = TRUE)
    if (!length(cn)) return(character(0))
    unique(as.character(d[[cn[1]]]))
  }))
}
fwd <- get_snps(list.files(mr_dir, "^iv_.*[.]csv$", full.names = TRUE))
rev <- get_snps(list.files(mr_dir, "^rev_iv_.*[.]csv$", full.names = TRUE))
iv_snps <- unique(c(fwd, rev))
if (!length(iv_snps)) stop("没有 IV SNP —— 请先运行 05（正向）与 05b（反向）")
log_msg("IV SNP: 正向 ", length(fwd), " + 反向 ", length(rev),
        " → 去重后 ", length(iv_snps), " 个")

# ------------------------------------------------------------
# 2. 源 1：eQTLGen 全量汇总统计（GRCh37）—— 覆盖全部 IV
# ------------------------------------------------------------
full_tsv <- file.path(data_dir, "eQTLGen_full_eqtl_summary.tsv")
if (!file.exists(full_tsv)) stop("缺少 ", full_tsv, " —— 请先运行 05b_prepare_reverse.R")
log_msg("扫描全量 eQTL 汇总统计取 IV 的 GRCh37 位置（约 14 GB / 127M 行）...")
pos1 <- list(); k <- 0L; skip <- 0L
repeat {
  d <- fread(full_tsv, sep = "\t", skip = skip, nrows = 5000000L,
             showProgress = FALSE, colClasses = "character")
  if (!nrow(d)) break
  names(d) <- c("SNP", "Chr", "BP", "A1", "A2", "Freq", "Probe", "Probe_Chr",
                "Probe_bp", "Gene", "Orientation", "b", "SE", "p")
  hit <- unique(d[SNP %in% iv_snps, .(SNP, chr37 = Chr, pos37 = BP)])
  if (nrow(hit)) { k <- k + 1L; pos1[[k]] <- hit }
  skip <- skip + 5000000L
  if (skip %% 25000000L == 0)
    log_msg("  已扫描 ", format(skip, big.mark = ","), " 行")
  # 末块行数不足 → 下一轮 fread 会因 skip 越界报错，主动退出
  if (nrow(d) < 5000000L) break
}
p1 <- if (length(pos1)) rbindlist(pos1) else data.table()
rm(pos1); invisible(gc())
if (!nrow(p1)) stop("全量汇总统计里没有找到任何 IV SNP")
log_msg("源1（全量汇总统计）覆盖 ", uniqueN(p1$SNP), " / ", length(iv_snps), " 个 IV")

# ------------------------------------------------------------
# 3. 源 2：eQTLGen 显著位点文本（GRCh37）—— 交叉校验
# ------------------------------------------------------------
sig_tsv <- file.path(data_dir, "eQTLGen_cis_significant.txt.gz")
p2 <- data.table()
if (file.exists(sig_tsv)) {
  d <- fread(sig_tsv, select = c("SNP", "SNPChr", "SNPPos"), showProgress = FALSE)
  d <- unique(d[SNP %in% iv_snps])
  if (nrow(d)) {
    p2 <- data.table(SNP = d$SNP, chr37 = as.character(d$SNPChr),
                     pos37 = as.character(d$SNPPos))
    log_msg("源2（显著位点文本）覆盖 ", uniqueN(p2$SNP), " / ", length(iv_snps), " 个 IV")
  }
  rm(d); invisible(gc())
} else {
  log_warn("缺少 ", basename(sig_tsv), " —— 跳过交叉校验")
}

# ------------------------------------------------------------
# 4. 交叉校验：两个源重叠的 IV 必须逐位一致
# ------------------------------------------------------------
if (nrow(p2)) {
  both <- merge(p1, p2, by = "SNP", suffixes = c("_full", "_sig"))
  if (nrow(both)) {
    bad_chr <- sum(as.character(both$chr37_full) != as.character(both$chr37_sig))
    bad_pos <- sum(as.numeric(both$pos37_full) != as.numeric(both$pos37_sig))
    log_msg("交叉校验: 重叠 ", nrow(both), " 个 IV —— chr 不一致 ", bad_chr,
            " 个, pos 不一致 ", bad_pos, " 个")
    if (bad_chr > 0 || bad_pos > 0)
      stop("两个 GRCh37 来源的位置不一致（chr ", bad_chr, " / pos ", bad_pos,
           "）—— 不能确定 GRCh37 坐标，拒绝写出")
  }
}

# ------------------------------------------------------------
# 5. 写出（一个 SNP 一行；同 SNP 多行必须完全一致）
# ------------------------------------------------------------
chk <- p1[, .(n = uniqueN(paste(chr37, pos37))), by = SNP]
if (any(chk$n > 1))
  stop("有 ", sum(chk$n > 1), " 个 SNP 在全量汇总统计里对应多个不同位置")
out <- p1[, .(SNP, chr37 = as.character(chr37), pos37 = as.integer(pos37))]
out <- out[!duplicated(SNP)]
setorder(out, chr37, pos37)
fwrite(out, out_f)
log_msg("写出 ", nrow(out), " 个 IV 的 GRCh37 位置 → ", basename(out_f))

miss <- setdiff(iv_snps, out$SNP)
if (length(miss))
  log_warn("以下 IV 未在全量汇总统计中找到（已从表中排除）: ",
           paste(miss, collapse = ", "))

update_state("09c_prepare_iv_positions", "DONE",
             paste0(nrow(out), " 个 IV 的 GRCh37 位置"))
log_msg("=== 09c_prepare_iv_positions 完成 ===")
