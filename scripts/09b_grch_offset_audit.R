#!/usr/bin/env Rscript
# ============================================================
# 09b_grch_offset_audit.R
# 量化 eQTLGen(GRCh37) → FinnGen R12(GRCh38) 的位置偏移
#
# 为什么需要它：
#   项目里多处按 rsID 匹配（正确），但 README 曾把「chr16 差 34 kb、
#   chr22 差 396 kb」当作偏移上界 —— 这两个数只来自两个共享位点，
#   并非全局分布。实测 367 个 IV SNP 的偏移中位数 371 kb、最大 2.87 Mb，
#   若按 ±700 kb 窗口匹配会漏掉 54/367 个 IV SNP。
#
# 输入：
#   results/01_data/iv_snp_positions_grch37.csv   （IV SNP 的 GRCh37 位置）
#   results/01_data/confounders/*.gz               （FinnGen R12，GRCh38 位置）
# 输出：
#   results/01_data/iv_snp_grch37_grch38_offsets.csv
#   results/09_confounder/grch_offset_summary.csv
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages(library(data.table))
set_seed()

conf_dir <- ensure_dir(ROOT, CFG$paths$data, "confounders")
out_dir  <- ensure_dir(ROOT, CFG$paths$confounder)

g37_f <- file.path(ROOT, CFG$paths$data, "iv_snp_positions_grch37.csv")
if (!file.exists(g37_f)) stop("缺少 ", g37_f)
g37 <- fread(g37_f)
log_msg("IV SNP (GRCh37): ", nrow(g37), " 行，", uniqueN(g37$SNP), " 个唯一 SNP")

# ------------------------------------------------------------
# 1) 从已下载的 FinnGen R12 混杂表型里取 GRCh38 位置（按 rsID 精确匹配）
# ------------------------------------------------------------
files <- list.files(conf_dir, "\\.gz$", full.names = TRUE)
if (!length(files)) stop("缺少混杂表型文件，请先运行 scripts/09_confounder_download.sh")
log_msg("扫描 ", length(files), " 个 FinnGen R12 文件取 GRCh38 位置...")

pos38 <- list()
for (f in files) {
  d <- fread(f, select = c("#chrom", "pos", "rsids"), showProgress = FALSE)
  d <- d[rsids %in% g37$SNP]
  if (!nrow(d)) next
  # rsids 可能是逗号分隔的多个 rsID
  d <- d[, .(rsids = unlist(strsplit(rsids, ",")), chr38 = `#chrom`, pos38 = pos), by = .I]
  d <- d[rsids %in% g37$SNP]
  pos38[[basename(f)]] <- unique(d, by = "rsids")
}
all38 <- unique(rbindlist(pos38, fill = TRUE), by = "rsids")
log_msg("GRCh38 位置命中: ", nrow(all38), " / ", uniqueN(g37$SNP))

# ------------------------------------------------------------
# 2) 合并 + 计算偏移
# ------------------------------------------------------------
m <- merge(g37, all38, by.x = "SNP", by.y = "rsids")
m <- m[chr37 == chr38]                     # 染色体编号本身不一致的先剔除
m[, `:=`(chr37 = as.integer(chr37), chr38 = as.integer(chr38),
         offset = as.integer(pos38) - as.integer(pos37),
         abs_offset = abs(as.integer(pos38) - as.integer(pos37)))]

fwrite(m, file.path(ROOT, CFG$paths$data, "iv_snp_grch37_grch38_offsets.csv"))
log_msg("写出偏移明细: results/01_data/iv_snp_grch37_grch38_offsets.csv")

# ------------------------------------------------------------
# 3) 汇总统计（按染色体 + 整体分布 + 关键阈值）
# ------------------------------------------------------------
n <- nrow(m)
q <- function(p) as.numeric(quantile(m$abs_offset, p, names = FALSE))

per_chr <- m[, list(n = .N,
                    min_abs = min(abs_offset),
                    median_abs = median(abs_offset),
                    max_abs = max(abs_offset)),
            by = chr37]
per_chr <- per_chr[order(-max_abs)]

dist <- data.table(
  # 区间必须写成互斥的显式上下界：标签 ">500kb" / ">1.5Mb" 会被读成嵌套区间，
  # 而实际是 500kb–1.5Mb 与 >1.5Mb 两个不重叠的带
  bucket = c("0", "<10kb", "10-50kb", "50-100kb", "100-500kb",
             "500kb-1.5Mb", ">1.5Mb"),
  n = c(sum(m$abs_offset == 0),
        sum(m$abs_offset > 0 & m$abs_offset < 10000),
        sum(m$abs_offset >= 10000 & m$abs_offset < 50000),
        sum(m$abs_offset >= 50000 & m$abs_offset < 100000),
        sum(m$abs_offset >= 100000 & m$abs_offset < 500000),
        sum(m$abs_offset >= 500000 & m$abs_offset <= 1500000),
        sum(m$abs_offset > 1500000)),
  pct = c(mean(m$abs_offset == 0),
          mean(m$abs_offset > 0 & m$abs_offset < 10000),
          mean(m$abs_offset >= 10000 & m$abs_offset < 50000),
          mean(m$abs_offset >= 50000 & m$abs_offset < 100000),
          mean(m$abs_offset >= 100000 & m$abs_offset < 500000),
          mean(m$abs_offset >= 500000 & m$abs_offset <= 1500000),
          mean(m$abs_offset > 1500000)))

summary_dt <- data.table(
  metric = c("n_snps", "n_chr_mismatch_dropped", "offset_min",
             "offset_median", "offset_p90", "offset_p99", "offset_max",
             "n_needing_shift_gt_500kb", "n_needing_shift_gt_700kb",
             "n_needing_shift_gt_1_5Mb", "min_safe_position_window_bp"),
  value = c(n, uniqueN(g37$SNP) - n,
            min(m$abs_offset), q(0.5), q(0.9), q(0.99), max(m$abs_offset),
            sum(m$abs_offset > 500000), sum(m$abs_offset > 700000),
            sum(m$abs_offset > 1500000),
            max(m$abs_offset)))

fwrite(summary_dt, file.path(out_dir, "grch_offset_summary.csv"))
fwrite(dist, file.path(out_dir, "grch_offset_distribution.csv"))
fwrite(per_chr, file.path(out_dir, "grch_offset_by_chromosome.csv"))

log_msg("=== 09b GRCh37→GRCh38 偏移审计 ===")
log_msg("中位 ", q(0.5), " bp；p90 ", q(0.9), " bp；最大 ", max(m$abs_offset), " bp")
log_msg("需 >500 kb 位移的 IV SNP: ", sum(m$abs_offset > 500000), " / ", n)
log_msg("需 >1.5 Mb 位移的 IV SNP: ", sum(m$abs_offset > 1500000), " / ", n)
log_msg("→ 结论：一律按 rsID 匹配；若必须用位置，窗口需 >= ±", max(m$abs_offset) / 1e6, " Mb")
