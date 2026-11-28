#!/usr/bin/env Rscript
# ============================================================
# 06c_extract_eqtlgen_targets.R
# 从 eQTLGen 全量汇总统计中提取目标基因的**未筛选** cis-eQTL 记录。
#
# 为什么需要：
#   主分析 06_coloc_smr.R 的 eQTL 侧用的是 eQTLGen_cis_significant.txt.gz
#   （仅显著位点）→ 按结局显著性预筛 → 条件化偏倚，且 PP4 与
#   「未筛选」的脑区 eQTL PP4 不在同一尺度上，无法比较。
#   本脚本用 05b 提取的 eQTLGen_full_eqtl_summary.tsv（14.3 GB，全量、
#   127,337,391 行）抽出目标基因的全部 cis 记录，作为
#   「全血 · 未筛选」的基线，与「脑区 · 未筛选」在同一尺度上对比。
#
# 产出：
#   results/01_data/eqtlcat_brain/eqtlgen_full_targets.tsv
#     列：SNP Chr BP A1 A2 Freq Probe b SE p Gene
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages(library(data.table))
set_seed()

data_dir <- ensure_dir(ROOT, CFG$paths$data)
out_dir <- ensure_dir(ROOT, CFG$paths$data, "eqtlcat_brain")
out_tsv <- file.path(out_dir, "eqtlgen_full_targets.tsv")
update_state("06c_extract_eqtlgen_targets", "START")

full_tsv <- file.path(data_dir, "eQTLGen_full_eqtl_summary.tsv")
if (!file.exists(full_tsv)) stop("缺少 ", full_tsv)

# 目标基因 → probe（eQTLGen 的 Probe 就是 Ensembl gene ID）
target_symbols <- c(
  "ADAT1", "ANKRD54", "BCAR1", "C22ORF23", "CDC42EP1", "CFDP1", "EIF3L",
  "GCAT", "GGA1", "GNA12", "H1F0", "LGALS1", "LGALS2", "LIMCH1", "MICALL1",
  "NOL12", "PICK1", "RP11-252K23.2", "RP11-77K12.3", "TOMM22", "TRIOBP",
  "Z83844.1", "ZFP1"
)
map_f <- file.path(data_dir, "eQTLGen_probe_symbol_map.csv")
mp <- fread(map_f)
mp[, sym := toupper(gene_symbol)]
probe_map <- mp[sym %in% target_symbols, .(Probe = probeID, sym)]
target_probes <- probe_map$Probe
log_msg("目标基因 ", nrow(probe_map), " 个 → probe ", length(target_probes), " 个")

if (file.exists(out_tsv) && file.info(out_tsv)$size > 1e6) {
  log_msg("目标基因全量 eQTL 已存在，跳过提取")
} else {
  log_msg("扫描全量 eQTL 文件（约 14 GB / 127M 行），抽取目标 probe 的记录...")
  out <- list(); k <- 0L; skip <- 0L; scanned <- 0L
  repeat {
    d <- fread(full_tsv, sep = "\t", skip = skip, nrows = 5000000L,
               showProgress = FALSE, colClasses = "character")
    if (!nrow(d)) break
    names(d) <- c("SNP", "Chr", "BP", "A1", "A2", "Freq", "Probe", "Probe_Chr",
                  "Probe_bp", "Gene", "Orientation", "b", "SE", "p")
    hit <- d[Probe %in% target_probes]
    if (nrow(hit)) { k <- k + 1L; out[[k]] <- hit }
    scanned <- scanned + nrow(d)
    skip <- skip + 5000000L
    if (skip %% 25000000L == 0)
      log_msg("  已扫描 ", format(scanned, big.mark = ","), " 行")
    # 读到文件尾：末块行数不足 → 下一轮 fread 会因 skip 越界报错，主动退出
    if (nrow(d) < 5000000L) break
  }
  h <- rbindlist(out, fill = TRUE)
  if (!nrow(h)) stop("未找到目标 probe 的记录")
  h <- merge(h, probe_map, by = "Probe", all.x = TRUE)
  h[, `:=`(b = as.numeric(b), SE = as.numeric(SE), p = as.numeric(p),
           BP = as.numeric(BP), Freq = as.numeric(Freq))]
  setcolorder(h, c("SNP", "Chr", "BP", "A1", "A2", "Freq", "Probe", "b", "SE", "p", "sym"))
  fwrite(h, out_tsv, sep = "\t")
  log_msg("输出 ", format(nrow(h), big.mark = ","), " 行 / ", uniqueN(h$sym), " 个基因 -> ",
          basename(out_tsv))
  rm(out, h, d); invisible(gc())
}

update_state("06c_extract_eqtlgen_targets", "DONE")
log_msg("=== 06c_extract_eqtlgen_targets 完成 ===")
