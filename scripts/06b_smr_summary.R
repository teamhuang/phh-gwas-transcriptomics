#!/usr/bin/env Rscript
# ============================================================
# 06b_smr_summary.R
# SMR/HEIDI 汇总 + 整合假设基因（不重跑 SMR）
#
# 用途：SMR 单结局约 1 小时，5 个结局串行需约 5 小时。
#       SMR 可安全并行（各自写独立 .smr），因此把「跑 SMR」与
#       「汇总 + 整合」拆开：本脚本只读已存在的 .smr 结果做汇总。
#
# 修正（2026-11-14）：
#   1. 只汇总「本次声明的结局」对应的 .smr 文件。
#      目录里残留的调试文件（如 smr_eqtlgen_test.smr）会让行数与 FDR 全错。
#   2. MR 证据：mr_sig 全部 FALSE（阴性）是真实结果，
#      不能退化成「把全部 MR 基因当显著」→ 否则人人 evidence_score=2。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({ library(data.table) })

set_seed()
c_dir <- ensure_dir(ROOT, CFG$paths$coloc)
cs_cfg <- CFG$coloc_smr

# ------------------------------------------------------------
# 0. 输入
# ------------------------------------------------------------
cand_files <- c(
  file.path(ROOT, CFG$paths$transcriptomics, "candidate_genes_deg.csv"),
  file.path(ROOT, CFG$paths$ml, "selected_genes.csv")
)
cand_all <- unique(unlist(lapply(cand_files[file.exists(cand_files)], function(f) fread(f)$gene)))
if (!length(cand_all)) cand_all <- c("AQP1", "AQP4", "SLC4A10", "KCNK4", "CLDN5",
                                    "AIF1", "GFAP", "TTR", "LTF", "NPR3")
cand_all <- toupper(cand_all)

outcome_smr <- list(
  hydrocephalus     = file.path(ROOT, CFG$paths$data, "finngen_R12_G6_HYDROCEPH.min.smr.tsv"),
  communicating_hc  = file.path(ROOT, CFG$paths$data, "finngen_R12_G6_HCCOMM.min.smr.tsv"),
  obstructive_hc    = file.path(ROOT, CFG$paths$data, "finngen_R12_G6_HCOBSTR.min.smr.tsv"),
  sah               = file.path(ROOT, CFG$paths$data, "finngen_R12_I9_SAH.min.smr.tsv"),
  ich               = file.path(ROOT, CFG$paths$data, "finngen_R12_I9_ICH.min.smr.tsv")
)
outcome_smr <- outcome_smr[file.exists(unlist(outcome_smr))]

# ------------------------------------------------------------
# 1. SMR 汇总
# ------------------------------------------------------------
smr_files <- file.path(c_dir, paste0("smr_", names(outcome_smr), ".smr"))
smr_files <- smr_files[file.exists(smr_files)]
if (!length(smr_files)) { log_warn("未找到任何 .smr 结果，SMR 汇总跳过") } else {
  log_msg("SMR 结果文件 ", length(smr_files), " 个: ",
          paste(sub("^smr_", "", sub("\\.smr$", "", basename(smr_files))), collapse = ", "))
  smr_dt <- rbindlist(lapply(smr_files, function(f) {
    d <- fread(f)
    d[, outcome := sub("^smr_", "", sub("\\.smr$", "", basename(f)))]
    d
  }), fill = TRUE)

  # probeID 是 ENSG —— 映射回 symbol
  map_file <- file.path(ROOT, CFG$paths$data, "eQTLGen_probe_symbol_map.csv")
  if (file.exists(map_file)) {
    mp <- fread(map_file)
    smr_dt <- merge(smr_dt, mp, by.x = "probeID", by.y = "probeID", all.x = TRUE)
  }

  # FDR 需在「每个结局内部」做 BH（5 个结局是独立的检验族）
  # 先按结局分组算 p_SMR 的 BH，再在全局再校正一次（保守做法）
  smr_dt[, fdr_within_outcome := p.adjust(p_SMR, "BH"), by = outcome]
  smr_dt[, fdr := p.adjust(p_SMR, "BH")]

  smr_dt[, pass := fdr < cs_cfg$smr$fdr & (is.na(p_HEIDI) | p_HEIDI > cs_cfg$smr$heidi_p)]
  smr_dt[, pass_within := fdr_within_outcome < cs_cfg$smr$fdr &
                     (is.na(p_HEIDI) | p_HEIDI > cs_cfg$smr$heidi_p)]

  fwrite(smr_dt, file.path(c_dir, "smr_heidi_summary.csv"))
  log_msg("SMR 汇总: ", nrow(smr_dt), " 行; 通过 FDR<", cs_cfg$smr$fdr,
          " 且 HEIDI>", cs_cfg$smr$heidi_p, ": ", sum(smr_dt$pass, na.rm = TRUE),
          "; 结局内 FDR 版本通过: ", sum(smr_dt$pass_within, na.rm = TRUE))

  # 逐结局小结（写入报告用）
  per_out <- smr_dt[, .(
    n_probe        = .N,
    min_p_SMR      = min(p_SMR, na.rm = TRUE),
    n_fdr_sig      = sum(fdr < cs_cfg$smr$fdr, na.rm = TRUE),
    n_fdr_sig_heidi_pass = sum(pass, na.rm = TRUE),
    n_within_fdr   = sum(fdr_within_outcome < cs_cfg$smr$fdr, na.rm = TRUE)
  ), by = outcome]
  fwrite(per_out, file.path(c_dir, "smr_summary_by_outcome.csv"))
  print(per_out)

  # 候选基因子集
  if (!is.null(smr_dt$gene_symbol))
    fwrite(smr_dt[gene_symbol %in% cand_all][order(p_SMR)],
           file.path(c_dir, "smr_candidate_genes.csv"))

  # FDR 显著但 HEIDI 不通过的（LD 驱动信号）——单独留档供讨论
  fwrite(smr_dt[fdr < cs_cfg$smr$fdr & !pass][order(p_SMR)],
         file.path(c_dir, "smr_fdr_sig_heidi_fail.csv"))
}

# ------------------------------------------------------------
# 2. 整合假设基因
# ------------------------------------------------------------
coloc_dt <- if (file.exists(file.path(c_dir, "coloc_results.csv")))
  fread(file.path(c_dir, "coloc_results.csv")) else data.table()

coloc_strong <- if (nrow(coloc_dt)) coloc_dt[verdict == "strong"]$gene else character(0)
coloc_sugg   <- if (nrow(coloc_dt)) coloc_dt[verdict == "suggestive"]$gene else character(0)

smr_pass <- if (exists("smr_dt")) {
  s <- smr_dt[pass == TRUE]
  if (!is.null(s$gene_symbol)) unique(s$gene_symbol) else character(0)
} else character(0)

# MR 证据（05 的主检验，BH-FDR 后仍显著的基因）
# 注意：mr_sig 全部为 FALSE（阴性）是真实结果，不能退化成「把全部 MR 基因当显著」
mr_sig_genes <- character(0)
mr_file2 <- file.path(ROOT, CFG$paths$mr, "mr_results_main_fdr.csv")
if (file.exists(mr_file2)) {
  mr2 <- fread(mr_file2)
  if ("mr_sig" %in% names(mr2)) {
    mr_sig_genes <- unique(toupper(as.character(mr2[mr_sig == TRUE]$gene)))
  } else if ("gene" %in% names(mr2) && "fdr" %in% names(mr2)) {
    mr_sig_genes <- unique(toupper(as.character(mr2[fdr < CFG$mr$fdr]$gene)))
  }
  log_msg("MR 主检验行数: ", nrow(mr2), "; FDR 显著基因: ", length(mr_sig_genes))
}

all_genes <- cand_all
hc <- data.table(gene = union(all_genes, union(coloc_strong, union(smr_pass, mr_sig_genes))))
hc[, coloc_strong := gene %in% coloc_strong]
hc[, coloc_suggestive := gene %in% coloc_sugg]
hc[, smr_pass := gene %in% smr_pass]
hc[, mr_sig := gene %in% mr_sig_genes]
# 证据权重：MR 显著是最强信号；共定位强证据次之；SMR/提示性共定位各 +1
hc[, evidence_score := mr_sig * 2 + coloc_strong * 2 + coloc_suggestive + smr_pass]
fwrite(hc[order(-evidence_score)], file.path(c_dir, "integrated_hypothesis.csv"))
log_msg("整合假设基因: ", nrow(hc), " (MR 显著 ", length(mr_sig_genes),
        ", 共定位强 ", length(coloc_strong), ", 共定位提示 ", length(coloc_sugg),
        ", SMR 通过 ", length(smr_pass),
        "; evidence_score>0: ", sum(hc$evidence_score > 0), ")")

update_state("06_coloc_smr", "DONE", paste(nrow(hc), "假设基因"))
log_msg("=== 06b_smr_summary 完成 ===")
