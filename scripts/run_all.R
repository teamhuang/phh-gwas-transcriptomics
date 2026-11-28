#!/usr/bin/env Rscript
# ============================================================
# run_all.R — 主控：按序运行各模块，记录 pipeline_state.csv
# 用法: Rscript scripts/run_all.R [stage]   stage 缺省 = all
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

stage <- commandArgs(trailingOnly = TRUE)
stage <- if (length(stage) >= 1 && !is.na(stage[1]) && nzchar(stage[1])) stage[1] else "all"
RSCRIPT <- file.path(R.home("bin"), "Rscript")
PY <- "python"
# 从 R 调 bash 会命中 C:\Windows\System32\bash.exe（= WSL），在本机必然报错。
# 必须显式指向 Git for Windows 自带的 bash。
GIT_BASH <- c("C:/Program Files/Git/bin/bash.exe",
              "C:/Program Files (x86)/Git/bin/bash.exe")
GIT_BASH <- GIT_BASH[file.exists(GIT_BASH)][1]

run_r <- function(script) {
  log_msg(">>> 运行 ", script)
  r <- system2(RSCRIPT, file.path(ROOT, "scripts", script), stdout = "", stderr = "")
  if (r != 0) log_err(script, " 退出码 ", r) else log_msg(script, " 完成")
  invisible(r == 0)
}
run_py <- function(script, args = character(0)) {
  log_msg(">>> 运行 ", script)
  r <- system2(PY, c(file.path(ROOT, "scripts", script), args), stdout = "", stderr = "")
  if (r != 0) log_err(script, " 退出码 ", r) else log_msg(script, " 完成")
  invisible(r == 0)
}
run_sh <- function(script, args = character(0)) {
  if (is.na(GIT_BASH)) {
    log_err("找不到 Git bash，无法运行 ", script, "（WSL bash 不可用）")
    return(invisible(FALSE))
  }
  log_msg(">>> 运行 ", script)
  r <- system2(GIT_BASH, c(file.path(ROOT, "scripts", script), args), stdout = "", stderr = "")
  if (r != 0) log_err(script, " 退出码 ", r) else log_msg(script, " 完成")
  invisible(r == 0)
}

stages <- c(
  download = function() run_r("01_download_data.R"),
  # 01b：从 .gz 生成 .tsv（MR 读）/ .min.smr.tsv（SMR 读）。
  # 05 / 05b / 06 全部依赖这两个文件——原先 run_all 从不跑 01b，
  # 于是在没有这些产物的机器上 `run_all.R all` 会在 05 阶段停住。
  prepare_gwas = function() run_r("01b_prepare_gwas.R"),
  transcriptomics = function() run_r("02_geo_transcriptomics.R"),
  wgcna = function() run_r("03_wgcna_enrich.R"),
  ml = function() run_r("04_ml_features.R"),
  mr = function() run_r("05_cis_mr.R"),
  # 反向 MR：需先 prepare（提取 BESD 全量汇总统计）再跑主分析
  mr_prepare_reverse = function() run_r("05b_prepare_reverse.R"),
  mr_reverse = function() run_r("05b_reverse_mr.R"),
  coloc = function() run_r("06_coloc_smr.R"),
  # SMR 汇总 + 整合（不重跑 SMR，可单独重跑）
  coloc_summary = function() run_r("06b_smr_summary.R"),
  # 脑组织 eQTL 独立验证（06c）——三步，顺序不可颠倒：
  #   ① 06c_fetch_gtex_gene_anchors.py  抓 GRCh38 TSS（row group 选择的坐标系依据）
  #   ② 06c_extract_eqtlcat_brain.py    逐脑区远程提取 eQTL Catalogue 全量统计
  #   ③ 06c_extract_eqtlgen_targets.R   抽 eQTLGen 全量记录作「全血·未筛选」基线
  brain_anchors = function() run_py("06c_fetch_gtex_gene_anchors.py"),
  brain_extract = function() {
    qtd <- c("QTD000146", "QTD000151", "QTD000156", "QTD000161", "QTD000166",
             "QTD000171", "QTD000176", "QTD000181", "QTD000186", "QTD000191",
             "QTD000196", "QTD000201", "QTD000206")
    tis <- c("amygdala", "anterior_cingulate_cortex", "caudate_basal_ganglia",
             "cerebellum", "cerebellum_hemisphere", "cortex",
             "dorsolateral_prefrontal_cortex", "hippocampus", "hypothalamus",
             "nucleus_accumbens", "putamen_basal_ganglia", "spinal_cord",
             "substantia_nigra")
    ok <- TRUE
    for (i in seq_along(qtd)) ok <- run_py("06c_extract_eqtlcat_brain.py",
                                           c(qtd[i], tis[i])) && ok
    invisible(ok)
  },
  brain_eQtl = function() run_r("06c_extract_eqtlgen_targets.R"),
  # 脑区方向性复制 + 共定位复核（依赖上面已提取的 <QTD>.csv）
  brain_validation = function() run_r("06c_gtex_brain_validation.R"),
  singlecell = function() run_r("07_singlecell.R"),
  # IV 混杂检验：PhenoScanner 不可达 → 用 FinnGen R12 同源汇总统计替代。
  # 需先下载 17 个混杂表型（13 GB，幂等；已存在则跳过）。
  confounder_download = function() run_sh("09_confounder_download.sh", "4"),
  confounder = function() run_r("09_confounder_check.R"),
  # 生成 IV SNP 的 GRCh37 位置表（09c）—— 09b 的输入。
  # 该文件此前没有任何脚本生产（会话中手工生成），干净环境下 09b 必失败。
  iv_positions = function() run_r("09c_prepare_iv_positions.R"),
  # GRCh37→GRCh38 位置偏移审计（09b）：量化「必须按 rsID 匹配」的必要性
  grch_offset = function() run_r("09b_grch_offset_audit.R"),
  drug = function() run_py("08_drug_docking.py"),
  report = function() run_r("10_final_report.R"),
  # 报告结构一致性检查（10b）：表格列数/空单元格/章节顺序/关键数字
  report_check = function() run_r("10b_check_report_consistency.R")
)

if (stage == "all") {
  for (s in names(stages)) {
    log_msg("========== 阶段: ", s, " ==========")
    tryCatch(stages[[s]](), error = function(e) log_err("阶段 ", s, " 异常: ", conditionMessage(e)))
  }
} else if (stage %in% names(stages)) {
  stages[[stage]]()
} else {
  stop("未知阶段: ", stage, "。可用: ", paste(names(stages), collapse = ", "))
}
log_msg("=== run_all 结束 ===")
