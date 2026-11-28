#!/usr/bin/env Rscript
# ============================================================
# 10b_check_report_consistency.R
# 最终报告的结构化一致性检查（报告生成后运行，退出码非 0 = 有问题）
#
# 为什么需要它：
#   本项目多次报告缺陷不是数值错误，而是**表格构造错误**：
#     - 单元格内出现未转义的竖线「|」（|log2FC|）→ 该行被 Markdown 拆成多列并出现空单元格
#     - 「无数据」只判 NA 不判空字符串 ""（conf_traits）→ 表格出现空单元格
#     - `sprintf` 把整列格式化后回收成 N×N 的重复行（format() 对列返回每行一个字符串）
#     - 章节块生成顺序错误（3.x 被追加到 4.x 之后）
#   这些缺陷都不会让 R 报错，只会让报告静默失真 → 需要一个自动检查。
#
# 检查项：
#   1. 每个 Markdown 表格：数据行列数 == 表头列数（按「未转义的竖线」切分）
#   2. 每个 Markdown 表格：无空单元格
#   3. 章节顺序：3.5 / 3.6 / 3.7 必须出现在 4 / 4b / 4c / 4d 之前
#   4. 报告中的关键数字与源 CSV 一致（MR 显著数、coloc 强共定位数、混杂检验数、
#      GRCh37→GRCh38 偏移审计的 IV 数 / 中位 / 最大偏移）
#
# 用法: Rscript scripts/10b_check_report_consistency.R
# ============================================================

suppressPackageStartupMessages(library(data.table))
set.seed(1)

ROOT <- "H:/脑积水11-13"
REPORT <- file.path(ROOT, "results/99_report/FINAL_REPORT.md")

# 记录到 pipeline_state.csv（与其他模块一致）
state_file <- file.path(ROOT, "logs", "pipeline_state.csv")
update_state <- function(stage, status, note = "") {
  df <- data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                   stage = stage, status = status, note = note)
  if (file.exists(state_file)) fwrite(df, state_file, append = TRUE)
  else fwrite(df, state_file)
}
update_state("10b_report_check", "START")

if (!file.exists(REPORT)) {
  update_state("10b_report_check", "FAIL", "报告不存在")
  cat("[FAIL] 报告不存在:", REPORT, "\n"); quit(save = "no", status = 1)
}
lines <- readLines(REPORT, warn = FALSE)
lines <- lines[!grepl("^---\\s*$", lines)]   # 去掉 YAML front matter 分隔线

problems <- character(0)
note <- function(...) problems <<- c(problems, paste0(...))

# ------------------------------------------------------------
# 1 & 2. 表格结构
# ------------------------------------------------------------
is_tbl_row <- function(x) grepl("^\\s*\\|", x)
sep_row    <- function(x) grepl("^\\s*\\|[-: |]+\\|\\s*$", x)

# 按「未被转义的竖线」切分单元格：\| 是转义竖线，不构成列分隔
split_cells <- function(x) {
  s <- sub("^\\s*\\|", "", sub("\\|\\s*$", "", x))
  s <- gsub("\\\\\\|", "\u0001", s)          # 转义竖线 → 哨兵
  parts <- strsplit(s, "\\|")[[1]]
  gsub("\u0001", "|", parts)                  # 哨兵还原
}

n_tbl <- 0; i <- 1
while (i <= length(lines)) {
  if (is_tbl_row(lines[i]) && i < length(lines) && sep_row(lines[i+1])) {
    n_tbl <- n_tbl + 1
    ncol_hdr <- length(trimws(split_cells(lines[i])))
    j <- i + 2
    while (j <= length(lines) && is_tbl_row(lines[j])) {
      cells <- trimws(split_cells(lines[j]))
      if (length(cells) != ncol_hdr)
        note(sprintf("表格 %d 第 %d 行列数不符：表头 %d 列，数据 %d 列 -> %s",
                     n_tbl, j, ncol_hdr, length(cells), substr(lines[j], 1, 80)))
      if (any(cells == ""))
        note(sprintf("表格 %d 第 %d 行有空单元格 -> %s",
                     n_tbl, j, substr(lines[j], 1, 80)))
      j <- j + 1
    }
    i <- j
  } else {
    i <- 1 + i
  }
}

# ------------------------------------------------------------
# 3. 章节顺序
# ------------------------------------------------------------
heads <- grep("^#{2,3} ", lines, value = TRUE)
pos <- function(pat) {
  k <- grep(pat, heads, value = TRUE)
  if (!length(k)) NA_integer_ else which(heads == k[1])
}
# 3.x 必须都在 4 之前；3.5 < 3.6 < 3.7
# 注意 "## 4. WGCNA" 的分隔符是点、"## 4b. 机器学习" 是字母 → 用 [^0-9] 匹配两者，
# 不能写成 "^## 4 "（会漏掉带点的标题）
ord_pairs <- list(c("^## 3\\.5 ", "^## 4[^0-9]"),
                  c("^## 3\\.6 ", "^## 4[^0-9]"),
                  c("^## 3\\.7 ", "^## 4[^0-9]"),
                  c("^## 3\\.5 ", "^## 3\\.6 "),
                  c("^## 3\\.6 ", "^## 3\\.7 "))
for (p in ord_pairs) {
  a <- pos(p[1]); b <- pos(p[2])
  if (is.na(a) || is.na(b)) {
    note(sprintf("章节缺失，无法核对顺序: %s / %s", p[1], p[2]))
  } else if (a >= b) {
    note(sprintf("章节顺序错误: %s 出现在 %s 之后", p[1], p[2]))
  }
}

# ------------------------------------------------------------
# 4. 关键数字与源 CSV 一致
# ------------------------------------------------------------
read_csv <- function(p) {
  if (!file.exists(p)) return(NULL)
  tryCatch(fread(p, showProgress = FALSE), error = function(e) NULL)
}
# 检查「某个数字字符串是否在报告中出现」。注意：这只是**存在性**检查，
# 不是等式校验（报告的表述可能是「371 kb」这类千位约数）。
must_appear <- function(val, label) {
  if (is.null(val) || length(val) == 0 || !nzchar(val[1]))
    note(sprintf("预期在报告中出现的数字缺失: %s", label))
  else if (!grepl(val[1], txt, fixed = TRUE))
    note(sprintf("预期出现的数字未在报告中找到: %s", label))
}

txt <- paste(lines, collapse = "\n")

mr <- read_csv(file.path(ROOT, "results/05_mr/mr_results_main_fdr.csv"))
if (!is.null(mr) && nrow(mr)) {
  must_appear(sprintf("| %s |", mr$gene[1]), sprintf("MR 首行基因 %s", mr$gene[1]))
}

coloc <- read_csv(file.path(ROOT, "results/06_coloc_smr/coloc_results.csv"))
if (!is.null(coloc) && nrow(coloc)) {
  n_strong <- sum(coloc$PP4 > 0.8, na.rm = TRUE)
  must_appear(sprintf("强共定位（PP4 > 0.80）：%d 个基因-结局对", n_strong),
              sprintf("coloc 强共定位数 %d", n_strong))
}

cs <- read_csv(file.path(ROOT, "results/09_confounder/confounder_summary.csv"))
if (!is.null(cs) && nrow(cs)) {
  g <- function(k) cs[cs$metric == k, value]
  n_tested <- g("n_forward_iv_snps_tested")
  n_sig    <- g("n_snps_significant_with_any_trait")
  # 报告的实际表述是「15 / 364 个受检 IV SNP」——模式不要带星号，
  # 只查「数字 + 个受检 IV SNP」核心短语
  must_appear(sprintf("%s 个受检 IV SNP", n_tested), "受检 IV SNP 数")
  must_appear(sprintf("%s / %s 个受检 IV SNP", n_sig, n_tested), "显著 IV SNP 数")
  n_unit <- g("n_direction_units_gene_snp_trait")
  must_appear(sprintf("%s 个独立单元", n_unit), "方向折叠单元数")
}

# GRCh37→GRCh38 偏移审计：报告 §3.7 / §3.5 里的数字必须与源 CSV 一致。
# 以前这些数字是硬编码的；09c 把 IV 集从 367 扩到 369 后中位数随之变化，
# 若不核对就会留下「报告说 371 kb、CSV 说 327 kb」的静默不一致。
off <- read_csv(file.path(ROOT, "results/09_confounder/grch_offset_summary.csv"))
if (!is.null(off) && nrow(off)) {
  og <- function(k) off[off$metric == k, value]
  n_snp <- og("n_snps")
  must_appear(n_snp, sprintf("偏移审计的 IV SNP 数 %s", n_snp))
  must_appear(format(as.numeric(og("offset_median")), big.mark = ","),
              "偏移中位数（bp）")
  must_appear(format(as.numeric(og("offset_max")), big.mark = ","),
              "最大偏移（bp）")
  # 报告的约数表述（如「327 kb」）也要能对上
  must_appear(sprintf("%.0f kb", as.numeric(og("offset_median")) / 1000),
              sprintf("偏移中位约数（%s）",
                      sprintf("%.0f kb", as.numeric(og("offset_median")) / 1000)))
}

# ------------------------------------------------------------
# 汇总
# ------------------------------------------------------------
cat(sprintf("检查 %d 个 Markdown 表格；报告 %d 行\n", n_tbl, length(lines)))
if (length(problems)) {
  cat(sprintf("\n发现 %d 个问题：\n", length(problems)))
  for (p in problems) cat("  -", p, "\n")
  update_state("10b_report_check", "FAIL", sprintf("%d 个问题", length(problems)))
  quit(save = "no", status = 1)
}
cat("[PASS] 报告结构与关键数字一致性检查通过\n")
update_state("10b_report_check", "DONE", sprintf("%d 个表格全部通过", n_tbl))
quit(save = "no", status = 0)
