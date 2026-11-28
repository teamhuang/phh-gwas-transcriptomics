#!/usr/bin/env Rscript
# ============================================================
# 公共工具函数：日志、目录、配置加载、种子、HTTP 下载（含重试）
# ============================================================

suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
})

PROJ <- normalizePath(file.path(dirname(sys.frame(1)$ofile %||% "."), ".."), mustWork = FALSE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# ---- 项目根定位（脚本可能从任意 cwd 调用）----
get_proj_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  if (length(fa) > 0) {
    script <- normalizePath(sub("^--file=", "", fa[1]), mustWork = FALSE)
    return(normalizePath(file.path(dirname(script), ".."), mustWork = FALSE))
  }
  return(getwd())
}

ROOT <- get_proj_root()
setwd(ROOT)

# ---- 配置 ----
CFG <- yaml::read_yaml(file.path(ROOT, "config", "config.yaml"))

# ---- 日志 ----
log_dir <- file.path(ROOT, CFG$paths$logs)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
LOG_FILE <- file.path(log_dir, paste0(format(Sys.time(), "%Y%m%d"), "_run.log"))

log_msg <- function(..., level = "INFO") {
  # 注意：log_msg 把 ... 透传给 paste0，而 paste0 自己也有 collapse 形参。
  # 若这里写成 paste0(..., collapse = "")，调用方若也传了 collapse=
  # （如 list.files(...)[1:5], collapse = ", "）就会「collapse 有多个对应实参」报错。
  # 分两步：先 paste0(...) 让调用方的 collapse 正常生效，再把结果拼成单串。
  body <- paste0(...)
  body <- paste(body, collapse = "")
  msg <- sprintf("[%s] [%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level, body)
  message(msg)
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

log_err <- function(...) log_msg(..., level = "ERROR")
log_warn <- function(...) log_msg(..., level = "WARN")

# ---- 输出目录 ----
ensure_dir <- function(...) {
  d <- file.path(...)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

# ---- 种子 ----
set_seed <- function() set.seed(CFG$global$seed)

# ---- 带重试的下载 ----
download_retry <- function(url, destfile, tries = 3, quiet = FALSE, timeout = 600,
                           expected_size = NULL) {
  # 已存在且（若给出 expected_size）大小匹配才跳过
  if (file.exists(destfile) && file.size(destfile) > 0 &&
      (is.null(expected_size) || file.size(destfile) == expected_size)) {
    log_msg("已存在，跳过下载: ", destfile)
    return(TRUE)
  }
  if (file.exists(destfile) && !is.null(expected_size) && file.size(destfile) != expected_size) {
    log_warn("文件不完整 (", file.size(destfile), " / ", expected_size, ")，重新下载")
    unlink(destfile)
  }
  ensure_dir(dirname(destfile))
  for (i in seq_len(tries)) {
    ok <- tryCatch({
      options(timeout = timeout)
      download.file(url, destfile, mode = "wb", quiet = quiet, method = "libcurl")
      file.exists(destfile) && file.size(destfile) > 0
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) {
      log_msg("下载成功: ", basename(destfile))
      return(TRUE)
    }
    log_warn("下载失败 (", i, "/", tries, "): ", url)
    Sys.sleep(3)
  }
  # 记录手动下载地址
  cat(url, "\t", destfile, "\n",
      file = file.path(ROOT, CFG$paths$logs, "download_fallback_urls.txt"), append = TRUE)
  FALSE
}

# ---- 管道阶段状态 ----
state_file <- file.path(ROOT, "logs", "pipeline_state.csv")
update_state <- function(stage, status, note = "") {
  df <- data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                   stage = stage, status = status, note = note)
  if (file.exists(state_file)) fwrite(df, state_file, append = TRUE)
  else fwrite(df, state_file)
}

# ---- 检查必需包 ----
require_pkgs <- function(pkgs, from_cran = character(), from_bioc = character(),
                         from_gh = list()) {
  missing <- pkgs[!vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE), logical(1))]
  if (length(missing) == 0) return(invisible(TRUE))
  stop("缺少包: ", paste(missing, collapse = ", "),
       "\n请运行 scripts/install_packages.R 补装")
}

# ---- 基因 symbol 规范化辅助 ----
upper_sym <- function(x) toupper(trimws(as.character(x)))
