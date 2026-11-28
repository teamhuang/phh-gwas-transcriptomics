#!/usr/bin/env Rscript
# ============================================================
# test_pipeline.R — 快速冒烟测试：核心包加载 + 配置 + 关键文件
# ============================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

ok <- TRUE
pkgs <- c("TwoSampleMR","coloc","colocboost","susieR","MRPRESSO","MendelianRandomization",
          "forestploter","Seurat","harmony","DoubletFinder","WGCNA","limma","DESeq2",
          "clusterProfiler","GEOquery","AUCell","STRINGdb","yaml","glmnet","pROC","forestploter")
for (pk in pkgs) {
  ok_pkg <- requireNamespace(pk, quietly = TRUE)
  cat(sprintf("  %-24s %s\n", pk, ifelse(ok_pkg, "OK", "MISSING")))
  if (!ok_pkg) ok <- FALSE
}
cat("\n配置端点:\n")
for (n in names(CFG$genetic$outcome$endpoints))
  cat(sprintf("  %-20s %s\n", n, CFG$genetic$outcome$endpoints[[n]]))

files <- c("results/01_data/finngen_R12_manifest.tsv",
           "results/01_data/finngen_R12_G6_HYDROCEPH.gz",
           "results/01_data/finngen_R12_I9_SAH.gz",
           "results/01_data/finngen_R12_I9_ICH.gz",
           "results/01_data/SMR_EUR_ld.tar.gz",
           "external/smr-1.3.1-win-x86_64/smr-1.3.1-win.exe")
cat("\n数据文件:\n")
for (f in files) {
  ex <- file.exists(file.path(ROOT, f))
  cat(sprintf("  %-55s %s\n", f, ifelse(ex, "OK", "MISSING")))
  if (!ex) ok <- FALSE
}
cat(ifelse(ok, "\n=== 冒烟测试: 全部通过 ===\n", "\n=== 冒烟测试: 有缺失项 ===\n"))
