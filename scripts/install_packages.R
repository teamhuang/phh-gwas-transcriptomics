#!/usr/bin/env Rscript
# ============================================================
# 安装所有依赖包（一次运行；已装的跳过）
# 适配本机：R 4.6.1 UCRT, R_LIBS_USER = D:/R/library
# ============================================================

options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/",
                  BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor/"))

cran_pkgs <- c(
  "yaml", "data.table", "ggplot2", "dplyr", "tidyr", "stringr",
  "glmnet", "randomForest", "e1071", "pROC", "caret",
  "matrixStats", "matrixModels", "forestploter", "openxlsx", "writexl",
  "ggvenn", "VennDiagram", "patchwork", "cowplot", "RColorBrewer",
  "coloc", "MendelianRandomization", "jsonlite", "msigdbr", "doParallel"
)

bioc_pkgs <- c(
  "GEOquery", "limma", "DESeq2", "WGCNA", "clusterProfiler", "org.Hs.eg.db",
  "ReactomePA", "fgsea", "enrichplot", "GSVA", "AUCell", "Seurat",
  "SingleR", "celldex", "harmony", "DoubletFinder", "STRINGdb",
  "zellkonverter", "BiocManager"
)

gh_pkgs <- c(
  "MRCIEU/TwoSampleMR",
  "rondolab/MR-PRESSO",
  "StatFunGen/colocboost",
  "chris-mcginnis-ucsf/DoubletFinder"
)

install_missing <- function(pkgs, installer) {
  miss <- pkgs[!vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE), logical(1))]
  for (p in miss) {
    message(">>> 安装 ", p)
    try(installer(p), silent = TRUE)
    cat(p, requireNamespace(p, quietly = TRUE), "\n")
  }
}

install_missing(cran_pkgs, function(p) install.packages(p))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
install_missing(bioc_pkgs, function(p) BiocManager::install(p, ask = FALSE, update = FALSE))
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
for (gh in gh_pkgs) {
  pkg <- basename(sub(".*=", "", gh))
  if (!requireNamespace(pkg, quietly = TRUE)) {
    try(devtools::install_github(gh), silent = TRUE)
  }
}
message("=== 依赖检查完成 ===")
