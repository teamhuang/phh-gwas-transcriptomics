#!/usr/bin/env Rscript
# ============================================================
# 00_ld.R — LD 工具（本机无 plink，改用 BEDMatrix 读 1000G EUR）
# 提供：
#   ld_init(path)              打开 BEDMatrix（延迟加载，全量 22.6M SNP × 503 样本）
#   ld_clump_local(snps, r2, kb)  基于本地基因型的贪心 clumping（按 P 从小到大）
#   ld_r2(snps)                返回两两 r² 矩阵
# 说明：BEDMatrix 的 colnames 形如 "rsID_A2"，A2 = BIM 第 6 列（minor/alt）。
#       基因型 0/1/2 对应该位点的 A1(=BIM col5) 计数；r² 为平方相关，与方向无关。
# ============================================================

suppressPackageStartupMessages(library(BEDMatrix))

LD_STATE <- new.env(parent = emptyenv())

# ---- 打开参考面板（只读元数据，不载入基因型）----
ld_init <- function(bed_prefix) {
  if (!is.null(LD_STATE$bm)) return(LD_STATE$bm)
  bed <- paste0(bed_prefix, ".bed")
  fam <- paste0(bed_prefix, ".fam")
  bim <- paste0(bed_prefix, ".bim")
  for (f in c(bed, fam, bim))
    if (!file.exists(f)) stop("LD 参考文件缺失: ", f)
  bm <- BEDMatrix(bed)          # 自动读取同名前 .fam / .bim
  LD_STATE$bm <- bm
  LD_STATE$snp <- sub("_.*$", "", colnames(bm))
  LD_STATE$bm
}

# ---- 位置索引（用于 cis 窗口筛选；BIM 第 3 列 = 位置，第 1 列 = 染色体）----
ld_init_bim <- function(bim_path) {
  if (!is.null(LD_STATE$pos)) return(LD_STATE$pos)
  b <- fread(bim_path, header = FALSE,
             col.names = c("chr", "snp", "cm", "pos", "a1", "a2"),
             showProgress = FALSE)
  LD_STATE$pos <- b
  b
}

# ---- 位置某组 SNP 的索引 ----
ld_index <- function(snps) {
  bm <- ld_init(LD_STATE$prefix)
  which(LD_STATE$snp %in% snps)
}

# ---- 两两 r²（仅对共有的、面板中存在的 SNP）----
ld_r2 <- function(snps, snps2 = NULL) {
  bm <- ld_init(LD_STATE$prefix)
  s2 <- if (is.null(snps2)) snps else snps2
  i1 <- which(LD_STATE$snp %in% snps)
  i2 <- which(LD_STATE$snp %in% s2)
  common <- intersect(snps, s2)
  if (length(common) < 2) return(matrix(NA_real_, 0, 0))
  # 重新按 common 顺序对齐
  i1 <- which(LD_STATE$snp[match(common, LD_STATE$snp)] %in% common)
  i1 <- match(common, LD_STATE$snp)
  i2 <- i1
  g <- bm[, i1, drop = FALSE]
  g <- matrix(as.numeric(g), nrow = nrow(g))
  r <- stats::cor(g)
  r^2
}

# ---- 贪心 clumping：按 P 升序保留，剔除与已保留 SNP r² > 阈值的 ----
ld_clump_local <- function(snps, pval, r2_thresh = 0.001, verbose = FALSE) {
  snps <- snps[!is.na(snps)]
  if (length(snps) == 0) return(snps)
  bm <- ld_init(LD_STATE$prefix)
  idx <- match(snps, LD_STATE$snp)
  ok <- !is.na(idx)
  if (!any(ok)) return(character(0))
  snps <- snps[ok]; idx <- idx[ok]
  pval <- pval[ok]
  ord <- order(pval, na.last = TRUE)
  snps <- snps[ord]; idx <- idx[ord]; pval <- pval[ord]

  keep <- logical(length(snps))
  keep[1] <- TRUE
  for (i in seq_along(snps)) {
    if (!keep[i]) next
    if (i == length(snps)) break
    cand <- which(!keep[(i + 1):length(snps)]) + i
    if (!length(cand)) break
    need <- cand[!(cand %in% which(keep))]
    if (!length(need)) break
    g1 <- as.numeric(bm[, idx[i]]); g2 <- as.numeric(bm[, idx[need]])
    m <- !is.na(g1) & !is.na(g2)
    r2v <- rep(NA_real_, length(need))
    if (any(m)) {
      cc <- stats::cor(g1[m], g2[m, drop = FALSE])
      r2v <- as.numeric(cc[1, ])^2
    }
    drop_idx <- need[!is.na(r2v) & r2v > r2_thresh]
    if (length(drop_idx)) keep[drop_idx] <- FALSE
  }
  if (verbose)
    message(sprintf("  LD clumping: %d → %d (r² > %g)", length(snps), sum(keep), r2_thresh))
  snps[keep]
}
