#!/usr/bin/env Rscript
# ============================================================
# 13b_independent_direction.R — WP3: 关键位点方向复制（bim 桥梁）
#
# 背景：Sakaue 系列（GCST90018xxx）的 variant_id 列全为 NA（实测 0 行含
#   rsID）→ 无法按 rsID 匹配。改用 **chr+pos+alleles 三元组** 经本地
#   1000G bim（GRCh37，与 Sakaue 同 genome build）桥接到 rsID。
#   注意：bim 是 LD 面板子集（22.6M/原始 GWAS 阵列的 SNV），若某 SNV 不在
#   面板 → 该点标记 not_evaluable（不当作反向证据）。
#
# 方法（预注册）：
#   1. 对每个 (源, SNP) 在源文件中取 chr+pos+EA/NEA+beta+p；
#   2. 在 FinnGen 同结局取同 SNP 的 alt+beta+p；
#   3. EA 对齐：独立源 EA == FinnGen ref → beta 取负；否则不变（还处理
#      互补链：EA 等于互补碱基时同样归一到 alt 方向简化为 sign 记录）；
#   4. same_direction = sign(独立 beta) == sign(FinnGen beta)；
#   5. 一致性 = 按 (源, SNP) 汇总；分级 strong/partial/not_supported/
#      not_evaluable 按预注册标准（见 13_wp3 头注释）。
# ============================================================

suppressPackageStartupMessages({ library(data.table) })

ROOT <- "H:/脑积水11-13"
gwas_dir <- file.path(ROOT, "results", "01_data", "independent_gwas")
val_dir <- file.path(ROOT, "results", "12_independent_validation")
dir.create(val_dir, showWarnings = FALSE, recursive = TRUE)

# ---- bim 桥梁（chr16/22 子集；已预抽取）----
bim <- fread(file.path(gwas_dir, "g1000_eur_chr16_22.bim"),
             header = FALSE, sep = "\t",
             col.names = c("chr", "snp", "pos", "a1", "a2"))
log_msg2 <- function(...) message(sprintf("[WP3-dir] %s", paste0(...)))

# 关键位点：WP2 的两个核心位点 + 混杂检验关键 IV + TOMM22 单 IV
KEY <- data.table(
  chr = c(rep("16", 5), rep("22", 4)),
  snp = c("rs59347518", "rs66685023", "rs6564261", "rs11639783", "rs11149831",
          "rs139858", "rs5756819", "rs139843", "rs4820308"),
  finngen_outcome = c(rep("I9_SAH", 5), rep("G6_HYDROCEPH", 4)),
  # 源结局匹配：chr16 位点有 SAH 源可验证；chr22 位点属脑积水结局，
  # SAH 源与它表型不匹配 → 只做"表型不适用"标注，不当反向证据。
  source_outcome = c(rep("SAH", 5), rep("phenotype_mismatch", 4)))
stopifnot(nrow(KEY) == 9L)

# 位置从 bim 取（GRCh37，与源文件同 build）
KEY[, pos := bim$pos[match(snp, bim$snp)]]
log_msg2("关键位点: ", KEY[, .N], " 个, 全部有位置: ", !any(is.na(KEY$pos)))

# rs139858 bim pos=38293623，但源窗口上限 39176216 ✓；rs5756819=38188195 ✓
log_msg2("pos 表: ", paste(KEY$snp, KEY$pos, sep = "=", collapse = ", "))

SOURCES <- c(SAH_UKB_BBJ = "GCST90018923_buildGRCh37.tsv.gz",
             SAH_BBJ     = "GCST90018703_buildGRCh37.tsv.gz")
# ICH 源（用于 chr16 的 ICH 结局参照——chr16 位点为 SAH 特异，ICH 预期阴性）
SOURCES_ICH <- c(ICH_BBJ = "GCST90018650_buildGRCh37.tsv.gz")
# Larsson ICH（含 FinnGen，方向对照）
SOURCES_LARSSON <- c(ICH_LARSSON = "Meta_ICH_chr16_all.tsv")

# ---- FinnGen 参考值（alt 方向的 beta/p）----
# ⚠ 形参名 snp 会被 data.table 的 [ ] 优先解析为列 → d[snp == snp] 恒为全表。
#   这是 README 记录的「data.table [ 优先解析同名列」坑。用别名形参 + 列引用。
read_fin <- function(outcome, want_snp) {
  f <- file.path(ROOT, "results", "01_data", paste0("finngen_R12_", outcome, ".tsv"))
  d <- fread(f, sep = "\t", select = c("snp", "ref", "alt", "beta", "sebeta", "pval"))
  r <- d[get("snp") == want_snp]
  if (!nrow(r)) return(NULL)
  list(EA = r$alt[1], ref = r$ref[1], Beta = r$beta[1], P = r$pval[1],
       SE = r$sebeta[1])
}

# ---- 逐行扫描源文件，取目标位置行 ----
extract_rows <- function(file_path, gz, want_chr, want_pos) {
  # want_* 为向量（同一源一次性抽取）
  if (gz) con <- gzfile(file_path, "rt") else con <- file(file_path, "rt")
  on.exit(close(con))
  out <- list(); k <- 0L
  # 8192k 缓冲加速大文件顺序读
  repeat {
    lines <- readLines(con, n = 500000L, warn = FALSE)
    if (!length(lines)) break
    parts <- strsplit(lines, "\t", fixed = TRUE)
    ch <- vapply(parts, function(p) p[1], "")
    body <- ch == want_chr
    if (!any(body)) next
    pp <- parts[body]
    pos <- as.integer(sapply(pp, function(p) if (length(p) >= 2L) p[2] else NA_character_))
    keep <- pos %in% want_pos
    if (any(keep)) {
      k <- k + 1L
      out[[k]] <- data.table(raw = vapply(pp[keep], paste, character(1), collapse = "\t"))
    }
  }
  if (!length(out)) return(data.table(SNP = character(), chr = character(), pos = integer(),
                                     EA = character(), NEA = character(), EAF = numeric(),
                                     Beta = numeric(), StdErr = numeric(), Pvalue = numeric()))
  raw <- unique(unlist(out, use.names = FALSE))
  fields <- strsplit(raw, "\t", fixed = TRUE)
  gf <- function(i) vapply(fields, function(p) if (length(p) >= i) p[i] else "", "")
  if (nzchar(gf(1)[1]) && !grepl("^\\d+$", gf(1)[1])) { # 含表头
    hdr <- which(gf(1) == "chromosome")
    if (length(hdr)) {
      fields <- fields[-hdr]
      gf <- function(i) vapply(fields, function(p) if (length(p) >= i) p[i] else "", "")
    }
  }
  data.table(chr = gf(1), pos = as.integer(gf(2)), EA = gf(3), NEA = gf(4),
             EAF = as.numeric(gf(5)), Beta = as.numeric(gf(6)),
             StdErr = as.numeric(gf(7)), Pvalue = as.numeric(gf(8))) ->
  dt
  # 同位置唯一化（Sakaue 中同 chr:pos 一般唯一；若多行保留 p 最小者）
  dt[order(chr, pos, Pvalue)][, .SD[1], by = .(chr, pos)]
}

# ---- 逐源 × 逐位点 ----
dir_rows <- list(); k <- 0L

run_source <- function(src_name, file, gz, source_outcome) {
  for (i in seq_len(nrow(KEY))) {
    # 跳过表型不匹配位点（chr22 脑积水位点 vs SAH 源）
    if (KEY$source_outcome[i] != "SAH") next
    want_snp <- KEY$snp[i]
    fp <- file.path(gwas_dir, file)
    if (!file.exists(fp)) { log_msg2("缺失 ", file); next }
    d <- extract_rows(fp, gz, KEY$chr[i], KEY$pos[i])
    r <- d[get("chr") == KEY$chr[i] & get("pos") == KEY$pos[i] & nzchar(get("EA"))]
    if (!nrow(r)) {
      k <<- k + 1L
      dir_rows[[k]] <<- data.table(
        source = src_name, snp = want_snp, outcome = KEY$finngen_outcome[i],
        source_outcome = source_outcome, indep_EA = NA_character_,
        indep_beta = NA_real_, indep_p = NA_real_, indep_se = NA_real_,
        fin_EA = NA_character_, fin_beta = NA_real_, fin_p = NA_real_, fin_se = NA_real_,
        ea_alignment = "not_found", same_direction = NA,
        verdict = "not_evaluable",
        independence = src_name)
      next
    }
    r <- r[1]
    fin <- read_fin(KEY$finngen_outcome[i], want_snp)
    if (is.null(fin)) {
      k <<- k + 1L
      dir_rows[[k]] <<- data.table(
        source = src_name, snp = want_snp, outcome = KEY$finngen_outcome[i],
        source_outcome = source_outcome, indep_EA = r$EA, indep_beta = r$Beta,
        indep_p = r$Pvalue, indep_se = r$StdErr, fin_EA = NA_character_,
        fin_beta = NA_real_, fin_p = NA_real_, fin_se = NA_real_,
        ea_alignment = "fin_missing", same_direction = NA,
        verdict = "not_evaluable", independence = src_name)
      next
    }
    # EA 对齐到 FinnGen alt 方向（取第一行；Sakaue 中同位置唯一）
    r <- r[1]
    ea_i <- toupper(r$EA)[1]; ref_i <- toupper(r$NEA)[1]
    alt_f <- toupper(fin$EA)[1]; ref_f <- toupper(fin$ref)[1]
    beta_i <- as.numeric(r$Beta)[1]; se_i <- as.numeric(r$StdErr)[1]
    pv <- as.numeric(r$Pvalue)[1]
    compLUT <- setNames(c("T", "A", "G", "C"), c("A", "T", "C", "G"))
    cmp_alt_f <- unname(compLUT[alt_f])
    b_aligned <- if (identical(ea_i, alt_f)) beta_i
                 else if (identical(ea_i, cmp_alt_f)) beta_i
                 else -beta_i
    align <- if (identical(ea_i, alt_f) && identical(ref_i, ref_f)) "EA==alt"
             else if (identical(ea_i, cmp_alt_f)) "complement_alt"
             else if (identical(ea_i, ref_f)) "EA==ref(flipped)" else "other"
    same <- isTRUE(all.equal(sign(b_aligned), sign(fin$Beta)))
    verdict <- if (!same) "not_supported" else
      if (!is.na(pv) && pv < 5e-8) "strong_support" else "partial_support"
    k <<- k + 1L
    dir_rows[[k]] <<- data.table(
      source = src_name, snp = want_snp, outcome = KEY$finngen_outcome[i],
      source_outcome = source_outcome, indep_EA = ea_i, indep_beta = beta_i,
      indep_p = pv, indep_se = se_i,
      fin_EA = fin$EA, fin_beta = fin$Beta, fin_p = fin$P, fin_se = fin$SE,
      ea_alignment = align, same_direction = same,
      verdict = verdict, independence = src_name)
  }
}

log_msg2("--- SAH 源（UKB+BBJ / BBJ）---")
run_source("SAH_UKB_BBJ", "GCST90018923_buildGRCh37.tsv.gz", TRUE, "SAH")
run_source("SAH_BBJ", "GCST90018703_buildGRCh37.tsv.gz", TRUE, "SAH")

log_msg2("--- Larsson ICH（有 rsID 列，单独路径）---")
read_fin_larsson <- function() {
  # Meta_ICH: SNP EA NEA EAF FreqSE Beta StdErr Pvalue Direction HetISq HetChiSq
  #           HetDf HetPVal chr pos （chr 为数值，pos 为 GRCh37）
  f <- file.path(gwas_dir, "Meta_ICH_chr16_all.tsv")
  g <- fread(f, sep = "\t", showProgress = FALSE,
             colClasses = c(SNP = "character", EA = "character"))
  g
}
garsson <- read_fin_larsson()
append_larsson <- function(i) {
  want_snp <- KEY$snp[i]
  gt_snp <- KEY$pos[i]
  r <- garsson[garsson$SNP == want_snp & garsson$pos == gt_snp]
  fin <- read_fin(KEY$finngen_outcome[i], want_snp)
  if (!nrow(r) || is.null(fin)) {
    k <<- k + 1L
    dir_rows[[k]] <<- data.table(
      source = "ICH_LARSSON", snp = want_snp, outcome = KEY$finngen_outcome[i],
      source_outcome = "ICH", indep_EA = NA_character_, indep_beta = NA_real_,
      indep_p = NA_real_, indep_se = NA_real_, fin_EA = NA_character_,
      fin_beta = NA_real_, fin_p = NA_real_, fin_se = NA_real_,
      ea_alignment = "not_found",
      same_direction = NA, verdict = "not_evaluable",
      independence = "low (FinnGen participates in meta)")
  } else {
    r <- r[1]
    ea_i <- toupper(r$EA)[1]; beta_i <- as.numeric(r$Beta)[1]
    pv <- as.numeric(r$Pvalue)[1]; se_i <- as.numeric(r$StdErr)[1]
    alt_f <- toupper(fin$EA)[1]
    b_aligned <- if (identical(ea_i, alt_f)) beta_i else -beta_i
    same <- isTRUE(all.equal(sign(b_aligned), sign(fin$Beta)))
    k <<- k + 1L
    dir_rows[[k]] <<- data.table(
      source = "ICH_LARSSON", snp = want_snp, outcome = KEY$finngen_outcome[i],
      source_outcome = "ICH", indep_EA = ea_i, indep_beta = beta_i,
      indep_p = pv, indep_se = se_i, fin_EA = fin$EA, fin_beta = fin$Beta,
      fin_p = fin$P, fin_se = fin$SE,
      ea_alignment = if (identical(ea_i, alt_f)) "EA==alt" else "EA!=alt(flipped)",
      same_direction = same,
      verdict = if (!same) "not_supported" else if (!is.na(pv) && pv < 5e-8)
        "strong_support" else "partial_support",
      independence = "low (FinnGen participates in meta)")
  }
}
for (i in seq_len(nrow(KEY))) {
  if (KEY$source_outcome[i] != "phenotype_mismatch") append_larsson(i)
}

dir_dt <- rbindlist(dir_rows, fill = TRUE)
fwrite(dir_dt, file.path(val_dir, "wp3_direction_replication.csv"))
log_msg2("产出 ", nrow(dir_dt), " 行 -> wp3_direction_replication.csv")

cat("\n== 汇总（按源 × 方向）==\n")
print(dir_dt[, .(n = .N, n_same = sum(same_direction, na.rm = TRUE),
                 n_strong = sum(verdict == "strong_support", na.rm = TRUE),
                 n_partial = sum(verdict == "partial_support", na.rm = TRUE),
                 n_not_sup = sum(verdict == "not_supported", na.rm = TRUE),
                 n_not_eval = sum(verdict == "not_evaluable", na.rm = TRUE)),
             by = source])
cat("\n== 明细 ==\n")
print(dir_dt[, .(source, snp, outcome, indep_EA, indep_beta, indep_p,
                 fin_beta, fin_p, ea_alignment, same_direction, verdict)])