#!/usr/bin/env Rscript
# ============================================================
# 06_coloc_smr.R
# 共定位（coloc.abf）+ SMR/HEIDI
#
# 2026-11-14 实测修正：
#   1. SMR 的 eQTL 侧改用本地 eQTLGen BESD（原脚本指向 GTEx lite，
#      但 GTEx lite 的 probe ID 是 GTEx gene ID，与 FinnGen SNP 无法对齐；
#      eQTLGen BESD 的 esi 第 1/2 列为 chr/rsID，与 FinnGen 直接匹配）。
#      已实测 SMR 能跑通并产出 15,702 行结果。
#   2. GWAS 侧必须用 .min.smr.tsv（snp/A1/A2/freq/b/se/p/N），
#      不能用原始 .tsv —— SMR 要求固定列名与 A1/A2 顺序。
#   3. LD 用本地 g1000_eur（BEDMatrix 可读的 .bed/.bim/.fam），
#      与 05 的 clumping 用同一份参考，保证一致性。
#   4. SMR 一次性跑全基因组（不按基因循环）——eQTLGen BESD 已含全部 cis-eQTL。
#   5. coloc 的 SNP 区域取 eQTLGen 显著 SNP 的 ±500kb（按基因），
#      用同一批 SNP 同时喂给 eQTL 与 GWAS 两侧，避免区域定义不一致。
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({ library(coloc); library(data.table) })

set_seed()
c_dir <- ensure_dir(ROOT, CFG$paths$coloc)
update_state("06_coloc_smr", "START")
cs_cfg <- CFG$coloc_smr
smr_exe <- file.path(ROOT, "external", "smr-1.3.1-win-x86_64", "smr-1.3.1-win.exe")

# YAML 科学计数法会被 read_yaml 解析成 character → 统一转 numeric
numify <- function(x) {
  if (is.character(x)) {
    v <- suppressWarnings(as.numeric(x))
    if (!is.na(v)) return(v)
  }
  x
}
cs_cfg$coloc$p1      <- numify(cs_cfg$coloc$p1)
cs_cfg$coloc$p2      <- numify(cs_cfg$coloc$p2)
cs_cfg$coloc$p12     <- numify(cs_cfg$coloc$p12)
cs_cfg$coloc$eqtl_p  <- numify(cs_cfg$coloc$eqtl_p)
cs_cfg$smr$fdr       <- numify(cs_cfg$smr$fdr)
cs_cfg$smr$heidi_p   <- numify(cs_cfg$smr$heidi_p)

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
log_msg("转录组/ML 候选基因: ", length(cand_all))

# 共定位只在「有 MR 证据的基因」上做（coloc 是验证性分析，不是筛选工具）：
#   1) 05 已跑过的 MR 暴露基因；
#   2) MR 结果里名义 P 最靠前的若干个；
#   3) 多数据集方向一致的基因（02 的 direction_consistency.csv）；
#   4) 方向一致基因不足时，用 |logFC| 最大的 DEG 补足到上限。
# 上限由 config$coloc_smr$coloc$max_candidates 控制（默认 60）——
# 3,000+ 基因 × 5 结局的 coloc 需要数小时且没有统计学必要。
max_cand <- cs_cfg$coloc$max_candidates %||% 60

cand <- character(0)
mr_file <- file.path(ROOT, CFG$paths$mr, "mr_results_main_fdr.csv")
mr_sig_genes <- character(0)
if (file.exists(mr_file)) {
  mr <- fread(mr_file)
  # MR 显著基因必须无条件进入共定位候选 —— 它们是唯一被多重校正过的信号，
  # 若因候选上限被截断掉，coloc 就无法对「最强证据」做独立验证
  # （2026-11-15 实测：05 扩容到 250 后 5 条 MR 显著基因有 4 个被 head(60) 截断）。
  if ("mr_sig" %in% names(mr)) {
    mr_sig_genes <- unique(toupper(as.character(mr[mr_sig == TRUE]$gene)))
  } else if ("fdr" %in% names(mr)) {
    mr_sig_genes <- unique(toupper(as.character(mr[fdr < (CFG$mr$fdr %||% 0.05)]$gene)))
  }
  cand <- unique(c(cand, toupper(as.character(mr$gene))))
}
# 反向 MR 显著基因同样纳入（与正向方向性对照的候选集）
rev_f <- file.path(ROOT, CFG$paths$mr, "reverse_mr_results.csv")
if (file.exists(rev_f)) {
  rv <- fread(rev_f)
  if ("mr_sig" %in% names(rv))
    cand <- unique(c(cand, toupper(as.character(rv[mr_sig == TRUE]$gene))))
}
dir_file <- file.path(ROOT, CFG$paths$transcriptomics, "direction_consistency.csv")
if (file.exists(dir_file)) {
  dc <- fread(dir_file)
  if ("consistent" %in% names(dc)) dc <- dc[consistent == TRUE]
  cand <- unique(c(cand, toupper(as.character(dc$gene))))
}
# 补足：按各数据集 DEG 的 |logFC| 绝对值排序取前若干
if (length(cand) < max_cand) {
  tt_files <- list.files(file.path(ROOT, CFG$paths$transcriptomics), "_full_topTable\\.csv$",
                         full.names = TRUE)
  if (length(tt_files)) {
    tt <- rbindlist(lapply(tt_files, function(f) fread(f, select = c("gene", "logFC"))),
                    fill = TRUE)
    tt <- tt[!is.na(logFC)]
    tt[, agg_lfc := max(abs(logFC)), by = gene]
    cand <- unique(c(cand, toupper(as.character(tt[order(-agg_lfc)]$gene))))
  }
}
# 与转录组/ML 候选取交集 —— 但 MR 显著基因不受此限制：
# 它们按定义就是 eQTLGen 里没有 DEG 支持的基因（共定位恰恰要检验这一点）
cand_all_up <- toupper(cand_all)
cand <- head(unique(c(cand, intersect(mr_sig_genes, cand_all_up))), max_cand)
# 再补入 MR 显著基因（即使不在转录组候选里也保留）
cand <- unique(c(cand, mr_sig_genes))
log_msg("共定位候选基因（限 ", max_cand, " + MR 显著强制纳入 ", length(mr_sig_genes),
        "）: ", length(cand))
if (!length(cand)) stop("无候选基因可做共定位")

eq_file <- file.path(ROOT, CFG$paths$data, "eQTLGen_cis_significant.txt.gz")
if (!file.exists(eq_file)) stop("缺少 eQTLGen cis-eQTL 文件")
eq <- fread(eq_file, sep = "\t", showProgress = FALSE)
eq[, gene := toupper(GeneSymbol)]
eq_cand <- eq[gene %in% cand]
log_msg("候选基因 eQTLGen 记录: ", format(nrow(eq_cand), big.mark = ","))

endpoints <- c(
  hydrocephalus    = "G6_HYDROCEPH",
  communicating_hc = "G6_HCCOMM",
  obstructive_hc   = "G6_HCOBSTR",
  sah              = "I9_SAH",
  ich              = "I9_ICH"
)
outcome_smr <- file.path(ROOT, CFG$paths$data, paste0("finngen_R12_", endpoints, ".min.smr.tsv"))
outcome_ts  <- file.path(ROOT, CFG$paths$data, paste0("finngen_R12_", endpoints, ".tsv"))
keep <- file.exists(outcome_smr) & file.exists(outcome_ts)
outcome_smr <- outcome_smr[keep]; outcome_ts <- outcome_ts[keep]
endpoints <- endpoints[keep]
if (!length(outcome_smr)) stop("缺少 .min.smr.tsv，请先运行 01b_prepare_gwas.R")
names(outcome_smr) <- names(outcome_ts) <- names(endpoints)

# ------------------------------------------------------------
# 1. coloc.abf
# ------------------------------------------------------------
load_gwas_region <- function(d, snps) {
  # d 可以是已读入的 data.table（每结局只读盘一次），也可以是文件路径
  if (is.character(d)) d <- fread(d, sep = "\t", showProgress = FALSE)
  d <- d[snp %in% snps]
  if (!nrow(d)) return(NULL)
  # 返回 data.table（不是 list）：调用方还要按 SNP 去重并重新对齐两侧顺序，
  # 若这里返回 list，`g[!duplicated(g$snp)]` 会退化成 list 下标取整 → 破坏 g。
  d <- d[!duplicated(d$snp)]
  if (!nrow(d)) return(NULL)
  d
}

# eQTL 侧等位基因频率：从 eQTLGen BESD 的 .esi 第 7 列取（AF of A2）
load_eqtl_maf <- local({
  cache <- NULL
  function(snps) {
    if (is.null(cache)) {
      esi <- list.files(file.path(ROOT, CFG$paths$data, "eQTLGen_BESD"),
                        pattern = "\\.esi$", full.names = TRUE)[1]
      if (is.na(esi)) return(NULL)
      e <- fread(esi, header = FALSE, showProgress = FALSE)
      # data.table::setnames(x, old, new) —— 顺序不能反
      setnames(e, c("chr", "snp", "pos", "bp", "A1", "A2", "af"))
      cache <<- e[, .(snp, af)]
    }
    cache[cache$snp %in% snps]
  }
})

build_region <- function(gene_symbol, half_window_bp = cs_cfg$coloc$region_half_window_bp) {
  # 注意：函数参数不能叫 `gene` —— eq_cand 有同名列 `gene`，
  # data.table 的 [ 会优先解析同名列 → 表达式恒为 TRUE → 每个基因都拿到全部记录。
  d <- eq_cand[eq_cand$gene == gene_symbol]
  if (!nrow(d)) return(NULL)
  d <- d[d$Pvalue < cs_cfg$coloc$eqtl_p]
  if (!nrow(d)) return(NULL)
  ctr <- median(d$SNPPos)
  lo <- ctr - half_window_bp; hi <- ctr + half_window_bp
  list(chrom = d$SNPChr[1], snps = d$SNP[d$SNPPos >= lo & d$SNPPos <= hi],
       ctr = ctr, n_eqtl = nrow(d))
}

run_coloc <- function(gene_symbol, gwas_file, outcome_name) {
  reg <- build_region(gene_symbol)
  if (is.null(reg) || !length(reg$snps)) return(NULL)

  e <- eq_cand[eq_cand$gene == gene_symbol & eq_cand$SNP %in% reg$snps]
  e <- e[order(e$SNP, e$Pvalue), .SD[1], by = SNP]
  g <- load_gwas_region(gwas_file, reg$snps)
  if (is.null(g)) return(NULL)

  # 只保留两侧共有 SNP（coloc 要求 SNPSet 对齐）
  # FinnGen 原始表一个 SNP 可能有多行（多 rsid / 多位点）→ 已在 load_gwas_region 去重。
  e <- e[!duplicated(e$SNP)]
  common <- intersect(e$SNP, g$snp)
  if (length(common) < cs_cfg$coloc$min_common_snps) return(NULL)
  e <- e[match(common, e$SNP)]
  g <- g[match(common, g$snp)]
  if (nrow(e) != nrow(g) || any(is.na(g$snp))) return(NULL)

  # eQTL 侧 MAF（来自 BESD .esi）
  maf_tbl <- load_eqtl_maf(common)
  if (is.null(maf_tbl) || !nrow(maf_tbl)) return(NULL)
  # .esi 的 SNP 列名为小写 snp → 统一成 SNP；
  # 一个 rsID 在 .esi 中可能出现多次（不同位置）→ 按 SNP 去重避免 merge 后行数膨胀
  setnames(maf_tbl, "snp", "SNP")
  maf_tbl <- maf_tbl[!duplicated(maf_tbl$SNP)]
  e <- merge(e, maf_tbl, by = "SNP")
  # merge 会重排行 → 两侧必须重新按同一顺序对齐
  g <- g[match(e$SNP, g$snp)]
  if (nrow(e) != nrow(g) || any(is.na(g$snp))) return(NULL)
  if (nrow(e) < cs_cfg$coloc$min_common_snps) return(NULL)
  maf_e <- pmin(e$af, 1 - e$af)
  maf_g <- pmin(g$af_alt, 1 - g$af_alt)
  # MAF 必须 >0 且 <1
  ok <- !is.na(maf_e) & maf_e > 0 & maf_e < 1 & !is.na(maf_g) & maf_g > 0 & maf_g < 1
  # FinnGen 部分 SNP 的 beta/se/pval/af 可能缺失 → coloc 内部对 NA 判定会抛
  # 「需要 TRUE/FALSE 值的地方不可以用缺少值」，必须先剔除
  ok <- ok & !is.na(e$Pvalue) & !is.na(e$Zscore) & !is.na(e$NrSamples) & e$NrSamples > 0 &
    !is.na(g$pval) & !is.na(g$beta) & !is.na(g$sebeta) & g$sebeta > 0
  if (sum(ok) < cs_cfg$coloc$min_common_snps) return(NULL)
  e <- e[ok]; g <- g[ok]; maf_e <- maf_e[ok]; maf_g <- maf_g[ok]

  # coloc 要求 list，元素名必须为 type/snp/pvalues/beta/varbeta/MAF...
  d1 <- list(snp = e$SNP, pvalues = e$Pvalue,
             beta = e$Zscore / sqrt(e$NrSamples), varbeta = 1 / e$NrSamples,
             MAF = maf_e, N = e$NrSamples,
             effect_allele = e$AssessedAllele, other_allele = e$OtherAllele,
             type = "quant")
  d2 <- list(snp = g$snp, pvalues = g$pval,
             beta = g$beta, varbeta = g$sebeta^2,
             MAF = maf_g, N = 468823,
             effect_allele = g$alt, other_allele = g$ref,
             type = "quant")

  res <- tryCatch(
    coloc::coloc.abf(d1, d2, p1 = cs_cfg$coloc$p1, p2 = cs_cfg$coloc$p2,
                     p12 = cs_cfg$coloc$p12),
    error = function(e) { log_warn("coloc 失败 ", gene_symbol, "/", outcome_name, ": ", conditionMessage(e)); NULL })
  if (is.null(res) || is.null(res$summary)) return(NULL)

  # coloc 5.x 的 summary 列名是 PP.H0.abf / PP.H1.abf / ... / PP.H4.abf
  sm <- res$summary
  pp <- function(nm) { v <- sm[[nm]]; if (is.null(v)) NA_real_ else as.numeric(v[1]) }
  pp4 <- pp("PP.H4.abf")
  data.table(
    gene = gene_symbol, outcome = outcome_name,
    n_snps = length(e$SNP), n_eqtl_sig = reg$n_eqtl,
    PP0 = pp("PP.H0.abf"), PP1 = pp("PP.H1.abf"),
    PP2 = pp("PP.H2.abf"), PP3 = pp("PP.H3.abf"), PP4 = pp4,
    verdict = if (!is.na(pp4) && pp4 > cs_cfg$coloc$pp_h4_strong) "strong"
              else if (!is.na(pp4) && pp4 > cs_cfg$coloc$pp_h4_suggestive) "suggestive"
              else "none"
  )
}

coloc_res <- list()
for (i in seq_along(outcome_ts)) {
  on <- names(outcome_ts)[i]
  log_msg("coloc 结局: ", on)
  # 结局表只读一次，缓存起来供该结局的所有基因复用
  # （否则 21M 行表会被每个基因重复读盘一次）
  gwas_cache <- fread(outcome_ts[i], sep = "\t", showProgress = FALSE)
  for (g in cand) {
    r <- tryCatch(run_coloc(g, gwas_cache, on),
                  error = function(e) { log_warn("coloc 异常 ", g, "/", on, ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) coloc_res[[paste(g, on, sep = "_")]] <- r
  }
  rm(gwas_cache); invisible(gc())
}
coloc_dt <- rbindlist(coloc_res, fill = TRUE)
if (!is.null(coloc_dt) && nrow(coloc_dt)) {
  fwrite(coloc_dt, file.path(c_dir, "coloc_results.csv"))
  log_msg("coloc 完成: ", nrow(coloc_dt), " 基因-结局对; PP4>", cs_cfg$coloc$pp_h4_strong,
          ": ", sum(coloc_dt$verdict == "strong", na.rm = TRUE),
          "; 提示性: ", sum(coloc_dt$verdict == "suggestive", na.rm = TRUE))
} else {
  coloc_dt <- data.table()
  log_warn("coloc 未产生结果")
}

# ------------------------------------------------------------
# 2. SMR / HEIDI（全基因组，一次性）
# ------------------------------------------------------------
besd_dir <- file.path(ROOT, CFG$paths$data, "eQTLGen_BESD")
besd_base <- sub("\\.besd$", "", grep("\\.besd$", list.files(besd_dir, full.names = TRUE), value = TRUE)[1])
ld_prefix <- file.path(ROOT, CFG$paths$data, "g1000_eur", "g1000_eur")

if (!is.na(besd_base) && file.exists(smr_exe) && file.exists(paste0(ld_prefix, ".bed"))) {
  for (i in seq_along(outcome_smr)) {
    on <- names(outcome_smr)[i]
    out_base <- file.path(c_dir, paste0("smr_", on))
    # 幂等：已有完整 .smr 结果则跳过重算（SMR 单结局约 1 小时，5 个结局共约 5 小时）。
    # 完整性判据用行数（SMR 是渐进写盘，中途 kill 会留下半截文件 → 不能只看文件大小）。
    prev <- paste0(out_base, ".smr")
    if (file.exists(prev)) {
      nlines <- tryCatch(length(readLines(prev, n = 1000000L)), error = function(e) 0L)
      # 期望行数 = probe 数（19,250 probes 中有 cis-eQTL 的约 15,701）+ 1 行表头
      if (nlines >= 15000) {
        log_msg("SMR: ", on, " —— 已有完整结果（", nlines, " 行），跳过")
        next
      } else {
        log_warn("SMR: ", on, " —— 已有文件仅 ", nlines, " 行（不完整），重新计算")
      }
    }
    log_msg("SMR: ", on)
    # SMR 1.3.1 无 --seed 选项（加了会报 "Invalid option"）
    cmd <- sprintf('"%s" --bfile "%s" --gwas-summary "%s" --beqtl-summary "%s" --out "%s" --thread-num 4 --diff-freq-prop 0.2',
                   smr_exe, ld_prefix, outcome_smr[i], besd_base, out_base)
    rc <- system(cmd)
    if (rc != 0) log_err("SMR 失败: ", on, " (rc=", rc, ")")
  }

  # 汇总 + 整合：交给独立脚本 06b_smr_summary.R（可脱离 SMR 单独重跑）
  log_msg("SMR 计算完成，交由 06b_smr_summary.R 汇总")
} else {
  log_warn("SMR 前置文件不全（", besd_base, " / smr.exe / LD），SMR 模块跳过")
}

# ------------------------------------------------------------
# 3. 汇总 + 整合 → 交给 06b_smr_summary.R
# ------------------------------------------------------------
# 拆分原因：SMR 五个结局各约 1 小时，串行不可接受；
# 而 SMR 可安全并行（各自写独立 .smr），汇总则只需读盘。
# 因此「跑 SMR」与「汇总/整合」分离，06b 可在不重跑 SMR 的前提下单独执行。
sum_script <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "06b_smr_summary.R")
if (file.exists(sum_script)) {
  log_msg("调用 06b_smr_summary.R 做 SMR 汇总与整合 ...")
  rs <- system2("Rscript", sum_script)
  log_msg("06b 退出码: ", rs)
} else {
  log_warn("未找到 06b_smr_summary.R，跳过汇总与整合")
}

update_state("06_coloc_smr", "DONE")
log_msg("=== 06_coloc_smr 完成 ===")
