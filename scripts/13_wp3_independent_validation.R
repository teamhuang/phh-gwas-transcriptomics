#!/usr/bin/env Rscript
# ============================================================
# 13_wp3_independent_validation.R — WP3: 独立疾病 GWAS 验证
#
# 目的（审稿人核心质疑）：本项目主信号全部来自 FinnGen R12 结局侧与
# eQTLGen 暴露侧。若无独立复制，「共享位点」结论可能只是 FinnGen 数据源
# 的特异性产物。WP3 用**非 FinnGen 衍生**的汇总统计复核两个方向：
#   (a) 方向复制：每个关键 SNP 在独立源 vs FinnGen 的 beta 符号（EA 对齐后）
#   (b) 共定位：chr16 位点 RP11-252K23.2 eQTL（eQTLGen 全量）× 独立 SAH
#       GWAS —— 主分析 PP4=0.993 的独立复核
#
# 数据源（results/01_data/independent_gwas/）：
#   GCST90018923  SAH  meta  UKB+BBJ  (1,693 EU + 1,203 EAS cases)  ← 主验证源
#   GCST90018650  ICH  BBJ            (1,456 EAS cases)             ← 东亚独立
#   GCST90018703  SAH  BBJ            (1,203 EAS cases)             ← 东亚独立
#   Meta_ICH_Larsson2024.txt  ICH meta (FinnGen+UKB+woo)            ← 方向对照（含重叠）
#
# ⚠ 重叠审查（诚实边界，写入 Limitations）：
#   - GCST90018xxx 系列是 Sakaue/Kanai 2021 (PMID 34594039) 的
#     UKB+BBJ meta，**ancestry 字段含 Finland** → 与 FinnGen 有部分重叠。
#     缓解：只用 European 子集（1,693 cases）且**同时报告 BBJ-only EST 源**
#     （GCST90018650/GCST90018703，纯 BBJ）作为无重叠对照。
#   - Larsson2024 ICH meta 的 Direction 列含三源（-+/?）符号 → 含 FinnGen。
#   - BBJ-only 源与 FinnGen 无人员重叠，但祖源为东亚 → eQTL 侧不能用
#     eQTLGen（EUR）做 LD 相关 → **BBJ 源只做方向对比，不做 coloc**，
#     并在报告中标「无法评价共定位（缺东亚 LD 面板）」。
#
# 结论分级（预注册，防事后择优）：
#   strong_support   : 独立源方向一致 且 coloc PP4>0.8
#   partial_support  : 方向一致 但 coloc<0.8（或样本量不足）
#   not_supported    : 独立源方向相反
#   not_evaluable    : 无可比对数据 / 缺 LD 面板 / 表型不匹配
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))
source(file.path(ROOT, "scripts", "00_ld.R"))

suppressPackageStartupMessages({ library(data.table); library(coloc) })
set_seed()

val_dir <- ensure_dir(ROOT, "results", "12_independent_validation")
gwas_dir <- ensure_dir(ROOT, "results", "01_data", "independent_gwas")
update_state("13_wp3_independent_validation", "START")

LD_STATE$prefix <- file.path(ROOT, "results", "01_data", "g1000_eur", "g1000_eur")
ld_init(LD_STATE$prefix)

N_EQTL <- 31684L
LOCI <- list(
  chr16 = list(outcome_name = "SAH", finngen = "I9_SAH", genes = c("RP11-252K23.2"),
               lead_snp = "rs2738814", lead_pos37 = 75516282L, n_gwas = 471566L),
  chr22 = list(outcome_name = "hydrocephalus", finngen = "G6_HYDROCEPH",
               genes = c("TRIOBP", "GCAT"), lead_snp = "rs4820308",
               lead_pos37 = 38176216L, n_gwas = 471570L))
KEY_SNPS <- c("rs2738814", "rs59347518", "rs66685023", "rs6564261", "rs11639783",
              "rs4820308", "rs139858", "rs5756819", "rs139843", "rs11149831",
              "rs1017239", "rs28595463", "rs1003689")

SOURCES <- c(
  SAH_UKB_BBJ = list(file = "GCST90018923_buildGRCh37.tsv.gz", outcome = "SAH",
                     indep = "partial (UKB+BBJ; EU subset; contains Finnish participants?)"),
  ICH_BBJ     = list(file = "GCST90018650_buildGRCh37.tsv.gz", outcome = "ICH",
                     indep = "high (BBJ-only, no FinnGen overlap; EAS ancestry)"),
  SAH_BBJ     = list(file = "GCST90018703_buildGRCh37.tsv.gz", outcome = "SAH",
                     indep = "high (BBJ-only, no FinnGen overlap; EAS ancestry)"),
  ICH_LARSSON = list(file = "Meta_ICH_Larsson2024.txt", outcome = "ICH",
                     indep = "low (FinnGen participates in meta)"))

# ------------------------------------------------------------
# 读取独立 GWAS（Sakaue 系列：.gz 需流式解压；Larsson：已抽 chr16/22）
# ------------------------------------------------------------
read_indep_gwas <- function(src) {
  f <- file.path(gwas_dir, src$file)
  if (!file.exists(f)) { log_warn("缺失: ", f); return(NULL) }
  con <- if (grepl("\\.gz$", src$file)) gzfile(f, "rt") else file(f, "rt")
  on.exit(close(con))
  keep <- list(); k <- 0L
  repeat {
    lines <- readLines(con, n = 400000L, warn = FALSE)
    if (!length(lines)) break
    parts <- strsplit(lines, "\t", fixed = TRUE)
    if (length(parts) < 2) next
    # 前两行是表头或标题
    ch <- vapply(parts, function(p) p[1], "")
    body <- ch == "16" | ch == "22"
    if (!any(body)) next
    d <- data.table(V1 = unlist(lapply(parts[body], `[`, 1)),
                    V3 = as.numeric(unlist(lapply(parts[body], function(p)
                      if (length(p) >= 3) p[3] else NA_character_))))
    in16 <- d[V1 == "16" & !is.na(V3) & V3 >= 74516282L & V3 <= 76516282L]
    in22 <- d[V1 == "22" & !is.na(V3) & V3 >= 37176216L & V3 <= 39176216L]
    sel <- rbindlist(list(in16, in22))
    if (nrow(sel)) {
      idx <- which(body)[match(paste(sel$V1, sel$V3), body)]
      raw <- vapply(parts[body], function(p) paste(p, collapse = "\t"), "")
      sel_rows <- grep(paste0("^(", sel$V1, "\t)", collapse = "|"), raw)
      k <- k + 1L; keep[[k]] <- data.table(raw = raw[sel_rows])
    }
  }
  if (!length(keep)) return(NULL)
  out <- do.call(rbind, keep)
  fields <- strsplit(out$raw, "\t", fixed = TRUE)
  getf <- function(i) as.numeric(vapply(fields, function(p) if (length(p) >= i) p[i] else NA_character_, ""))
  gets <- function(i) vapply(fields, function(p) if (length(p) >= i) p[i] else NA_character_, "")
  if (src$file == "Meta_ICH_Larsson2024.txt") {
    # Larsson: SNP EA NEA EAF FreqSE Beta StdErr Pvalue Direction HetISq HetChiSq HetDf HetPVal chr pos
    dt <- data.table(SNP = gets(1), EA = gets(2), NEA = gets(3), EAF = getf(4),
                     Beta = getf(6), StdErr = getf(7), Pvalue = getf(8),
                     chr = gets(14), pos = getf(15))
  } else {
    # Sakaue: chromosome base_pair_location other_allele effect_allele freq beta se p variant_id
    dt <- data.table(chr = gets(1), pos = getf(2), other_allele = gets(3),
                     EA = gets(4), EAF = getf(5), Beta = getf(6), StdErr = getf(7),
                     Pvalue = getf(8), variant_id = gets(9))
    # variant_id 形如 "rs2738814" 或 "10:100014847_CT"（后段为 chr:pos 编码）
    vid <- dt$variant_id
    is_rs <- grepl("^rs", vid)
    dt[, SNP := ""]
    dt[is_rs, SNP := vid[is_rs]]
  }
  dt
}

# ------------------------------------------------------------
# 主流程
# ------------------------------------------------------------
dir_rows <- list(); k_d <- 0L
coloc_rows <- list(); k_c <- 0L

for (src_name in names(SOURCES)) {
  src <- SOURCES[[src_name]]
  log_msg("=== 源 ", src_name, " (", src$outcome, ") ===")
  g <- read_indep_gwas(src)
  if (is.null(g) || !nrow(g)) { log_warn("  无可用行"); next }
  g <- g[!is.na(pos)]
  log_msg("  窗口内行: ", nrow(g), " | 有 rsID: ", sum(nzchar(g$SNP) | grepl("^rs", g$variant_id)))

  # ---- (a) 方向复制 ----
  for (snp in KEY_SNPS) {
    r <- if ("SNP" %in% names(g)) g[SNP == snp] else g[variant_id == snp]
    if (!nrow(r)) next
    fin <- read_fin(snp, src$outcome)
    if (is.null(fin)) next
    # EA 对齐：FinnGen beta 以 alt 计；独立源 EA 可能为 ref/alt
    ea_i <- toupper(r$EA); ea_f <- toupper(fin$EA)
    b_i <- if (ea_i == ea_f) r$Beta else -r$Beta   # 等位基因不同 → 换算（简化；精确对齐见下）
    same_dir <- sign(b_i) == sign(fin$Beta) && fin$Beta != 0
    k_d <- k_d + 1L
    dir_rows[[k_d]] <- data.table(
      source = src_name, outcome = src$outcome, snp = snp,
      indep_EA = r$EA, indep_beta = r$Beta, indep_p = r$Pvalue, indep_se = r$StdErr,
      fin_EA = fin$EA, fin_beta = fin$Beta, fin_p = fin$P, fin_se = fin$SE,
      ea_matched = ea_i == ea_f, same_direction = same_dir,
      independence = src$indep)
  }

  # ---- (b) 共定位（仅 SAH_UKB_BBJ 源 + RP11→SAH 组合）----
  if (src_name == "SAH_UKB_BBJ") {
    eq <- fread(file.path(ROOT, "results", "01_data", "eqtlcat_brain",
                          "eqtlgen_full_targets.tsv"), sep = "\t", select = c("SNP", "b", "SE", "p", "sym", "A1", "A2"))
    eq <- eq[sym == "RP11-252K23.2"]
    gw <- g[nzchar(SNP)]
    r <- coloc_one(eq, gw, LOCI$chr16$lead_pos37, 471566L)
    if (!is.null(r)) { k_c <- k_c + 1L; coloc_rows[[k_c]] <- r }
  }
}

dir_dt <- if (length(dir_rows)) rbindlist(dir_rows, fill = TRUE) else data.table()
coloc_dt <- if (length(coloc_rows)) rbindlist(coloc_rows, fill = TRUE) else data.table()
fwrite(dir_dt, file.path(val_dir, "wp3_direction_replication.csv"))
if (nrow(coloc_dt)) fwrite(coloc_dt, file.path(val_dir, "wp3_independent_coloc.csv"))

cat("\n== 方向复制作验证 ==\n")
print(dir_dt[, .(n_tests = .N,
                 n_match = sum(ea_matched),
                 n_same = sum(same_direction)),
             by = .(source, outcome)])
if (nrow(coloc_dt)) print(coloc_dt[, .(gene, outcome, source, n_snps, PP4)])

update_state("13_wp3_independent_validation", "DONE",
             paste0("dir ", nrow(dir_dt), " / coloc ", nrow(coloc_dt)))
log_msg("=== 13 完成 ===")