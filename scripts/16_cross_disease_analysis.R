#!/usr/bin/env Rscript
# ============================================================
# 16_cross_disease_analysis.R — 跨疾病位点分析（决定论文路线 A/B）
#
# 评审核心质疑：chr16 coloc 只在 SAH 上验证、chr22 只在脑积水验证——
# 「共享遗传调控信号」从未被直接检验。本脚本回答两个问题：
#   (1) 方向对照：chr16 的 5 个 CS lead SNP 与 chr22 的 3 个 lead SNP
#       在全部 5 个 FinnGen 结局上的 beta/SE/P（rsID 精确匹配，EA 对齐）
#   (2) 疾病–疾病共定位：chr16 区域 SAH × 脑积水 GWAS、
#       chr22 区域脑积水 × SAH/ICH GWAS（全量统计 coloc.abf）
#
# 判读（预设）：
#   跨疾病 PP4 高 + 方向一致 → 路线 A（共享主线可保留）
#   PP3 高（不同因果变异）或 PP2 高（仅一侧关联）或信号弱 → 路线 B
#     （标题/结论降级为「相关调控基因的整合发现与验证」）
#
# 注意：结局侧全为 FinnGen（同一队列）→ 样本重叠会机械抬高 PP4，
#   该偏倚在报告中明确标注；若 PP4 高，仍需独立 GWAS 复核（WP3 源）。
# ============================================================

suppressPackageStartupMessages({ library(data.table); library(coloc) })
set.seed(42)
ROOT <- "H:/脑积水11-13"
out_dir <- file.path(ROOT, "results", "16_cross_disease")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) message(sprintf("[cross-dz] %s", paste0(...)))

OUTCOMES <- data.table(
  code = c("I9_SAH", "I9_ICH", "G6_HYDROCEPH", "G6_HCCOMM", "G6_HCOBSTR"),
  label = c("SAH", "ICH", "Hydrocephalus", "Communicating HC", "Obstructive HC"),
  N = c(4180 + 450276, 5112 + 450016, 2897 + 463029, 753 + 497451, 544 + 497451))

LOCI <- list(
  chr16 = list(chr = "16", lead38 = 75482384L, half_mb = 0.5,
               genes = c("RP11-252K23.2", "BCAR1"),
               leads = c("rs59347518", "rs66685023", "rs6564261", "rs11639783", "rs11149831")),
  chr22 = list(chr = "22", lead38 = 37780209L, half_mb = 0.5,
               genes = c("TRIOBP", "GCAT", "H1F0"),
               leads = c("rs139858", "rs5756819", "rs139843", "rs4820308")))

# ---- (1) 方向对照表 ----
dir_rows <- list(); k <- 0L
for (ln in names(LOCI)) {
  L <- LOCI[[ln]]
  for (i in seq_len(nrow(OUTCOMES))) {
    oc <- OUTCOMES[i]
    f <- file.path(ROOT, "results", "01_data", paste0("finngen_R12_", oc$code, ".tsv"))
    if (!file.exists(f)) next
    # 窗口预抽（避免整表 7GB 读入）
    tag <- if (L$chr == "16") "chr16" else "chr22"
    wf <- file.path(ROOT, "results", "01_data", paste0("crossdz_", oc$code, "_", tag, ".tsv"))
    d <- fread(wf, sep = "\t", showProgress = FALSE,
               select = c("snp", "ref", "alt", "beta", "sebeta", "pval"))
    for (snp_i in L$leads) {
      # ⚠ data.table 的 [ 里循环变量名不能与列名相同（会全 TRUE）
      r <- d[d$snp == snp_i]
      if (!nrow(r)) {
        k <- k + 1L
        dir_rows[[k]] <- data.table(locus = ln, snp = snp_i, outcome = oc$label,
          N = oc$N, ref = NA_character_, alt = NA_character_, beta = NA_real_,
          se = NA_real_, p = NA_real_, found = FALSE)
      } else {
        k <- k + 1L
        dir_rows[[k]] <- data.table(locus = ln, snp = snp_i, outcome = oc$label,
          N = oc$N, ref = r$ref, alt = r$alt, beta = r$beta,
          se = r$sebeta, p = r$pval, found = TRUE)
      }
    }
  }
}
dir_dt <- rbindlist(dir_rows)
# 锚点结局的 ref/alt（每个 SNP 在其驱动结局下的等位方向）
anchor <- data.table(
  snp = c("rs59347518", "rs66685023", "rs6564261", "rs11639783", "rs11149831",
          "rs139858", "rs5756819", "rs139843", "rs4820308"),
  anchor_outcome = c(rep("SAH", 5), rep("Hydrocephalus", 4)))
dir_dt <- merge(dir_dt, anchor, by = "snp", all.x = TRUE)
# 用 match 取锚点行（避免 merge 重复键笛卡尔积）
anchor_ea <- dir_dt[dir_dt$outcome == dir_dt$anchor_outcome,
                    .(snp, anchor_alt = alt)]
dir_dt[, anchor_alt := anchor_ea$anchor_alt[match(snp, anchor_ea$snp)]]
dir_dt[, beta_aligned := fifelse(is.na(beta), NA_real_,
                                 fifelse(alt == anchor_alt, beta, -beta))]
fwrite(dir_dt, file.path(out_dir, "cross_disease_direction_table.csv"))
log_msg("方向对照表: ", nrow(dir_dt), " 行")

# ---- (2) 疾病–疾病共定位 ----
extract_region <- function(code, chr, lead38, half_mb) {
  # 窗口已由 awk 预抽（避免整表 7GB 读入）
  tag <- if (chr == "16") "chr16" else "chr22"
  f <- file.path(ROOT, "results", "01_data", paste0("crossdz_", code, "_", tag, ".tsv"))
  d <- fread(f, sep = "\t", showProgress = FALSE)
  d <- d[abs(d$pos - lead38) <= half_mb * 1e6]
  d <- d[!duplicated(d$snp)]
  d
}

coloc_pair <- function(ln, code1, code2, N1, N2) {
  L <- LOCI[[ln]]
  d1 <- extract_region(code1, L$chr, L$lead38, L$half_mb)
  d2 <- extract_region(code2, L$chr, L$lead38, L$half_mb)
  common <- intersect(d1$snp, d2$snp)
  if (length(common) < 200) return(NULL)
  d1 <- d1[match(common, d1$snp)]; d2 <- d2[match(common, d2$snp)]
  # EA 对齐到 d1 的 alt
  flip <- toupper(d2$alt) != toupper(d1$alt)
  b2 <- ifelse(flip, -d2$beta, d2$beta)
  ok <- !is.na(d1$pval) & d1$sebeta > 0 & !is.na(d2$pval) & d2$sebeta > 0 &
        !is.na(d1$af_alt) & d1$af_alt > 0 & d1$af_alt < 1 &
        !is.na(d2$af_alt) & d2$af_alt > 0 & d2$af_alt < 1
  d1 <- d1[ok]; d2 <- d2[ok]; b2 <- b2[ok]
  if (nrow(d1) < 200) return(NULL)
  dd1 <- list(snp = d1$snp, pvalues = d1$pval, beta = d1$beta, varbeta = d1$sebeta^2,
              MAF = pmin(d1$af_alt, 1 - d1$af_alt), N = N1, type = "quant")
  dd2 <- list(snp = d2$snp, pvalues = d2$pval, beta = b2, varbeta = d2$sebeta^2,
              MAF = pmin(d2$af_alt, 1 - d2$af_alt), N = N2, type = "quant")
  r <- suppressWarnings(coloc::coloc.abf(dd1, dd2))
  data.table(locus = ln, outcome1 = code1, outcome2 = code2,
             n_snps = nrow(d1),
             PP0 = r$summary[["PP.H0.abf"]], PP1 = r$summary[["PP.H1.abf"]],
             PP2 = r$summary[["PP.H2.abf"]], PP3 = r$summary[["PP.H3.abf"]],
             PP4 = r$summary[["PP.H4.abf"]],
             min_p_outcome1 = min(d1$pval), min_p_outcome2 = min(d2$pval))
}

coloc_rows <- list(); kc <- 0L
# chr16: SAH × 各脑积水结局
for (oc in c("G6_HYDROCEPH", "G6_HCCOMM", "G6_HCOBSTR")) {
  r <- coloc_pair("chr16", "I9_SAH", oc,
                  OUTCOMES[code == "I9_SAH"]$N, OUTCOMES[code == oc]$N)
  if (!is.null(r)) { kc <- kc + 1L; coloc_rows[[kc]] <- r }
}
# chr22: 脑积水 × SAH/ICH
for (oc in c("I9_SAH", "I9_ICH")) {
  r <- coloc_pair("chr22", "G6_HYDROCEPH", oc,
                  OUTCOMES[code == "G6_HYDROCEPH"]$N, OUTCOMES[code == oc]$N)
  if (!is.null(r)) { kc <- kc + 1L; coloc_rows[[kc]] <- r }
}
# 附加：chr16 SAH×ICH（同脑室内出血轴的参照）
r <- coloc_pair("chr16", "I9_SAH", "I9_ICH",
                OUTCOMES[code == "I9_SAH"]$N, OUTCOMES[code == "I9_ICH"]$N)
if (!is.null(r)) { kc <- kc + 1L; coloc_rows[[kc]] <- r }
# chr22: 交通性/梗阻性 × 脑积水主结局（亚型参照）
for (oc in c("G6_HCCOMM", "G6_HCOBSTR")) {
  r <- coloc_pair("chr22", "G6_HYDROCEPH", oc,
                  OUTCOMES[code == "G6_HYDROCEPH"]$N, OUTCOMES[code == oc]$N)
  if (!is.null(r)) { kc <- kc + 1L; coloc_rows[[kc]] <- r }
}
coloc_dt <- rbindlist(coloc_rows, fill = TRUE)
fwrite(coloc_dt, file.path(out_dir, "cross_disease_coloc.csv"))

log_msg("== 方向对照（lead SNP × 结局）==")
print(dir_dt[, .(snp, outcome, beta = round(beta_aligned, 3),
                 se = signif(se, 2), p = signif(p, 2), found)][order(snp, outcome)])
log_msg("== 疾病–疾病共定位 ==")
print(coloc_dt[, .(locus, outcome1, outcome2, n_snps,
                   PP2 = signif(PP2, 3), PP3 = signif(PP3, 3), PP4 = signif(PP4, 3))])
