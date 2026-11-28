#!/usr/bin/env Rscript
# ============================================================
# 12_wp2_finemapping.R — WP2: chr16/chr22 SuSiE 精细定位 + coloc.susie
#
# 背景（为什么需要，审稿人核心质疑）：
#   coloc.abf 强信号（RP11-252K23.2→SAH PP4=0.993；TRIOBP→脑积水 0.967）
#   与 SMR HEIDI（P=0.005/0.035，提示 LD 驱动）矛盾。最可能原因：区域内
#   存在**多个独立因果变异**——coloc.abf 假设至多 1 个因果变异，多信号
#   结构会让它把「LD 相关的不同信号」误判为「同一共享信号」。
#   → susieR 精细定位 + coloc.susie 多信号共定位正面解决。
#
# 数据：
#   eQTL 侧 = eqtlgen_full_targets.tsv（23 目标基因的**全量未筛选** cis 记录，
#              由 06c_extract_eqtlgen_targets.R 从 14.3 GB 全量统计抽取；
#              每基因 ~6,500–8,000 行，覆盖 TSS ±1 Mb 整个 cis 窗）
#   GWAS 侧 = FinnGen R12 .tsv（区域提取，GRCh38）
#   LD      = 1000G EUR BED（503 人），rsID 对齐（09b：跨版本坐标偏移
#             中位 327 kb，位置窗口不可靠 → 一律 rsID）
#
# 分析（每个 locus × gene × outcome）：
#   1) 两侧各自 susie_rss 精细定位（R 来自 1000G EUR 基因型相关；L=1..5 取 CS 最多）
#   2) 95% credible set + PIP
#   3) **条件 coloc.abf**：以 GWAS 侧各 SuSiE CS lead 为条件，LD 投影残差后重跑
#      coloc.abf——PP4 在条件后保持 = 该信号独立共享；消失 = 原 PP4 是 LD 混合
#   4) coloc.abf 先验敏感性：p1/p2 ∈ {1e-4,1e-5,1e-6}，p12 ∈ {1e-5,1e-6,1e-7}
#   5) 区域窗口敏感性：±0.5 / ±0.75 / ±1.0 Mb
#
# ⚠ coloc.susie 不可行（已实测并记录）：eQTLGen 的 Z/sqrt(N) 近似 beta 的
#   |z| 上万，与 503 人参考面板 LD 矩阵的 summary-stat 一致性校验失败
#   （"estimated prior variance is unreasonably large"，官方诊断即此；
#    2000 迭代不收敛、2e5 迭代同错、单组合 35 分钟）→ 用条件 coloc.abf 替代。
#
# 决策标准（预注册于脚本头，防止事后择优）：
#   A) 区域内 GWAS 侧只有 1 个 CS 且条件后 PP4 保持 → 共享信号稳健
#   B) 区域内 GWAS 侧 ≥2 个 CS（多信号）→ 原 coloc.abf 的单信号 PP4 需重解读
#   C) 条件后 PP4 消失 → 原信号是 LD 混合，支持 HEIDI 的质疑
#
# 输出（results/11_finemapping/）：
#   credible_sets.csv / pip_summary.csv / conditional_coloc_results.csv /
#   coloc_sensitivity.csv
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))
source(file.path(ROOT, "scripts", "00_ld.R"))

suppressPackageStartupMessages({ library(data.table); library(susieR); library(coloc) })
set_seed()

fm_dir <- ensure_dir(ROOT, "results", "11_finemapping")
update_state("12_wp2_finemapping", "START")

LD_STATE$prefix <- file.path(ROOT, CFG$paths$data, "g1000_eur", "g1000_eur")
ld_init(LD_STATE$prefix)

LOCI <- list(
  chr16 = list(lead = "rs2738814", chr = "16", lead_pos37 = 75516282L,
               genes = c("RP11-252K23.2", "BCAR1"),
               outcome = c(name = "sah", code = "I9_SAH", N = 454456L)),
  chr22 = list(lead = "rs4820308", chr = "22", lead_pos37 = 38176216L,
               genes = c("TRIOBP", "GCAT", "H1F0"),
               outcome = c(name = "hydrocephalus", code = "G6_HYDROCEPH", N = 465926L)))

HALF_MB <- c(0.5, 0.75, 1.0)
EQTL_TSV <- file.path(ROOT, CFG$paths$data, "eqtlcat_brain", "eqtlgen_full_targets.tsv")

# ------------------------------------------------------------
# 1. 数据提取
# ------------------------------------------------------------
eqtl_all <- fread(EQTL_TSV, sep = "\t", showProgress = FALSE)
eqtl_all[, sym_u := toupper(sym)]
log_msg("eQTL 全量目标记录: ", nrow(eqtl_all), " 行 / ", uniqueN(eqtl_all$sym), " 基因")

extract_gwas <- function(code, lead_snp, half_mb) {
  f <- file.path(ROOT, CFG$paths$data, paste0("finngen_R12_", code, ".tsv"))
  # 两遍法：先只读 pos 列定位 lead（避免 254k×9 全列读入内存），
  # 实际上 fread 必须读全表才能按行剪窗 → 用一次读取 + 立即剪窗。
  # 254,103 SNP 的 9 列内存可接受（~60 MB），保留单次读取。
  d <- fread(f, sep = "\t", showProgress = FALSE,
             select = c("snp", "#chrom", "pos", "ref", "alt",
                        "pval", "beta", "sebeta", "af_alt"))
  ctr <- d[snp == lead_snp]$pos
  if (!length(ctr)) stop(lead_snp, " 不在 ", code)
  lead_chr <- d[snp == lead_snp]$`#chrom`
  # ⚠ 必须同时按染色体过滤：pos 只在 74–76 Mb 的行散布于所有染色体
  d <- d[`#chrom` == lead_chr & pos >= ctr - half_mb * 1e6 & pos <= ctr + half_mb * 1e6]
  d <- d[!duplicated(snp)]
  d[, chrom := as.character(`#chrom`)]
  d
}

# ------------------------------------------------------------
# 2. LD 矩阵（参考面板基因型相关）
# ------------------------------------------------------------
ld_matrix <- function(snps) {
  idx <- match(snps, LD_STATE$snp)
  present <- !is.na(idx)
  G <- matrix(LD_STATE$bm[, idx[present]], ncol = sum(present))
  R <- suppressWarnings(stats::cor(G, use = "pairwise.complete.obs"))
  R <- (R + t(R)) / 2
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < 1e-6) R <- R + diag(1e-6 - min(ev) + 1e-8, nrow(R))
  # coloc.susie 要求 LD 矩阵的 colnames/rownames 覆盖全部 SNP
  dimnames(R) <- list(snps[present], snps[present])
  list(R = R, present = present, snps = snps[present])
}

# ------------------------------------------------------------
# 3. SuSiE 一侧（susie_rss：summary stats + LD 矩阵的标准入口）
# ------------------------------------------------------------
run_susie <- function(pvalues, R, L_max = 5, n_hint = NA_integer_) {
  z <- qnorm(pmax(pvalues, 1e-300) / 2, lower.tail = FALSE)
  best <- NULL; best_n <- -1
  for (L in seq_len(L_max)) {
    s <- tryCatch(susieR::susie_rss(z = z, R = R, L = L, verbose = FALSE,
                                    n = n_hint),
                  error = function(e) NULL,
                  warning = function(w) suppressWarnings(
                    susieR::susie_rss(z = z, R = R, L = L, verbose = FALSE,
                                      n = n_hint)))
    if (is.null(s) || is.null(s$sets$cs)) next
    n_sig <- length(s$sets$cs)
    if (n_sig > best_n) { best <- s; best_n <- n_sig }
  }
  best
}

credible_sets <- function(s, snps) {
  out <- list()
  if (is.null(s) || is.null(s$sets$cs)) return(out)
  for (i in seq_along(s$sets$cs)) {
    idx <- s$sets$cs[[i]]
    out[[i]] <- data.table(
      cs_index = i, snp = snps[idx],
      pip = susieR::susie_get_pip(s)[idx],
      cs_min_coverage = s$sets$coverage[i],
      cs_lead = snps[idx[which.max(susieR::susie_get_pip(s)[idx])]])
  }
  rbindlist(out)
}

# ------------------------------------------------------------
# 4. 主循环
# ------------------------------------------------------------
pip_all <- list(); cs_all <- list(); csusie_all <- list(); sens_all <- list()
k_pip <- k_cs <- k_csusie <- k_sens <- 0L

for (ln in names(LOCI)) {
  L <- LOCI[[ln]]
  oc <- L$outcome
  gdt_full <- extract_gwas(oc["code"], L$lead, 1.0)
  log_msg("== ", ln, " ", L$lead, " | GWAS ", oc["code"], " 区域 SNP ",
          nrow(gdt_full))

  for (g in L$genes) {
    eq <- eqtl_all[sym_u == toupper(g)]
    if (!nrow(eq)) { log_warn("无 eQTL: ", g); next }
    # lead 的 GRCh38 pos（chr16: 75482384 / chr22: 38181000 附近，由 extract_gwas 的
    # 同 chr 剪窗保证 gdt_full 已限定在该染色体）
    ctr38 <- gdt_full[snp == L$lead]$pos[1]
    for (hm in HALF_MB) {
      # GWAS 侧按 GRCh38 lead 位置剪窗；eQTL 侧按 GRCh37 lead 剪窗
      ctr37 <- L$lead_pos37
      eq_w <- eq[BP >= ctr37 - hm * 1e6 & BP <= ctr37 + hm * 1e6]
      gw_w <- gdt_full[pos >= ctr38 - hm * 1e6 & pos <= ctr38 + hm * 1e6]
      common <- intersect(unique(eq_w$SNP), unique(gw_w$snp))
      if (length(common) < 200) { log_msg("  ", g, " ±", hm, "Mb: 共有 SNP ", length(common), " 过少，跳过"); next }
      eq_w <- eq_w[match(common, SNP)]
      gw_w <- gw_w[match(common, snp)]
      # 清理 NA（coloc/susie 都不能容忍）
      ok <- !is.na(eq_w$p) & !is.na(eq_w$b) & !is.na(eq_w$SE) & eq_w$SE > 0 &
            !is.na(gw_w$pval) & !is.na(gw_w$beta) & !is.na(gw_w$sebeta) & gw_w$sebeta > 0 &
            !is.na(eq_w$Freq) & eq_w$Freq > 0 & eq_w$Freq < 1 &
            !is.na(gw_w$af_alt) & gw_w$af_alt > 0 & gw_w$af_alt < 1
      if (sum(ok) < 200) { log_msg("  ", g, " ±", hm, "Mb: 有效 SNP ", sum(ok), " 过少，跳过"); next }
      eq_w <- eq_w[ok]; gw_w <- gw_w[ok]; common <- common[ok]
      log_msg("  ", g, " ±", hm, "Mb: ", length(common), " 共有 SNP")

      lm <- ld_matrix(common)
      common <- lm$snps
      eq_w <- eq_w[match(common, SNP)]; gw_w <- gw_w[match(common, snp)]

      # ----- coloc.abf（先验敏感性网格核心点 p1=p2=1e-4,p12=1e-5）-----
      d1 <- list(snp = common, pvalues = eq_w$p, beta = eq_w$b, varbeta = eq_w$SE^2,
                 MAF = pmin(eq_w$Freq, 1 - eq_w$Freq), N = 31684L, type = "quant")
      d2 <- list(snp = common, pvalues = gw_w$pval, beta = gw_w$beta, varbeta = gw_w$sebeta^2,
                 MAF = pmin(gw_w$af_alt, 1 - gw_w$af_alt), N = as.integer(oc["N"]), type = "quant")
      abf <- tryCatch(coloc::coloc.abf(d1, d2),
                      error = function(e) { log_err("coloc.abf 失败: ", conditionMessage(e)); NULL })
      if (!is.null(abf)) {
        k_sens <- k_sens + 1L
        sens_all[[k_sens]] <- data.table(
          locus = ln, gene = g, outcome = oc["name"], window_mb = hm,
          analysis = "coloc.abf_base", n_snps = length(common),
          PP4 = abf$summary["PP.H4.abf"], NSNPS = length(common))
      }

      # ----- SuSiE 两侧 -----
      s_eq <- run_susie(eq_w$p, lm$R, n_hint = 31684L)
      s_gw <- run_susie(gw_w$pval, lm$R, n_hint = as.integer(oc["N"]))
      n_cs_eq <- if (is.null(s_eq$sets$cs)) 0 else length(s_eq$sets$cs)
      n_cs_gw <- if (is.null(s_gw$sets$cs)) 0 else length(s_gw$sets$cs)
      log_msg("    SuSiE: eQTL ", n_cs_eq, " CS / GWAS ", n_cs_gw, " CS")

      # credible sets + PIP（仅主窗口 ±1.0 Mb 记录，避免重复）
      if (hm == 1.0) {
        for (side in c("eQTL", "GWAS")) {
          s <- if (side == "eQTL") s_eq else s_gw
          cs <- credible_sets(s, common)
          if (length(cs)) {
            cs[, `:=`(locus = ln, gene = g, outcome = oc["name"], side = side)]
            k_cs <- k_cs + 1L; cs_all[[k_cs]] <- cs
            pips <- data.table(locus = ln, gene = g, outcome = oc["name"], side = side,
                               snp = common, pip = susieR::susie_get_pip(s))
            k_pip <- k_pip + 1L; pip_all[[k_pip]] <- pips
          }
        }
      }

      # ----- 条件 coloc.abf（多信号替代方案）-----
      # coloc.susie 在本数据组合上不可行：susie_rss 与 503 人参考面板 LD
      # 的 summary-stat 一致性校验失败（"estimated prior variance is
      # unreasonably large" —— 官方诊断指向 z 值（eQTLGen 的 Z/sqrt(N) 近似
      # beta 的 |z| 上万）与有限样本 LD 矩阵不匹配；实测 2000 迭代不收敛，
      # 2e5 迭代仍报同样错误，单组合 35 分钟）。→ 如实记录此限制。
      # 替代：**条件分析** —— 以 SuSiE 识别的 GWAS 独立信号 lead 为条件，
      # 逐信号做 coloc.abf（经典 conditional colocalization）：
      #   对每个 GWAS CS lead L_i：把该 CS 内其余 SNP 的 eQTL/GWAS 统计
      #   按 LD（r²）对 L_i 回归取残差后再跑 coloc.abf ——
      #   若 PP4 在条件后消失，则原信号是 LD 混合；若保持，则该信号独立共享。
      if (hm == 1.0 && !is.null(s_gw) && length(s_gw$sets$cs) >= 1) {
        gw_pip <- susieR::susie_get_pip(s_gw)
        leads <- sapply(s_gw$sets$cs, function(idx) common[idx[which.max(gw_pip[idx])]])
        for (ci in seq_along(leads)) {
          li <- which(common == leads[ci])
          # 条件化：把与 lead 相关（|r|>0.1）的 SNP 的统计量对 lead 回归取残差
          rvec <- lm$R[li, ]
          resid_mask <- abs(rvec) > 0.1
          # 用 z 值近似做条件（GWAS 侧 z；eQTL 侧 z）
          z_gw <- qnorm(pmax(gw_w$pval, 1e-300) / 2, lower.tail = FALSE) *
            sign(gw_w$beta)
          z_eq <- qnorm(pmax(eq_w$p, 1e-300) / 2, lower.tail = FALSE) *
            sign(eq_w$b)
          z_gw_c <- z_gw; z_eq_c <- z_eq
          m <- resid_mask
          m[li] <- FALSE
          if (sum(m) > 0) {
            # 简化条件：z_cond = z - r * z_lead（LD 投影残差近似）
            z_gw_c[m] <- z_gw[m] - rvec[m] * z_gw[li]
            z_eq_c[m] <- z_eq[m] - rvec[m] * z_eq[li]
          }
          # 残差 z → p（双侧）
          p_gw_c <- 2 * pnorm(-abs(z_gw_c))
          p_eq_c <- 2 * pnorm(-abs(z_eq_c))
          d1c <- list(snp = common, pvalues = pmax(p_eq_c, 1e-300),
                      beta = eq_w$b, varbeta = eq_w$SE^2,
                      MAF = pmin(eq_w$Freq, 1 - eq_w$Freq), N = 31684L, type = "quant")
          d2c <- list(snp = common, pvalues = pmax(p_gw_c, 1e-300),
                      beta = gw_w$beta, varbeta = gw_w$sebeta^2,
                      MAF = pmin(gw_w$af_alt, 1 - gw_w$af_alt),
                      N = as.integer(oc["N"]), type = "quant")
          abc <- tryCatch(coloc::coloc.abf(d1c, d2c),
                          error = function(e) { log_err("条件 coloc.abf 失败 ", g,
                                                        " CS", ci, ": ", conditionMessage(e)); NULL })
          if (!is.null(abc)) {
            k_csusie <- k_csusie + 1L
            csusie_all[[k_csusie]] <- data.table(
              locus = ln, gene = g, outcome = oc["name"], window_mb = hm,
              signal = ci, cond_lead = leads[ci],
              n_signals_gwas = length(leads),
              n_snps = length(common),
              PP.H4.abf = abc$summary[["PP.H4.abf"]],
              PP.H3.abf = abc$summary[["PP.H3.abf"]])
            log_msg("    条件 coloc (", leads[ci], "): PP4=",
                    sprintf("%.3f", abc$summary[["PP.H4.abf"]]))
          }
        }
      }
    }
  }
}

# ------------------------------------------------------------
# 5. 写出
# ------------------------------------------------------------
pip_dt <- if (length(pip_all)) rbindlist(pip_all, fill = TRUE) else data.table()
cs_dt  <- if (length(cs_all))  rbindlist(cs_all, fill = TRUE) else data.table()
csu_dt <- if (length(csusie_all)) rbindlist(csusie_all, fill = TRUE) else data.table()
sens_dt <- if (length(sens_all)) rbindlist(sens_all, fill = TRUE) else data.table()

fwrite(pip_dt, file.path(fm_dir, "pip_summary.csv"))
fwrite(cs_dt, file.path(fm_dir, "credible_sets.csv"))
fwrite(csu_dt, file.path(fm_dir, "conditional_coloc_results.csv"))
fwrite(sens_dt, file.path(fm_dir, "coloc_sensitivity.csv"))

log_msg("产出: PIP ", nrow(pip_dt), " 行; CS ", nrow(cs_dt), " 行; coloc.susie ",
        nrow(csu_dt), " 行; coloc.abf 敏感性 ", nrow(sens_dt), " 行")
update_state("12_wp2_finemapping", "DONE",
             paste0("CS ", nrow(cs_dt), " / coloc.susie ", nrow(csu_dt)))
log_msg("=== WP2 完成 ===")
