#!/usr/bin/env Rscript
# ============================================================
# 12b_conditional_coloc.R — WP2 修正版条件共定位 + 先验敏感性
#
# ⚠ 为什么重写（2026-11-17 发现并修正）：
#   12_wp2_finemapping.R 的「条件 coloc.abf」只把条件化后的 z 残差转回
#   p 值传入（12_wp2_finemapping.R:253-261），beta/varbeta 原样未动。
#   coloc.abf 对 type="quant" 的 ABF **只由 beta/varbeta（经 MAF/N 折算
#   sdY）计算，完全不使用 pvalues**（实测：打乱 pvalues / p×1e-100，
#   PP4 逐位不变）。→ 旧 conditional_coloc_results.csv 全部 17 行 PP4
#   与基线逐位相同是 no-op 的必然输出，不是「共享信号稳健」的科学结论。
#   旧文件备份为 conditional_coloc_results_invalid_noop.txt。
#
# 修正后的方法（COJO 式多信号条件共定位，预注册判读不变）：
#   对 GWAS 侧 SuSiE 识别的每个独立信号 lead L_i：
#     条件集 S = 其余信号 leads（保留 L_i，剔除其余信号）
#     z_res = z − R[·,S] (R_SS + λI)^{-1} z_S        （GWAS 与 eQTL 两侧同步）
#     R²_{j|S} = R[j,S] (R_SS + λI)^{-1} R[S,j]
#     z_cond = z_res / sqrt(max(1 − R²_{j|S}, 0.01))  （null 下方差归一）
#     剔除 R²_{j|S} > 0.99 的 SNP（与被剔除信号近共线，无独立信息；保留 L_i）
#     beta_cond = z_cond · se；varbeta_cond = se²     ← ABF 的真实输入
#   再跑 coloc.abf。
#   判读：PP4_cond 高 ⇔ 该基因 eQTL 与 GWAS 信号 i 共享；
#         PP4_cond≈0 而 PP4_base 高 ⇔ 原共定位由其他信号 / LD 混合驱动。
#   注：条件集只取「其余 GWAS leads」，不条件化 eQTL 自身信号——
#       eQTL 侧额外的独立信号由 coloc 的 H3（不同因果变异）自然吸收。
#
# 先验敏感性：p1=p2 ∈ {1e-4,1e-3,1e-2} × p12 ∈ {1e-6,1e-5,1e-4}，
#   分别施加于 baseline 与每个条件化数据集（修正版条件结果的稳健性）。
#
# 产出（results/11_finemapping/）：
#   conditional_coloc_results.csv（修正版，覆盖）
#   conditional_coloc_results_invalid_noop.txt（旧 no-op 结果备份）
#   coloc_prior_sensitivity.csv
#   conditional_z_vectors.csv（z / z_cond 逐 SNP，供诊断图）
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))
source(file.path(ROOT, "scripts", "00_ld.R"))

suppressPackageStartupMessages({ library(data.table); library(susieR); library(coloc) })
set_seed()

fm_dir <- ensure_dir(ROOT, "results", "11_finemapping")
update_state("12b_conditional_coloc", "START")

LD_STATE$prefix <- file.path(ROOT, CFG$paths$data, "g1000_eur", "g1000_eur")
ld_init(LD_STATE$prefix)

LOCI <- list(
  chr16 = list(lead = "rs2738814", chr = "16", lead_pos37 = 75516282L,
               genes = c("RP11-252K23.2", "BCAR1"),
               outcome = c(name = "sah", code = "I9_SAH", N = 454456L)),
  chr22 = list(lead = "rs4820308", chr = "22", lead_pos37 = 38176216L,
               genes = c("TRIOBP", "GCAT", "H1F0"),
               outcome = c(name = "hydrocephalus", code = "G6_HYDROCEPH", N = 465926L)))

EQTL_TSV <- file.path(ROOT, CFG$paths$data, "eqtlcat_brain", "eqtlgen_full_targets.tsv")
N_EQTL <- 31684L
RIDGE_STEPS <- c(0, 1e-8, 1e-6, 1e-4, 1e-2)

# ------------------------------------------------------------
# 数据提取（与 12 相同）
# ------------------------------------------------------------
eqtl_all <- fread(EQTL_TSV, sep = "\t", showProgress = FALSE)
eqtl_all[, sym_u := toupper(sym)]
log_msg("eQTL 全量目标记录: ", nrow(eqtl_all), " 行 / ", uniqueN(eqtl_all$sym), " 基因")

extract_gwas <- function(code, lead_snp, half_mb) {
  f <- file.path(ROOT, CFG$paths$data, paste0("finngen_R12_", code, ".tsv"))
  d <- fread(f, sep = "\t", showProgress = FALSE,
             select = c("snp", "#chrom", "pos", "ref", "alt",
                        "pval", "beta", "sebeta", "af_alt"))
  ctr <- d[snp == lead_snp]$pos
  if (!length(ctr)) stop(lead_snp, " 不在 ", code)
  lead_chr <- d[snp == lead_snp]$`#chrom`
  d <- d[`#chrom` == lead_chr & pos >= ctr - half_mb * 1e6 & pos <= ctr + half_mb * 1e6]
  d <- d[!duplicated(snp)]
  d[, chrom := as.character(`#chrom`)]
  d
}

ld_matrix <- function(snps) {
  idx <- match(snps, LD_STATE$snp)
  present <- !is.na(idx)
  G <- matrix(LD_STATE$bm[, idx[present]], ncol = sum(present))
  R <- suppressWarnings(stats::cor(G, use = "pairwise.complete.obs"))
  R <- (R + t(R)) / 2
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < 1e-6) R <- R + diag(1e-6 - min(ev) + 1e-8, nrow(R))
  dimnames(R) <- list(snps[present], snps[present])
  list(R = R, present = present, snps = snps[present])
}

run_susie <- function(pvalues, R, L_max = 5, n_hint = NA_integer_) {
  z <- qnorm(pmax(pvalues, 1e-300) / 2, lower.tail = FALSE)
  best <- NULL; best_n <- -1
  for (L in seq_len(L_max)) {
    s <- tryCatch(susieR::susie_rss(z = z, R = R, L = L, verbose = FALSE, n = n_hint),
                  error = function(e) NULL,
                  warning = function(w) suppressWarnings(
                    susieR::susie_rss(z = z, R = R, L = L, verbose = FALSE, n = n_hint)))
    if (is.null(s) || is.null(s$sets$cs)) next
    n_sig <- length(s$sets$cs)
    if (n_sig > best_n) { best <- s; best_n <- n_sig }
  }
  best
}

safe_solve_inv <- function(M) {
  d <- mean(diag(M)); if (!is.finite(d) || d <= 0) d <- 1
  for (f in RIDGE_STEPS) {
    inv <- tryCatch(solve(M + diag(f * d, nrow(M))), error = function(e) NULL)
    if (!is.null(inv)) return(list(inv = inv, ridge = f))
  }
  stop("LD 条件子矩阵不可逆（含 ridge 阶梯仍失败）")
}

# COJO 式条件化：给定 z 向量、LD 矩阵 R、条件集 S 索引
# 返回 list(z_cond, keep, R2)——z_cond 已方差归一，keep 为有效 SNP 掩码
condition_z <- function(z, R, s_idx, keep_lead_idx = integer(0)) {
  B <- R[, s_idx, drop = FALSE]
  inv <- safe_solve_inv(R[s_idx, s_idx, drop = FALSE])
  coef <- B %*% (inv$inv %*% z[s_idx])          # R[jS] R_SS^{-1} z_S
  z_res <- z - as.numeric(coef)
  Cc <- B %*% inv$inv                            # n×|S|
  R2 <- as.numeric(rowSums(Cc * B))              # R²_{j|S}
  R2 <- pmin(pmax(R2, 0), 0.9999)
  z_cond <- z_res / sqrt(pmax(1 - R2, 0.01))     # 方差归一（下限防炸尾）
  keep <- (1 - R2) > 0.01
  if (length(keep_lead_idx)) keep[keep_lead_idx] <- TRUE
  list(z_cond = z_cond, keep = keep, R2 = R2, ridge = inv$ridge)
}

# ------------------------------------------------------------
# 旧 no-op 结果备份（审计留档）
# ------------------------------------------------------------
old_cond_file <- file.path(fm_dir, "conditional_coloc_results.csv")
if (file.exists(old_cond_file)) {
  old <- fread(old_cond_file)
  fwrite(old, file.path(fm_dir, "conditional_coloc_results_invalid_noop.txt"), sep = "\t")
  log_msg("旧条件共定位结果（no-op）已备份: conditional_coloc_results_invalid_noop.txt (",
          nrow(old), " 行)")
}

# ------------------------------------------------------------
# 与 credible_sets.csv 的 GWAS leads 交叉核对
# ------------------------------------------------------------
cs_ref_file <- file.path(fm_dir, "credible_sets.csv")
cs_ref <- if (file.exists(cs_ref_file)) fread(cs_ref_file) else NULL
check_leads <- function(locus, gene, leads) {
  if (is.null(cs_ref) || !nrow(cs_ref)) return(NA_character_)
  ref <- cs_ref[cs_ref$locus == locus & cs_ref$gene == gene & cs_ref$side == "GWAS"]
  if (!nrow(ref)) return(NA_character_)
  ref_leads <- unique(ref$cs_lead)
  miss <- setdiff(leads, ref_leads); extra <- setdiff(ref_leads, leads)
  if (!length(miss) && !length(extra)) "match" else
    paste0("mismatch: missing=", paste(miss, collapse = ","), " extra=", paste(extra, collapse = ","))
}

# ------------------------------------------------------------
# 主循环
# ------------------------------------------------------------
cond_all <- list(); prior_all <- list(); zvec_all <- list(); drop_all <- list()
k_cond <- k_prior <- k_zv <- k_drop <- 0L

for (ln in names(LOCI)) {
  L <- LOCI[[ln]]; oc <- L$outcome
  gdt_full <- extract_gwas(oc["code"], L$lead, 1.0)
  ctr38 <- gdt_full[snp == L$lead]$pos[1]
  log_msg("== ", ln, " ", L$lead, " | GWAS ", oc["code"], " GRCh38 pos ", ctr38,
          " 区域 SNP ", nrow(gdt_full))

  for (g in L$genes) {
    eq <- eqtl_all[sym_u == toupper(g)]
    if (!nrow(eq)) { log_warn("无 eQTL: ", g); next }
    ctr37 <- L$lead_pos37
    eq_w <- eq[BP >= ctr37 - 1e6 & BP <= ctr37 + 1e6]
    gw_w <- gdt_full[pos >= ctr38 - 1e6 & pos <= ctr38 + 1e6]
    common <- intersect(unique(eq_w$SNP), unique(gw_w$snp))
    if (length(common) < 200) { log_msg("  ", g, ": 共有 SNP 过少，跳过"); next }
    eq_w <- eq_w[match(common, SNP)]; gw_w <- gw_w[match(common, snp)]
    ok <- !is.na(eq_w$p) & !is.na(eq_w$b) & !is.na(eq_w$SE) & eq_w$SE > 0 &
          !is.na(gw_w$pval) & !is.na(gw_w$beta) & !is.na(gw_w$sebeta) & gw_w$sebeta > 0 &
          !is.na(eq_w$Freq) & eq_w$Freq > 0 & eq_w$Freq < 1 &
          !is.na(gw_w$af_alt) & gw_w$af_alt > 0 & gw_w$af_alt < 1
    if (sum(ok) < 200) { log_msg("  ", g, ": 有效 SNP 过少，跳过"); next }
    eq_w <- eq_w[ok]; gw_w <- gw_w[ok]; common <- common[ok]

    # ---- 等位基因对齐（12 旧版缺失，实测 flip 18.2–18.5%）----
    # eQTLGen 的 b 对应其 A1（AssessedAllele）；FinnGen 的 beta 对应 alt。
    # A1==alt → 同向；A1==ref → beta 需翻转；其他（互补链/多等位）→ 剔除。
    a1u <- toupper(eq_w$A1); a2u <- toupper(eq_w$A2)
    refu <- toupper(gw_w$ref); altu <- toupper(gw_w$alt)
    same_dir <- a1u == altu & a2u == refu
    flip_dir <- a1u == refu & a2u == altu
    b_eq_aligned <- ifelse(flip_dir, -eq_w$b, eq_w$b)
    keep_allele <- same_dir | flip_dir
    n_drop_allele <- sum(!keep_allele)
    if (n_drop_allele > 0)
      log_msg("    等位基因对齐: 同向 ", sum(same_dir), " / 反向翻转 ", sum(flip_dir),
              " / 剔除 ", n_drop_allele)
    eq_w <- eq_w[keep_allele]; gw_w <- gw_w[keep_allele]
    common <- common[keep_allele]
    b_eq_aligned <- b_eq_aligned[keep_allele]
    if (length(common) < 200) { log_msg("  ", g, ": 对齐后 SNP 过少，跳过"); next }

    # LD 面板覆盖筛选：present 掩码必须**同时**作用于 SNP 名与全部平行向量
    # （此前的 match(common, eq_w$SNP) 写法在 eq_w 重排后恒等返回 1..n，
    #  b_eq_aligned 未做 present 掩码 → beta 与 SNP 名错位 → coloc 输入损坏）
    ld_idx <- match(common, LD_STATE$snp)
    ld_present <- !is.na(ld_idx)
    lm <- ld_matrix(common)
    common <- lm$snps
    eq_w <- eq_w[ld_present]; gw_w <- gw_w[ld_present]
    b_eq_aligned <- b_eq_aligned[ld_present]
    log_msg("  ", g, " ±1Mb: ", length(common), " 共有 SNP（LD 面板覆盖）")

    se_eq <- eq_w$SE; se_gw <- gw_w$sebeta
    z_eq <- qnorm(pmax(eq_w$p, 1e-300) / 2, lower.tail = FALSE) * sign(b_eq_aligned)
    z_gw <- qnorm(pmax(gw_w$pval, 1e-300) / 2, lower.tail = FALSE) * sign(gw_w$beta)

    # ---- SuSiE（GWAS 侧定独立信号；与 12 同参数以复现 leads）----
    s_eq <- run_susie(eq_w$p, lm$R, n_hint = N_EQTL)
    s_gw <- run_susie(gw_w$pval, lm$R, n_hint = as.integer(oc["N"]))
    n_cs_eq <- if (is.null(s_eq$sets$cs)) 0 else length(s_eq$sets$cs)
    n_cs_gw <- if (is.null(s_gw$sets$cs)) 0 else length(s_gw$sets$cs)
    log_msg("    SuSiE: eQTL ", n_cs_eq, " CS / GWAS ", n_cs_gw, " CS")
    if (n_cs_gw == 0) { log_msg("    GWAS 侧无 CS，跳过条件分析"); next }
    gw_pip <- susieR::susie_get_pip(s_gw)
    leads <- sapply(s_gw$sets$cs, function(idx) common[idx[which.max(gw_pip[idx])]])
    lc <- check_leads(ln, g, leads)
    log_msg("    GWAS leads: ", paste(leads, collapse = ","), " | 与 credible_sets.csv: ", lc)

    mk_data <- function(beta, varbeta, MAF, N, snps = common) {
      list(snp = snps, pvalues = pmin(2 * pnorm(-abs(beta / sqrt(varbeta))), 1),
           beta = beta, varbeta = varbeta, MAF = MAF, N = N, type = "quant")
    }
    maf_eq <- pmin(eq_w$Freq, 1 - eq_w$Freq)
    maf_gw <- pmin(gw_w$af_alt, 1 - gw_w$af_alt)
    N_gw <- as.integer(oc["N"])

    run_coloc <- function(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5) {
      # suppressWarnings：仅 sdY.est 的「从 MAF/varbeta 估计 sdY」确定性提示
      tryCatch(suppressWarnings(coloc::coloc.abf(d1, d2, p1 = p1, p2 = p2, p12 = p12)),
               error = function(e) { log_err("coloc.abf 失败: ", conditionMessage(e)); NULL })
    }
    pp_get <- function(res, nm) { v <- res$summary[[nm]]; as.numeric(if (is.null(v)) NA_real_ else v[1]) }

    # ---- baseline（真实 beta，对齐后；修正版复算作参照）----
    abf0 <- run_coloc(mk_data(b_eq_aligned, se_eq^2, maf_eq, N_EQTL),
                      mk_data(gw_w$beta, se_gw^2, maf_gw, N_gw))
    if (!is.null(abf0)) {
      k_cond <- k_cond + 1L
      cond_all[[k_cond]] <- data.table(
        locus = ln, gene = g, outcome = oc["name"], analysis = "baseline",
        signal = 0L, cond_lead = NA_character_, other_leads = NA_character_,
        n_signals_gwas = length(leads), n_cond_snps = length(common),
        PP.H0.abf = pp_get(abf0, "PP.H0.abf"), PP.H1.abf = pp_get(abf0, "PP.H1.abf"),
        PP.H2.abf = pp_get(abf0, "PP.H2.abf"), PP.H3.abf = pp_get(abf0, "PP.H3.abf"),
        PP.H4.abf = pp_get(abf0, "PP.H4.abf"), ridge = NA_real_,
        r2_lead_vs_others = NA_real_)
    }

    # ---- 逐信号条件化（保留信号 i，剔除其余信号）----
    for (ci in seq_along(leads)) {
      li <- which(common == leads[ci])
      s_idx <- which(common %in% leads[-ci])
      if (!length(s_idx)) {
        log_msg("    信号 ", ci, " (", leads[ci], "): 无其他 lead 可条件化，= baseline")
        s_idx <- li  # 条件化自身 → z_res=0，仅作占位；结果不写
        next
      }
      c_gw <- condition_z(z_gw, lm$R, s_idx, keep_lead_idx = li)
      c_eq <- condition_z(z_eq, lm$R, s_idx, keep_lead_idx = li)
      keep <- c_gw$keep
      log_msg("    信号 ", ci, " (", leads[ci], "): 条件化后保留 ", sum(keep), "/",
              length(common), " SNP；lead 的 1−R²|S = ",
              sprintf("%.3f", 1 - c_gw$R2[li]))
      beta_eq_c <- c_eq$z_cond * se_eq; vb_eq_c <- se_eq^2
      beta_gw_c <- c_gw$z_cond * se_gw; vb_gw_c <- se_gw^2
      k_snps <- common[keep]
      abf1 <- run_coloc(mk_data(beta_eq_c[keep], vb_eq_c[keep], maf_eq[keep], N_EQTL, k_snps),
                        mk_data(beta_gw_c[keep], vb_gw_c[keep], maf_gw[keep], N_gw, k_snps))
      if (is.null(abf1)) next
      k_cond <- k_cond + 1L
      cond_all[[k_cond]] <- data.table(
        locus = ln, gene = g, outcome = oc["name"], analysis = "conditional",
        signal = ci, cond_lead = leads[ci],
        other_leads = paste(leads[-ci], collapse = ","),
        n_signals_gwas = length(leads), n_cond_snps = sum(keep),
        PP.H0.abf = pp_get(abf1, "PP.H0.abf"), PP.H1.abf = pp_get(abf1, "PP.H1.abf"),
        PP.H2.abf = pp_get(abf1, "PP.H2.abf"), PP.H3.abf = pp_get(abf1, "PP.H3.abf"),
        PP.H4.abf = pp_get(abf1, "PP.H4.abf"), ridge = c_gw$ridge,
        r2_lead_vs_others = 1 - c_gw$R2[li])
      log_msg("      条件后 PP4=", sprintf("%.4f", pp_get(abf1, "PP.H4.abf")),
              " PP3=", sprintf("%.4f", pp_get(abf1, "PP.H3.abf")))

      # ---- z 向量留档（诊断图用）----
      k_zv <- k_zv + 1L
      zvec_all[[k_zv]] <- data.table(
        locus = ln, gene = g, outcome = oc["name"], signal = ci, cond_lead = leads[ci],
        snp = common,
        z_gwas = round(z_gw, 4), z_gwas_cond = round(c_gw$z_cond, 4),
        z_eqtl = round(z_eq, 3), z_eqtl_cond = round(c_eq$z_cond, 3))

      # ---- 先验敏感性（条件化数据集）----
      for (p1 in c(1e-4, 1e-3, 1e-2)) for (p12 in c(1e-6, 1e-5, 1e-4)) {
        r <- run_coloc(mk_data(beta_eq_c[keep], vb_eq_c[keep], maf_eq[keep], N_EQTL, k_snps),
                       mk_data(beta_gw_c[keep], vb_gw_c[keep], maf_gw[keep], N_gw, k_snps),
                       p1 = p1, p2 = p1, p12 = p12)
        if (is.null(r)) next
        k_prior <- k_prior + 1L
        prior_all[[k_prior]] <- data.table(
          locus = ln, gene = g, outcome = oc["name"], analysis = "conditional",
          signal = ci, cond_lead = leads[ci], p1 = p1, p2 = p1, p12 = p12,
          PP.H4.abf = pp_get(r, "PP.H4.abf"))
      }
    }

    # ---- 先验敏感性（baseline）----
    if (!is.null(abf0)) {
      for (p1 in c(1e-4, 1e-3, 1e-2)) for (p12 in c(1e-6, 1e-5, 1e-4)) {
        r <- run_coloc(mk_data(b_eq_aligned, se_eq^2, maf_eq, N_EQTL),
                       mk_data(gw_w$beta, se_gw^2, maf_gw, N_gw), p1 = p1, p2 = p1, p12 = p12)
        if (is.null(r)) next
        k_prior <- k_prior + 1L
        prior_all[[k_prior]] <- data.table(
          locus = ln, gene = g, outcome = oc["name"], analysis = "baseline",
          signal = 0L, cond_lead = NA_character_, p1 = p1, p2 = p1, p12 = p12,
          PP.H4.abf = pp_get(r, "PP.H4.abf"))
      }
    }

    # ---- drop-CS 敏感性（处理 lead 共线性：chr16 rs59347518×rs11639783 r²=0.948）----
    # COJO 条件化在近共线 lead 间不稳定（条件矩阵病态、方差归一放大噪声）。
    # 替代验证：把「目标信号 CS」整块剔除后重跑 baseline coloc.abf——
    # 若 PP4 掉落 → 原共定位由被剔除的该信号驱动；若 PP4 保持 → 共定位由
    # 剩余区域（含目标信号）驱动，与条件化结论交叉印证。
    if (TRUE) {
      for (ci in seq_along(leads)) {
        cs_idx_gw <- s_gw$sets$cs[[ci]]
        drop_snps <- common[cs_idx_gw]
        kk <- !common %in% drop_snps
        if (sum(kk) < 200) next
        rd <- run_coloc(mk_data(b_eq_aligned[kk], se_eq[kk]^2, maf_eq[kk], N_EQTL, common[kk]),
                        mk_data(gw_w$beta[kk], se_gw[kk]^2, maf_gw[kk], N_gw, common[kk]))
        if (is.null(rd)) next
        k_drop <- k_drop + 1L
        drop_all[[k_drop]] <- data.table(
          locus = ln, gene = g, outcome = oc["name"], drop_signal = ci,
          dropped_cs_lead = leads[ci], n_dropped = length(drop_snps),
          n_remaining = sum(kk),
          PP.H4.abf = pp_get(rd, "PP.H4.abf"))
        log_msg("    drop-CS ", ci, " (", leads[ci], ", 剔 ", length(drop_snps), " SNP): PP4=",
                sprintf("%.4f", pp_get(rd, "PP.H4.abf")))
      }
    }
  }
}

# ------------------------------------------------------------
# 写出
# ------------------------------------------------------------
cond_dt <- rbindlist(cond_all, fill = TRUE)
prior_dt <- rbindlist(prior_all, fill = TRUE)
zv_dt <- if (length(zvec_all)) rbindlist(zvec_all) else data.table()
drop_dt <- if (length(drop_all)) rbindlist(drop_all) else data.table()
fwrite(cond_dt, old_cond_file)
fwrite(prior_dt, file.path(fm_dir, "coloc_prior_sensitivity.csv"))
fwrite(zv_dt, file.path(fm_dir, "conditional_z_vectors.csv"))
fwrite(drop_dt, file.path(fm_dir, "coloc_drop_cs_sensitivity.csv"))

log_msg("产出: 条件共定位 ", nrow(cond_dt), " 行; 先验敏感性 ", nrow(prior_dt),
        " 行; z 向量 ", nrow(zv_dt), " 行; drop-CS ", nrow(drop_dt), " 行")
print(cond_dt[, .(locus, gene, signal, cond_lead, n_cond_snps,
                  PP4 = round(PP.H4.abf, 4), PP3 = round(PP.H3.abf, 4))])
print(drop_dt[, .(locus, gene, dropped_cs_lead, n_dropped, PP4 = round(PP.H4.abf, 4))])
update_state("12b_conditional_coloc", "DONE",
             paste0("conditional ", nrow(cond_dt), " / prior_sens ", nrow(prior_dt),
                    " / drop_cs ", nrow(drop_dt)))
log_msg("=== 12b 完成 ===")
