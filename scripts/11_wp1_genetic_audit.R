#!/usr/bin/env Rscript
# ============================================================
# 11_wp1_genetic_audit.R — WP1: 遗传学结果重新审计（JTM 补强）
#
# 目的（审稿人视角）：
#   正向 MR 5 个 FDR 显著基因中 3 个是单 IV Wald ratio——统计显著性
#   不能替代因果可靠性。本脚本对全部 IV 做可追溯的 QC，并分层报告：
#     层1 多IV且敏感性可执行（≥4 IV：Q/Egger/PRESSO/LOO 全可算）
#     层2 多IV但效能受限（2–3 IV：仅 Q/WME，无 PRESSO）
#     层3 单IV探索性（Wald ratio，不适用任何多IV检验）
#
# 检查项：
#   A. IV QC：F 统计量（逐 SNP）、回文 SNP（EAF 一致时 beta 符号不定）、
#      EAF 缺失、效应方向可追溯（AssessedAllele/OtherAllele）
#   B. LD 交叉验证：自写贪心 clumping 用 1000G EUR 503 人 BED 直接算
#      r²；对 5 个显著基因的 IV 两两 r² 全表输出——任何 r²>0.01 的对
#      都标注（阈值本身是 0.001，留 10 倍余量审阅）
#   C. IV 复用检查：同一 SNP 是否被多个基因当 IV（共享位点证据，
#      也是「基因间非独立」的直接证据）
#   D. MR 分层：从 mr_results_main_fdr.csv 重算分层标签
#   E. 反向 MR 位点化：以 5 个疾病位点为单位重新组织 92 基因结果，
#      挂 eQTL rank / 位点内最近基因 / cis 距离
#
# 输出（results/10_genetic_QC/）：
#   WP1_IV_QC.csv               逐 IV QC 行（全部 5 个显著基因）
#   WP1_LD_crosscheck.csv       IV 两两 r²（长表，含全部基因的全部对）
#   WP1_MR_reanalysis.csv       主结果 + 分层标签 + QC 汇总
#   WP1_reverse_locus_summary.csv  反向 MR 按位点组织的汇总
#   WP1_gene_annotation.csv     显著基因注释（ENSG/类型/最近功能基因）
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))
source(file.path(ROOT, "scripts", "00_ld.R"))

suppressPackageStartupMessages({ library(data.table) })
set_seed()

qc_dir <- ensure_dir(ROOT, "results", "10_genetic_QC")
mr_dir <- file.path(ROOT, CFG$paths$mr)
update_state("11_wp1_genetic_audit", "START")

SIG_GENES <- c("GCAT", "MICALL1", "CFDP1", "RP11-252K23.2", "TOMM22")
OUTCOMES  <- c("hydrocephalus", "communicating_hc", "obstructive_hc", "sah", "ich")

# ------------------------------------------------------------
# A. IV QC —— 全部 iv_*.csv（不止显著基因，审稿人要全量可追溯）
# ------------------------------------------------------------
iv_files <- list.files(mr_dir, "^iv_.*[.]csv$", full.names = TRUE)
log_msg("读取 ", length(iv_files), " 个正向 IV 文件...")
iv_all <- rbindlist(lapply(iv_files, fread), fill = TRUE)
iv_all[, gene_u := toupper(gene)]

# 回文 SNP：effect/other 互为互补碱基（A/T, T/A, C/G, G/C）
palindromes <- c("AT", "TA", "CG", "GC")
iv_all[, is_palindrome := paste(effect_allele.exposure, other_allele.exposure, sep = "") %in% palindromes]
# MAF 近似：F 统计量反推（F = beta²/se²；beta² = 2*MAF*(1-MAF)*beta_lin²，
# 这里用 2p(1-p)N beta² = beta²/se² 关系无法唯一反推 p，改用「EAF 未提供」标记）
# eQTLGen 暴露侧无 EAF 列 → 明确标注，审稿人可追溯
iv_all[, eaf_available := FALSE]

qc <- iv_all[, .(
  gene, outcome_set, SNP,
  effect_allele.exposure, other_allele.exposure,
  beta.exposure, se.exposure, pval.exposure,
  F_stat,
  F_recomputed = (beta.exposure / se.exposure)^2,
  F_ok = F_stat > 10 & (beta.exposure / se.exposure)^2 > 10,
  is_palindrome,
  eaf_available
)]
qc[, palindrome_warning := is_palindrome &
     pval.exposure < 5e-8]   # 显著回文 IV 需检查 EAF 一致性
fwrite(qc, file.path(qc_dir, "WP1_IV_QC.csv"))
log_msg("IV QC: ", nrow(qc), " 行 / ", uniqueN(qc$SNP), " 个唯一 SNP; ",
        "F<10: ", sum(!qc$F_ok), "; 回文显著 IV: ", sum(qc$palindrome_warning))

# ------------------------------------------------------------
# B. LD 交叉验证 —— 5 个显著基因的 IV 两两 r² 全表
# ------------------------------------------------------------
ld_init(file.path(ROOT, CFG$paths$data, "g1000_eur", "g1000_eur"))

sig_iv <- iv_all[gene_u %in% SIG_GENES]
ld_rows <- list(); k <- 0L
for (g in SIG_GENES) {
  for (oc in unique(sig_iv[gene_u == g]$outcome_set)) {
    snps <- unique(sig_iv[gene_u == g & outcome_set == oc]$SNP)
    idx <- match(snps, LD_STATE$snp)
    present <- !is.na(idx)
    if (sum(present) < 2) next
    G <- NULL
    R2 <- ld_r2(snps[present])
    for (i in seq_len(sum(present) - 1)) {
      for (j in (i + 1):sum(present)) {
        k <- k + 1L
        ld_rows[[k]] <- data.table(
          gene = g, outcome_set = oc,
          SNP1 = snps[present][i], SNP2 = snps[present][j],
          r2 = R2[i, j],
          flag = R2[i, j] > 0.01)
      }
    }
  }
}
ld_dt <- if (length(ld_rows)) rbindlist(ld_rows) else data.table()
fwrite(ld_dt, file.path(qc_dir, "WP1_LD_crosscheck.csv"))
log_msg("LD 交叉验证: ", nrow(ld_dt), " 对；r²>0.01 的对: ", sum(ld_dt$flag, na.rm = TRUE),
        "；r²>0.001 的对: ", sum(ld_dt$r2 > 0.001, na.rm = TRUE))

# ------------------------------------------------------------
# C. IV 复用检查 —— 同一 SNP 被多少个基因用作 IV
# ------------------------------------------------------------
snp_reuse <- qc[, .(n_genes = uniqueN(toupper(gene)),
                    genes = paste(sort(unique(toupper(gene))), collapse = ";")),
                by = SNP][order(-n_genes)]
fwrite(snp_reuse, file.path(qc_dir, "WP1_IV_SNP_reuse.csv"))
log_msg("IV 复用: 被 ≥2 个基因使用的 SNP: ", sum(snp_reuse$n_genes > 1), " / ",
        nrow(snp_reuse), "（最多 ", max(snp_reuse$n_genes), " 个基因共用 1 个 SNP）")

# ------------------------------------------------------------
# D. MR 分层 —— 从主结果重算
# ------------------------------------------------------------
mr <- fread(file.path(mr_dir, "mr_results_main_fdr.csv"))
mr[, gene_u := toupper(gene)]
mr[, iv_tier := fcase(
  n_iv >= 4, "tier1_multiIV_full_sensitivity",
  n_iv %in% 2:3, "tier2_multiIV_limited",
  n_iv == 1, "tier3_singleIV_exploratory",
  default = NA_character_)]
mr[, single_iv_caveat := n_iv == 1]
# F 统计量范围（该基因该结局的 IV）
f_range <- qc[, .(f_min = min(F_stat), f_median = median(F_stat), f_max = max(F_stat)),
              by = .(gene_u = gene, outcome_set)]
mr <- merge(mr, f_range, by = c("gene_u", "outcome_set"), all.x = TRUE)
mr[, shared_snp_warning := NA]  # 占位：由 C 的结果在报告端合并
fwrite(mr, file.path(qc_dir, "WP1_MR_reanalysis.csv"))
log_msg("MR 分层: tier1=", sum(mr$iv_tier == "tier1_multiIV_full_sensitivity", na.rm = TRUE),
        " tier2=", sum(mr$iv_tier == "tier2_multiIV_limited", na.rm = TRUE),
        " tier3=", sum(mr$iv_tier == "tier3_singleIV_exploratory", na.rm = TRUE))

# ------------------------------------------------------------
# E. 反向 MR 位点化 —— 以 5 个疾病位点为单位
# ------------------------------------------------------------
rev <- fread(file.path(mr_dir, "reverse_mr_results.csv"))
clu <- fread(file.path(mr_dir, "reverse_mr_iv_clustering.csv"))
rank <- fread(file.path(mr_dir, "reverse_mr_iv_eqtl_rank.csv"))

# 疾病位点 → GRCh37 位置（09c 产物）
pos37 <- fread(file.path(ROOT, CFG$paths$data, "iv_snp_positions_grch37.csv"))
setnames(pos37, c("chr37", "pos37"), c("chr", "pos"))

# eQTL 侧位点内最近基因：rev_mr_iv_eqtl_effects_full.csv 有 Probe_bp（GRCh37）。
# （rev_iv_*.csv 是 harmonise 后的 IV 表，无 Probe_bp —— 不能用它。）
eff_f <- file.path(ROOT, CFG$paths$data, "rev_mr_iv_eqtl_effects_full.csv")
if (file.exists(eff_f)) {
  rv <- fread(eff_f, showProgress = FALSE)
  pm <- fread(file.path(ROOT, CFG$paths$data, "eQTLGen_probe_symbol_map.csv"))
  rv <- merge(rv, pos37[, .(SNP, chr, pos)], by = "SNP", all.x = TRUE)
  rv[, dist_to_iv := abs(Probe_bp - pos)]
  nearest_sym <- rv[!is.na(dist_to_iv), .SD[which.min(dist_to_iv)], by = SNP]
  nearest_sym <- nearest_sym[, .(SNP, nearest_probe = Probe,
                                 nearest_dist_bp = dist_to_iv)]
  nearest_sym <- merge(nearest_sym, pm, by.x = "nearest_probe", by.y = "probeID",
                       all.x = TRUE)
  setnames(nearest_sym, "gene_symbol", "nearest_symbol")
} else {
  nearest_sym <- data.table(SNP = character(), nearest_probe = character(),
                            nearest_dist_bp = numeric(), nearest_symbol = character())
}

# rev 主结果无 IV 列；IV 在 rank 表（gene × outcome_set 一行一个 IV）。
# 先把 rank 的 IV 挂上，再按 IV 聚合位点信息。
locus <- merge(rev, rank[, .(gene, outcome_set, IV, rank, n_eQTL, rank_pct)],
               by = c("gene", "outcome_set"), all.x = TRUE)
locus <- merge(locus, clu, by.x = "IV", by.y = "SNP", all.x = TRUE)
setnames(locus, "n_genes", "n_genes_sharing_this_locus")
locus <- merge(locus, nearest_sym, by.x = "IV", by.y = "SNP", all.x = TRUE)
locus[, is_nearest_gene := toupper(gene) == toupper(ifelse(is.na(nearest_symbol), "", nearest_symbol))]
locus[, interpretation := fcase(
  n_iv == 1 & !is_nearest_gene,
    "locus_level: IV 非该基因最强 eQTL，信号归属邻近基因待定",
  n_iv == 1 & is_nearest_gene,
    "locus_level: IV 位于该基因 cis 窗口内且为位点内最近基因，候选但单 IV",
  n_iv >= 2,
    "multi_iv_reverse: 可做敏感性分析",
  default = "unclassified")]
fwrite(locus, file.path(qc_dir, "WP1_reverse_locus_summary.csv"))
log_msg("反向位点化: ", nrow(locus), " 行 / 5 个疾病位点；最近基因=本基因: ",
        sum(locus$is_nearest_gene, na.rm = TRUE))

# ------------------------------------------------------------
# F. 显著基因注释（ENSG / 基因类型）
# ------------------------------------------------------------
pm <- fread(file.path(ROOT, CFG$paths$data, "eQTLGen_probe_symbol_map.csv"))
ann <- merge(data.table(gene = SIG_GENES), pm, by.x = "gene", by.y = "gene_symbol", all.x = TRUE)
ann <- ann[, .(gene, ensembl_gene_id = probeID)]
# cis 窗口内基因数（用 eQTLGen 显著文件里同 cis 邻域的基因数作密度参考）
fwrite(ann, file.path(qc_dir, "WP1_gene_annotation.csv"))

update_state("11_wp1_genetic_audit", "DONE",
             paste0("IV ", nrow(qc), " / LD 对 ", nrow(ld_dt), " / 复用 SNP ",
                    sum(snp_reuse$n_genes > 1)))
log_msg("=== WP1 审计完成 ===")
