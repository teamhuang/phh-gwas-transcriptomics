#!/usr/bin/env Rscript
# ============================================================
# 09_confounder_check.R
# IV 混杂关联检验（PhenoScanner 的本地替代方案）
#
# 为什么不用 PhenoScanner：
#   1. PhenoScanner 主机在本机不可达（curl 全部端点返回 000，WebFetch 返回 502）；
#   2. 其 API 需注册 token，本助手不可代为输入凭据。
#   替代方案：FinnGen R12 汇总统计 —— 与本项目结局完全同源、同祖源（芬兰人群）、
#   同一基因组版本（GRCh38），按 rsID 精确匹配，比跨数据库的位置匹配更可靠。
#
# 检验内容（每个 IV × 每个混杂表型）：
#   1) 混杂表型中该 SNP 的效应量是否显著（P < 5e-8）；
#   2) 该关联方向是否与「IV→疾病」方向相反（提示混杂可能解释 MR 效应）；
#   3) 混杂表型中的 beta 与疾病 beta 的符号关系。
# 输出：
#   results/09_confounder/confounder_iv_assoc.csv   —— 每个 IV×混杂表型的原始关联
#   results/09_confounder/confounder_snp_summary.csv —— 每个 SNP 的汇总判定
#   results/09_confounder/confounder_flagged_genes.csv —— 被标记的基因
#   results/09_confounder/confounder_summary.csv    —— 总体统计
#
# 前置：bash scripts/09_confounder_download.sh
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages(library(data.table))
set_seed()

mr_dir    <- ensure_dir(ROOT, CFG$paths$mr)
conf_dir  <- ensure_dir(ROOT, CFG$paths$data, "confounders")
out_dir   <- ensure_dir(ROOT, CFG$paths$confounder)
update_state("09_confounder", "START")

# YAML 里的科学计数法（如 5.0e-8）会被 read_yaml 解析成 character
numify <- function(x) {
  if (is.character(x)) {
    v <- suppressWarnings(as.numeric(x))
    if (!is.na(v)) return(v)
  }
  x
}

# ------------------------------------------------------------
# 1. 混杂表型定义（读 config/config.yaml → mr.confounder_check.traits）
#    与 09_confounder_download.sh 一一对应
# ------------------------------------------------------------
cfg_cf <- CFG$mr$confounder_check
CONF_P <- numify(cfg_cf$p_threshold %||% 5e-8)
tr <- cfg_cf$traits
conf_traits <- data.table(
  endpoint = vapply(tr, function(x) x$endpoint, ""),
  label    = vapply(tr, function(x) x$label, "")
)
log_msg("混杂表型: ", nrow(conf_traits), " 个（阈值 P<", CONF_P, "）")

# ------------------------------------------------------------
# 2. 收集 IV（正向 + 反向）
# ------------------------------------------------------------
log_msg("读取 IV 清单...")
IV_COLS <- c("gene", "outcome_set", "SNP",
             "effect_allele.exposure", "other_allele.exposure",
             "beta.exposure", "se.exposure",
             "effect_allele.outcome", "other_allele.outcome",
             "beta.outcome", "se.outcome", "pval.outcome")
iv_f <- list.files(mr_dir, "^iv_.*[.]csv$", full.names = TRUE)
iv_r <- list.files(mr_dir, "^rev_iv_.*[.]csv$", full.names = TRUE)

read_ivs <- function(files, dir_tag) {
  if (!length(files)) return(NULL)
  rbindlist(lapply(files, function(x) {
    d <- fread(x, select = IV_COLS)
    d[, direction := dir_tag]
    d
  }), fill = TRUE)
}
# 正向：暴露 = eQTL（IV 是 cis-eQTL），效应量语义为「表达 → 疾病」
# 反向：暴露 = 疾病（IV 是疾病全基因组显著 SNP），效应量语义为「疾病 → 表达」
ivs <- rbindlist(list(read_ivs(iv_f, "forward"), read_ivs(iv_r, "reverse")),
                 fill = TRUE)
n_fwd <- sum(ivs$direction == "forward")
log_msg("IV 行数: ", nrow(ivs), "（正向 ", n_fwd, "，反向 ", nrow(ivs) - n_fwd, "）")

# 每个 SNP 只查一次混杂表型，再合并回 IV 行
snps <- unique(ivs$SNP)
log_msg("唯一 IV SNP: ", length(snps))

# ------------------------------------------------------------
# 3. 逐个混杂表型扫描（按 rsID 精确匹配）
#    FinnGen 列: #chrom pos ref alt rsids nearest_genes pval mlogp beta sebeta af_alt ...
# ------------------------------------------------------------
scan_one <- function(ep, label, snp_vec) {
  f <- file.path(conf_dir, paste0("finngen_R12_", ep, ".gz"))
  if (!file.exists(f)) {
    log_warn("缺少混杂表型文件，跳过: ", ep)
    return(NULL)
  }
  # 只读需要的列；按 rsids 过滤
  cols <- c("#chrom", "pos", "ref", "alt", "rsids", "pval", "mlogp",
            "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls")
  d <- fread(f, select = cols, showProgress = FALSE)
  d <- d[rsids %in% snp_vec]
  if (!nrow(d)) {
    log_msg("  ", ep, ": 0 个 IV SNP 命中")
    return(NULL)
  }
  # rsids 可能是逗号分隔的多个 rsID → 拆开
  # 注意：by=.I 时 j 之外的列会被丢弃，必须在 j 里显式保留
  d <- d[, .(rsids = unlist(strsplit(rsids, ",")),
             ref = ref, alt = alt, pos = pos,
             pval = pval, beta = beta, sebeta = sebeta, af_alt = af_alt), by = .I]
  d <- d[rsids %in% snp_vec]
  d <- d[!duplicated(rsids)]
  d[, `:=`(endpoint = ep, conf_label = label,
           conf_p = as.numeric(pval), conf_beta = as.numeric(beta),
           conf_se = as.numeric(sebeta), conf_af = as.numeric(af_alt))]
  log_msg("  ", ep, ": 命中 ", nrow(d), " / ", length(snp_vec), " 个 IV SNP")
  d[, .(SNP = rsids, endpoint, conf_label, conf_p, conf_beta, conf_se,
        conf_af, conf_ref = ref, conf_alt = alt, conf_pos = pos)]
}

log_msg("扫描 FinnGen R12 混杂表型...")
assoc <- rbindlist(lapply(seq_len(nrow(conf_traits)), function(i) {
  scan_one(conf_traits$endpoint[i], conf_traits$label[i], snps)
}), fill = TRUE)

if (!nrow(assoc)) {
  log_warn("无任何混杂关联结果")
  update_state("09_confounder", "DONE", "0 命中")
  quit(save = "no", status = 0)
}
log_msg("混杂关联表: ", nrow(assoc), " 行")

# ------------------------------------------------------------
# 4. 方向一致性：混杂关联方向 vs IV→疾病方向
#
# 只对**正向 MR 的 IV**（cis-eQTL 作工具变量）做混杂判定：
#   反向 MR 的 IV 是疾病位点本身，它与任何表型的关联是「按构造」存在的，
#   不是混杂，混进去只会制造假阳性。
#
#   正向语义：暴露 = 基因表达（ea_exp），结局 = 疾病（ea_out）。
#   混杂 beta 以 conf_alt 为准（FinnGen beta 是 alt 的效应）。
#   统一换算到 effect_allele.exposure 上再比较符号。
# ------------------------------------------------------------
iv_fwd <- ivs[direction == "forward"]
# assoc 每个 (SNP, endpoint) 唯一；iv_fwd 每个 (gene, outcome_set, SNP) 一行
# → merge 后每个 IV × 每个混杂表型一行
# 注意：同一 SNP 可服务于多个基因（实测 9 个 SNP 跨 >1 基因）→ 键在 x 侧重复，
#       data.table 默认拒绝 1:many 连接，必须显式 allow.cartesian=TRUE
m <- merge(iv_fwd, assoc, by = "SNP", all.x = TRUE, allow.cartesian = TRUE)

# 把混杂 beta 换算到 effect_allele.exposure 上
flip_conf <- function(conf_beta, conf_alt, conf_ref, target_allele) {
  ifelse(is.na(target_allele), NA_real_,
    ifelse(conf_alt == target_allele, conf_beta,
      ifelse(conf_ref == target_allele, -conf_beta, NA_real_)))
}
m[, conf_beta_on_ea := flip_conf(conf_beta, conf_alt, conf_ref,
                                 effect_allele.exposure)]

# 把疾病 beta 换算到 effect_allele.exposure 上
flip_out <- function(ob, ea_out, oa_out, target) {
  ifelse(is.na(ea_out) | is.na(target), NA_real_,
    ifelse(ea_out == target, ob,
      ifelse(oa_out == target, -ob, NA_real_)))
}
m[, beta_out_on_ea := flip_out(beta.outcome, effect_allele.outcome,
                               other_allele.outcome, effect_allele.exposure)]

m[, dir_conf_vs_disease := ifelse(is.na(conf_beta_on_ea) | is.na(beta_out_on_ea), NA_character_,
                            ifelse(sign(conf_beta_on_ea) == sign(beta_out_on_ea),
                                   "same", "opposite"))]
m[, dir_conf_vs_exposure := ifelse(is.na(conf_beta_on_ea) | is.na(beta.exposure), NA_character_,
                             ifelse(sign(conf_beta_on_ea) == sign(beta.exposure),
                                    "same", "opposite"))]
m[, conf_significant := !is.na(conf_p) & conf_p < CONF_P]
m[, pval_disease := pval.outcome]

fwrite(m, file.path(out_dir, "confounder_iv_assoc.csv"))

# ------------------------------------------------------------
# 5. SNP 级汇总
# ------------------------------------------------------------
snp_sum <- m[, .(
  n_traits     = .N,
  n_sig        = sum(conf_significant %in% TRUE),
  sig_traits   = paste(unique(conf_label[which(conf_significant %in% TRUE)]), collapse = ";"),
  min_conf_p   = min(conf_p, na.rm = TRUE),
  max_abs_conf_beta = max(abs(conf_beta), na.rm = TRUE),
  # 只在「显著关联」的混杂表型上统计方向相反的次数（否则会被大量不显著的
  # 弱关联稀释，得出无意义的计数）
  n_sig_opposite_vs_disease = sum(conf_significant %in% TRUE &
                                    dir_conf_vs_disease == "opposite")
), by = SNP]
snp_sum[, confounded := n_sig > 0]
log_msg("IV SNP 中与混杂表型显著关联的: ", sum(snp_sum$confounded), " / ", nrow(snp_sum))
fwrite(snp_sum, file.path(out_dir, "confounder_snp_summary.csv"))

# ------------------------------------------------------------
# 6. 基因级汇总（仅正向 IV）
# ------------------------------------------------------------
gene_sum <- m[, .(
  n_iv            = uniqueN(SNP),
  n_iv_confounded = uniqueN(SNP[which(conf_significant %in% TRUE)]),
  conf_traits     = paste(unique(conf_label[which(conf_significant %in% TRUE)]), collapse = ";"),
  n_sig_opposite  = sum(conf_significant %in% TRUE &
                          dir_conf_vs_disease == "opposite"),
  n_tested_traits = uniqueN(conf_label)
), by = .(gene, outcome_set)]
gene_sum[, confounded := n_iv_confounded > 0]
fwrite(gene_sum, file.path(out_dir, "confounder_gene_summary.csv"))
fwrite(gene_sum[confounded == TRUE], file.path(out_dir, "confounder_flagged_genes.csv"))

# ------------------------------------------------------------
# 7. 总体统计（summary_dt 的构造挪到 7b 之后 —— 需要 dir_stab 的指标）
# ------------------------------------------------------------
# 实际接受混杂检验的 SNP 只有**正向 IV**（反向 IV 是疾病位点本身，
# 与混杂表型的关联按构造存在，纳入只会制造假阳性）→ 报告须区分
# 「收进候选池的 IV SNP 数」与「实际检验的 IV SNP 数」。
n_fwd_snps <- uniqueN(ivs[ direction == "forward"]$SNP)
n_rev_snps <- uniqueN(ivs[ direction == "reverse"]$SNP)

# 按混杂表型汇总（便于写 Limitations）
by_trait <- m[conf_significant %in% TRUE, .(n_sig_iv = uniqueN(SNP),
                                            n_assoc = .N), by = .(endpoint, conf_label)]
fwrite(by_trait, file.path(out_dir, "confounder_by_trait.csv"))

# 显著关联明细（报告与人工复核用）
sig_detail <- m[conf_significant %in% TRUE,
                .(gene, outcome_set, SNP,
                  conf_label, conf_p, conf_beta, conf_beta_on_ea,
                  beta_out_on_ea, beta.exposure,
                  dir_conf_vs_disease, dir_conf_vs_exposure,
                  effect_allele.exposure, effect_allele.outcome,
                  conf_ref, conf_alt)]
fwrite(sig_detail[order(conf_p)], file.path(out_dir, "confounder_significant_detail.csv"))
log_msg("显著关联明细: ", nrow(sig_detail), " 行（", uniqueN(sig_detail$SNP), " 个 SNP）")

# ------------------------------------------------------------
# 7b. 方向判定的**稳定性**检验
#
#    sig_detail 的每一行是 (gene, SNP, trait, 结局)。同一个
#    (gene, SNP, trait) 会在 5 个疾病结局上各出现一次 → 这 5 行是
#    **伪重复**（同一个混杂关联，结局侧换了 5 次），不是 5 个独立证据。
#    报告里任何「方向相反 N 次」的计数都必须先折叠到 (gene,SNP,trait)
#    层面，否则会把 5 个结局当成 5 票。
#
#    折叠后检验两件事：
#      (a) dir_conf_vs_disease 在 5 个结局之间是否稳定？
#          疾病 beta 在不同结局上本就可能变号（尤其 ich 的 |beta| 中位
#          仅 0.024，是全部结局里最弱的），若混杂 beta 固定而疾病 beta
#          变号，则「方向相反」纯属结局侧噪声，不能作为混杂证据。
#      (b) dir_conf_vs_exposure 在同一 (SNP, trait) 被多个基因共享时是否
#          稳定？暴露 beta 是**基因特异**的，同一位点对不同基因可有相反
#          符号 → 混杂与暴露「同向/反向」的判定本身依赖基因归属，
#          说明该轴无法独立于基因做混杂判定。
# ------------------------------------------------------------
dir_stab <- sig_detail[, .(
  n_outcomes       = .N,
  conf_p           = min(conf_p),
  conf_beta_on_ea  = conf_beta_on_ea[1],
  beta_exposure    = beta.exposure[1],
  dir_vs_exposure  = dir_conf_vs_exposure[1],
  n_same_vs_disease  = sum(dir_conf_vs_disease == "same"),
  n_opposite_vs_disease = sum(dir_conf_vs_disease == "opposite"),
  n_genes_sharing  = uniqueN(gene)
), by = .(gene, SNP, conf_label)]

# 注意：`:=` 右侧的 .N 指的是**整张表**的行数，不是分组大小 → 必须用 n_outcomes 列
dir_stab[, dir_vs_disease_unanimous :=
           n_same_vs_disease == n_outcomes | n_opposite_vs_disease == n_outcomes]
dir_stab[, dir_vs_disease_verdict :=
           ifelse(n_same_vs_disease == n_outcomes, "same",
           ifelse(n_opposite_vs_disease == n_outcomes, "opposite", NA_character_))]
dir_stab[, dir_flips_across_outcomes := !dir_vs_disease_unanimous]
fwrite(dir_stab[order(conf_p)], file.path(out_dir, "confounder_direction_stability.csv"))

n_units <- nrow(dir_stab)
n_unan  <- sum(dir_stab$dir_vs_disease_unanimous)
n_flip  <- sum(dir_stab$dir_flips_across_outcomes)
log_msg("方向稳定性: ", n_units, " 个 (gene,SNP,trait) 折叠单元；",
        "跨结局方向一致 ", n_unan, "，翻转 ", n_flip)

# 同一 (SNP, trait) 被多个基因共享时，conf~exposure 轴是否一致
shared_chk <- dir_stab[, .(n_genes = uniqueN(gene),
                           n_same = sum(dir_vs_exposure == "same"),
                           n_opposite = sum(dir_vs_exposure == "opposite")),
                       by = .(SNP, conf_label)]
shared_chk[, flips_across_genes := n_same > 0 & n_opposite > 0]
shared_chk <- shared_chk[n_genes > 1]
fwrite(shared_chk, file.path(out_dir, "confounder_shared_snp_direction.csv"))
log_msg("共享 (SNP,trait) 中 conf~exposure 方向随基因归属翻转: ",
        sum(shared_chk$flips_across_genes), " / ", nrow(shared_chk))

# ------------------------------------------------------------
# 7c. 总体统计表（放在 7b 之后，以便带上方向稳定性指标）
# ------------------------------------------------------------
summary_dt <- data.table(
  metric = c("n_iv_rows_forward", "n_iv_rows_reverse",
             "n_unique_iv_snps",
             "n_forward_iv_snps_tested", "n_reverse_iv_snps_excluded",
             "n_confounder_traits", "n_assoc_rows",
             "n_snps_significant_with_any_trait",
             "n_genes_tested", "n_genes_with_confounded_iv",
             "conf_significance_threshold",
             "n_direction_units_gene_snp_trait",
             "n_direction_unanimous_across_outcomes",
             "n_direction_flips_across_outcomes"),
  value  = c(n_fwd, nrow(ivs) - n_fwd, length(snps),
             n_fwd_snps, n_rev_snps,
             nrow(conf_traits), nrow(m),
             sum(snp_sum$confounded),
             uniqueN(gene_sum$gene), sum(gene_sum$confounded),
             sprintf("%g", CONF_P),
             nrow(dir_stab),
             sum(dir_stab$dir_vs_disease_unanimous),
             sum(dir_stab$dir_flips_across_outcomes))
)
fwrite(summary_dt, file.path(out_dir, "confounder_summary.csv"))
log_msg("总体: ", sum(gene_sum$confounded), " / ", uniqueN(gene_sum$gene),
        " 个基因存在与混杂表型显著关联的 IV")

# ------------------------------------------------------------
# 8. 位点级归因：混杂 IV 是否落在已知的共享位点里
#
#    §3.5.2 已证明 chr16 rs2738814 与 chr22 rs4820308 两个位点各自被
#    多个基因共享（BCAR1/RP11-252K23.2、GCAT/H1F0/TRIOBP）。
#    这里检验：混杂关联显著的 IV 是否也落在这些位点附近 ——
#    若是，则「混杂」与「多基因共享位点」是同一现象的两个侧面，
#    而不是独立的第四类证据。
# ------------------------------------------------------------
# 用混杂表型文件里的 GRCh38 坐标给 15 个 SNP 定位（任取一个存在的表型即可）
ref_ep <- conf_traits$endpoint[1]
ref_f <- file.path(conf_dir, paste0("finngen_R12_", ref_ep, ".gz"))
if (file.exists(ref_f)) {
  rd <- fread(ref_f, select = c("#chrom", "pos", "rsids"), showProgress = FALSE)
  snp_pos <- unique(rd[rsids %in% unique(sig_detail$SNP),
                        .(SNP = rsids, chr38 = `#chrom`, pos38 = pos)])
  snp_pos <- snp_pos[!duplicated(SNP)]

  # 已知共享位点（来自 06c 的 gtex_brain_coloc_locus_summary.csv）
  known_locus <- data.table(
    locus = c("chr16_rs2738814", "chr22_rs4820308"),
    chr38 = c(16L, 22L), pos38 = c(75482384L, 37780209L))
  LOC_WIN <- 500000L

  for (i in seq_len(nrow(known_locus))) {
    L <- known_locus[i]
    hit <- snp_pos[chr38 == L$chr38 & abs(pos38 - L$pos38) <= LOC_WIN]
    if (nrow(hit)) {
      sig_detail[SNP %in% hit$SNP, known_locus := L$locus]
      log_msg("混杂 IV 落在已知共享位点 ", L$locus, " 内: ",
              paste(hit$SNP, collapse = ", "))
    }
  }
  fwrite(sig_detail[order(conf_p)], file.path(out_dir, "confounder_significant_detail.csv"))

  # 位点级汇总：每个混杂位点涉及哪些基因
  if (!is.null(sig_detail$known_locus)) {
    loc_sum <- sig_detail[!is.na(known_locus), .(
      n_genes = uniqueN(gene),
      genes   = paste(sort(unique(gene)), collapse = ";"),
      n_snps  = uniqueN(SNP),
      snps    = paste(sort(unique(SNP)), collapse = ";"),
      traits  = paste(sort(unique(conf_label)), collapse = ";")),
      by = known_locus]
    fwrite(loc_sum, file.path(out_dir, "confounder_locus_summary.csv"))
  }
}

update_state("09_confounder", "DONE",
             paste0(sum(snp_sum$confounded), "/", nrow(snp_sum), " SNP 显著关联"))
log_msg("=== 09_confounder_check 完成 ===")
