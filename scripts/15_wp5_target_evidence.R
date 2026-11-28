#!/usr/bin/env Rscript
# ============================================================
# 15_wp5_target_evidence.R — WP5: 转化靶点证据库（v2，schema 已实测）
#
# 重构（方案决定）：删除「GCAT×MC-1 对接」作为转化主结果，改为
#   Genetically informed therapeutic target prioritization。
#
# OT GraphQL schema（2026-11-19 实测确定）：
#   target { biotype functionDescriptions associatedDiseases { count
#     rows { disease { name } score datasourceScores { id score } } }
#     drugAndClinicalCandidates { count rows { maxClinicalStage
#     drug { id name } } } }
#   （knownDrugs 字段已不存在于 Target；score 是标量 Float）
#
# 分级（预注册）：
#   T1 已有药物/临床候选（drugAndClinicalCandidates count>0，maxClinicalStage≥3）
#   T2 临床候选（1≤maxClinicalStage<3）
#   T3 有 OT 关联分支持（score ≥ 0.2）或强功能注释
#   T4 仅计算预测
# ============================================================

suppressPackageStartupMessages({ library(data.table); library(httr); library(jsonlite) })

ROOT <- "H:/脑积水11-13"
out_dir <- file.path(ROOT, "results", "15_translational_target")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
log_msg <- function(...) message(sprintf("[WP5-target] %s", paste0(...)))

core <- data.table(
  gene = c("GCAT", "CFDP1", "MICALL1", "TOMM22", "TRIOBP", "RP11-252K23.2",
           "CTSS", "CD1C", "SERPINA3", "AQP1", "CLDN5"),
  tier = c("A", "A", "C", "C", "B", "B", "aux", "aux", "aux", "aux", "aux"),
  ensg = c("ENSG00000100116", "ENSG00000153774", "ENSG00000100139",
           "ENSG00000100216", "ENSG00000100106", "ENSG00000261783",
           "ENSG00000163131", "ENSG00000158481", "ENSG00000111199",
           "ENSG00000240583", "ENSG00000184113"))

ot_query <- function(ensg) {
  q <- sprintf(paste0('{"query":"{ target(ensemblId: \\"%s\\") { approvedSymbol biotype ',
                      'functionDescriptions associatedDiseases { count rows { disease { name } ',
                      'score datasourceScores { id score } } } drugAndClinicalCandidates { count ',
                      'rows { maxClinicalStage drug { id name } } } } }"}'), ensg)
  r <- POST("https://api.platform.opentargets.org/api/v4/graphql",
            body = q, content_type_json(), timeout(60))
  if (http_error(r)) return(NULL)
  j <- fromJSON(content(r, as = "text", encoding = "UTF-8"), simplifyVector = TRUE)
  if (!is.null(j$errors)) return(NULL)
  j$data$target
}

func_rows <- list(); drug_rows <- list(); kf <- 0L; kd <- 0L
for (i in seq_len(nrow(core))) {
  e <- core$ensg[i]; g <- core$gene[i]
  t <- tryCatch(ot_query(e), error = function(e) NULL)
  if (is.null(t)) {
    log_msg(g, ": OT 查询失败")
    kf <- kf + 1L
    func_rows[[kf]] <- data.table(gene = g, tier = core$tier[i], ensg = e,
                                  ot_biotype = NA_character_, ot_function = NA_character_,
                                  n_associated_diseases = NA_integer_, top_disease = NA_character_,
                                  ot_score_top = NA_real_, ot_genetic_source_top = NA_real_)
    kd <- kd + 1L
    drug_rows[[kd]] <- data.table(gene = g, ensg = e, n_drug_candidates = NA_integer_,
                                  max_clinical_stage = NA_integer_, top_drug = NA_character_)
    next
  }
  ad <- t$associatedDiseases
  rows <- tryCatch(as.data.frame(ad$rows), error = function(e) NULL)
  if (!is.null(rows) && nrow(rows) > 0) {
    top1 <- rows[1, ]
    ds <- top1$datasourceScores
    gen_sc <- if (!is.null(ds) && is.data.frame(ds) && nrow(ds) > 0) {
      gwas <- ds[ds$id == "gwas_credible_sets", ]
      if (nrow(gwas) > 0) gwas$score[1] else NA_real_
    } else NA_real_
    kf <- kf + 1L
    fd <- t$functionDescriptions
    if (!is.null(fd) && length(fd) > 1) fd <- fd[1]   # 多 isoform 文本向量 → 只取第一段
    func_rows[[kf]] <- data.table(
      gene = g, tier = core$tier[i], ensg = e,
      ot_biotype = t$biotype,
      ot_function = if (is.null(fd)) NA_character_ else substr(fd, 1, 200),
      n_associated_diseases = ad$count,
      top_disease = top1$disease$name, ot_score_top = top1$score,
      ot_genetic_source_top = gen_sc)
  } else {
    kf <- kf + 1L
    func_rows[[kf]] <- data.table(gene = g, tier = core$tier[i], ensg = e,
                                  ot_biotype = t$biotype, ot_function = NA_character_,
                                  n_associated_diseases = ad$count, top_disease = NA_character_,
                                  ot_score_top = NA_real_, ot_genetic_source_top = NA_real_)
  }
  drc <- t$drugAndClinicalCandidates
  rr <- tryCatch(as.data.frame(drc$rows), error = function(e) NULL)
  if (!is.null(rr) && nrow(rr) > 0) {
    kd <- kd + 1L
    drug_rows[[kd]] <- data.table(gene = g, ensg = e,
                                  n_drug_candidates = drc$count,
                                  max_clinical_stage = max(rr$maxClinicalStage, na.rm = TRUE),
                                  top_drug = paste(head(rr$drug$name, 3), collapse = "; "))
  } else {
    kd <- kd + 1L
    drug_rows[[kd]] <- data.table(gene = g, ensg = e, n_drug_candidates = drc$count,
                                  max_clinical_stage = 0L, top_drug = NA_character_)
  }
  log_msg(g, ": diseases=", func_rows[[kf]]$n_associated_diseases,
          " score=", round(func_rows[[kf]]$ot_score_top, 3),
          " drugs=", drug_rows[[kd]]$n_drug_candidates)
  Sys.sleep(1)
}

func_dt <- rbindlist(func_rows, fill = TRUE)
drug_dt <- rbindlist(drug_rows, fill = TRUE)

# DGIdb（08 已有）
dgi_file <- file.path(ROOT, "results", "09_drug_docking", "dgidb_interactions.csv")
dgi <- if (file.exists(dgi_file)) fread(dgi_file) else data.table(gene = character(), drug = character(), score = numeric())
setnames(dgi, c("gene", "dgi_drug", "dgi_score"))
dgi[, dgi_drug_count := .N, by = gene]
dgi_u <- unique(dgi[, .(gene, dgi_drug_count)])

# 本项目遗传证据
gen_ev <- data.table(
  gene = core$gene,
  mr_sig = c(1L, 1L, 1L, 1L, 0L, 1L, 0L, 0L, 0L, 0L, 0L),
  mr_tier = c("tier1_multiIV", "tier1_multiIV", "tier3_singleIV", "tier3_singleIV",
              "singleIV_exploratory", "singleIV_exploratory", NA, NA, NA, NA, NA),
  coloc_strong = c(0L, 0L, 0L, 0L, 1L, 1L, 0L, 0L, 0L, 0L, 0L),
  brain_replication = c("3/13 tissues", NA, NA, NA, "11/13", "13/13", NA, NA, NA, NA, NA),
  indep_direction = c("partial (3/3 sources)", NA, NA, "yes (1 IV)", NA,
                      "yes (5/5 SNPs x 3 sources)", NA, NA, NA, NA, NA),
  transcriptomic_meta = c("ns", "ns (I2=0.25, 3/3 layers)", "ns", "ns", "ns",
                          "not_evaluable (no microarray probe)", "ns",
                          "sig (I2=0.91)", "sig (I2=0.89)", "ns", "ns"))

sum_dt <- Reduce(function(x, y) merge(x, y, by = "gene", all.x = TRUE),
                 list(core, func_dt[, .(gene, ot_biotype, n_associated_diseases, top_disease,
                                        ot_score_top, ot_genetic_source_top)],
                      drug_dt[, .(gene, n_drug_candidates, max_clinical_stage, top_drug)],
                      dgi_u, gen_ev))
sum_dt[, evidence_tier := fcase(
  n_drug_candidates > 0 & max_clinical_stage %in% c("PHASE_3", "PHASE_4", "FILED", "APPROVED"),
  "T1_drug_or_late_clinical",
  n_drug_candidates > 0 & !(max_clinical_stage %in% c("WITHDRAWAL", "SUSPENDED", "UNKNOWN")),
  "T2_clinical_candidate",
  n_drug_candidates > 0, "T2_withdrawn_or_suspended",
  !is.na(ot_score_top) & ot_score_top >= 0.2, "T3_ot_association_support",
  default = "T4_computational_only")]
sum_dt[, translational_note := fcase(
  evidence_tier == "T1_drug_or_late_clinical",
  paste0("已有临床期>=3 的药物候选（", top_drug, "）；本项目遗传证据不改变成药性结论"),
  evidence_tier == "T2_clinical_candidate",
  paste0("存在早期临床候选（", top_drug, "，", max_clinical_stage, "）"),
  evidence_tier == "T2_withdrawn_or_suspended",
  paste0("仅撤回/中止药物记录（", top_drug, "）→ 无现行可用药物"),
  evidence_tier == "T3_ot_association_support",
  "无药物；OT 关联分（含 gwas_credible_sets）支持进一步机制研究",
  default = "仅计算预测证据；优先级最低")]
setorder(sum_dt, evidence_tier, -n_drug_candidates, -ot_score_top, na.last = TRUE)

fwrite(func_dt, file.path(out_dir, "gene_function_evidence.csv"))
fwrite(drug_dt, file.path(out_dir, "drug_target_evidence.csv"))
fwrite(sum_dt, file.path(out_dir, "targetability_summary.csv"))
log_msg("产出: ", nrow(func_dt), " 功能行 / ", nrow(drug_dt), " 药物行 / ", nrow(sum_dt), " 汇总")
print(sum_dt[, .(gene, tier, evidence_tier, n_drug_candidates, max_clinical_stage,
                 n_associated_diseases, ot_score_top = round(ot_score_top, 3))])
