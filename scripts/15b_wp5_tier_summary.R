#!/usr/bin/env Rscript
# ============================================================
# 15b_wp5_tier_summary.R — WP5 汇总重算（幂等，不调 API）
#
# 背景：15 主脚本需调 OT GraphQL API（11 基因 × 2 次查询，慢且后台易中断）；
#   API 部分成功后证据表已落盘（gene_function_evidence.csv /
#   drug_target_evidence.csv），本脚本只做合并 + 证据分级，可反复重跑。
#
# 分级（预注册，2026-11-19 修订：max_clinical_stage 是枚举字符串非数字；
#   WITHDRAWAL/SUSPENDED 不算可用药物证据）：
#   T1 drug_or_late_clinical  : PHASE_3/PHASE_4/FILED/APPROVED
#   T2 clinical_candidate     : 有药物记录且非撤回/中止（如 PHASE_1/2）
#   T2 withdrawn_or_suspended : 仅撤回/中止药物记录 → 无现行可用药物
#   T3 ot_association_support : 无药物；OT score ≥ 0.2
#   T4 computational_only     : 仅计算预测
# ============================================================
suppressPackageStartupMessages(library(data.table))
ROOT <- "H:/脑积水11-13"
out_dir <- file.path(ROOT, "results", "15_translational_target")
core <- data.table(
  gene = c("GCAT","CFDP1","MICALL1","TOMM22","TRIOBP","RP11-252K23.2",
           "CTSS","CD1C","SERPINA3","AQP1","CLDN5"),
  tier = c("A","A","C","C","B","B","aux","aux","aux","aux","aux"),
  ensg = c("ENSG00000100116","ENSG00000153774","ENSG00000100139","ENSG00000100216",
           "ENSG00000100106","ENSG00000261783","ENSG00000163131","ENSG00000158481",
           "ENSG00000111199","ENSG00000240583","ENSG00000184113"))
func_dt <- fread(file.path(out_dir, "gene_function_evidence.csv"))
drug_dt <- fread(file.path(out_dir, "drug_target_evidence.csv"))
dgi <- fread(file.path(ROOT, "results/09_drug_docking/dgidb_interactions.csv"))
setnames(dgi, c("gene","dgi_drug","dgi_score"))
dgi[, dgi_drug_count := .N, by = gene]
dgi_u <- unique(dgi[, .(gene, dgi_drug_count)])
gen_ev <- data.table(
  gene = core$gene,
  mr_sig = c(1L,1L,1L,1L,0L,1L,0L,0L,0L,0L,0L),
  mr_tier = c("tier1_multiIV","tier1_multiIV","tier3_singleIV","tier3_singleIV",
              "singleIV_exploratory","singleIV_exploratory",NA,NA,NA,NA,NA),
  coloc_strong = c(0L,0L,0L,0L,1L,1L,0L,0L,0L,0L,0L),
  brain_replication = c("3/13 tissues",NA,NA,NA,"11/13","13/13",NA,NA,NA,NA,NA),
  indep_direction = c("partial (3/3 sources)",NA,NA,"yes (1 IV)",NA,
                      "yes (5/5 SNPs x 3 sources)",NA,NA,NA,NA,NA),
  transcriptomic_meta = c("ns","ns (I2=0.25, 3/3 layers)","ns","ns","ns",
                          "not_evaluable (no microarray probe)","ns",
                          "sig (I2=0.91)","sig (I2=0.89)","ns","ns"))
sum_dt <- Reduce(function(x,y) merge(x,y,by="gene",all.x=TRUE),
  list(core, func_dt[, .(gene, ot_biotype, n_associated_diseases, top_disease,
                         ot_score_top, ot_genetic_source_top)],
       drug_dt[, .(gene, n_drug_candidates, max_clinical_stage, top_drug)],
       dgi_u, gen_ev))
sum_dt[, evidence_tier := fcase(
  n_drug_candidates > 0 & max_clinical_stage %in% c("PHASE_3","PHASE_4","FILED","APPROVED"),
  "T1_drug_or_late_clinical",
  n_drug_candidates > 0 & !(max_clinical_stage %in% c("WITHDRAWAL","SUSPENDED","UNKNOWN")),
  "T2_clinical_candidate",
  n_drug_candidates > 0, "T2_withdrawn_or_suspended",
  !is.na(ot_score_top) & ot_score_top >= 0.2, "T3_ot_association_support",
  default = "T4_computational_only")]
sum_dt[, translational_note := fcase(
  evidence_tier == "T1_drug_or_late_clinical",
  paste0("已有临床期>=3 的药物候选（", top_drug, "）"),
  evidence_tier == "T2_clinical_candidate",
  paste0("存在早期临床候选（", top_drug, "，", max_clinical_stage, "）"),
  evidence_tier == "T2_withdrawn_or_suspended",
  paste0("仅撤回/中止药物记录（", top_drug, "）→ 无现行可用药物"),
  evidence_tier == "T3_ot_association_support",
  "无药物；OT 关联分（含 gwas_credible_sets）支持进一步机制研究",
  default = "仅计算预测证据；优先级最低")]
setorder(sum_dt, evidence_tier, -n_drug_candidates, -ot_score_top, na.last=TRUE)
fwrite(sum_dt, file.path(out_dir, "targetability_summary.csv"))
cat("rows:", nrow(sum_dt), " unique:", uniqueN(sum_dt$gene), "\n")
print(sum_dt[, .(gene, tier, evidence_tier, top_drug, max_clinical_stage,
                 ot_score_top = round(ot_score_top, 3))])
