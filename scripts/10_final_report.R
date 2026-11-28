#!/usr/bin/env Rscript
# ============================================================
# 10_final_report.R — 汇总各模块结果 → Markdown 总报告
# 含：GSE 核实表、阈值达标表、高置信基因、局限声明、STROBE-MR
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({ library(data.table) })

rp_dir <- ensure_dir(ROOT, CFG$paths$report)
update_state("10_report", "START")

p <- function(f) file.path(ROOT, f)
exists_dt <- function(f) file.exists(p(f))
read_or_na <- function(f) if (exists_dt(f)) fread(p(f)) else NULL
# 从 metric/value 两列的汇总表里取某个指标的字符串值
get_metric <- function(dt, metric_name) {
  if (is.null(dt) || !nrow(dt)) return("NA")
  v <- dt[dt$metric == metric_name, value]
  if (!length(v)) "NA" else as.character(v[1])
}

# ---------- 阈值达标表 ----------
# 注意：单元格内不能出现未转义的竖线「|」—— Markdown 会把它当列分隔符，
# 导致该行被拆成多列并出现空单元格。|log2FC|、|r| 这类写法必须写成 \|…\|。
thr <- data.table(
  module = c("DEG", "WGCNA", "富集", "ML", "MR", "MR敏感性", "共定位", "SMR", "scRNA", "对接"),
  metric = c("adj.P / \\|log2FC\\|", "R² / \\|r\\| / MM / GS", "q", "算法交集", "IV P / F / IVW P",
             "Q / Egger / PRESSO", "PP.H4", "FDR / HEIDI", "nFeature / MT%", "结合能 / RMSD"),
  threshold = c("< 0.05 / > 1 (0.585)", "> 0.85 / > 0.5 / > 0.8 / > 0.2", "< 0.05",
                "≥ 2", "5e-8 / > 10 / < 0.05 (FDR)", "均 > 0.05", "> 0.8", "< 0.05 / > 0.05",
                "200-6000 / < 10-20%", "≤ -7 kcal/mol / < 2 Å"),
  status = "见各模块输出"
)

# ---------- 高置信基因 ----------
# 06 实际输出 integrated_hypothesis.csv（evidence_score）+ smr_heidi_summary.csv
ih <- read_or_na("results/06_coloc_smr/integrated_hypothesis.csv")
coloc_res <- read_or_na("results/06_coloc_smr/coloc_results.csv")
smr_res <- read_or_na("results/06_coloc_smr/smr_heidi_summary.csv")
mr <- read_or_na("results/05_mr/mr_results_main_fdr.csv")

md <- c(
  "---",
  sprintf("# %s", CFG$project$title),
  sprintf("生成时间: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "",
  "> **结论定位：假设生成（hypothesis-generating）**。本分析为纯计算研究，未经实验验证。",
  "",
  "## 1. 数据核实（编号可靠性）",
  "",
  "| FinnGen 终点 | 物种 | 组织 | 病例/对照 | 状态 |",
  "|---|---|---|---|---|"
)


ecc <- read_or_na("results/01_data/endpoint_case_counts.csv")
if (!is.null(ecc)) {
  md <- c(md, apply(ecc, 1, function(r)
    sprintf("| FinnGen R12 %s | Homo sapiens | - | %s/%s | 已核实 |", r[1], r[3], r[4])))
}
gsev <- read_or_na("results/02_transcriptomics/gse_verification_table.csv")
if (!is.null(gsev)) {
  md <- c(md, "",
          "**GEO 数据集（02 脚本逐条核实）**", "",
          "| GSE | 平台 | n | 组织/分组 | 把握度 | 角色 | 状态 |",
          "|---|---|---|---|---|---|---|")
  md <- c(md, apply(gsev, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
} else {
  md <- c(md, "| GSE13353 / GSE54083 / GSE122897 | 待核 | 动脉瘤壁 | 待核 | 需运行 02 并人工核对 |")
}

md <- c(md, "",
        "## 2. MR 主结果（IVW / Wald, FDR<0.05）", "")
if (!is.null(mr) && nrow(mr)) {
  sig <- mr[mr_sig == TRUE]
  if (nrow(sig)) {
    md <- c(md, "| gene | outcome | n_IV | OR [95%CI] | P | FDR |", "|---|---|---|---|---|---|")
    md <- c(md, apply(sig, 1, function(r)
      sprintf("| %s | %s | %s | %.2f [%.2f, %.2f] | %.2e | %.3f |",
              r[["gene"]], r[["outcome_set"]], r[["n_iv"]],
              as.numeric(r[["OR"]]), as.numeric(r[["OR_lo"]]), as.numeric(r[["OR_hi"]]),
              as.numeric(r[["pval"]]), as.numeric(r[["fdr"]]))))
  } else {
    md <- c(md, "（无 FDR 显著结果——按方案要求如实报告阴性）", "",
            "**最接近显著的 10 条（名义 P）：**", "",
            "| gene | outcome | n_IV | OR [95%CI] | P |", "|---|---|---|---|---|")
    top <- mr[order(pval)][1:min(10, .N)]
    md <- c(md, apply(top, 1, function(r)
      sprintf("| %s | %s | %s | %.2f [%.2f, %.2f] | %.4f |",
              r[["gene"]], r[["outcome_set"]], r[["n_iv"]],
              as.numeric(r[["OR"]]), as.numeric(r[["OR_lo"]]), as.numeric(r[["OR_hi"]]),
              as.numeric(r[["pval"]]))))
  }
} else {
  md <- c(md, "（05 尚未运行）")
}

# ---------- 2b. 反向 MR ----------
rev_mr <- read_or_na("results/05_mr/reverse_mr_results.csv")
rev_cmp <- read_or_na("results/05_mr/reverse_vs_forward_mr.csv")
md <- c(md, "", "## 2b. 反向 MR（疾病 → 基因表达）", "")
if (!is.null(rev_mr) && nrow(rev_mr)) {
  rev_sig <- rev_mr[mr_sig == TRUE]
  md <- c(md, sprintf("- 反向 MR 主检验：%d 行 / %d 个基因（FDR<%.2f 显著 %d 个）",
                      nrow(rev_mr), uniqueN(rev_mr$gene),
                      CFG$mr$fdr, nrow(rev_sig)),
          "",
          "**方法说明**：暴露 = FinnGen 疾病全基因组显著 SNP（G6_HYDROCEPH / I9_SAH）；",
          "结局 = eQTLGen 全量 cis-eQTL（从本地 BESD 经 `smr --beqtl-summary --query 1.0` 提取",
          "127,337,391 行全量汇总统计，**不按结局显著性预筛**，以避免条件化偏倚；",
          "注：R 侧无 BESD 读取器——`qtlbgen`/`BEDPRS` 在 Bioc 3.23 与 CRAN 均不存在，故走 SMR 二进制导出）；",
          "工具变量 = 该基因在疾病 IV 位点上的 cis-eQTL（F>10 后按 LD clumping 去相关）。",
          "结局为基因表达，效应量为标准化 beta（非 OR）。")
  if (nrow(rev_sig)) {
    md <- c(md, "", "**FDR 显著的反向 MR 结果（按 P 排序）**", "",
            "| gene | 疾病 | n_IV | beta [95%CI] | P | FDR | Steiger |",
            "|---|---|---|---|---|---|---|")
    md <- c(md, apply(rev_sig[order(pval)][1:min(30, .N)], 1, function(r)
      sprintf("| %s | %s | %s | %.3f [%.3f, %.3f] | %.2e | %.2e | %s |",
              r[["gene"]], r[["outcome_set"]], r[["n_iv"]],
              as.numeric(r[["beta"]]), as.numeric(r[["beta_lo"]]), as.numeric(r[["beta_hi"]]),
              as.numeric(r[["pval"]]), as.numeric(r[["fdr"]]),
              ifelse(is.na(r[["steiger_correct"]]), "NA",
                     ifelse(as.logical(r[["steiger_correct"]]), "TRUE", "FALSE")))))
  }
  # IV 聚集度：判断信号是位点级还是基因级
  iv_files <- list.files(p("results/05_mr"), pattern = "^rev_iv_.*\\.csv$", full.names = TRUE)
  if (length(iv_files)) {
    ivs <- rbindlist(lapply(iv_files, function(f) {
      d <- fread(f)
      if (!nrow(d)) return(NULL)
      d[, c("gene", "outcome_set", "SNP")]
    }), fill = TRUE)
    if (!is.null(ivs) && nrow(ivs)) {
      snp_tab <- sort(table(ivs$SNP), decreasing = TRUE)
      md <- c(md, "", "**IV 聚集度（关键解读）**", "",
              sprintf("- 92 个基因的反向 MR IV 全部收敛到少数几个疾病位点：%s",
                      paste(sprintf("%s（%d 个基因）", names(snp_tab)[1:min(6, length(snp_tab))],
                                    as.integer(snp_tab)[1:min(6, length(snp_tab))]),
                            collapse = "、")),
              "- 即绝大多数「显著」反向 MR 结果由 1–2 个疾病位点驱动；",
              "- 且该位点上的 eQTL 属于**邻近基因**（非该基因自身的最强 cis-eQTL）",
              "- → 这是**位点级（locus-level）信号，不足以支持基因特异的反向因果路径**。")
    }
    # IV 在该基因自身 eQTL 列表中的排名（量化「位点级」程度）
    rk_f <- file.path(ROOT, CFG$paths$mr, "reverse_mr_iv_eqtl_rank.csv")
    if (file.exists(rk_f)) {
      rk <- fread(rk_f)
      if (nrow(rk)) {
        md <- c(md, "",
                sprintf("- **IV 在该基因自身 eQTL 列表中的强度排名：中位第 %d 名**（每个基因共 %d 个显著 eQTL，中位 %d 个）；",
                        median(rk$rank), median(rk$n_eQTL), median(rk$n_eQTL)),
                sprintf("  - IV 的 P 值 / 该基因最强 eQTL 的 P 值，中位比值 **%.1e** → IV 在该基因内部只是中等强度的 eQTL",
                        median(rk$P_ratio, na.rm = TRUE)),
                sprintf("  - IV 排在该基因 eQTL 列表前 5%% 的仅 **%d / %d** 行",
                        sum(rk$rank_pct < 0.05), nrow(rk)))
      }
    }
  }
  md <- c(md, "",
          "**⚠ 解读限制**：全部 92 个基因的反向 MR 均只有 **1 个 IV**（Wald ratio），",
          "故异质性（Q）、Egger 截距、MR-PRESSO、LOO 在统计上均不可估计（全部 NA）；",
          "22 个 FDR 显著结果**不能表述为「已确立反向因果」**，只能作为位点级提示，",
          "需更大样本与多 IV 数据复核。")
  if (!is.null(rev_cmp) && nrow(rev_cmp) && "fwd_beta" %in% names(rev_cmp)) {
    have_fwd <- sum(!is.na(rev_cmp$fwd_beta))
    if (have_fwd > 0) {
      md <- c(md, "",
              sprintf("- 双向对照（按 gene + outcome 匹配）：%d 行中有正向结果可比 %d 行",
                      nrow(rev_cmp), have_fwd),
              sprintf("- 双向均 FDR<%.2f 显著：**%d 个**（%s）",
                      CFG$mr$fdr, sum(rev_cmp$both_sig == TRUE, na.rm = TRUE),
                      if (sum(rev_cmp$both_sig == TRUE, na.rm = TRUE))
                        paste(rev_cmp[both_sig == TRUE]$gene, collapse = ", ") else "无"),
              sprintf("- 仅正向显著 %d 个；仅反向显著 %d 个",
                      sum(rev_cmp$fwd_only_sig == TRUE, na.rm = TRUE),
                      sum(rev_cmp$rev_only_sig == TRUE, na.rm = TRUE)),
              sprintf("- Steiger 判定反向方向更可能：%d 行",
                      sum(rev_cmp$steiger_supports_reverse == TRUE, na.rm = TRUE)),
              "",
              "> **注意**：正反向 MR 的 beta 是同一协方差在两个回归方向上的斜率，",
              "> 符号在代数上必然相同——**不能用「符号相反/相同」作为方向一致性证据**。",
              "> 方向性诊断以 Steiger 检验为准。")
    }
  }
} else {
  md <- c(md, "（反向 MR 尚未运行，请先执行 scripts/05b_prepare_reverse.R 与 scripts/05b_reverse_mr.R）")
}

md <- c(md, "", "## 3. 共定位 / SMR 与整合证据", "")
if (!is.null(coloc_res) && nrow(coloc_res)) {
  md <- c(md, "### 3.1 coloc.abf", "",
          "| gene | outcome | n_SNP | PP3 | PP4 | verdict |", "|---|---|---|---|---|---|")
  cs <- coloc_res[order(-PP4)][1:min(20, .N)]
  md <- c(md, apply(cs, 1, function(r)
    sprintf("| %s | %s | %s | %.4f | %.4f | %s |",
            r[["gene"]], r[["outcome"]], r[["n_snps"]],
            as.numeric(r[["PP3"]]), as.numeric(r[["PP4"]]), r[["verdict"]])))
  md <- c(md, "",
          sprintf("- 强共定位（PP4 > %.2f）：%d 个基因-结局对",
                  CFG$coloc_smr$coloc$pp_h4_strong,
                  sum(coloc_res$verdict == "strong", na.rm = TRUE)),
          sprintf("- 提示性（PP4 > %.2f）：%d 个基因-结局对",
                  CFG$coloc_smr$coloc$pp_h4_suggestive,
                  sum(coloc_res$verdict == "suggestive", na.rm = TRUE)))
} else {
  md <- c(md, "### 3.1 coloc.abf", "", "（coloc 未产生结果或 06 尚未运行）")
}

if (!is.null(smr_res) && nrow(smr_res)) {
  md <- c(md, "", "### 3.2 SMR / HEIDI", "",
          sprintf("- SMR 检验行数：%s（eQTLGen BESD 全基因组 cis-eQTL）",
                  format(nrow(smr_res), big.mark = ",")),
          sprintf("- 通过 FDR<%.2f 且 HEIDI p>%.2f：%d 行",
                  CFG$coloc_smr$smr$fdr, CFG$coloc_smr$smr$heidi_p,
                  sum(smr_res$pass == TRUE, na.rm = TRUE)),
          sprintf("- 最小 p_SMR：%.3e", min(smr_res$p_SMR, na.rm = TRUE)))
  # 逐结局小结
  smr_by_out <- read_or_na("results/06_coloc_smr/smr_summary_by_outcome.csv")
  if (!is.null(smr_by_out) && nrow(smr_by_out)) {
    md <- c(md, "", "**逐结局 SMR 汇总**", "",
            "| outcome | probes | min p_SMR | FDR 显著 | FDR 显著且过 HEIDI |",
            "|---|---|---|---|---|")
    md <- c(md, apply(smr_by_out, 1, function(r)
      sprintf("| %s | %s | %.2e | %s | %s |", r[["outcome"]], r[["n_probe"]],
              as.numeric(r[["min_p_SMR"]]), r[["n_fdr_sig"]],
              r[["n_fdr_sig_heidi_pass"]])))
  }
  # FDR 显著但 HEIDI 不通过（LD 驱动）
  smr_fail <- read_or_na("results/06_coloc_smr/smr_fdr_sig_heidi_fail.csv")
  if (!is.null(smr_fail) && nrow(smr_fail)) {
    md <- c(md, "", sprintf("**FDR 显著但未通过 HEIDI（提示 LD 驱动而非共因果）：%d 行**",
                            nrow(smr_fail)), "",
            "| gene | outcome | top SNP | p_SMR | FDR | p_HEIDI | nsnp_HEIDI |",
            "|---|---|---|---|---|---|---|")
    md <- c(md, apply(smr_fail[order(smr_fail$p_SMR)][1:min(15, .N)], 1, function(r)
      sprintf("| %s | %s | %s | %.2e | %.3f | %.3f | %s |",
              ifelse(is.na(r[["gene_symbol"]]), r[["probeID"]], r[["gene_symbol"]]),
              r[["outcome"]], r[["topSNP"]], as.numeric(r[["p_SMR"]]),
              as.numeric(r[["fdr"]]), as.numeric(r[["p_HEIDI"]]), r[["nsnp_HEIDI"]])))
  }
}

md <- c(md, "", "### 3.3 整合假设基因（evidence_score）", "")
if (!is.null(ih) && nrow(ih)) {
  md <- c(md, sprintf("- 整合基因总数：%d；evidence_score > 0 的基因：%d",
                      nrow(ih), sum(ih$evidence_score > 0, na.rm = TRUE)),
          "",
          "| gene | coloc强 | coloc提示 | SMR通过 | MR显著 | evidence_score |",
          "|---|---|---|---|---|---|")
  top_ih <- ih[order(-evidence_score)]
  top_ih <- top_ih[top_ih$evidence_score > 0]
  if (nrow(top_ih)) {
    md <- c(md, apply(top_ih[1:min(30, .N)], 1, function(r)
      sprintf("| %s | %s | %s | %s | %s | %s |", r[["gene"]], r[["coloc_strong"]],
              r[["coloc_suggestive"]], r[["smr_pass"]],
              ifelse("mr_sig" %in% names(r), r[["mr_sig"]], "-"),
              r[["evidence_score"]])))
  } else {
    md <- c(md, "（**所有整合基因的 evidence_score 均为 0**——MR / coloc / SMR 三条遗传学路径均未给出通过多重校正与敏感性检验的信号，这是本研究的真实阴性结论）")
  }
} else {
  md <- c(md, "（整合结果待生成）")
}

md <- c(md, "", "### 3.4 三路径交集的关键基因（人工判读）", "")
if (!is.null(mr) && !is.null(rev_mr) && !is.null(coloc_res)) {
  key_genes <- unique(c(mr[mr_sig == TRUE]$gene, rev_mr[mr_sig == TRUE]$gene,
                         coloc_res[verdict %in% c("strong", "suggestive")]$gene))
  key_genes <- toupper(as.character(key_genes))
  fwd_key <- mr[gene %in% key_genes]
  rev_key <- rev_mr[gene %in% key_genes]
  col_key <- coloc_res[gene %in% key_genes]
  # SMR 每个基因有 5 行（每结局一行）→ 只取 p_SMR 最小的那行，否则会显示无关结局的数值
  smr_key <- if (!is.null(smr_res) && nrow(smr_res))
    smr_res[gene_symbol %in% key_genes][order(p_SMR), .SD[1], by = gene_symbol] else NULL
  md <- c(md, "| gene | 正向 MR | 反向 MR | coloc PP4 | SMR (最强结局) |", "|---|---|---|---|---|")
  for (g in key_genes) {
    fm <- fwd_key[gene == g & mr_sig == TRUE]
    fs <- if (nrow(fm)) sprintf("FDR=%.2g", as.numeric(fm$fdr[1])) else "不显著"
    rmv <- rev_key[gene == g & mr_sig == TRUE]
    rs <- if (nrow(rmv)) sprintf("FDR=%.2g", as.numeric(rmv$fdr[1])) else "不显著"
    cr <- col_key[gene == g]
    cs <- if (nrow(cr))
      sprintf("%.3f (%s)", max(as.numeric(cr$PP4), na.rm = TRUE),
              cr$verdict[which.max(cr$PP4)]) else "-"
    sm <- if (!is.null(smr_key)) smr_key[gene_symbol == g] else NULL
    ss <- if (!is.null(sm) && nrow(sm)) {
      heidi <- if ("p_HEIDI" %in% names(sm)) as.numeric(sm$p_HEIDI[1]) else NA_real_
      sprintf("%s FDR=%.2g, HEIDI P=%.3f%s", as.character(sm$outcome[1]),
              as.numeric(sm$fdr[1]), heidi,
              if (!is.na(heidi) && heidi <= (CFG$coloc_smr$smr$heidi_p %||% 0.05))
                "（未通过）" else "")
    } else "-"
    md <- c(md, sprintf("| %s | %s | %s | %s | %s |", g, fs, rs, cs, ss))
  }
  md <- c(md, "",
          "> **注意**：RP11-252K23.2 与 TRIOBP 同时出现在 coloc 强共定位与 SMR 的 FDR 显著集，",
          "> 但在 SMR 中**均未通过 HEIDI**（P=0.005 / 0.035）。coloc 的 PP4（支持共因果）与",
          "> SMR 的 HEIDI（提示 LD 驱动）对同一区域给出方向相反的解读，不能只取其一。")
}

md <- c(md, "",
        "## 3.5 脑组织 eQTL 独立验证（GTEx v10，eQTL Catalogue 全量统计）", "")

brain_coloc  <- read_or_na("results/06_coloc_smr/gtex_brain_coloc.csv")
brain_locus  <- read_or_na("results/06_coloc_smr/gtex_brain_coloc_locus_summary.csv")
brain_repl   <- read_or_na("results/06_coloc_smr/gtex_brain_direction_replication.csv")
blood_coloc  <- read_or_na("results/06_coloc_smr/eqtlgen_blood_unfiltered_coloc.csv")

if (!is.null(brain_coloc) && nrow(brain_coloc)) {
  md <- c(md, "",
    "**目的**：本研究的全部 eQTL 证据（MR 暴露、反向 MR 结局、共定位、SMR）均来自 eQTLGen 全血",
    "（Phase I, n=31,684），而 PHH 的病理部位是脉络丛/室管膜/脑室系统 → 脑组织 eQTL 是更贴近的暴露来源。",
    "本节用 eQTL Catalogue 托管的 **GTEx v10 脑区全量汇总统计**（13 个脑区，未按显著性预筛）",
    "独立复核关键基因。", "",
    "**为何必须用 eQTL Catalogue 的全量统计**：本地 GTEx_V8_cis_eqtl_summary_lite BESD 与",
    "GTEx Portal API **均只返回显著位点**（实测 Brain_Cortex 导出 710,612 行、p 值上界 9.99993e-06，",
    "无一行 p>0.05；TRIOBP v8 API 10,120 条、最大 p=5.31e-05）→ 用它们做共定位等于按结局显著性预筛，",
    "构成条件化偏倚。eQTL Catalogue 的 `*.all.parquet` 是全量统计",
    "（实测 cortex 提取结果：91.3% 的行 p>0.05，中位 p=0.466），故采用此源。",
    "eQTL Catalogue 基于 GRCh38、eQTLGen 基于 GRCh37 → 方向比较时已做互补链等位基因对齐。", "",
    "**提取完整性（2026-11-16 修正并重验）**：提取器最初用 eQTLGen 的 **GRCh37**",
    "位点窗口去筛 eQTL Catalogue 的 **GRCh38** parquet row group，跨版本坐标偏移",
    "（当时 367 个正向 IV 上实测中位 371 kb、最大 2.87 Mb；含反向 IV 后 369 个上",
    "为 327 kb / 2.87 Mb，最大偏移不变）导致整段 row group 被跳过——cortex 的 chr16+chr22",
    "共 96 个 row group 只选中 72 个，**漏 45 个**；抽取 300 个「缺失」TRIOBP rsID",
    "直查远程 parquet，**74 个确实存在且基因归属正确**，证明是提取器真实丢数据。",
    "现改为用 Ensembl REST 的 **GRCh38 TSS**（TSS ±1 Mb）按染色体分别判定 row group",
    "位置相交（混合染色体组按全部窗口），并把 NOL12 的 Ensembl ID 更新为现行",
    "ENSG00000273899（旧 ID 已撤销，旧实现该基因整基因 0 行）。",
    "修正后与「读全 chr16+chr22 全部 row group」的 ground truth 逐一核对：",
    "cortex **19/19** 目标基因的不同 rsID 数与新结果**完全一致**（0 处偏少）；",
    "13 个脑区全部重跑，相对旧版新增 87,718 行、**丢失 0 行**，",
    "唯一 top eQTL 有变化的是 NOL12（旧实现因 Ensembl ID 已撤销而整基因 0 行）；",
    "其余每个基因的 top eQTL（SNP + p）完全不变 → **coloc 的信号来源未被破坏**",
    "（位点级汇总表与修正前逐值相同）。", "")

  md <- c(md, "### 3.5.1 方向性复制：全血 IV 在脑组织中是否仍是同一基因的 cis-eQTL", "")
  if (!is.null(brain_repl) && nrow(brain_repl)) {
    n_found <- sum(brain_repl$found_in_brain)
    n_sig <- sum(brain_repl$found_in_brain & brain_repl$brain_p < 0.05, na.rm = TRUE)
    n_conc <- sum(brain_repl$dir_concordant %in% TRUE, na.rm = TRUE)
    n_disc <- sum(brain_repl$dir_concordant %in% FALSE, na.rm = TRUE)
    sig_rows <- brain_repl[brain_repl$found_in_brain == TRUE & brain_repl$brain_p < 0.05]
    conc_rate <- if (nrow(sig_rows)) mean(sig_rows$dir_concordant == TRUE, na.rm = TRUE) else NA_real_
    md <- c(md, sprintf(
      "共 %s 个 gene×tissue 组合（23 个目标基因 × 13 个脑区）；脑区 eQTL 中**可检出该 IV** 的组合 %s（%.1f%%），",
      format(nrow(brain_repl), big.mark = ","), format(n_found, big.mark = ","),
      100 * n_found / nrow(brain_repl)), "",
      sprintf("其中脑区侧达到名义显著（P<0.05）的 %s 个，**效应方向与 eQTLGen 全血一致 %s 个 / 相反 %s 个**（一致率 %.1f%%）。",
        format(n_sig, big.mark = ","), format(n_conc, big.mark = ","),
        format(n_disc, big.mark = ","), 100 * conc_rate), "",
      "各脑区 eQTL 样本量仅 180–298（GTEx v10），远小于 eQTLGen 全血的 31,684，",
      "故「脑区中检不出」只能解读为**检出力不足**，不构成对该基因的否证。", "")
  }

  md <- c(md, "### 3.5.2 共定位复核：脑组织 eQTL 侧重跑 coloc.abf", "",
    "为使脑区 PP4 与主分析可比，本节额外建立**「全血 · 未筛选」基线**：",
    "从 eQTLGen 全量汇总统计（127,337,391 行）抽取目标基因的全部 cis 记录（160,023 行，71.9% 的行 p>0.05），",
    "用**与脑区完全相同**的流程重跑 coloc。两者 PP4 因此在同一尺度上。", "")
  if (!is.null(brain_locus) && nrow(brain_locus)) {
    md <- c(md, "| gene | 结局 | 脑区 | 脑区最高 PP4 | 脑区中位 PP4 | 有信号的脑区数 | 全血基线 PP4 | 驱动 GWAS 信号 | 共享该位点的基因 |", "|---|---|---|---|---|---|---|---|---|")
    for (i in seq_len(nrow(brain_locus))) {
      r <- brain_locus[i]
      bg <- if (!is.null(blood_coloc) && nrow(blood_coloc)) {
        bb <- blood_coloc[blood_coloc$gene == r$gene & blood_coloc$outcome == r$outcome]
        if (nrow(bb)) sprintf("%.3f", max(as.numeric(bb$PP4), na.rm = TRUE)) else "-"
      } else "-"
      md <- c(md, sprintf("| %s | %s | chr%s | %.3f | %.3f | %d | %s | %s (P=%.2g) | %s |",
        r$gene, r$outcome, r$region_chr, as.numeric(r$brain_max_PP4),
        as.numeric(r$brain_med_PP4), as.integer(r$n_tissues_with_signal), bg,
        r$driver_snp, as.numeric(r$driver_gwas_p), r$genes_sharing_locus))
    }
    md <- c(md, "", "**判读**：", "",
      "- **RP11-252K23.2 → SAH**：13/13 个脑区全部支持，PP4 最高 0.990、中位 0.981，",
      "  与全血基线 0.993 几乎相同（比值 0.978–0.997）。脑组织**独立复现**了全血中的共定位信号。",
      "- **TRIOBP → 脑积水**：11/13 个脑区支持，PP4 最高 0.957、中位 0.889，全血基线 0.967。",
      "  同样在脑组织中复现。",
      "- **GCAT → 脑积水**：脑区 PP4 最高 0.767（3 个脑区 >0.5），而全血基线仅 1.2e-05 →",
      "  该位点的证据**在脑组织中更强**，提示 GCAT 的作用可能更偏脑组织而非全血。",
      "",
      "> **⚠ 位点级归因的限制（必须与上表一起呈现）**：",
      "> 上述 5 个 (基因, 结局, 位点) 组合只对应 **2 个独立的 GWAS 位点**：",
      "> chr16 的 rs2738814（P=9.56e-15，被 BCAR1 与 RP11-252K23.2 共享）",
      "> 与 chr22 的 rs4820308（P=1.36e-08，被 GCAT / H1F0 / TRIOBP 共享）。",
      "> 每个位点内**没有任何一个基因窗口是单基因窗口**（`attribution` 全为 `shared_2_3_genes`），",
      "> 因此 coloc 的高 PP4 只能支持「该**位点**上的 eQTL 信号与该**疾病**共定位」，",
      "> **不能**据此断定是 RP11-252K23.2 或 TRIOBP 这个特定基因在驱动疾病。",
      "> 该判读与 SMR 的 HEIDI 结论（两个基因均未通过 HEIDI，提示 LD 驱动）方向一致。")
  }
} else {
  md <- c(md, "", "（06c 尚未运行，暂无脑组织 eQTL 验证结果）")
}

# §4.x 先在局部作用域生成，最后再接在 §3.7 之后 → 保证报告里 3.x / 4.x 的顺序
md_4plus <- local({
md <- character(0)   # 局部副本，从空开始，避免把外层 md 整段重复一遍
md <- c(md, "",
        "## 4. WGCNA / 富集 / PPI", "")
wgcna_cor <- read_or_na("results/03_wgcna/module_trait_cor.csv")
wgcna_hub <- read_or_na("results/03_wgcna/module_hub_genes.csv")
ppi_hub   <- read_or_na("results/03_wgcna/ppi_hub_genes.csv")
if (!is.null(wgcna_cor) && nrow(wgcna_cor)) {
  key <- wgcna_cor[order(p)][1:min(10, .N)]
  md <- c(md, "**关键模块-性状相关（Fisher-z 跨数据集 meta）**", "",
          "| module | r_meta | P | n_datasets |", "|---|---|---|---|")
  md <- c(md, apply(key, 1, function(r)
    sprintf("| %s | %.3f | %.2e | %s |", r[["module"]], as.numeric(r[["cor"]]),
            as.numeric(r[["p"]]), r[["n_datasets"]])))
}
if (!is.null(wgcna_hub) && nrow(wgcna_hub)) {
  md <- c(md, "",
          sprintf("- 关键模块 hub 基因（|kME|>0.8 且 |GS|>0.2）：%d 个",
                  nrow(wgcna_hub)),
          sprintf("  - %s", paste(head(wgcna_hub$gene, 30), collapse = ", ")))
}
go <- read_or_na("results/03_wgcna/GO_enrichment.csv")
keg <- read_or_na("results/03_wgcna/KEGG_enrichment.csv")
gsea <- read_or_na("results/03_wgcna/GSEA_KEGG.csv")
if (!is.null(go)) md <- c(md, sprintf("- GO 富集条目（q<0.05）：%d", nrow(go)))
if (!is.null(keg)) md <- c(md, sprintf("- KEGG 富集条目（q<0.05）：%d", nrow(keg)))
if (!is.null(gsea)) {
  sig <- gsea[is.na(gsea$padj) | gsea$padj < CFG$enrichment$gsea_fdr, ]
  sig <- sig[abs(sig$NES) >= CFG$enrichment$gsea_nes]
  md <- c(md, sprintf("- GSEA 显著通路（|NES|>%.1f, FDR<%.2f）：%d",
                      CFG$enrichment$gsea_nes, CFG$enrichment$gsea_fdr, nrow(sig)))
  if (nrow(sig)) md <- c(md, sprintf("  - %s",
    paste(head(sig[order(sig$padj)]$pathway, 10), collapse = " / ")))
}
if (!is.null(ppi_hub) && nrow(ppi_hub)) {
  md <- c(md, sprintf("- PPI hub（前 %d）：%s", nrow(ppi_hub),
                      paste(ppi_hub$gene, collapse = ", ")))
}

md <- c(md, "", "## 4b. 机器学习特征排序", "")
ml_auc <- read_or_na("results/04_ml/auc_results.csv")
ml_sel <- read_or_na("results/04_ml/selected_genes.csv")
if (!is.null(ml_sel) && nrow(ml_sel)) {
  md <- c(md, sprintf("- 入选特征基因（≥2 算法交集）：%s",
                      paste(ml_sel$gene, collapse = ", ")))
}
if (!is.null(ml_auc) && nrow(ml_auc)) {
  comb <- ml_auc[gene == "combined"]
  if (nrow(comb)) md <- c(md, sprintf("- 联合 AUC：%.3f [%.3f, %.3f]（仅作优先排序，不作诊断价值主张）",
                      as.numeric(comb$auc[1]), as.numeric(comb$lo[1]), as.numeric(comb$hi[1])))
}

md <- c(md, "", "## 4c. 单细胞表达定位", "")
sc_map <- read_or_na("results/07_singlecell/gene_symbol_mapping.csv")
sc_pass <- read_or_na("results/07_singlecell/gene_localization_pass.csv")
sc_top <- read_or_na("results/07_singlecell/gene_localization_top.csv")
hpa <- read_or_na("results/07_singlecell/hpa_evidence.csv")
if (!is.null(sc_map) && nrow(sc_map)) {
  md <- c(md, sprintf("- 人→鼠同源映射（HomoloGene build68）命中：%d",
                      sum(sc_map$present == TRUE, na.rm = TRUE)))
}
if (!is.null(sc_pass) && nrow(sc_pass)) {
  md <- c(md, sprintf("- 定位通过（pct_exp>0.25）的基因-细胞对：%d", nrow(sc_pass)))
}
if (!is.null(sc_top) && nrow(sc_top)) {
  md <- c(md, "", "| human_gene | celltype | cluster | n_cells | pct_exp |",
          "|---|---|---|---|---|")
  md <- c(md, apply(sc_top[1:min(20, .N)], 1, function(r)
    sprintf("| %s | %s | %s | %s | %.3f |", r[["human_gene"]],
            ifelse(is.na(r[["celltype"]]), "-", r[["celltype"]]),
            r[["cluster"]], r[["n_cells"]], as.numeric(r[["pct_exp"]]))))
}
if (!is.null(hpa) && nrow(hpa)) md <- c(md, sprintf("- HPA 记录：%d 行", nrow(hpa)))

md <- c(md, "", "## 4d. 药物预测与分子对接", "")
dgidb <- read_or_na("results/09_drug_docking/dgidb_interactions.csv")
dock <- read_or_na("results/09_drug_docking/docking_results.csv")
dsigdb <- read_or_na("results/09_drug_docking/enrichr_DSigDB.csv")
if (!is.null(dgidb)) md <- c(md, sprintf("- DGIdb 药物-靶点互作：%d", nrow(dgidb)))
if (!is.null(dsigdb)) md <- c(md, sprintf("- DSigDB 富集条目：%d", nrow(dsigdb)))
if (!is.null(dock) && nrow(dock)) {
  md <- c(md, "", "| gene | drug | structure | binding_energy (kcal/mol) | class |",
          "|---|---|---|---|---|")
  md <- c(md, apply(dock[order(dock$binding_energy)][1:min(10, .N)], 1, function(r)
    sprintf("| %s | %s | %s | %.3f | %s |", r[["gene"]], r[["drug"]],
            r[["pdb"]], as.numeric(r[["binding_energy"]]), r[["class"]])))
  strong <- sum(dock$binding_energy <= CFG$drug$docking$binding_strong, na.rm = TRUE)
  md <- c(md, sprintf("- 强结合（≤ %.1f kcal/mol）：%d 条",
                      CFG$drug$docking$binding_strong, strong))
}
md
})

md <- c(md, "",
        "## 3.6 IV 混杂关联检验（FinnGen R12 同源汇总统计）", "")

conf_sum  <- read_or_na("results/09_confounder/confounder_summary.csv")
conf_snp  <- read_or_na("results/09_confounder/confounder_snp_summary.csv")
conf_gene <- read_or_na("results/09_confounder/confounder_gene_summary.csv")
conf_trt  <- read_or_na("results/09_confounder/confounder_by_trait.csv")

if (!is.null(conf_sum) && nrow(conf_sum)) {
  md <- c(md,
    "**为什么不用 PhenoScanner**：PhenoScanner 主机在本机不可达（curl 全部端点返回 000，",
    "WebFetch 返回 502），且其 API 需注册 token。**替代方案**：FinnGen R12 汇总统计 ——",
    "与本项目结局完全同源、同祖源（芬兰人群）、同一基因组版本（GRCh38），",
    "按 rsID 精确匹配，比跨数据库的位置匹配更可靠；混杂因子清单参照 PhenoScanner 的常用集合选取。", "",
    sprintf(paste0("检验了 **%s 个 IV SNP** × **%s 个混杂表型**（高血压、BMI、他汀/降压用药、",
                   "吸烟、房颤、CHD、卒中、心梗、T2D、肥胖、睡眠呼吸暂停、抑郁、骨质疏松、",
                   "动脉粥样硬化等）；混杂关联显著性阈值 P<5e-8。",
                   "受检的 %s 个 SNP 全部来自**正向 MR 的 cis-eQTL IV**；",
                   "反向 MR 的 %s 个疾病位点 SNP 不纳入（疾病位点与混杂表型的关联按构造存在，纳入只会制造假阳性）。"),
            get_metric(conf_sum, "n_forward_iv_snps_tested"),
            get_metric(conf_sum, "n_confounder_traits"),
            get_metric(conf_sum, "n_forward_iv_snps_tested"),
            get_metric(conf_sum, "n_reverse_iv_snps_excluded")), "")

  n_snps_conf <- get_metric(conf_sum, "n_snps_significant_with_any_trait")
  n_genes_conf <- get_metric(conf_sum, "n_genes_with_confounded_iv")
  n_genes_tot  <- get_metric(conf_sum, "n_genes_tested")
  md <- c(md, sprintf(
    "**结果**：%s / %s 个受检 IV SNP 与至少一个混杂表型达到全基因组显著（P<5e-8），涉及 %s / %s 个基因-结局组合。",
    n_snps_conf, get_metric(conf_sum, "n_forward_iv_snps_tested"), n_genes_conf, n_genes_tot), "")

  if (!is.null(conf_trt) && nrow(conf_trt)) {
    md <- c(md, "| 混杂表型 | 受累 IV SNP 数 |", "|---|---|")
    for (i in seq_len(nrow(conf_trt))) {
      md <- c(md, sprintf("| %s | %d |", conf_trt$conf_label[i], conf_trt$n_sig_iv[i]))
    }
    md <- c(md, "")
  }

  # 关键基因的混杂状态
  # 注意「方向」一列必须用**折叠到 (gene,SNP,trait) 层面**的稳定性表，
  # 不能用 conf_gene$n_sig_opposite —— 后者按 (gene, outcome_set) 分组，
  # 同一混杂关联会在 5 个疾病结局上各计一次，把 1 个证据数成 5 个。
  dir_stab <- read_or_na("results/09_confounder/confounder_direction_stability.csv")
  mr_sig_genes <- read_or_na("results/05_mr/mr_results_main_fdr.csv")
  coloc_sig_genes <- read_or_na("results/06_coloc_smr/coloc_results.csv")
  kgenes <- unique(c(
    if (!is.null(mr_sig_genes)) mr_sig_genes[mr_sig == TRUE]$gene else NULL,
    if (!is.null(coloc_sig_genes)) coloc_sig_genes[PP4 > 0.8]$gene else NULL))
  if (!is.null(conf_gene) && nrow(conf_gene) && length(kgenes)) {
    md <- c(md, "**关键基因（MR FDR 显著 / coloc PP4>0.8）的混杂状态**：", "",
            "| 基因 | 结局 | IV 数 | 与混杂表型显著关联的 IV 数 | 混杂表型 | 方向判定（折叠到 gene×SNP×trait） |",
            "|---|---|---|---|---|---|")
    for (gg in kgenes) {
      sub <- conf_gene[gene == gg]
      if (!nrow(sub)) next
      for (i in seq_len(nrow(sub))) {
        # 该基因的混杂关联在「折叠层面」的方向：全部 same / 全部 opposite / 翻转
        dsub <- if (!is.null(dir_stab) && nrow(dir_stab))
          dir_stab[dir_stab$gene == gg] else NULL
        ddesc <- if (is.null(dsub) || !nrow(dsub)) "—"
          else {
            n_un <- sum(dsub$dir_vs_disease_unanimous %in% TRUE)
            n_fl <- sum(dsub$dir_flips_across_outcomes %in% TRUE)
            sprintf("%d 个一致（%d 同向 / %d 反向）+ %d 个随结局翻转",
                    n_un,
                    sum(dsub$dir_vs_disease_verdict == "same", na.rm = TRUE),
                    sum(dsub$dir_vs_disease_verdict == "opposite", na.rm = TRUE),
                    n_fl)
          }
        # 注意：conf_traits 无混杂关联时是**空字符串**（""），不是 NA
        # → 判空必须同时判 NA 与 nchar()==0，否则表格里会出现空单元格
        tr_txt <- sub$conf_traits[i]
        if (is.na(tr_txt) || nchar(trimws(tr_txt)) == 0) tr_txt <- "—（无显著混杂关联）"
        md <- c(md, sprintf("| %s | %s | %d | %d | %s | %s |",
                            sub$gene[i], sub$outcome_set[i], sub$n_iv[i],
                            sub$n_iv_confounded[i], tr_txt, ddesc))
      }
    }
    md <- c(md, "")
  }

  # 方向稳定性：决定「方向性混杂证据」这条解读路径是否成立
  # （放在位点归因之前 —— 先确定哪些发现站得住，再解释它们落在哪）
  if (!is.null(dir_stab) && nrow(dir_stab)) {
    n_units <- nrow(dir_stab)
    n_unan  <- sum(dir_stab$dir_vs_disease_unanimous %in% TRUE)
    n_flip  <- sum(dir_stab$dir_flips_across_outcomes %in% TRUE)
    un <- dir_stab[dir_vs_disease_unanimous %in% TRUE]
    n_opp_un <- sum(un$dir_vs_disease_verdict == "opposite", na.rm = TRUE)
    n_same_un <- sum(un$dir_vs_disease_verdict == "same", na.rm = TRUE)
    md <- c(md, "**⚠ 方向判定的稳定性检验（本次新增）**：", "",
      sprintf("- 显著混杂关联共 %d 行，但折叠到 **(gene, SNP, 混杂表型)** 层面后只有 **%d 个独立单元**——",
              nrow(read_or_na("results/09_confounder/confounder_significant_detail.csv")), n_units),
      "  同一个混杂关联会在 5 个疾病结局上各出现一次，属于**伪重复**，不是 5 份独立证据。",
      "  任何「方向相反 N 次」的计数都必须先折叠，否则会把 1 个证据数成 5 个。",
      sprintf("- 折叠后，**混杂 beta 与疾病 beta 的方向在 5 个结局之间只有 %d/%d 个单元保持一致**（%d 个单元翻转）。",
              n_unan, n_units, n_flip),
      "  混杂 beta 固定不变、而疾病 beta 在不同结局上变号 → 「方向相反」主要由**结局侧效应量**驱动",
      "  （ich 的 |beta| 中位仅 0.024，是 5 个结局里最弱的），属噪声而非混杂证据。",
      sprintf("- 方向跨结局完全一致的 %d 个单元中，**%d 个为反向、%d 个为同向**：",
              n_unan, n_opp_un, n_same_un),
      "  - **反向（可作方向性混杂证据）**：RP11-252K23.2 / rs11149831 × {antihypertensive, chd,",
      "    myocardial_infarction} —— 3 个混杂表型各在 5/5 个疾病结局上全部反向；",
      "  - **同向（不支持混杂解释）**：LYZ / rs10161362 × {hypertension, antihypertensive}、",
      "    EDN3 / rs259963 × {hypertension, antihypertensive}、MLKL / rs6564926 × bmi",
      "    —— 混杂与疾病效应同向，不构成「混杂反向拉动 MR 效应」的模式。",
      "  → 因此「方向性混杂证据」只落在 **RP11-252K23.2** 这一个关键基因上；",
      "    CFDP1、BCAR1、H1F0、TRIOBP 的方向则随疾病结局翻转，不能作为方向性证据。")
  }
  shared_chk <- read_or_na("results/09_confounder/confounder_shared_snp_direction.csv")
  if (!is.null(shared_chk) && nrow(shared_chk)) {
    md <- c(md, "",
      sprintf("- 同一 (SNP, 混杂表型) 被多个基因共享时，**「混杂 vs 暴露」的方向判定会随基因归属翻转**：%d/%d 个共享单元如此。",
              sum(shared_chk$flips_across_genes %in% TRUE), nrow(shared_chk)),
      "  典型例：rs1003689 与 BMI 的关联，对 H1F0（暴露 beta = +0.334）与 TRIOBP（暴露 beta = −0.232）",
      "  **方向相反**——因为暴露 beta 是基因特异的，同一位点对不同基因可有相反符号。",
      "  → 「混杂与暴露同向/反向」这一轴**无法独立于基因做混杂判定**；")
  }

  # 位点级归因（放在稳定性检验之后 —— 先确定哪些发现站得住，再解释它们落在哪）
  conf_loc <- read_or_na("results/09_confounder/confounder_locus_summary.csv")
  if (!is.null(conf_loc) && nrow(conf_loc)) {
    md <- c(md, "",
      "**位点归因：混杂关联的 IV 落在已知的「多基因共享位点」内部**——", "")
    for (i in seq_len(nrow(conf_loc))) {
      md <- c(md, sprintf("- **%s**：涉及 %d 个 IV SNP（%s），基因 %s，混杂表型 %s。",
                          conf_loc$known_locus[i], conf_loc$n_snps[i], conf_loc$snps[i],
                          conf_loc$genes[i], conf_loc$traits[i]))
    }
    md <- c(md, "",
      "这说明「混杂关联」与 §3.5.2 的「位点级归因受限」**不是两类独立证据，而是同一现象的两面**：",
      "chr16 rs2738814 附近与 chr22 rs4820308 附近的变异同时驱动多个相邻基因的表达，",
      "并同时与心血管/血压/BMI 等表型关联 → 在 MR 中表现为「该基因的 eQTL 与疾病相关」，",
      "在混杂检验中表现为「该 IV 与心血管表型相关」。",
      "**因此不能把这两条信号读作基因特异的因果证据，也不能读作已证实的混杂解释。**", "")
  }

  md <- c(md,
    "> **解读边界（已按上述稳定性检验修订）**：IV 与混杂表型的显著关联**不等于**混杂解释了 MR 效应。",
    "> 方向性混杂证据要求「混杂 beta 与疾病 beta 反向」在**多个结局上稳定成立**——",
    "> 本数据中只有 RP11-252K23.2 满足这一条件；同向单元（LYZ / EDN3 / MLKL）不构成混杂解释，",
    "> 其余条目的方向随疾病结局翻转，同样不能作为方向性证据。",
    "> 逐条判定见 `results/09_confounder/confounder_significant_detail.csv`（逐行）与",
    "> `results/09_confounder/confounder_direction_stability.csv`（折叠后）。", "")
} else {
  md <- c(md, "> 混杂检验结果尚未生成（需先运行 `bash scripts/09_confounder_download.sh` 与 `scripts/09_confounder_check.R`）。", "")
}

md <- c(md, "",
        "## 3.7 基因组版本偏移审计（eQTLGen GRCh37 → FinnGen R12 GRCh38）", "")

off_sum  <- read_or_na("results/09_confounder/grch_offset_summary.csv")
off_dist <- read_or_na("results/09_confounder/grch_offset_distribution.csv")
off_chr  <- read_or_na("results/09_confounder/grch_offset_by_chromosome.csv")

if (!is.null(off_sum) && nrow(off_sum)) {
  md <- c(md,
    "**为什么需要这项审计**：本项目在多个环节跨库比对（eQTLGen 的暴露 vs FinnGen 的结局与混杂表型；",
    "eQTL Catalogue 的脑区 eQTL vs eQTLGen 全血 eQTL）。eQTLGen 标注为 **GRCh37**，",
    "FinnGen R12 与 eQTL Catalogue 均为 **GRCh38** → 同一 rsID 在两个版本间的坐标并不相同。",
    "此前文档中「chr16 差 34 kb、chr22 差 396 kb」的数字**只来自两个共享位点**，并非全局上界；",
    "本节对全部 IV SNP 做实测。", "",
    sprintf("实测 **%s 个 IV SNP**（按 rsID 精确匹配，染色体编号全部一致，丢弃 %s 个）",
            get_metric(off_sum, "n_snps"), get_metric(off_sum, "n_chr_mismatch_dropped")),
    sprintf("绝对偏移量：中位 **%s bp**、p90 %s bp、p99 %s bp、**最大 %s bp**（约 %.2f Mb）",
            format(as.numeric(get_metric(off_sum, "offset_median")), big.mark = ","),
            format(as.numeric(get_metric(off_sum, "offset_p90")), big.mark = ","),
            format(as.numeric(get_metric(off_sum, "offset_p99")), big.mark = ","),
            format(as.numeric(get_metric(off_sum, "offset_max")), big.mark = ","),
            as.numeric(get_metric(off_sum, "offset_max")) / 1e6),
    sprintf("需要 >500 kb 位移的 IV SNP **%s** 个（其中 >1.5 Mb 的 **%s** 个）",
            get_metric(off_sum, "n_needing_shift_gt_500kb"),
            get_metric(off_sum, "n_needing_shift_gt_1_5Mb")), "")

  if (!is.null(off_dist) && nrow(off_dist)) {
    md <- c(md, "**偏移分布**", "",
            "| 绝对偏移区间 | SNP 数 | 占比 |", "|---|---|---|")
    for (i in seq_len(nrow(off_dist))) {
      md <- c(md, sprintf("| %s | %d | %.1f%%", off_dist$bucket[i],
                          off_dist$n[i], 100 * as.numeric(off_dist$pct[i])))
    }
    md <- c(md, "")
  }

  if (!is.null(off_chr) && nrow(off_chr)) {
    ch <- off_chr[order(-as.numeric(off_chr$max_abs))][1:min(8, .N)]
    md <- c(md, "**偏移最大的染色体（按最大绝对偏移排序，前 8）**", "",
            "| 染色体 | SNP 数 | 中位偏移 (bp) | 最大偏移 (bp) |", "|---|---|---|---|")
    for (i in seq_len(nrow(ch))) {
      md <- c(md, sprintf("| chr%s | %d | %s | %s |", ch$chr37[i], ch$n[i],
                          format(as.numeric(ch$median_abs[i]), big.mark = ","),
                          format(as.numeric(ch$max_abs[i]), big.mark = ",")))
    }
    md <- c(md, "")
  }

  md <- c(md,
    "**方法学结论（已在本项目中落实）**：", "",
    "- 所有跨数据库匹配**一律按 rsID 精确匹配**，不使用位置窗口；",
    sprintf("- 若任何环节必须使用位置坐标，窗口至少需 **±%.1f Mb**（覆盖实测最大偏移 %.2f Mb），",
            ceiling(as.numeric(get_metric(off_sum, "offset_max")) / 1e6),
            as.numeric(get_metric(off_sum, "offset_max")) / 1e6),
    sprintf("  此前基于 ±700 kb 窗口的做法会漏掉 %s/%s 个 IV SNP；",
            get_metric(off_sum, "n_needing_shift_gt_500kb"), get_metric(off_sum, "n_snps")),
    "- §3.5 的脑区 eQTL（eQTL Catalogue，GRCh38）与全血 eQTL（eQTLGen，GRCh37）比对时，",
    "  已通过 rsID + 互补链等位基因对齐处理，不依赖坐标。", "",
    "明细见 `results/01_data/iv_snp_grch37_grch38_offsets.csv` 与",
    "`results/09_confounder/grch_offset_{summary,distribution,by_chromosome}.csv`。")
} else {
  md <- c(md, "", "（09b 尚未运行，暂无偏移审计结果）")
}

md <- c(md, md_4plus)

md <- c(md, "",
        "## 5. 阈值达标表", "",
        "| 模块 | 指标 | 阈值 | 状态 |", "|---|---|---|---|",
        apply(thr, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))

md <- c(md, "",
        "## 6. 局限性（Limitations）",
        "",
        "1. **反向 MR 已实施（05b），但其结果不可作因果证据**——92 个基因的反向 MR 每个仅 1 个 IV，Q/Egger/PRESSO/LOO 全部不可估计；22 个 FDR 显著结果由 1–2 个疾病位点（rs4820308、rs2738814）驱动，且 eQTL 属于邻近基因而非该基因自身最强 cis-eQTL，属**位点级信号**。",
        "2. **混杂检验已用 FinnGen R12 同源汇总统计完成（§3.6），未使用 PhenoScanner**——PhenoScanner 主机在本机不可达（curl 全部端点返回 000，WebFetch 返回 502），且其 API 需注册 token。替代方案与结局同源、同祖源、同基因组版本（GRCh38）且按 rsID 精确匹配，但混杂因子集合是**预设的 17 个**（参照 PhenoScanner 常用清单选取），不是 PhenoScanner 的全量扫描，因此**不能排除未纳入表型的残余混杂**；",
        "2b. **两条最强候选的 IV 同时与心血管/血压/BMI 表型显著关联**（§3.6）——RP11-252K23.2 的唯一 IV（rs11149831）与 CHD（P=5.1e-14）、心梗（P=2.2e-8）、降压用药（P=9.7e-9）显著关联；CFDP1 的 rs1017239 与 CHD（P=7.4e-12）、心梗（P=4.0e-9）关联；TRIOBP/H1F0 的 rs1003689 与 BMI（P=4.5e-8）关联。**但这些 IV 全部落在 §3.5.2 已识别的两个多基因共享位点内（chr16 rs2738814、chr22 rs4820308）**，因此「混杂关联」与「位点级归因受限」是同一现象的两面，既不能读作基因特异因果证据，也不能读作已证实的混杂解释。**且经方向稳定性检验（§3.6），140 行显著关联折叠后只有 28 个独立单元、方向跨结局一致的仅 8/28（20/28 翻转）→ 只有 RP11-252K23.2 构成方向性混杂证据，其余条目的方向随疾病结局翻转，不能作方向性证据；**",
        "3. **共定位为验证性分析**，候选上限 60（`coloc_smr.coloc.max_candidates`，MR 显著基因强制纳入不受限），非全基因组扫描。",
        "4. **MR 候选上限 250**（`mr.max_candidates`）——3,117 个 DEG 全跑需数十小时；截断规则：先验基因 ∪ 反向 MR 基因 ∪ 方向一致基因 ∪ 按 |logFC| 排名的 DEG。",
        "5. FinnGen 脑积水病例数有限（~2,897），MR 效能不足可能产生假阴性；",
        "6. **三条遗传学路径的证据强度极不均衡**——正向 MR 5 条 FDR 显著（GCAT、MICALL1、CFDP1、RP11-252K23.2、TOMM22），其中 3 条只有 1 个 IV，敏感性检验不可估计；coloc 2 条强共定位（PP4=0.993 / 0.967）+ 1 条提示性；SMR 仍无一条通过 HEIDI。**coloc 的 2 条强信号恰好是 SMR 中未通过 HEIDI 的那两个基因**（HEIDI P=0.005 / 0.035）——coloc 的 PP4 与 SMR 的 HEIDI 对同一区域给出方向相反的解读（前者支持共因果，后者提示 LD 驱动），不能只取其一。",
        "7. PHH 无人类特异性大样本转录组，候选基因来自出血性脑损伤替代数据；",
        "8. eQTL 来自血液/一般脑组织，与脉络丛/室管膜局部表达可能不完全一致；脑组织 eQTL（GTEx v10 脑区，13 个脑区）已用于独立复核（见 §3.5）：RP11-252K23.2→SAH 在 13/13 个脑区复现（PP4 最高 0.990 vs 全血基线 0.993），TRIOBP→脑积水在 11/13 个脑区复现（最高 0.957 vs 0.967）；但 GTEx 脑区 n=180–298 远小于 eQTLGen 全血的 31,684，**脑区阴性结果只能解读为检出力不足**，且 GTEx 脑区不含脉络丛/室管膜本身；",
        "8b. **脑区共定位的位点级归因受限**：§3.5 的 5 个显著组合只对应 2 个独立 GWAS 位点（chr16 rs2738814 被 BCAR1 + RP11-252K23.2 共享；chr22 rs4820308 被 GCAT + H1F0 + TRIOBP 共享），**无单基因窗口**，故高 PP4 只能支持「该位点上的 eQTL 信号与该疾病共定位」，不能归因到单一基因；这与 SMR 的 HEIDI 结论（两基因均未通过）方向一致；",
        "9. **单细胞为小鼠胚胎/成年脉络丛**，非人类 PHH；人→鼠同源映射用 NCBI HomoloGene build68，结果仅作细胞类型定位提示；定位规则含 n_cells ≥ 50 门槛，低丰度细胞类型特异基因可能被漏检。",
        "10. **ML 模块仅作特征优先排序**，小样本下不做诊断价值主张（方案预设）。",
        "11. **对接仅说明潜在可成药性**——盒子为几何中心而非口袋定位，未做共晶配体重对接 RMSD 验证与 MD 复核。",
        "12. **WGCNA 的 module-trait 相关为跨数据集 Fisher-z meta**（因单数据集样本量小、且合并矩阵存在残余批次效应），已在 `module_trait_cor_by_dataset.csv` 保留原始分层相关以便复核。",
        "13. 纯计算研究，所有结果均为假设生成性质，需湿实验验证（qPCR/WB/原位杂交）。",
        "13b. **跨基因组版本比对的残余风险**——eQTLGen 为 GRCh37、FinnGen R12 与 eQTL Catalogue 为 GRCh38，实测 369 个 IV SNP（364 正向 + 5 反向）的坐标偏移中位 327 kb、最大 2.87 Mb（§3.7）。本项目所有跨库比对均按 rsID 精确匹配，但 rsID 本身在极端情况下可能存在多位置或等位基因不一致，需在湿实验阶段用目标区域的原始测序/表达数据复核关键位点（rs2738814、rs4820308）。",
        "",
        "## 7. STROBE-MR",
        "",
        "检查表见 `results/05_mr/strobe_mr_checklist.csv`。",
        "",
        "---",
        sprintf("*报告由 %s 生成；配置: config/config.yaml*", CFG$project$name))

writeLines(md, p("results/99_report/FINAL_REPORT.md"))
log_msg("总报告: results/99_report/FINAL_REPORT.md")
update_state("10_report", "DONE")
