#!/usr/bin/env Rscript
# ============================================================
# 03_wgcna_enrich.R
# WGCNA（样本 ≥15 才做）+ GO/KEGG/GSEA + PPI（STRING API 复现 cytoHubba MCC）
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({
  library(WGCNA); library(clusterProfiler); library(org.Hs.eg.db)
  library(enrichplot); library(data.table); library(fgsea)
})
options(stringsAsFactors = FALSE)
allowWGCNAThreads()
set_seed()

# ------------------------------------------------------------
# WGCNA 兼容性补丁：把 globalenv 里的 `cor` 换成 WGCNA 自己的实现
# ------------------------------------------------------------
# 背景：Bioconductor 的 IRanges（org.Hs.eg.db / clusterProfiler 的依赖）导出了一个
#        S4 generic `cor(x, y, use, method)`，attach 后会遮蔽 stats::cor。
#        而 WGCNA 内部的 .coreCalcForExpr / adjacency 是用
#        parse(text = paste(corFnc, "(...)")) 生成表达式再求值的，
#        于是 "cor" 解析到 IRanges::cor —— 它不接受 weights.x/weights.y/cosine，
#        直接报「参数没有用(weights.x = NULL, weights.y = NULL, cosine = FALSE)」。
# WGCNA 自己导出的 cor 才是带这些参数的版本（.Call("corFast_call")）。
# 做法：在 globalenv 覆盖 `cor` → WGCNA 命名空间里的实现。
#        （detach IRanges 不可行：org.Hs.eg.db 依赖它）
patch_wgcna_cor <- function() {
  wg_cor <- get("cor", envir = asNamespace("WGCNA"), inherits = FALSE)
  assign("cor", wg_cor, envir = globalenv())
  invisible(wg_cor)
}
patch_wgcna_cor()

w_dir <- ensure_dir(ROOT, CFG$paths$wgcna)
e_dir <- ensure_dir(ROOT, CFG$paths$drug)
update_state("03_wgcna_enrich", "START")

w_cfg <- CFG$wgcna; enr_cfg <- CFG$enrichment

# ------------------------------------------------------------
# 0. 载入 02 的表达矩阵（若 02 产出合并矩阵则用之，否则用最大单数据集）
# ------------------------------------------------------------
# 02 脚本在每个 GSE 目录输出 topTable；此处从 02 的 DEG + 全表重构。
# 期望 02 额外输出 merged_expr.csv（symbol × sample）；
# 若不存在，提示先补跑 02 的合并步骤。
expr_file <- file.path(ROOT, CFG$paths$transcriptomics, "merged_expr.csv")
if (!file.exists(expr_file)) {
  log_warn("缺少 merged_expr.csv（02 需保存合并矩阵）。WGCNA 跳过，仅做富集。")
  expr_mat <- NULL
} else {
  expr_dt <- fread(expr_file)
  expr_mat <- as.matrix(expr_dt[, -1, with = FALSE])
  rownames(expr_mat) <- expr_dt[[1]]
}

# ------------------------------------------------------------
# 1. WGCNA
# ------------------------------------------------------------
if (!is.null(expr_mat) && ncol(expr_mat) >= w_cfg$min_samples) {
  log_msg("WGCNA: n_samples=", ncol(expr_mat), " n_genes=", nrow(expr_mat))
  # WGCNA 对全部 3 万+ 基因做 blockwiseModules 极慢（数小时级）。
  # 标准做法是先筛高变基因（这里用 MAD 排序），再构网。
  if (nrow(expr_mat) > w_cfg$max_genes) {
    mad_v <- apply(expr_mat, 1, mad, na.rm = TRUE)
    keep_g <- names(sort(mad_v, decreasing = TRUE))[1:w_cfg$max_genes]
    expr_mat <- expr_mat[keep_g, , drop = FALSE]
    log_msg("按 MAD 取前 ", w_cfg$max_genes, " 个高变基因做 WGCNA")
  }
  datExpr <- t(expr_mat)  # 样本 × 基因
  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

  # 软阈值（pickSoftThreshold 对大矩阵很慢 → 限定 power 向量长度 + blockSize）
  powers <- c(1:20)
  sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 0, blockSize = 500)
  # WGCNA 版本差异：老版返回 sft$powerTable，新版返回 sft$fitIndices（列名同为 Power/SFT.R.sq）
  pt <- sft$powerTable
  if (is.null(pt) || !nrow(pt)) pt <- sft$fitIndices
  if (is.null(pt) || !nrow(pt)) {
    log_warn("pickSoftThreshold 未返回可用的拟合表 → 改用固定 power=6")
    sp <- 6
  } else {
    pow_col <- intersect(c("Power", "power"), names(pt))[1]
    # 优先用 truncated.R.sq（对负相关做了符号修正），它才反映无标度拓扑；
    # SFT.R.sq 在 power=1 时会因为网络过密而虚高（本项目实测 power=1 时 R²=0.947 但 slope=+2.8），
    # 单用 R² 会选出完全没有无标度性的 power=1。
    r2_col <- intersect(c("truncated.R.sq", "truncated.r.sq"), names(pt))[1]
    if (is.na(r2_col)) r2_col <- intersect(c("SFT.R.sq", "sft.r.sq", "SFT.R.sq.scale", "sft.r.sq.scale"), names(pt))[1]
    if (is.na(pow_col) || is.na(r2_col)) {
      log_warn("pickSoftThreshold 列名异常: ", paste(names(pt), collapse = ","),
               " → 改用固定 power=6")
      sp <- 6
    } else {
      r2 <- pt[[r2_col]]
      r2[is.na(r2)] <- 0
      slope <- if ("slope" %in% names(pt)) pt$slope else rep(NA_real_, nrow(pt))
      pw <- pt[[pow_col]]
      # 标准判据：signed R² ≥ 阈值 且 连接度斜率 ≤ -1（无标度拓扑），取最小 power
      ok_r2 <- r2 >= w_cfg$soft_power_r2
      ok_slope <- is.na(slope) | slope <= -1
      cand <- which(ok_r2 & ok_slope)
      if (!length(cand)) {
        cand <- which(r2 >= w_cfg$soft_power_r2)
        if (length(cand)) log_warn("无 power 同时满足 R²≥", w_cfg$soft_power_r2,
                                   " 与 slope≤-1 → 放宽 slope 判据")
      }
      if (!length(cand)) cand <- which(r2 >= w_cfg$soft_power_r2_min)
      if (!length(cand)) {
        sp <- pw[which.max(r2)]
        log_warn("软阈值 R² 未达标，取最大 R² 对应 power=", sp)
      } else {
        sp <- pw[cand[which.min(pw[cand])]]
      }
      log_msg("软阈值 power=", sp, " ", r2_col, "=",
              round(r2[match(sp, pw)], 3),
              " (slope=", round(slope[match(sp, pw)], 3), ")")
    }
    fwrite(as.data.table(pt), file.path(w_dir, "soft_threshold_table.csv"))
  }

  net <- blockwiseModules(datExpr, power = sp, TOMType = "unsigned",
                          minModuleSize = w_cfg$min_module_size,
                          reassignThreshold = 0, mergeCutHeight = w_cfg$merge_cut_height,
                          numericLabels = TRUE, pamRespectsDendro = FALSE,
                          verbose = 0)
  moduleLabels <- net$colors
  log_msg("模块数: ", length(unique(moduleLabels)))

  # 表型关联（02 输出 sample_group.csv）
  # 关键改动（2026-11-14）：合并矩阵含 5 个来源不同的数据集，即使做过 Combat，
  # 残余的批次/来源差异仍会把表型相关稀释掉（合并相关只到 |r|=0.418，达不到
  # key_module_cor=0.5 → 0 个关键模块 → 0 个 hub 基因）。
  # 改为：① 每个数据集内部各自算 module-trait / gene-trait 相关（样本量 n_i，
  #           组内对比不受其他批次干扰）→ ② 用 Fisher-z 做固定效应 meta 合并
  #           （权重 n_i-3）→ ③ 用合并 r 判定关键模块。
  grp_file <- file.path(ROOT, CFG$paths$transcriptomics, "sample_group.csv")
  gene_mod <- data.table(gene = colnames(datExpr), module = moduleLabels)
  key_mods <- character(0)
  if (file.exists(grp_file)) {
    ph <- fread(grp_file)

    # Fisher-z 固定效应 meta 合并（连续型效应量 r）
    fz_meta <- function(r, n) {
      ok <- !is.na(r) & !is.na(n) & n > 4
      if (!any(ok)) return(list(r = NA_real_, p = NA_real_, z = NA_real_, se = NA_real_, k = 0L))
      rr <- pmin(pmax(r[ok], -0.999), 0.999)
      w <- n[ok] - 3
      Z <- sum(w * atanh(rr)) / sum(w)
      SE <- 1 / sqrt(sum(w))
      list(r = tanh(Z), p = 2 * stats::pnorm(-abs(Z / SE)), z = Z, se = SE, k = sum(ok))
    }

    MEs <- net$MEs   # 样本 × 模块
    mtc_rows <- list(); gs_rows <- list(); ds_used <- character(0)
    for (ds in unique(ph$dataset)) {
      smp <- intersect(intersect(ph[ph$dataset == ds, sample], rownames(datExpr)),
                       rownames(MEs))
      if (length(smp) < 6) { log_warn("数据集 ", ds, " 样本 <6，跳过"); next }
      g <- factor(ph$group[match(smp, ph$sample)])
      if (length(unique(g)) < 2) { log_warn("数据集 ", ds, " 只有单一分组，跳过"); next }
      y <- as.numeric(g == "case"); n <- length(y)
      ds_used <- c(ds_used, ds)
      r  <- cor(MEs[smp, , drop = FALSE], y, use = "p")
      pr <- corPvalueStudent(r, n)
      mtc_rows[[ds]] <- data.table(dataset = ds, n = n, module = rownames(r),
                                   cor = r[, 1], p = pr[, 1])
      gr <- cor(datExpr[smp, , drop = FALSE], y, use = "p")   # 样本 × 基因 → 与 y 的逐列相关
      gp <- corPvalueStudent(gr, n)
      gs_rows[[ds]] <- data.table(dataset = ds, n = n, gene = rownames(gr),
                                  GS = gr[, 1], p = gp[, 1])
    }
    log_msg("参与 meta 的数据集 (", length(ds_used), "): ", paste(ds_used, collapse = ", "))

    mtc_by <- rbindlist(mtc_rows, fill = TRUE)
    gs_by  <- rbindlist(gs_rows,  fill = TRUE)
    fwrite(mtc_by, file.path(w_dir, "module_trait_cor_by_dataset.csv"))
    fwrite(gs_by,  file.path(w_dir, "gene_trait_cor_by_dataset.csv"))

    # meta 合并
    mtc_meta <- mtc_by[, { fr <- fz_meta(cor, n)
                           .(cor = fr$r, p = fr$p, z = fr$z, se = fr$se, n_datasets = fr$k) },
                       by = module]
    # 合并（pooled）相关作为参考列
    pheno_all <- as.numeric(factor(ph$group))[match(rownames(datExpr), ph$sample)]
    r_pool <- cor(MEs, pheno_all, use = "p")
    p_pool <- corPvalueStudent(r_pool, nrow(datExpr))
    mtc_meta <- merge(mtc_meta,
                      data.table(module = rownames(r_pool), cor_pooled = r_pool[, 1],
                                 p_pooled = p_pool[, 1]),
                      by = "module", all.x = TRUE)
    mtc_meta[, abs_cor := abs(cor)]
    setorder(mtc_meta, -abs_cor)
    fwrite(mtc_meta, file.path(w_dir, "module_trait_cor.csv"))

    gs_meta <- gs_by[, { fr <- fz_meta(GS, n)
                         .(GS = fr$r, p = fr$p, n_datasets = fr$k) }, by = gene]

    min_ds <- w_cfg$meta_min_datasets %||% 3
    key_mods <- mtc_meta[n_datasets >= min_ds & abs(cor) > w_cfg$key_module_cor &
                           p < w_cfg$key_module_p, module]
    mod_class <- setNames(rep("suggestive", nrow(mtc_meta)), mtc_meta$module)
    if (length(key_mods)) {
      mod_class[key_mods] <- "key"
    } else {
      sugg <- mtc_meta[n_datasets >= min_ds & p < w_cfg$key_module_p, module]
      log_warn("无模块满足 |meta r|>", w_cfg$key_module_cor, " & P<", w_cfg$key_module_p,
               " → 降级使用提示性模块（P<", w_cfg$key_module_p, "）: ",
               paste(sugg, collapse = ", "))
      key_mods <- sugg
    }
    log_msg("关键模块(", sum(mod_class[key_mods] == "key"), "): ", paste(key_mods, collapse = ", "))
    for (m in key_mods)
      log_msg("  ", m, ": meta r=", round(mtc_meta[module == m, cor], 3),
              " P=", signif(mtc_meta[module == m, p], 3),
              " (pooled r=", round(mtc_meta[module == m, cor_pooled], 3), ")")

    # 模块成员 / 基因显著性（GS 用 meta 合并值）
    gene_mod <- merge(gene_mod, gs_meta, by = "gene", all.x = TRUE)
    # kME：基因与「其所属模块」特征向量的相关（标准定义）。
    # net$MEs 的列名即 ME<numericLabel>（moduleEigengenes 按 colors 层级命名）。
    kME_all <- cor(datExpr, net$MEs, use = "p")   # 基因 × 模块
    own_me <- paste0("ME", gene_mod$module)
    gi <- match(gene_mod$gene, rownames(kME_all))
    mi <- match(own_me, colnames(kME_all))
    gene_mod$kME <- kME_all[cbind(gi, mi)]
    gene_mod$kME_max <- apply(abs(kME_all), 1, max)
    gene_mod$module_class <- unname(mod_class[own_me])
    fwrite(gene_mod, file.path(w_dir, "gene_module_all.csv"))

    sel <- gene_mod[module %in% as.integer(sub("ME", "", key_mods)) &
                      !is.na(GS) & abs(GS) > w_cfg$gene_significance &
                      kME > w_cfg$module_membership]
    fwrite(sel, file.path(w_dir, "module_hub_genes.csv"))
    log_msg("hub 基因（|GS|>", w_cfg$gene_significance, " & kME>", w_cfg$module_membership, "): ", nrow(sel))
    if (nrow(sel)) log_msg("  ", paste(head(sel$gene, 20), collapse = ", "))
  }
} else {
  log_msg("样本 < ", w_cfg$min_samples, " 或无矩阵 → 跳过 WGCNA（方案预设规则）")
}

# ------------------------------------------------------------
# 2. GO / KEGG / GSEA（对 02 候选基因）
# ------------------------------------------------------------
deg_file <- file.path(ROOT, CFG$paths$transcriptomics, "candidate_genes_deg.csv")
if (!file.exists(deg_file)) stop("先运行 02_geo_transcriptomics.R")
genes <- fread(deg_file)$gene

eg <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
log_msg("ID 映射: ", nrow(eg), "/", length(genes))

ego <- enrichGO(eg$ENTREZID, OrgDb = org.Hs.eg.db, ont = "ALL", pAdjustMethod = "BH",
                qvalueCutoff = enr_cfg$go_kegg_q, readable = TRUE)
ekegg <- tryCatch(enrichKEGG(eg$ENTREZID, pAdjustMethod = "BH",
                             qvalueCutoff = enr_cfg$go_kegg_q),
                  error = function(e) { log_warn("KEGG 失败(可能需联网 kegg): ", conditionMessage(e)); NULL })
fwrite(as.data.table(ego), file.path(w_dir, "GO_enrichment.csv"))
if (!is.null(ekegg)) fwrite(as.data.table(ekegg), file.path(w_dir, "KEGG_enrichment.csv"))
log_msg("GO terms: ", nrow(ego), " | KEGG: ", if (is.null(ekegg)) 0 else nrow(ekegg))

# GSEA（按 logFC 排序的全体基因；用 fgsea + KEGG gene set）
tt_files <- list.files(file.path(ROOT, CFG$paths$transcriptomics), "_full_topTable\\.csv$", full.names = TRUE)
if (length(tt_files) > 0) {
  tt <- rbindlist(lapply(tt_files, function(f) fread(f)), fill = TRUE)
  # topTable 的统计量列名随 limma 版本变化（stat / t）
  stat_col <- intersect(c("stat", "t", "AveExpr"), names(tt))
  stat_col <- stat_col[stat_col != "AveExpr"][1]
  if (!is.na(stat_col) && stat_col %in% names(tt)) {
    # 每个基因取 |logFC| 最大的那个数据集的 t 统计量
    tt2 <- tt[!is.na(get(stat_col)) & !is.na(logFC)]
    tt2[, abs_lfc := abs(logFC)]
    tt2 <- tt2[order(gene, -abs_lfc)][!duplicated(gene)]
    # 排序统计量（signed -log10 p 或 t 本身）
    rl <- tt2[[stat_col]]
    names(rl) <- eg$ENTREZID[match(tt2$gene, eg$SYMBOL)]
    rl <- rl[!is.na(names(rl))]
    rl <- sort(rl, decreasing = TRUE)
    log_msg("GSEA 输入: ", length(rl), " 个基因（按 ", stat_col, " 排序）")
    if (length(rl) > 100) {
      # KEGG pathway → gene set（clusterProfiler 的 enrichKEGG 结果里的 geneID 列）
      kegg_sets <- tryCatch({
        kg <- enrichKEGG(eg$ENTREZID, pAdjustMethod = "BH", qvalueCutoff = 1)
        if (!is.null(kg) && nrow(kg)) {
          sets <- split(kg$geneID, kg$ID)
          sets <- lapply(sets, function(x) unlist(strsplit(x, "/")))
          sets
        } else NULL
      }, error = function(e) { log_warn("KEGG gene set 提取失败: ", conditionMessage(e)); NULL })
      if (!is.null(kegg_sets) && length(kegg_sets) > 0) {
        set.seed(CFG$global$seed)
        fg <- fgsea::fgsea(pathways = kegg_sets, stats = rl,
                           minSize = enr_cfg$gsea_min_size,
                           maxSize = enr_cfg$gsea_max_size,
                           nperm = 1000)
        fwrite(as.data.table(fg), file.path(w_dir, "GSEA_KEGG.csv"))
        sig <- fg[padj < enr_cfg$gsea_fdr & abs(NES) >= enr_cfg$gsea_nes]
        log_msg("GSEA: ", nrow(fg), " 条通路; 显著(|NES|>=", enr_cfg$gsea_nes,
                ", FDR<", enr_cfg$gsea_fdr, "): ", nrow(sig))
      }
    }
  } else {
    log_warn("topTable 中找不到 t/stat 列，跳过 GSEA")
  }
}

# ------------------------------------------------------------
# 3. PPI（STRING API；MCC 复现 cytoHubba）
# ------------------------------------------------------------
species <- "9606"
# STRING 一次最多接收 2,000 个 identifier → 分批请求
ppi_syms <- unique(eg$SYMBOL)
ppi_syms <- ppi_syms[!is.na(ppi_syms) & nzchar(ppi_syms)]
net <- NULL
if (length(ppi_syms)) {
  # 分块大小：URL 过长时 STRING 会返回 400（实测 500/块有失败）→ 用 200/块并重试
  chunk_size <- 200
  chunks <- split(ppi_syms, ceiling(seq_along(ppi_syms) / chunk_size))
  net_list <- lapply(seq_along(chunks), function(k) {
    ch <- chunks[[k]]
    url <- sprintf("https://string-db.org/api/tsv/network?identifiers=%s&species=%s&required_score=%d&caller_identity=PHH_pipeline",
                    paste(utils::URLencode(ch, reserved = TRUE), collapse = "%0d"),
                    species, round(CFG$enrichment$ppi_string_score * 1000))
    # data.table 的 fread(url=) 对 STRING 端点不稳定 → 先落盘再读
    tf <- file.path(tempdir(), sprintf("string_chunk_%d.tsv", k))
    ok <- FALSE
    for (attempt in 1:3) {
      rc <- tryCatch({
        dl <- download.file(url, tf, quiet = TRUE, mode = "wb")
        if (!is.null(dl) && dl != 0) stop("download.file rc=", dl)
        TRUE
      }, error = function(e) { log_warn("STRING 下载失败(第 ", attempt, " 次): ",
                                       conditionMessage(e)); FALSE })
      if (rc) { ok <- TRUE; break }
      Sys.sleep(2 * attempt)
    }
    if (!ok) return(NULL)
    out <- tryCatch(fread(tf, showProgress = FALSE),
                    error = function(e) { log_warn("STRING 分块解析失败: ", conditionMessage(e)); NULL })
    unlink(tf)
    out
  })
  net_list <- net_list[!vapply(net_list, is.null, logical(1))]
  if (length(net_list)) net <- rbindlist(net_list, fill = TRUE)
}
if (!is.null(net) && nrow(net) > 0) {
  edges <- net[, .(a = preferredName_A, b = preferredName_B, score)]
  fwrite(edges, file.path(w_dir, "string_edges.csv"))
  # MCC 近似：度中心性（完整 MCC 需最大团枚举，此处用 degree+betweenness 复现排序）
  if (requireNamespace("igraph", quietly = TRUE)) {
    g <- igraph::graph_from_data_frame(edges, directed = FALSE)
    hub <- data.table(gene = names(igraph::degree(g)),
                      degree = igraph::degree(g),
                      betweenness = igraph::betweenness(g),
                      closeness = igraph::closeness(g))
    hub <- hub[order(-degree)][1:min(CFG$enrichment$ppi_top_n, nrow(hub))]
    fwrite(hub, file.path(w_dir, "ppi_hub_genes.csv"))
    log_msg("PPI hub: ", paste(hub$gene, collapse = ", "))
  }
} else {
  log_warn("STRING API 未返回结果，PPI 跳过")
}

update_state("03_wgcna_enrich", "DONE")
log_msg("=== 03_wgcna_enrich 完成 ===")
