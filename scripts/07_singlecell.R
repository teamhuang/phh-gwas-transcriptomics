#!/usr/bin/env Rscript
# ============================================================
# 07_singlecell.R
# 单细胞定位：Seurat QC（nFeature 200-6000, MT 10-20%, DoubletFinder）
# Harmony 整合 → 细胞类型注释 → 候选基因在各细胞类型表达/AUCell
# 目标细胞：脉络丛上皮 / 室管膜 / 小胶质巨噬 / 星形胶质
# 数据源：Dani 2021 GSE168704（核实后使用）+ Siletti 2023 子集
# ============================================================

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))) %||% ".",
                 "00_common.R"))

suppressPackageStartupMessages({
  library(Seurat); library(harmony); library(DoubletFinder)
  library(AUCell); library(data.table); library(Matrix)
})
set_seed()

sc_dir <- ensure_dir(ROOT, CFG$paths$singlecell)
update_state("07_singlecell", "START")
sc_cfg <- CFG$singlecell

# ------------------------------------------------------------
# 0. 候选基因
# ------------------------------------------------------------
# 单细胞定位是「表达层面验证」，不是筛选工具 —— 因此候选集合取多来源并集：
#   ① 06 的整合假设基因（有 coloc/SMR/MR 证据）
#   ② 02 的 DEG 候选基因（发现集主体）
#   ③ 03 的 WGCNA hub 基因
#   ④ 04 的 ML 特征基因
# HPA 佐证仅对优先子集查询（每个基因 2 次 HTTP 请求，全量 1,000+ 基因耗时过长）。
ih_file <- file.path(ROOT, CFG$paths$coloc, "integrated_hypothesis.csv")
deg_file <- file.path(ROOT, CFG$paths$transcriptomics, "candidate_genes_deg.csv")
hub_file <- file.path(ROOT, CFG$paths$wgcna, "module_hub_genes.csv")
ml_file  <- file.path(ROOT, CFG$paths$ml, "selected_genes.csv")

genes_ih <- if (file.exists(ih_file)) {
  ih <- fread(ih_file)
  if ("evidence_score" %in% names(ih)) ih[evidence_score > 0]$gene else character(0)
} else character(0)
genes_deg <- if (file.exists(deg_file)) fread(deg_file)$gene else character(0)
genes_hub <- if (file.exists(hub_file)) fread(hub_file)$gene else character(0)
genes_ml  <- if (file.exists(ml_file))  fread(ml_file)$gene  else character(0)

genes <- unique(toupper(c(genes_ih, genes_deg, genes_hub, genes_ml)))
genes <- genes[!is.na(genes) & genes != ""]
if (length(genes) == 0) { log_warn("无候选基因，跳过"); quit(save = "no") }
log_msg("定位基因 (", length(genes), "): 整合证据 ", length(genes_ih),
        " + DEG ", length(genes_deg), " + WGCNA hub ", length(genes_hub),
        " + ML ", length(genes_ml))
log_msg("  首批: ", paste(head(genes, 30), collapse = ", "))

# HPA 查询子集：优先整合证据基因 → WGCNA hub → ML → 方案预设先验基因 → DEG 补足
hpa_n <- sc_cfg$hpa_max_genes %||% 250
prior_genes <- c("AQP1", "AQP4", "SLC4A10", "KCNK4", "CLDN5", "AIF1", "GFAP", "TTR", "LTF", "NPR3")
hpa_pool <- unique(c(genes_ih, genes_hub, genes_ml, intersect(prior_genes, genes), genes_deg))
hpa_genes <- head(hpa_pool, hpa_n)
log_msg("HPA 查询子集: ", length(hpa_genes), " 个（上限 ", hpa_n, "）")

# ------------------------------------------------------------
# 1. 数据获取辅助（GSE → 10X 矩阵 → Seurat）
# ------------------------------------------------------------
# GSE168704（Dani et al. 2021, Nat Neurosci）补充文件为 CellRanger 三件套：
#   GSE168704_sc_rna_counts.{mtx.gz, genes.tsv.gz, barcodes.tsv.gz}
# 配套 GSE168704_sc_metadata.tsv.gz 提供作者标注的 cell.id（Epithelial /
# Mesenchymal / NeuroGlia / Endothelial / Immune）与 ventricle（LV/3V/4V）。
# 矩阵为小鼠 → 候选基因为人 symbol，需做同源映射。
GEO_SUPP_BASE <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/%s/suppl/"

download_gse_files <- function(gse_id, files) {
  fdir <- file.path(ROOT, CFG$paths$data, gse_id)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  base <- sprintf(GEO_SUPP_BASE, gse_id)
  for (f in files) {
    dest <- file.path(fdir, f)
    if (file.exists(dest) && file.size(dest) > 0) next
    log_msg("下载 ", f)
    ok <- tryCatch({
      utils::download.file(paste0(base, f), dest, quiet = TRUE, mode = "wb")
      file.exists(dest) && file.size(dest) > 0
    }, error = function(e) { log_warn("下载失败 ", f, ": ", conditionMessage(e)); FALSE })
    if (!ok) log_warn("  未取得 ", f)
  }
  fdir
}

# 读 CellRanger 三件套（barcodes 用作者 metadata 的 cellBC 对齐）
read_10x_triplet <- function(fdir, prefix = "GSE168704_sc_rna_counts") {
  mtx_f <- file.path(fdir, paste0(prefix, ".mtx.gz"))
  g_f   <- file.path(fdir, paste0(prefix, "_genes.tsv.gz"))
  b_f   <- file.path(fdir, paste0(prefix, "_barcodes.tsv.gz"))
  if (!all(file.exists(c(mtx_f, g_f, b_f)))) return(NULL)
  m <- Matrix::readMM(gzfile(mtx_f))
  genes <- fread(g_f, header = FALSE)$V1
  bcs   <- fread(b_f, header = FALSE)$V1
  colnames(m) <- bcs; rownames(m) <- genes
  m
}

# ------------------------------------------------------------
# 2. 主流程
# ------------------------------------------------------------
# 人→鼠同源映射。
# 注意：org.Mm.eg.db 的 SYMBOL keytype 只含小鼠符号，直接查人类 symbol 会全部落空。
#
# 路径选择（2026-11-14 实测）：
#   Ensembl REST 的批量 homology POST 端点现已 404（"page not found"），
#   仅剩「单 symbol GET」可用 —— 1,118 个基因逐个请求约需 1 小时，不可行。
#   BioMart martservice 也改版（POST 405 / GET 需 XML 转义），同样不可靠。
#   NCBI HomoloGene build68 是纯文本全表（275,237 行），一次下载即可离线映射，
#   且按 HID 聚类可自动处理一对多/多对一（取第一个小鼠 symbol）。
# 因此主路径 = 本地 HomoloGene；文件缺失时才退回 Ensembl REST 单 symbol GET。
HOMOLOGENE_URL <- "https://ftp.ncbi.nlm.nih.gov/pub/HomoloGene/build68/homologene.data"

ensure_homologene <- function() {
  f <- file.path(ROOT, CFG$paths$data, "ortholog", "homologene.data")
  if (!file.exists(f) || file.size(f) < 1e6) {
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    log_msg("下载 NCBI HomoloGene build68 ...")
    ok <- tryCatch({
      utils::download.file(HOMOLOGENE_URL, f, quiet = TRUE, mode = "wb")
      file.exists(f) && file.size(f) > 1e6
    }, error = function(e) { log_warn("HomoloGene 下载失败: ", conditionMessage(e)); FALSE })
    if (!ok) { log_warn("HomoloGene 不可用"); return(NULL) }
  }
  f
}

# 返回 named character: names = 人类 symbol, values = 小鼠 symbol
make_symbol_map <- function(human_genes) {
  hum <- toupper(unique(human_genes))
  map <- setNames(rep(NA_character_, length(hum)), hum)

  # ---- 主路径：本地 HomoloGene ----
  hg <- ensure_homologene()
  if (!is.null(hg)) {
    d <- fread(hg, header = FALSE, select = c(1, 2, 4),
               col.names = c("hid", "tax", "sym"))
    d <- d[d$tax %in% c("9606", "10090")]
    # 一个 HID 可能对应多个 symbol（别名词条）→ 每个物种取第一个
    hs <- d[d$tax == "9606", .(sym = sym[1]), by = hid]
    ms <- d[d$tax == "10090", .(sym = sym[1]), by = hid]
    common <- merge(hs, ms, by = "hid")
    h2m <- stats::setNames(common$sym.y, common$sym.x)
    hit <- intersect(hum, names(h2m))
    map[hit] <- h2m[hit]
    log_msg("HomoloGene 命中 ", length(hit), " / ", length(hum), " 个人类基因")
    if (sum(!is.na(map)) > 0) return(map)
  }

  # ---- 退化路径：Ensembl REST 单 symbol GET（慢，仅用于未命中的少数基因） ----
  miss <- hum[is.na(map)]
  log_warn("HomoloGene 未覆盖 ", length(miss), " 个基因，改用 Ensembl REST 单 symbol 查询")
  for (g in miss) {
    m <- tryCatch({
      res <- httr::GET(
        paste0("https://rest.ensembl.org/homology/symbol/homo_sapiens/", g),
        query = list(target_species = "mus_musculus", type = "orthologues"),
        httr::add_headers(Accept = "application/json", "User-Agent" = "Mozilla/5.0"),
        httr::timeout(60))
      j <- jsonlite::fromJSON(httr::content(res, as = "text", encoding = "UTF-8"),
                              simplifyVector = FALSE)
      if (is.null(j$data)) return(NA_character_)
      for (d in j$data) for (h in d$homologies)
        if (identical(h$type, "ortholog_one2one") || identical(h$type, "ortholog_one2many"))
          return(h$target$id)
      NA_character_
    }, error = function(e) NA_character_)
    if (!is.na(m)) map[[g]] <- m
  }
  # Ensembl 返回的是小鼠 Ensembl ID → 用 org.Mm.eg.db 换回 symbol
  ens <- map[!is.na(map) & grepl("^ENSMUSG", map)]
  if (length(ens) && requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
    suppressPackageStartupMessages(library(org.Mm.eg.db))
    mm <- tryCatch(
      AnnotationDbi::mapIds(org.Mm.eg.db, keys = unique(ens),
                             keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"),
      error = function(e) NULL)
    for (g in names(ens)) {
      s <- mm[[ens[[g]]]]
      if (!is.null(s) && !is.na(s)) map[[g]] <- s
    }
  }
  map
}

process_dataset <- function(name, fdir, meta_file = NULL) {
  counts <- read_10x_triplet(fdir)
  if (is.null(counts)) { log_warn(name, ": 未找到 10X 三件套矩阵"); return(NULL) }
  log_msg(name, ": 原始矩阵 ", nrow(counts), " 基因 × ", ncol(counts), " 细胞")

  # 作者标注的细胞类型 / 脑室（按 barcode 对齐）
  meta <- NULL
  if (!is.null(meta_file) && file.exists(meta_file)) {
    meta <- fread(meta_file)
    if ("cellBC" %in% names(meta)) {
      meta <- meta[match(colnames(counts), meta$cellBC)]
      ok <- !is.na(meta$cell.id)
      if (sum(ok) > 0.5 * nrow(meta)) {
        counts <- counts[, ok]; meta <- meta[ok]
        log_msg("  作者标注对齐: ", nrow(meta), " 细胞; 类型分布: ",
                paste(paste(names(table(meta$cell.id)), table(meta$cell.id), sep = "=", collapse = ", ")))
      } else {
        log_warn("  作者标注与 barcode 对齐率低（", round(mean(ok), 3), "）→ 不使用")
        meta <- NULL
      }
    }
  }

  obj <- CreateSeuratObject(counts, min.cells = 3, min.features = sc_cfg$qc$nfeature_min)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-|^mt-")
  obj <- subset(obj, subset = nFeature_RNA > sc_cfg$qc$nfeature_min & nFeature_RNA < sc_cfg$qc$nfeature_max &
                  percent.mt < sc_cfg$qc$mt_pct_max_brain)
  log_msg("  QC 后: ", ncol(obj), " 细胞")
  if (ncol(obj) < 100) { log_warn(name, ": QC 后细胞过少"); return(NULL) }

  obj <- NormalizeData(obj, verbose = FALSE) |> FindVariableFeatures(verbose = FALSE) |>
    ScaleData(verbose = FALSE) |> RunPCA(verbose = FALSE)

  # DoubletFinder
  if (sc_cfg$qc$remove_doublets && ncol(obj) > 500) {
    tryCatch({
      pN <- 0.25
      sw <- paramSweep_v3(obj, PCs = 1:10)
      pK <- as.numeric(rownames(sw)[which.max(sw$BCmetric)])
      nExp <- round(ncol(obj) * 0.075)
      obj <- doubletFinder_v3(obj, PCs = 1:10, pN = pN, pK = pK, nExp = nExp)
      df_col <- paste0("DF.classifications_", pN, "_", pK, "_", nExp)
      if (!df_col %in% colnames(obj[[]])) stop("doubletFinder 未生成列 ", df_col)
      obj <- subset(obj, subset = !!sym(.data[[df_col]]) != "Doublet")
      log_msg("  DoubletFinder pK=", pK, " nExp=", nExp, "，移除双细胞")
    }, error = function(e) log_warn("  DoubletFinder 失败，跳过: ", conditionMessage(e)))
  }

  # Harmony 整合（按脑室/批次）
  npc <- sc_cfg$integration$npc[1]
  reso <- sc_cfg$integration$resolution[1]
  obj$ventricle <- if (!is.null(meta) && "ventricle" %in% names(meta))
    meta$ventricle[match(colnames(obj), meta$cellBC)] else obj$orig.ident
  obj <- RunHarmony(obj, group.by.vars = "ventricle", verbose = FALSE)
  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:npc, verbose = FALSE) |>
    FindNeighbors(reduction = "harmony", dims = 1:npc, verbose = FALSE) |>
    FindClusters(resolution = reso, verbose = FALSE)
  log_msg("  聚类数: ", length(unique(obj$seurat_clusters)))

  # 作者注释作为参考标签（若可用）
  if (!is.null(meta) && "cell.id" %in% names(meta)) {
    a <- meta$cell.id[match(colnames(obj), meta$cellBC)]
    obj$author_celltype <- a
    fwrite(as.data.table(obj[[]][, c("author_celltype", "ventricle", "seurat_clusters")]),
           file.path(sc_dir, paste0(name, "_cell_metadata.csv")))
  }

  # 经典 marker 打分（鼠符号）
  obj <- obj |>
    AddModuleScore(features = list(c("Aif1","Ptprc","Fcgr3"),    # microglia
                                   c("Cldn5","Pdgfrb"),            # vasculature
                                   c("Foxj1","Tubb4a","Rfx2"),    # ependymal
                                   c("Ttr","Aqp1","Aqp4")),        # 脉络丛上皮 / CSF
                   name = c("microglia", "vasculature", "ependymal", "choroid_plexus"))
  return(obj)
}

# ------------------------------------------------------------
# 3. Dani 2021 脉络丛（GSE168704，单细胞 + 作者注释）
# ------------------------------------------------------------
dani_gse <- sc_cfg$datasets[[1]]$gse
dani_dir <- download_gse_files(dani_gse, c(
  "GSE168704_sc_rna_counts.mtx.gz",
  "GSE168704_sc_rna_counts_genes.tsv.gz",
  "GSE168704_sc_rna_counts_barcodes.tsv.gz",
  "GSE168704_sc_metadata.tsv.gz"))

# 已完成的 Seurat 对象（QC → DoubletFinder → Harmony → 聚类）直接复用，
# 只重跑「同源映射 + 表达定位 + HPA」这一步 —— 全流程重跑约 40 分钟。
rds_file <- file.path(sc_dir, "seurat_final.rds")
obj <- NULL
if (file.exists(rds_file)) {
  log_msg("复用已有 Seurat 对象: ", rds_file)
  obj <- tryCatch(readRDS(rds_file), error = function(e) {
    log_warn("读取缓存对象失败，将重新处理: ", conditionMessage(e)); NULL })
}
if (is.null(obj)) {
  obj <- process_dataset("Dani2021_CP", dani_dir,
                         meta_file = file.path(dani_dir, "GSE168704_sc_metadata.tsv.gz"))
}

if (!is.null(obj)) {
  # 候选基因（人 symbol）→ 鼠 symbol
  # sym_map 的 names = 人类 symbol，values = 小鼠 symbol（可能为 NA）
  sym_map <- make_symbol_map(genes)
  mouse_syms <- rownames(obj)
  target_pairs <- data.table(
    human_gene = names(sym_map),
    mouse_gene = unname(sym_map)
  )
  target_pairs <- target_pairs[!is.na(mouse_gene) & mouse_gene != ""]
  target_pairs[, present := mouse_gene %in% mouse_syms]
  fwrite(target_pairs, file.path(sc_dir, "gene_symbol_mapping.csv"))
  target_pairs <- target_pairs[present == TRUE]
  log_msg("候选基因映射到小鼠且存在: ", nrow(target_pairs), " / ", length(genes))
  if (!nrow(target_pairs)) {
    log_warn("无候选基因完成同源映射，跳过表达定位")
  }

  Idents(obj) <- obj$seurat_clusters
  all_marks <- tryCatch(
    FindAllMarkers(obj, only.pos = TRUE, min.pct = sc_cfg$markers$min_pct,
                   logfc.threshold = sc_cfg$markers$log2fc, verbose = FALSE),
    error = function(e) { log_warn("FindAllMarkers 失败: ", conditionMessage(e)); NULL })
  if (!is.null(all_marks))
    fwrite(as.data.table(all_marks), file.path(sc_dir, "all_cell_markers.csv"))

  # 表达定位：按 cluster 聚合
  norm <- GetAssayData(obj, layer = "data")
  cl <- as.character(obj$seurat_clusters)
  ct <- if ("author_celltype" %in% colnames(obj[[]])) obj$author_celltype else NA_character_
  exp_dt <- rbindlist(lapply(seq_len(nrow(target_pairs)), function(i) {
    g <- target_pairs$mouse_gene[i]
    gi <- match(g, rownames(norm))
    if (is.na(gi)) return(NULL)
    v <- as.numeric(norm[gi, ])
    data.table(human_gene = target_pairs$human_gene[i], mouse_gene = g,
               cluster = cl, celltype = ct, expr = v)[
                 , .(human_gene = human_gene[1], mouse_gene = mouse_gene[1],
                     cluster = cluster[1], celltype = celltype[1],
                     n_cells = .N, mean_expr = mean(expr), pct_exp = mean(expr > 0)),
                 by = .(human_gene, mouse_gene, cluster, celltype)]
  }), fill = TRUE)
  if (nrow(exp_dt)) {
    fwrite(exp_dt, file.path(sc_dir, "candidate_gene_celltype_expression.csv"))
    # 判定规则（config: gene_pass_rule）
    #   "pct.exp > 0.25 且平均表达位于该细胞类型前 50%"
    # 附加最小细胞数门槛：否则 1–2 个细胞的小 cluster 会被 pct_exp=1 排到最前，
    # 产出「ATPG2 只有一个细胞表达」这类无法解读的伪 top 结果。
    min_cells <- sc_cfg$localization$min_cells %||% 50
    # 每个细胞类型内，该基因的平均表达排名（前 50% = top_frac <= 0.5）
    exp_dt[, top_frac := frank(-mean_expr, ties.method = "min") / .N, by = celltype]
    pass <- exp_dt[pct_exp > 0.25 & n_cells >= min_cells & top_frac <= 0.5]
    fwrite(pass, file.path(sc_dir, "gene_localization_pass.csv"))
    log_msg("定位通过基因-细胞对（pct_exp>0.25, n_cells>=", min_cells,
            ", mean_expr 位于该细胞类型前 50%）: ", nrow(pass))
    if (nrow(pass)) {
      # 排序：先按细胞数（可靠性），再按表达强度
      top <- pass[order(-n_cells, -pct_exp, -mean_expr),
                  .(human_gene, mouse_gene, celltype, cluster, n_cells,
                    mean_expr, pct_exp)][1:min(30, .N)]
      fwrite(top, file.path(sc_dir, "gene_localization_top.csv"))
      log_msg("  Top: ", paste(unique(top$human_gene), collapse = ", "))
    }
  }

  # AUCell（鼠基因集）
  mouse_targets <- unique(target_pairs$mouse_gene)
  if (length(mouse_targets) >= 2) {
    tryCatch({
      rankings <- AUCell_buildRankings(norm, nCores = 2)
      auc <- AUCell_calcAUC(list(candidate_set = mouse_targets), rankings)
      obj@meta.data$AUCell_candidate <- as.numeric(getAUC(auc)["candidate_set", ])
      log_msg("AUCell 完成")
    }, error = function(e) log_warn("AUCell 失败: ", conditionMessage(e)))
  }
  saveRDS(obj, file.path(sc_dir, "seurat_final.rds"))
}

# HPA 佐证（脑/脉络丛表达 + IHC 可靠性）
# 端点：https://www.proteinatlas.org/<ENSG>.json —— 返回脑区/血液/单核脑等细分字段。
# 前置：先用 search_download.php 把人类 symbol → Ensembl ID。
# 注意（2026-11-14 实测）：HPA 返回 gzip 内容但不带 Content-Encoding 头，
# httr 不会自动解压 → 需手动 gunzip，否则 jsonlite 报 "invalid char in json text"。
hpa_http_text <- function(u) {
  res <- httr::GET(u, httr::add_headers("User-Agent" = "Mozilla/5.0"), httr::timeout(60))
  raw <- httr::content(res, as = "raw")
  if (length(raw) > 2 && raw[1] == as.raw(0x1f) && raw[2] == as.raw(0x8b))
    raw <- memDecompress(raw, type = "gzip")
  txt <- rawToChar(raw)
  Encoding(txt) <- "UTF-8"
  txt
}

hpa_lookup_ens <- function(g) {
  tryCatch({
    u <- sprintf("https://www.proteinatlas.org/api/search_download.php?search=%s&format=json&columns=g,eg",
                 g)
    j <- jsonlite::fromJSON(hpa_http_text(u), simplifyDataFrame = TRUE)
    if (!length(j) || !is.data.frame(j)) return(NA_character_)
    ens <- as.character(j$Ensembl[1])
    if (is.na(ens)) NA_character_ else ens
  }, error = function(e) NA_character_)
}

# 关注字段（脑 + CSF 稳态相关 + 免疫标记）
HPA_FIELDS <- c(
  "Gene", "Gene description", "Ensembl", "Uniprot", "Protein class",
  "RNA tissue specificity", "RNA tissue distribution",
  "RNA brain regional specificity", "RNA brain regional distribution",
  "RNA single nuclei brain specificity", "RNA single nuclei brain distribution",
  "RNA blood cell specificity", "RNA blood cell distribution",
  "Protein tissue specificity", "Protein tissue distribution",
  "Antibody", "Reliability (IH)", "Reliability (Mouse Brain)", "Reliability (IF)",
  "Subcellular location", "Blood expression cluster", "Brain expression cluster",
  "Single cell expression cluster"
)

hpa_fetch <- function(g) {
  ens <- hpa_lookup_ens(g)
  if (is.na(ens)) return(NULL)
  tryCatch({
    j <- jsonlite::fromJSON(hpa_http_text(sprintf("https://www.proteinatlas.org/%s.json", ens)),
                            simplifyVector = TRUE)
    if (!length(j) || !is.list(j)) return(NULL)
    keep <- intersect(HPA_FIELDS, names(j))
    # HPA 的部分字段是嵌套 list（各脑区/血细胞群的细分表）→ fwrite 无法写 list 列，
    # 统一压成字符串；缺失字段补 NA_character_。
    vals <- lapply(keep, function(k) {
      v <- j[[k]]
      if (is.null(v)) return(NA_character_)
      if (is.list(v)) {
        flat <- tryCatch(as.character(unlist(v)), error = function(e) NA_character_)
        if (!length(flat)) return(NA_character_)
        return(paste(flat, collapse = "; "))
      }
      if (length(v) != 1) return(paste(as.character(v), collapse = "; "))
      as.character(v)
    })
    names(vals) <- keep
    row <- as.data.table(as.list(vals))
    row[, "gene" := g]
    row
  }, error = function(e) { log_warn("HPA 查询失败 ", g, ": ", conditionMessage(e)); NULL })
}

hpa_rows <- rbindlist(lapply(hpa_genes, hpa_fetch), fill = TRUE)
if (!is.null(hpa_rows) && nrow(hpa_rows)) {
  # 兜底：任何残留的 list 列都压成字符串，否则 fwrite 报「列表页行 N 的类型是 NULL」
  list_cols <- names(hpa_rows)[sapply(hpa_rows, is.list)]
  for (cc in list_cols) {
    hpa_rows[, (cc) := vapply(get(cc), function(v) {
      if (is.null(v)) return(NA_character_)
      if (is.list(v)) return(paste(as.character(unlist(v)), collapse = "; "))
      as.character(v)
    }, character(1))]
  }
  fwrite(hpa_rows, file.path(sc_dir, "hpa_evidence.csv"))
  log_msg("HPA 记录: ", nrow(hpa_rows), " 行 / ", ncol(hpa_rows), " 列")
} else {
  log_warn("HPA 未取得记录")
}
log_msg("HPA IHC 需人工核对：https://www.proteinatlas.org （脑/脉络丛）")

update_state("07_singlecell", "DONE")
log_msg("=== 07_singlecell 完成 ===")
