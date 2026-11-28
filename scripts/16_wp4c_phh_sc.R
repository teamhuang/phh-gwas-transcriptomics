#!/usr/bin/env Rscript
# ============================================================
# 16_wp4c_phh_sc.R — WP4c: GSE272062 PHH 模型单细胞分析
#
# 数据：GSE272062（Lim 2022 系列）——LPA 脑室内注射建立 PHH 模型，
#   NeuN- 核 10x 3' v3；GSM8392289-91 = LPA rep1-3，GSM8392292-94 = vehicle rep1-3
#   （动物为统计单位，n=3/组 → pseudobulk 合法）
#
# 流程：
#   1) 解包 RAW.tar（每样本 barcodes/features/matrix 三件套）
#   2) Seurat QC（nFeature 200–6000，MT<20%）→ 归一化 → PCA → UMAP → 聚类
#   3) 细胞类型注释（marker 打分：Epithelial/ChP、Ependyma、Astro、Oligo、
#      Microglia/Immune、Endothelia、Neuroblast 等；参照 07 的 GSE168704 五大类）
#   4) 细胞类型比例：vehicle vs LPA（每动物比例 → Wilcoxon）
#   5) pseudobulk DEG：edgeR（以动物聚 pseudo-bulk → LPA vs vehicle，分细胞类型，
#      细胞数 ≥ 50 的类型才做；哺乳动物 n=3/组 → 仅描述性，不做事后功效声明）
#   6) 候选基因 × 细胞类型定位表
#
# 判读边界（写进产出与论文）：PHH 模型 ≠ 人类疾病；结果表述为
#   「候选基因在 PHH 模型的疾病支持（表达变化方向）」。
# 输出（results/14_disease_singlecell/）：
#   GSE272062_celltype_proportions.csv
#   GSE272062_pseudobulk_DEG.csv
#   candidate_gene_phh_localization.csv
#   GSE272062_cell_markers.csv（供人工核对注释）
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(Seurat); library(edgeR); library(Matrix)
})
set.seed(42)

ROOT <- "H:/脑积水11-13"
raw_dir <- file.path(ROOT, "results", "01_data", "GSE272062")
out_dir <- file.path(ROOT, "results", "14_disease_singlecell")
log_msg <- function(...) message(sprintf("[WP4c-PHH] %s", paste0(...)))

SAMPLES <- data.table(
  gsm = c("GSM8392289", "GSM8392290", "GSM8392291",
          "GSM8392292", "GSM8392293", "GSM8392294"),
  group = c("LPA", "LPA", "LPA", "vehicle", "vehicle", "vehicle"),
  rep = c(1, 2, 3, 1, 2, 3))
CANDIDATES <- c("AQP1", "CLDN5", "SERPINA3", "CTSS", "CD1C",
                "GCAT", "CFDP1", "TRIOBP", "TOMM22", "MICALL1")

# ---- 1. 解包 ----
tar_f <- file.path(raw_dir, "GSE272062_RAW.tar")
if (!file.exists(tar_f)) stop("RAW.tar 缺失")
if (!length(list.files(raw_dir, "mtx\\.gz$"))) {
  untar(tar_f, exdir = raw_dir)
  log_msg("解包完成: ", length(list.files(raw_dir)), " 文件")
}
files <- list.files(raw_dir)
log_msg("RAW 文件: ", paste(head(files, 12), collapse = ", "))

# ---- 2. 逐样本读入 + QC ----
obj_list <- list()
for (i in seq_len(nrow(SAMPLES))) {
  s <- SAMPLES$gsm[i]
  f_bar <- list.files(raw_dir, paste0(s, ".*barcodes.*\\.gz$"), full.names = TRUE)[1]
  f_feat <- list.files(raw_dir, paste0(s, ".*features.*\\.gz$"), full.names = TRUE)[1]
  f_mtx <- list.files(raw_dir, paste0(s, ".*matrix.*\\.gz$"), full.names = TRUE)[1]
  if (is.na(f_bar) || is.na(f_feat) || is.na(f_mtx)) {
    log_msg(s, ": 三件套缺失（文件名模式不匹配）——列出匹配: ",
            paste(list.files(raw_dir, s), collapse = " | "))
    stop("样本文件缺失 ", s)
  }
  m <- ReadMtx(mtx = f_mtx, cells = f_bar, features = f_feat)
  o <- CreateSeuratObject(m, project = s, min.cells = 3)
  o$sample <- s; o$group <- SAMPLES$group[i]; o$animal <- paste0(SAMPLES$group[i], "_r", SAMPLES$rep[i])
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^mt-|^MT-")
  obj_list[[s]] <- o
  log_msg(s, " (", SAMPLES$group[i], "): ", ncol(o), " 核")
}
sc <- merge(obj_list[[1]], obj_list[-1])
sc <- subset(sc, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)
log_msg("QC 后总核数: ", ncol(sc))

sc <- NormalizeData(sc, verbose = FALSE)
sc <- FindVariableFeatures(sc, nfeatures = 2000, verbose = FALSE)
sc <- ScaleData(sc, verbose = FALSE)
sc <- RunPCA(sc, npcs = 30, verbose = FALSE)
sc <- RunUMAP(sc, dims = 1:20, verbose = FALSE)
sc <- FindNeighbors(sc, dims = 1:20, verbose = FALSE)
sc <- FindClusters(sc, resolution = 0.5, verbose = FALSE)
sc <- JoinLayers(sc)
log_msg("聚类: ", length(unique(Idents(sc))), " 簇")

# ---- 3. 注释（marker 打分）----
markers_ref <- list(
  ChP_epithelial = c("Ttr", "Trf", "Krt18", "Krt8", "Aqp1", "Slc4a5", "Slc12a6"),
  Ependyma = c("Foxj1", "Tekt1", "Pifo", "Rfx2", "Ccdc153"),
  Astrocyte = c("Aqp4", "Gfap", "Aldoc", "Slc1a3", "Atp1a2"),
  Oligodendrocyte = c("Mbp", "Plp1", "Mog", "Mag", "Cnp"),
  Microglia_immune = c("Ptprc", "Ptprc", "Csf1r", "C1qa", "C1qb", "Ctss", "Aif1"),
  Endothelia = c("Pecam1", "Cldn5", "Flt1", "Kdr", "Vwf"),
  Pericyte_SMC = c("Pdgfrb", "Rgs5", "Acta2", "Tagln"),
  Neuroblast_neuron = c("Dcx", "Tubb3", "Rbfox3", "Snap25"))
for (ct in names(markers_ref)) {
  genes_avail <- intersect(markers_ref[[ct]], rownames(sc))
  if (length(genes_avail) < 2) next
  sc <- AddModuleScore(sc, features = list(unique(genes_avail)), name = paste0("score_", ct), verbose = FALSE)
}
score_cols <- grep("^score_", colnames(sc@meta.data), value = TRUE)
score_mat <- as.matrix(sc@meta.data[, score_cols, drop = FALSE])
sc$celltype_ref <- names(markers_ref)[max.col(score_mat, ties.method = "first")]
log_msg("注释分布: ", paste(names(table(sc$celltype_ref)), table(sc$celltype_ref),
                            sep = "=", collapse = ", "))

# 簇级 marker 供人工核对
Idents(sc) <- "seurat_clusters"
mk <- tryCatch(FindAllMarkers(sc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                              verbose = FALSE), error = function(e) NULL)
if (!is.null(mk)) {
  fwrite(as.data.table(mk), file.path(out_dir, "GSE272062_cell_markers.csv"))
  log_msg("簇 marker: ", nrow(mk), " 行")
}

# ---- 4. 细胞类型比例 ----
prop_dt <- as.data.table(sc@meta.data[, c("animal", "group", "celltype_ref")])
prop_wide <- dcast(prop_dt, animal + group ~ celltype_ref, fun.aggregate = length)
ct_cols <- setdiff(names(prop_wide), c("animal", "group"))
for (cc in ct_cols) prop_wide[[cc]] <- prop_wide[[cc]] / rowSums(prop_wide[, ..ct_cols]) * 100
prop_long <- melt(prop_wide, id.vars = c("animal", "group"), variable.name = "celltype", value.name = "pct")
prop_res <- prop_long[, {
  w <- wilcox.test(pct ~ group, exact = FALSE)$p.value
  .(p_wilcox = w,
    median_vehicle = median(pct[group == "vehicle"]),
    median_LPA = median(pct[group == "LPA"]))
}, by = celltype]
prop_res[, pct_change := median_LPA - median_vehicle]
prop_res[, p_adj := p.adjust(p_wilcox, "BH")]
fwrite(prop_res, file.path(out_dir, "GSE272062_celltype_proportions.csv"))
log_msg("比例表: ", nrow(prop_res), " 细胞类型; 显著(p_adj<0.05): ",
        sum(prop_res$p_adj < 0.05, na.rm = TRUE))

# ---- 5. pseudobulk DEG（edgeR，动物为单元）----
meta <- as.data.table(sc@meta.data[, c("animal", "group", "celltype_ref")])
meta[, cell := colnames(sc)]
counts <- GetAssayData(sc, layer = "counts")
pb_list <- list(); meta_list <- list()
cell_animal <- setNames(meta$animal, meta$cell)   # 每核 → 所属动物
for (ct in unique(meta$celltype_ref)) {
  cells_ct <- meta[celltype_ref == ct]$cell
  if (length(cells_ct) < 50) next
  animals <- unique(cell_animal[cells_ct])
  if (length(animals) < 4) next   # 至少 2v2
  m_ct <- counts[, cells_ct, drop = FALSE]
  # 按动物分列求和（列索引分组，不重复比较）
  animal_of_col <- cell_animal[colnames(m_ct)]
  agg <- sapply(animals, function(a) {
    idx <- which(animal_of_col == a)
    if (!length(idx)) return(rep(0, nrow(m_ct)))
    rowSums(as.matrix(m_ct[, idx, drop = FALSE]))
  })
  pb_list[[ct]] <- agg
  grp <- sub("_r\\d+$", "", animals)
  meta_list[[ct]] <- data.table(animal = animals,
                                group = SAMPLES$group[match(grp, SAMPLES$group)])
}
deg_rows <- list(); kr <- 0L
for (ct in names(pb_list)) {
  y <- DGEList(counts = pb_list[[ct]], samples = meta_list[[ct]])
  keep <- filterByExpr(y, group = y$samples$group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  if (ncol(y) < 4 || nrow(y) < 100) next
  y <- calcNormFactors(y)
  design <- model.matrix(~ group, data = y$samples)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = "groupvehicle")   # vehicle vs LPA（LPA 为参考）
  tt <- topTags(qlf, n = Inf)$table
  dt <- as.data.table(tt, keep.rownames = "gene")
  dt[, celltype := ct]
  dt[, direction_in_LPA := ifelse(logFC > 0, "down_in_LPA", "up_in_LPA")]  # coef=vehicle → logFC<0 = LPA 上调
  dt[logFC > 0, direction_in_LPA := "down_in_LPA"]
  dt[logFC < 0, direction_in_LPA := "up_in_LPA"]
  kr <- kr + 1L
  deg_rows[[kr]] <- dt
  log_msg(ct, ": ", nrow(dt), " 检验; FDR<0.05 ", sum(dt$FDR < 0.05))
}
deg_dt <- rbindlist(deg_rows, fill = TRUE)
fwrite(deg_dt, file.path(out_dir, "GSE272062_pseudobulk_DEG.csv"))
log_msg("pseudobulk DEG 合计: ", nrow(deg_dt), " 行（", uniqueN(deg_dt$celltype), " 细胞类型）")

# ---- 6. 候选基因定位 ----
cand_mouse <- c("Aqp1", "Cldn5", "Serpina3", "Ctss", "Cd1c",  # 小鼠同源符号（大写首字母）
                "Gcat", "Cfdp1", "Triobp", "Tomm22", "Micall1")
cand_loc <- deg_dt[gene %in% cand_mouse]
fwrite(cand_loc, file.path(out_dir, "candidate_gene_phh_localization.csv"))
log_msg("候选基因定位: ", nrow(cand_loc), " 行; FDR<0.05 ", sum(cand_loc$FDR < 0.05, na.rm = TRUE))
print(cand_loc[FDR < 0.1, .(gene, celltype, logFC = round(logFC, 2), FDR = signif(FDR, 2), direction_in_LPA)])

# 保存 Seurat 对象供绘图
saveRDS(sc, file.path(raw_dir, "GSE272062_seurat.rds"))
log_msg("=== WP4c 完成 ===")
