#!/usr/bin/env Rscript
# Refit GSE272062 pseudobulk edgeR with vehicle as reference (LPA - vehicle).
# Preserves original outputs; writes a complete auditable refit to 14_disease_singlecell/refit/.
suppressPackageStartupMessages({ library(data.table); library(Seurat); library(edgeR); library(Matrix) })
ROOT <- "H:/脑积水11-13"
out_dir <- file.path(ROOT, "results/14_disease_singlecell/refit")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sc <- readRDS(file.path(ROOT, "results/01_data/GSE272062/GSE272062_seurat.rds"))
meta <- as.data.table(sc@meta.data[, c("animal", "group", "celltype_ref")])
meta[, cell := colnames(sc)]
counts <- GetAssayData(sc, assay = "RNA", layer = "counts")
stopifnot(nrow(sc) == 24723L, ncol(sc) == 62526L,
          identical(sort(unique(meta$animal)), sort(c(paste0("LPA_r", 1:3), paste0("vehicle_r", 1:3)))),
          !anyDuplicated(meta$cell), identical(meta$cell, colnames(counts)))
pb_list <- list(); fits <- list(); deg_rows <- list(); disp_rows <- list(); det_rows <- list()
for (ct in sort(unique(meta$celltype_ref))) {
  cells <- meta[celltype_ref == ct]
  animals <- sort(unique(cells$animal))
  stopifnot(length(animals) == 6L)
  # Matrix multiplication avoids cell-order or parallel-vector misalignment.
  membership <- sparse.model.matrix(~0 + factor(cells$animal, levels = animals))
  colnames(membership) <- animals
  pb <- as.matrix(counts[, cells$cell, drop = FALSE] %*% membership)
  sample_meta <- data.table(animal = animals,
                            group = sub("_r[0-9]+$", "", animals))
  sample_meta[, group := relevel(factor(group), ref = "vehicle")]
  y <- DGEList(counts = pb, samples = sample_meta)
  y$samples$animal <- animals
  keep <- filterByExpr(y, group = y$samples$group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~group, data = y$samples)
  stopifnot(colnames(design)[2] == "groupLPA")
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = "groupLPA")
  tt <- topTags(qlf, n = Inf, sort.by = "PValue")$table
  dt <- as.data.table(tt, keep.rownames = "gene")
  dt[, celltype := ct]
  dt[, contrast := "LPA minus vehicle; coefficient groupLPA"]
  dt[, direction_in_LPA := fifelse(logFC > 0, "up_in_LPA", "down_in_LPA")]
  deg_rows[[ct]] <- dt
  disp_rows[[ct]] <- data.table(celltype = ct, n_genes_tested = nrow(y),
    common_dispersion = y$common.dispersion,
    prior_df = if (length(unique(fit$df.prior)) == 1) unique(fit$df.prior) else NA_real_,
    residual_df = unique(fit$df.residual))
  pb_export <- as.data.table(pb, keep.rownames = "gene")
  fwrite(pb_export, file.path(out_dir, paste0("pseudobulk_counts_", ct, ".csv")))
  # Saved fits permit independent coefficient/QC inspection; no summary-derived SE.
  cand <- c("Aqp1", "Cldn5", "Serpina3", "Ctss", "Cd1c",
            "Gcat", "Cfdp1", "Triobp", "Tomm22", "Micall1")
  det <- rbindlist(lapply(intersect(cand, rownames(counts)), function(g) {
    detection <- data.table(cell = cells$cell, group = cells$group,
                            detected = as.numeric(counts[g, cells$cell]) > 0)
    by_group <- detection[, .(n_nuclei = .N, n_detected = sum(detected),
                              detection_pct = 100 * mean(detected)), by = group]
    stopifnot(nrow(by_group) == 2L, identical(sort(by_group$group), c("LPA", "vehicle")))
    data.table(gene = g, celltype = ct,
      detection_pct_LPA = by_group$detection_pct[by_group$group == "LPA"],
      detection_pct_vehicle = by_group$detection_pct[by_group$group == "vehicle"],
      n_nuclei_LPA = by_group$n_nuclei[by_group$group == "LPA"],
      n_nuclei_vehicle = by_group$n_nuclei[by_group$group == "vehicle"])
  }))
  det_rows[[ct]] <- det
  saveRDS(list(y = y, design = design, fit = fit, qlf = qlf, pseudobulk = pb),
          file.path(out_dir, paste0("edgeR_fit_", ct, ".rds")))
}
deg <- rbindlist(deg_rows)
fwrite(deg, file.path(out_dir, "GSE272062_pseudobulk_DEG_LPA_vs_vehicle.csv"))
old <- fread(file.path(ROOT, "results/14_disease_singlecell/candidate_gene_phh_localization.csv"))
cand <- deg[gene %in% c("Aqp1", "Cldn5", "Serpina3", "Ctss", "Cd1c",
                       "Gcat", "Cfdp1", "Triobp", "Tomm22", "Micall1")]
cand <- merge(cand, rbindlist(det_rows), by = c("gene", "celltype"), all.x = TRUE)
cmp <- merge(cand[, .(gene, celltype, logFC, F, PValue, FDR)],
             old[, .(gene, celltype, old_logFC = logFC, old_F = F,
                     old_PValue = PValue, old_FDR = FDR)],
             by = c("gene", "celltype"), all = TRUE)
stopifnot(nrow(cand) == 48L, nrow(cmp) == 48L,
          max(abs(cmp$logFC + cmp$old_logFC)) < 1e-7,
          max(abs(cmp$F - cmp$old_F)) < 1e-7,
          max(abs(cmp$PValue - cmp$old_PValue)) < 1e-12,
          max(abs(cmp$FDR - cmp$old_FDR)) < 1e-12,
          all(c("Gfap", "S100a8", "S100a9") %in% deg$gene))
old_all <- fread(file.path(ROOT, "results/14_disease_singlecell/GSE272062_pseudobulk_DEG.csv"))
all_cmp <- merge(deg[, .(gene, celltype, logFC, F, PValue, FDR)],
                 old_all[, .(gene, celltype, old_logFC = logFC, old_F = F,
                             old_PValue = PValue, old_FDR = FDR)],
                 by = c("gene", "celltype"))
stopifnot(nrow(all_cmp) == nrow(deg), nrow(all_cmp) == nrow(old_all),
          max(abs(all_cmp$logFC + all_cmp$old_logFC)) < 1e-7,
          max(abs(all_cmp$F - all_cmp$old_F)) < 1e-6,
          max(abs(all_cmp$PValue - all_cmp$old_PValue)) < 1e-12,
          max(abs(all_cmp$FDR - all_cmp$old_FDR)) < 1e-12)
pos <- deg[gene %in% c("Gfap", "S100a8", "S100a9") & FDR < 0.05]
stopifnot(pos[gene == "Gfap" & celltype == "Astrocyte"]$logFC > 0,
          all(pos[gene %in% c("S100a8", "S100a9") & celltype == "Microglia_immune"]$logFC < 0))
fwrite(all_cmp, file.path(out_dir, "all_gene_original_vs_refit_assertions.csv"))
fwrite(pos, file.path(out_dir, "model_response_controls_LPA_vs_vehicle.csv"))
setorder(cand, celltype, FDR)
fwrite(deg, file.path(out_dir, "GSE272062_pseudobulk_DEG_LPA_vs_vehicle.csv"))
fwrite(cand, file.path(out_dir, "candidate_gene_phh_LPA_vs_vehicle.csv"))
fwrite(cmp, file.path(out_dir, "original_vs_refit_assertions.csv"))
fwrite(rbindlist(disp_rows), file.path(out_dir, "edgeR_dispersion_QC.csv"))
fwrite(cand, file.path(ROOT, "results/99_JTM_manuscript/supplementary/S18_PHH_effect_sizes.csv"))
cat("Refit verified: all 48 candidate tests match the original model after sign reversal.\n")
print(cand[FDR < 0.2, .(gene, celltype, logFC, F, PValue, FDR,
                         detection_pct_LPA, detection_pct_vehicle)])
print(pos[, .(gene, celltype, logFC, FDR)])
cat("No reconstructed confidence intervals are reported; exact P/FDR derive from saved QL fits.\n")
