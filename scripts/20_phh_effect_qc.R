#!/usr/bin/env Rscript
# Recalculate PHH candidate effect intervals and per-group detection rates.
suppressPackageStartupMessages({ library(data.table); library(Seurat) })
ROOT <- "H:/脑积水11-13"
sc <- readRDS(file.path(ROOT, "results/01_data/GSE272062/GSE272062_seurat.rds"))
deg <- fread(file.path(ROOT, "results/14_disease_singlecell/candidate_gene_phh_localization.csv"))
deg[, se_est := abs(logFC) / sqrt(F)]
deg[, ci_lo := logFC - qnorm(0.975) * se_est]
deg[, ci_hi := logFC + qnorm(0.975) * se_est]
deg[, ci_method := "Descriptive Wald normal 95% CI: logFC +/- 1.96*SE, SE=abs(logFC)/sqrt(F); reconstructed from summary output, not an exact saved-fit interval"]
# The model matrix uses LPA as reference; a positive coefficient is vehicle > LPA.
deg[, logFC_LPA_vs_vehicle := -logFC]
deg[, ci_LPA_lo := -ci_hi]
deg[, ci_LPA_hi := -ci_lo]
meta <- as.data.table(sc@meta.data[, c("animal", "group", "celltype_ref")])
meta[, cell := colnames(sc)]
counts <- GetAssayData(sc, assay = "RNA", layer = "counts")
det <- rbindlist(lapply(seq_len(nrow(deg)), function(i) {
  g <- deg$gene[i]; ct <- deg$celltype[i]
  cells <- meta[celltype_ref == ct]
  x <- as.numeric(counts[g, cells$cell])
  cells[, detected := x > 0]
  s <- cells[, .(n_nuclei = .N, n_detected = sum(detected),
                 detection_pct = 100 * mean(detected)), by = group]
  data.table(gene = g, celltype = ct,
    detection_pct_LPA = s$detection_pct[match("LPA", s$group)],
    detection_pct_vehicle = s$detection_pct[match("vehicle", s$group)],
    n_nuclei_LPA = s$n_nuclei[match("LPA", s$group)],
    n_nuclei_vehicle = s$n_nuclei[match("vehicle", s$group)])
}))
out <- merge(deg, det, by = c("gene", "celltype"), all.x = TRUE, sort = FALSE)
setorder(out, celltype, FDR)
fwrite(out, file.path(ROOT, "results/99_JTM_manuscript/supplementary/S18_PHH_effect_sizes.csv"))
stopifnot(nrow(out) == 48L,
          identical(out[order(gene, celltype), .(gene, celltype)],
                    deg[order(gene, celltype), .(gene, celltype)]),
          max(abs(out$ci_lo - (out$logFC - qnorm(0.975) * out$se_est))) < 1e-10,
          max(abs(out$ci_hi - (out$logFC + qnorm(0.975) * out$se_est))) < 1e-10,
          all(out$detection_pct_LPA >= 0 & out$detection_pct_LPA <= 100),
          all(out$detection_pct_vehicle >= 0 & out$detection_pct_vehicle <= 100))
print(out[gene %in% c("Micall1", "Triobp") & celltype == "Astrocyte"])
