#!/usr/bin/env Rscript
# Integrate chr16/chr22 candidate evidence without treating locus evidence as gene proof.
suppressPackageStartupMessages(library(data.table))
ROOT <- "H:/脑积水11-13"
mr <- fread(file.path(ROOT, "results/10_genetic_QC/global_mr_qc/mr_results_main_fdr_strict_qc.csv"))
heidi <- fread(file.path(ROOT, "results/06_coloc_smr/smr_heidi_summary.csv"))
diag <- fread(file.path(ROOT, "results/11_finemapping/validated_rerun/primary_L5_validation.csv"))
brain <- fread(file.path(ROOT, "results/06_coloc_smr/gtex_brain_coloc.csv"))
drop <- fread(file.path(ROOT, "results/11_finemapping/coloc_drop_cs_sensitivity.csv"))
blood <- fread(file.path(ROOT, "results/06_coloc_smr/eqtlgen_blood_unfiltered_coloc.csv"))
phh <- fread(file.path(ROOT, "results/99_JTM_manuscript/supplementary/S18_PHH_effect_sizes.csv"))
cand <- data.table(
  gene = c("CFDP1", "RP11-252K23.2", "BCAR1", "GCAT", "TRIOBP", "H1F0"),
  locus = c(rep("chr16", 3), rep("chr22", 3)),
  outcome = c(rep("sah", 3), rep("hydrocephalus", 3)))
out <- cand[, {
  g <- gene; oc <- outcome
  m <- mr[gene == g & outcome_set == oc]
  h <- heidi[gene_symbol == g & outcome == oc]
  d <- diag[gene == g & side == "GWAS"]
  de <- diag[gene == g & side == "eQTL"]
  bc <- brain[gene == g & outcome == ifelse(oc == "sah", "I9_SAH", "G6_HYDROCEPH")]
  dp <- drop[gene == g]
  bl <- blood[gene == g & outcome == ifelse(oc == "sah", "I9_SAH", "G6_HYDROCEPH")]
  ph <- phh[toupper(gene) == g]
  .(
    mr_n_iv = if (nrow(m)) m$n_iv[1] else NA_integer_,
    mr_or = if (nrow(m)) m$OR[1] else NA_real_,
    mr_fdr = if (nrow(m)) m$fdr[1] else NA_real_,
    mr_q_p = if (nrow(m)) m$Q_p[1] else NA_real_,
    mr_egger_intercept_p = if (nrow(m)) m$egger_intercept_p[1] else NA_real_,
    mr_presso_global_p = if (nrow(m)) m$presso_global_p[1] else NA_real_,
    mr_presso_n_outlier = if (nrow(m)) m$presso_n_outlier[1] else NA_integer_,
    mr_presso_corrected_estimate_available = if (nrow(m)) m$presso_outlier_corrected_estimate_available[1] else NA,
    mr_iv_note = fcase(
      g == "GCAT", "4 non-palindromic IVs; uniform 815-test QC; full sensitivity recomputed from same input",
      g == "TRIOBP", "2 IVs; FDR=0.0646, not an FDR-significant MR association",
      nrow(m) > 0 && m$n_iv[1] == 1, "single-IV exploratory",
      default = "multi-IV"),
    heidi_p = if (nrow(h)) h$p_HEIDI[1] else NA_real_,
    unfiltered_blood_pp4 = if (nrow(bl)) bl$PP4[1] else NA_real_,
    archived_drop_cs_pp4_min = if (nrow(dp)) min(dp$PP.H4.abf) else NA_real_,
    archived_drop_cs_pp4_max = if (nrow(dp)) max(dp$PP.H4.abf) else NA_real_,
    drop_cs_evidence_status = if (nrow(dp)) "Descriptive archive only: unsigned-Z original CS; not core evidence" else NA_character_,
    susie_gwas_converged = if (nrow(d)) d$converged[1] else NA,
    susie_eqtl_converged = if (nrow(de)) de$converged[1] else NA,
    susie_gwas_validated_cs = if (nrow(d)) d$validated_cs[1] else NA,
    susie_eqtl_validated_cs = if (nrow(de)) de$validated_cs[1] else NA,
    susie_gwas_estimate_s_rss = if (nrow(d)) d$estimate_s_rss[1] else NA_real_,
    susie_eqtl_estimate_s_rss = if (nrow(de)) de$estimate_s_rss[1] else NA_real_,
    gtex_n_regions_pp4_ge_0_5 = sum(bc$PP4 >= 0.5, na.rm = TRUE),
    gtex_n_regions_pp4_ge_0_8 = sum(bc$PP4 >= 0.8, na.rm = TRUE),
    gtex_max_pp4 = if (nrow(bc)) max(bc$PP4, na.rm = TRUE) else NA_real_,
    gtex_region_at_max = if (nrow(bc)) bc$tissue[which.max(bc$PP4)] else NA_character_,
    phh_n_tests = nrow(ph),
    phh_min_fdr = if (nrow(ph)) min(ph$FDR) else NA_real_,
    phh_min_fdr_celltype = if (nrow(ph)) ph$celltype[which.min(ph$FDR)] else NA_character_,
    phh_min_fdr_detection_lpa = if (nrow(ph)) ph$detection_pct_LPA[which.min(ph$FDR)] else NA_real_,
    phh_min_fdr_detection_vehicle = if (nrow(ph)) ph$detection_pct_vehicle[which.min(ph$FDR)] else NA_real_,
    external_genetic_evidence = ifelse(locus == "chr16",
      "chr16 locus direction concordance; RP11 cross-source PP4=0.48; not gene-specific validation",
      "No independent hydrocephalus GWAS; do not substitute locus direction for independent validation")
  )
}, by = .(gene, locus, outcome)]
out[, evidence_assignment := fcase(
  gene == "CFDP1", "MR-supported candidate; no blood coloc support; expression support exploratory",
  gene == "RP11-252K23.2", "Locus marker; single-IV MR and high coloc posterior; HEIDI/fine-mapping unresolved",
  gene == "BCAR1", "Neighbouring gene; no blood coloc support; HEIDI discordant; cerebellum PP4 context only",
  gene == "GCAT", "MR-supported candidate; no blood coloc support; HEIDI discordant; needs independent GWAS",
  gene == "TRIOBP", "Coloc-prioritized transcript; 2-IV MR not FDR-significant; HEIDI/fine-mapping unresolved",
  gene == "H1F0", "Neighbouring gene; no strong blood coloc support; not prioritized",
  default = "unassigned")]
out[, functional_priority := fcase(
  gene == "CFDP1", "Vascular-cell allele-specific expression and regulatory assays",
  gene == "RP11-252K23.2", "chr16 locus dissection; do not presume lncRNA is effector",
  gene == "BCAR1", "Include in chr16 allele-specific regulatory assays",
  gene == "GCAT", "Independent genetic replication before functional prioritization",
  gene == "TRIOBP", "chr22 regulatory dissection with matched-LD multi-signal methods",
  gene == "H1F0", "Context only; no current functional priority",
  default = "unassigned")]
fwrite(out, file.path(ROOT, "results/99_JTM_manuscript/tables/candidate_locus_evidence_matrix.csv"))
stopifnot(nrow(out) == 6L, out[gene == "GCAT"]$mr_n_iv == 4L,
          out[gene == "GCAT"]$mr_q_p > 0.85,
          all(out[gene %in% diag$gene]$susie_gwas_validated_cs == FALSE),
          all(out[gene %in% diag$gene]$susie_eqtl_validated_cs == FALSE))
print(out)
