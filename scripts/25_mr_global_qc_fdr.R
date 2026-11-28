#!/usr/bin/env Rscript
# Uniform post hoc palindromic-IV QC for all primary forward MR tests and BH-FDR.
# Original outputs are preserved. Strict-QC results are written separately.
# Instrument CSVs omit mr_keep and therefore also contain records filtered during
# harmonisation; main_old$n_iv is the pre-filter count, not necessarily nsnp.
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR); library(MRPRESSO) })
set.seed(42)
ROOT <- "H:/脑积水11-13"
mr_dir <- file.path(ROOT, "results/05_mr")
out_dir <- file.path(ROOT, "results/10_genetic_QC/global_mr_qc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
main_old <- fread(file.path(mr_dir, "mr_results_main_fdr.csv"))
all_old <- fread(file.path(mr_dir, "mr_all_with_sensitivity.csv"))
qc <- fread(file.path(ROOT, "results/10_genetic_QC/WP1_IV_QC.csv"))
qc[, exposure_eaf_available := FALSE]  # eQTLGen Phase I significant-eQTL input has no EAF column.
qc[, strict_qc_include := is_palindrome == FALSE]
qc[, exclusion_reason := fifelse(is_palindrome,
  "Palindromic A/T or C/G instrument without exposure EAF; exclude from strict-QC MR", "")]
stopifnot(nrow(main_old) == 815L, nrow(qc) == 1875L,
          sum(qc$is_palindrome) == 145L,
          all(main_old$n_iv >= 1L), !anyNA(main_old$pval),
          !any(qc$F_stat <= 10),
          !anyDuplicated(qc[, .(gene, outcome_set, SNP)]))
fwrite(qc, file.path(out_dir, "all_instruments_strict_qc.csv"))

endpoint_n <- c(hydrocephalus = 465926, communicating_hc = 498204,
                obstructive_hc = 497995, sah = 454456, ich = 455128)
method_list <- c("mr_ivw", "mr_wald_ratio", "mr_egger_regression",
                 "mr_weighted_median", "mr_weighted_mode")

prepare_input <- function(d, gene, outcome) {
  # Use brackets for TwoSampleMR's id.* names; this also works with data.table attached.
  d <- as.data.frame(d)
  d[["id.exposure"]] <- gene
  d[["id.outcome"]] <- outcome
  d[["exposure"]] <- gene
  d[["outcome"]] <- outcome
  d[["mr_keep"]] <- TRUE
  d[["eaf.exposure"]] <- NA_real_  # Never substitute an imputed exposure frequency.
  d[["samplesize.exposure"]] <- 31684L
  d[["samplesize.outcome"]] <- endpoint_n[[outcome]]
  stopifnot(!anyDuplicated(d[["SNP"]]), all(d[["se.exposure"]] > 0),
            all(d[["se.outcome"]] > 0), all(is.finite(d[["beta.exposure"]])),
            all(is.finite(d[["beta.outcome"]])))
  d
}

fit_primary <- function(d) {
  if (!nrow(d)) return(data.table(n_iv = 0L, b = NA_real_, se = NA_real_, pval = NA_real_,
    Q = NA_real_, Q_df = NA_real_, Q_p = NA_real_))
  if (nrow(d) == 1L) {
    b <- d[["beta.outcome"]] / d[["beta.exposure"]]
    se <- abs(d[["se.outcome"]] / d[["beta.exposure"]])
    return(data.table(n_iv = 1L, b = b, se = se,
      pval = 2 * pnorm(-abs(b / se)), Q = NA_real_, Q_df = NA_real_, Q_p = NA_real_))
  }
  # Match TwoSampleMR 0.7.14's archived primary estimator, including underdispersion handling.
  r <- TwoSampleMR::mr_ivw(d[["beta.exposure"]], d[["beta.outcome"]],
                           d[["se.exposure"]], d[["se.outcome"]])
  data.table(n_iv = r$nsnp, b = r$b, se = r$se, pval = r$pval,
             Q = r$Q, Q_df = r$Q_df, Q_p = r$Q_pval)
}

fit_sensitivity <- function(d, gene, outcome) {
  ans <- list()
  ans$methods <- if (nrow(d)) as.data.table(mr(d, method_list = method_list)) else data.table()
  if (nrow(ans$methods)) {
    ans$methods[, `:=`(gene = gene, outcome_set = outcome, n_iv = nrow(d),
      OR = exp(b), OR_lo = exp(b - 1.96 * se), OR_hi = exp(b + 1.96 * se))]
  }
  ans$heterogeneity <- if (nrow(d) >= 2L) {
    h <- as.data.table(mr_heterogeneity(d))
    h[method == "Inverse variance weighted"]
  } else data.table()
  ans$egger <- if (nrow(d) >= 3L) as.data.table(mr_pleiotropy_test(d)) else data.table()
  ans$loo <- if (nrow(d) >= 3L) as.data.table(mr_leaveoneout(d)) else data.table()
  ans$steiger <- tryCatch(as.data.table(directionality_test(d)), error = function(e) data.table())
  set.seed(42)  # Identical Monte Carlo stream for every PRESSO test; no adaptive precision claims.
  ans$presso <- if (nrow(d) >= 4L) tryCatch(
    run_mr_presso(d, NbDistribution = 1000, SignifThreshold = 0.05),
    error = function(e) NULL) else NULL
  ans
}

presso_info <- function(p) {
  if (is.null(p)) return(list(global_p = NA_real_, n_outlier = NA_integer_,
                              corrected_available = NA))
  tab <- p[[1]][["MR-PRESSO results"]][["MR-PRESSO results"]]
  outlier <- tab[["Outlier Index"]]
  corrected <- tab[["Outlier-corrected Causal Estimate"]]
  list(global_p = p[[1]][["MR-PRESSO results"]][["Global Test"]]$Pvalue[1],
       n_outlier = if (length(outlier)) sum(!is.na(outlier) & outlier != "") else 0L,
       corrected_available = length(corrected) > 0L && any(!is.na(corrected)))
}

new_main <- copy(main_old)
all_fits <- list(); loo_all <- list(); steiger_all <- list(); count_changes <- list()
presso_warnings <- character(); gcat_panel <- NULL
for (i in seq_len(nrow(main_old))) {
  g <- main_old$gene[i]; oc <- main_old$outcome_set[i]
  f <- file.path(mr_dir, paste0("iv_", g, "_", oc, ".csv"))
  stopifnot(file.exists(f))
  d <- fread(f)
  d[, is_palindrome := paste0(effect_allele.exposure, other_allele.exposure) %in%
      c("AT", "TA", "CG", "GC")]
  stopifnot(nrow(d) == main_old$n_iv[i], nrow(d) == qc[gene == g & outcome_set == oc, .N])
  r <- fit_primary(d[is_palindrome == FALSE])
  if (!identical(r$n_iv, main_old$n_iv[i])) {
    count_changes[[length(count_changes) + 1L]] <- data.table(gene = g, outcome_set = oc,
      archived_preQC_n_iv = main_old$n_iv[i], qc_n_iv = r$n_iv,
      archived_nsnp = main_old$nsnp[i],
      n_palindromic_without_EAF = sum(d$is_palindrome))
  }
  set(new_main, i, c("nsnp", "n_iv", "b", "se", "pval", "OR", "OR_lo", "OR_hi"),
      list(r$n_iv, r$n_iv, r$b, r$se, r$pval, exp(r$b),
           exp(r$b - 1.96 * r$se), exp(r$b + 1.96 * r$se)))
  di <- prepare_input(d[is_palindrome == FALSE], g, oc)
  sens <- fit_sensitivity(di, g, oc)
  if (nrow(sens$methods)) {
    sens$methods[, qc_rule := "A/T and C/G excluded without exposure EAF; no EAF imputation"]
    all_fits[[length(all_fits) + 1L]] <- sens$methods
  }
  if (nrow(sens$loo)) {
    sens$loo[, `:=`(gene = g, outcome_set = oc)]
    loo_all[[length(loo_all) + 1L]] <- sens$loo
  }
  if (nrow(sens$steiger)) {
    sens$steiger[, `:=`(gene = g, outcome_set = oc)]
    steiger_all[[length(steiger_all) + 1L]] <- sens$steiger
  }
  p_info <- presso_info(sens$presso)
  set(new_main, i, "Q_p", if (nrow(sens$heterogeneity)) sens$heterogeneity$Q_pval[1] else NA_real_)
  set(new_main, i, "egger_intercept_p", if (nrow(sens$egger)) sens$egger$pval[1] else NA_real_)
  set(new_main, i, "presso_global_p", p_info$global_p)
  set(new_main, i, "presso_n_outlier", p_info$n_outlier)
  set(new_main, i, "presso_outlier_corrected_estimate_available", p_info$corrected_available)
  if (nrow(sens$steiger)) {
    set(new_main, i, "steiger_correct", all(sens$steiger$correct_causal_direction, na.rm = TRUE))
    set(new_main, i, "steiger_pval", as.numeric(sens$steiger$steiger_pval[1]))
  } else {
    set(new_main, i, c("steiger_correct", "steiger_pval"), list(NA, NA_real_))
  }
  set(new_main, i, "loo_min_p", if (nrow(sens$loo)) min(sens$loo$p, na.rm = TRUE) else NA_real_)
  if (g == "GCAT" && oc == "hydrocephalus") {
    gcat_panel <- sens
    fwrite(as.data.table(di), file.path(out_dir, "GCAT_four_iv_harmonised.csv"))
  }
}

new_main[, method := fifelse(n_iv == 1L, "Wald ratio",
                      fifelse(n_iv >= 2L, "Inverse variance weighted", "Not estimable after palindrome QC"))]
new_main[, archived_preQC_n_iv := main_old$n_iv]
new_main[, archived_nsnp := main_old$nsnp]
new_main[, fdr_original := main_old$fdr]
new_main[, mr_sig_original := main_old$mr_sig]
new_main[, fdr := p.adjust(pval, method = "BH")]
new_main[, mr_sig := !is.na(fdr) & fdr < 0.05]
new_main[, iv_tier := fcase(n_iv >= 4L, "tier1_multiIV_full_sensitivity",
                            n_iv >= 2L, "tier2_multiIV_limited",
                            n_iv == 1L, "tier3_singleIV_exploratory",
                            default = "no_estimable_IV_after_QC")]
new_main[, exposure_effect_scale := "eQTLGen Zscore/sqrt(NrSamples); not verified per-SD expression"]
new_main[, qc_rule := "Exclude all A/T and C/G palindromic instruments because exposure EAF is unavailable"]
new_main[, qc_source := "25_mr_global_qc_fdr.R; uniform post hoc audit of original instrument tables"]
new_main[, sensitivity_recomputed_from_same_QC_input := TRUE]
new_main[, steiger_note := "Approximate directionality test using reported exposure/outcome sample sizes; binary outcomes treated quantitatively by TwoSampleMR; not biological causality proof"]

effect_diff <- new_main[, .(gene, outcome_set, archived_b = main_old$b, qc_b = b,
  archived_se = main_old$se, qc_se = se, archived_p = main_old$pval, qc_p = pval)]
effect_diff <- effect_diff[abs(archived_b - qc_b) > 1e-10 | abs(archived_se - qc_se) > 1e-10 |
                           abs(archived_p - qc_p) > 1e-8]
count_changes <- rbindlist(count_changes)
stopifnot(nrow(new_main) == 815L, nrow(count_changes) == 140L,
          nrow(effect_diff) == 0L,
          abs(new_main[gene == "GCAT" & outcome_set == "hydrocephalus"]$OR - 1.942424112) < 1e-8,
          new_main[gene == "GCAT" & outcome_set == "hydrocephalus"]$n_iv == 4L,
          new_main[gene == "GCAT" & outcome_set == "hydrocephalus"]$fdr < 0.05,
          sum(new_main$mr_sig) == 5L, !anyNA(new_main$pval),
          all(new_main$n_iv >= 1L), !is.null(gcat_panel))
fwrite(new_main, file.path(out_dir, "mr_results_main_fdr_strict_qc.csv"))
fwrite(effect_diff, file.path(out_dir, "mr_effect_changes_after_strict_qc.csv"))
fwrite(count_changes, file.path(out_dir, "mr_instrument_count_corrections_after_strict_qc.csv"))
fwrite(new_main[mr_sig == TRUE], file.path(out_dir, "mr_significant_pairs_strict_qc.csv"))
fwrite(rbindlist(all_fits, fill = TRUE), file.path(out_dir, "mr_all_sensitivity_strict_qc.csv"))
fwrite(rbindlist(loo_all, fill = TRUE), file.path(out_dir, "mr_leave_one_out_strict_qc.csv"))
fwrite(rbindlist(steiger_all, fill = TRUE), file.path(out_dir, "mr_steiger_strict_qc.csv"))
fwrite(gcat_panel$methods, file.path(out_dir, "GCAT_four_iv_sensitivity_methods.csv"))
fwrite(gcat_panel$heterogeneity, file.path(out_dir, "GCAT_four_iv_heterogeneity.csv"))
fwrite(gcat_panel$egger, file.path(out_dir, "GCAT_four_iv_egger_intercept.csv"))
fwrite(gcat_panel$loo, file.path(out_dir, "GCAT_four_iv_leave_one_out.csv"))

# Five-IV result is an explicitly deficient-instrument sensitivity, not an alternative primary model.
gcat_all <- fread(file.path(mr_dir, "iv_GCAT_hydrocephalus.csv"))
five <- fit_primary(gcat_all)
five[, `:=`(analysis = "Deficient-instrument sensitivity: includes palindromic rs112558299 with missing exposure EAF",
  OR = exp(b), OR_lo = exp(b - 1.96 * se), OR_hi = exp(b + 1.96 * se),
  interpretation = "Not a valid main analysis; allele orientation of the palindromic instrument cannot be established from the supplied exposure file")]
fwrite(five, file.path(out_dir, "GCAT_five_iv_including_palindrome_sensitivity.csv"))
summary <- data.table(item = c("original_estimable_tests", "strict_qc_estimable_tests", "original_IV_records",
  "excluded_palindromic_records", "affected_genes", "affected_pairs_with_effect_change",
  "pairs_with_n_iv_count_correction", "no_estimable_IV_pairs", "FDR_significant_pairs",
  "GCAT_n_IV", "GCAT_FDR", "PRESSO_seed", "PRESSO_NbDistribution"),
  value = c(nrow(main_old), nrow(new_main), nrow(qc), sum(!qc$strict_qc_include),
    uniqueN(qc[is_palindrome == TRUE]$gene), nrow(effect_diff), nrow(count_changes),
    sum(new_main$n_iv == 0), sum(new_main$mr_sig),
    new_main[gene == "GCAT" & outcome_set == "hydrocephalus"]$n_iv,
    new_main[gene == "GCAT" & outcome_set == "hydrocephalus"]$fdr, 42, 1000))
fwrite(summary, file.path(out_dir, "strict_qc_summary.csv"))
print(summary)
print(new_main[mr_sig == TRUE, .(gene, outcome_set, n_iv, OR, OR_lo, OR_hi, pval, fdr)])
print(gcat_panel$methods)
print(gcat_panel$heterogeneity)
print(gcat_panel$egger)
print(presso_info(gcat_panel$presso))
