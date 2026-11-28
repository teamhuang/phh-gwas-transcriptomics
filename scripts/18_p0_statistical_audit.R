#!/usr/bin/env Rscript
# P0 statistical audit: GCAT IV handling and cross-disease coloc diagnostics.
# Read-only for original MR/coloc results; writes separate audit products.
suppressPackageStartupMessages({ library(data.table); library(coloc); library(TwoSampleMR) })
set.seed(42)
ROOT <- "H:/脑积水11-13"
qc_dir <- file.path(ROOT, "results/10_genetic_QC")
cd_dir <- file.path(ROOT, "results/16_cross_disease")

# --- GCAT per-SNP QC and IVW sensitivity ------------------------------------
iv <- fread(file.path(ROOT, "results/05_mr/iv_GCAT_hydrocephalus.csv"))
iv[, is_palindrome := paste0(effect_allele.exposure, other_allele.exposure) %in%
     c("AT", "TA", "CG", "GC")]
iv[, included_in_qc_main_analysis := !is_palindrome]
iv[, effect_allele_frequency := NA_real_]
iv[, exposure_effect_scale := "eQTLGen Zscore/sqrt(NrSamples); not verified as expression SD"]
fwrite(iv, file.path(qc_dir, "GCAT_IV_QC.csv"))

mr_from_iv <- function(d) {
  # For binary outcomes TwoSampleMR's IVW is a fixed-effect IVW meta-analysis
  # of SNP Wald ratios (same as mr_ivw with default model).
  wald <- d$beta.outcome / d$beta.exposure
  wald_se <- d$se.outcome / abs(d$beta.exposure)
  w <- 1 / wald_se^2
  b <- sum(w * wald) / sum(w)
  se <- sqrt(1 / sum(w))
  q <- sum(w * (wald - b)^2)
  data.table(n_iv = nrow(d), b = b, se = se,
             OR = exp(b), OR_lo = exp(b - 1.96 * se), OR_hi = exp(b + 1.96 * se),
             p = 2 * pnorm(-abs(b / se)), Q = q,
             Q_df = nrow(d) - 1L, Q_p = pchisq(q, df = nrow(d) - 1L, lower.tail = FALSE))
}
sens <- rbind(
  cbind(analysis = "all_five_instruments_including_palindrome", mr_from_iv(iv)),
  cbind(analysis = "four_nonpalindromic_instruments_main_qc", mr_from_iv(iv[is_palindrome == FALSE]))
)
main <- fread(file.path(ROOT, "results/05_mr/mr_results_main_fdr.csv"))[
  gene == "GCAT" & outcome_set == "hydrocephalus"]
sens[, matches_original_main_or := abs(OR - main$OR[1]) < 1e-10]
sens[, Q_note := fcase(n_iv >= 3, "Cochran Q recomputed from the instruments in this analysis",
                       default = "not applicable")]
stopifnot(sens$n_iv[1] == 5L, sens$n_iv[2] == 4L,
          abs(sens$OR[1] - 1.433898848) < 1e-6,
          abs(sens$OR[2] - main$OR[1]) < 1e-6,
          abs(sens$p[2] - main$pval[1]) < 1e-10)
fwrite(sens, file.path(qc_dir, "GCAT_palindrome_sensitivity_recalculated.csv"))

# --- Cross-disease association evidence and prior sensitivity ---------------
outcomes <- data.table(
  code = c("I9_SAH", "I9_ICH", "G6_HYDROCEPH", "G6_HCCOMM", "G6_HCOBSTR"),
  label = c("SAH", "ICH", "Hydrocephalus", "Communicating HC", "Obstructive HC"),
  N = c(4180 + 450276, 5112 + 450016, 2897 + 463029, 753 + 497451, 544 + 497451))
loci <- list(
  chr16 = list(chr = "16", lead38 = 75482384L),
  chr22 = list(chr = "22", lead38 = 37780209L))
base <- fread(file.path(cd_dir, "cross_disease_coloc.csv"))

region <- function(code, locus) {
  L <- loci[[locus]]
  f <- file.path(ROOT, "results/01_data", paste0("crossdz_", code, "_", locus, ".tsv"))
  d <- fread(f, sep = "\t", showProgress = FALSE)
  d <- d[abs(d$pos - L$lead38) <= 5e5]
  d <- d[!duplicated(d$snp)]
}
pair_data <- function(locus, code1, code2) {
  d1 <- region(code1, locus); d2 <- region(code2, locus)
  common <- intersect(d1$snp, d2$snp)
  d1 <- d1[match(common, d1$snp)]; d2 <- d2[match(common, d2$snp)]
  flip <- toupper(d2$alt) != toupper(d1$alt)
  b2 <- ifelse(flip, -d2$beta, d2$beta)
  ok <- !is.na(d1$pval) & d1$sebeta > 0 & !is.na(d2$pval) & d2$sebeta > 0 &
        !is.na(d1$af_alt) & d1$af_alt > 0 & d1$af_alt < 1 &
        !is.na(d2$af_alt) & d2$af_alt > 0 & d2$af_alt < 1
  d1 <- d1[ok]; d2 <- d2[ok]; b2 <- b2[ok]
  list(snp = d1$snp, d1 = d1, d2 = d2, b2 = b2)
}
prior <- CJ(p1 = c(1e-4, 1e-3), p12 = c(1e-6, 1e-5, 1e-4))
prior <- prior[!(p1 == 1e-4 & p12 == 1e-5)]
prior[, p2 := p1]
rows <- list(); k <- 0L
for (i in seq_len(nrow(base))) {
  x <- base[i]
  pdat <- pair_data(x$locus, x$outcome1, x$outcome2)
  d1 <- pdat$d1; d2 <- pdat$d2
  n1 <- outcomes[code == x$outcome1]$N
  n2 <- outcomes[code == x$outcome2]$N
  dd1 <- list(snp = d1$snp, beta = d1$beta, varbeta = d1$sebeta^2,
              MAF = pmin(d1$af_alt, 1 - d1$af_alt), N = n1, type = "quant")
  dd2 <- list(snp = d2$snp, beta = pdat$b2, varbeta = d2$sebeta^2,
              MAF = pmin(d2$af_alt, 1 - d2$af_alt), N = n2, type = "quant")
  stopifnot(max(abs(d1$pval - 2 * pnorm(-abs(d1$beta / d1$sebeta))), na.rm = TRUE) < 1e-5)
  stopifnot(max(abs(d2$pval - 2 * pnorm(-abs(pdat$b2 / d2$sebeta))), na.rm = TRUE) < 1e-5)
  for (j in seq_len(nrow(prior))) {
  r <- suppressMessages(suppressWarnings(coloc.abf(dd1, dd2, p1 = prior$p1[j],
    p2 = prior$p2[j], p12 = prior$p12[j])))
    k <- k + 1L
    rows[[k]] <- data.table(locus = x$locus, outcome1 = x$outcome1,
      outcome2 = x$outcome2, p1 = prior$p1[j], p2 = prior$p2[j], p12 = prior$p12[j],
      PP0 = r$summary[["PP.H0.abf"]], PP1 = r$summary[["PP.H1.abf"]],
      PP2 = r$summary[["PP.H2.abf"]], PP3 = r$summary[["PP.H3.abf"]],
      PP4 = r$summary[["PP.H4.abf"]])
  }
}
fwrite(rbindlist(rows), file.path(cd_dir, "cross_disease_prior_sensitivity.csv"))

# These are association-strength diagnostics, not a numerical power calculation.
evidence <- rbindlist(lapply(seq_len(nrow(base)), function(i) {
  x <- base[i]
  pdat <- pair_data(x$locus, x$outcome1, x$outcome2)
  d1 <- pdat$d1; d2 <- pdat$d2
  i1 <- which.min(d1$pval); i2 <- which.min(d2$pval)
  n1 <- outcomes[code == x$outcome1]; n2 <- outcomes[code == x$outcome2]
  data.table(locus = x$locus, outcome1 = x$outcome1, outcome2 = x$outcome2,
    cases_outcome1 = n1$N - c(450276, 450016, 463029, 497451, 497451)[match(x$outcome1, outcomes$code)],
    controls_outcome1 = c(450276, 450016, 463029, 497451, 497451)[match(x$outcome1, outcomes$code)],
    cases_outcome2 = n2$N - c(450276, 450016, 463029, 497451, 497451)[match(x$outcome2, outcomes$code)],
    controls_outcome2 = c(450276, 450016, 463029, 497451, 497451)[match(x$outcome2, outcomes$code)],
    matched_snps = nrow(d1), min_p_outcome1 = d1$pval[i1], lead_snp_outcome1 = d1$snp[i1],
    lead_z_outcome1 = abs(d1$beta[i1] / d1$sebeta[i1]),
    min_p_outcome2 = d2$pval[i2], lead_snp_outcome2 = d2$snp[i2],
    lead_z_outcome2 = abs(pdat$b2[i2] / d2$sebeta[i2]),
    n_bonferroni_significant_outcome1 = sum(d1$pval < 0.05 / nrow(d1)),
    n_bonferroni_significant_outcome2 = sum(d2$pval < 0.05 / nrow(d2)),
    outcome2_regional_association = fifelse(min(d2$pval) < 0.05 / nrow(d2),
      "regional association detected", "no Bonferroni-significant regional association"),
    interpretation = "Low PP4 is no evidence of sharing; it is not proof of absence. Regional association diagnostics do not constitute a formal power calculation.")
}))
setnames(evidence, "matched_snps", "n_snps")
final <- merge(base, evidence, by = c("locus", "outcome1", "outcome2", "n_snps"),
               suffixes = c("_original", "_recalculated"))
fwrite(final, file.path(cd_dir, "cross_disease_power_table.csv"))
cat("GCAT sensitivity:\n"); print(sens)
cat("Cross-disease evidence table:\n"); print(final[, .(locus, outcome1, outcome2,
  min_p_outcome1_recalculated, min_p_outcome2_recalculated, PP1, PP3, PP4,
  outcome2_regional_association)])
