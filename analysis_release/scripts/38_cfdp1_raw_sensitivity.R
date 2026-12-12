# 38_cfdp1_raw_sensitivity.R -------------------------------------------------
# CFDP1->SAH sensitivity suite recomputed on the PRIMARY reporting scale
# (raw eQTLGen beta/SE as distributed), so that Figure 7 and Table S4d can be
# quoted on the scale the manuscript reports.
#
# Why this exists
# ---------------
# The locked sensitivity suite (Table S4d, Figure 7) was produced by
# TwoSampleMR on the pipeline exposure scale (a Z-statistic-derived beta that
# equals |Z|/sqrt(N) only for the two lead instruments of the mainline pairs;
# see Methods S.M.15/S.M.17). After the exposure-scale audit (scripts 28, 36)
# designated the raw eQTLGen beta/SE as the primary reporting scale, the
# mainline 4-IV IVW and the leave-one-out estimates were recomputed on that
# scale, but the robust and pleiotropy estimators (weighted median, weighted
# mode, MR-Egger, MR-PRESSO) were still audit-scale only. This script closes
# that gap for the CFDP1 mainline pair, using the SAME R version and the SAME
# estimator code path (TwoSampleMR::mr_ivw = multiplicative random-effects IVW)
# as the locked screen, so the primary-scale column is estimator-identical to
# the locked table except for the exposure scale.
#
# Inputs
# ------
#   results/05_mr/iv_CFDP1_sah.csv            locked per-IV table
#                                             (pipeline exposure beta/SE +
#                                             FinnGen outcome beta/SE)
#   results/21_scale_audit/eqtlgen_raw815_cache.csv
#                                             raw eQTLGen (Probe, SNP) ->
#                                             b/SE/A1/A2/Freq, streamed from the
#                                             14 GB file by script 36
# Outputs
# -------
#   results/22_cfdp1_raw_sensitivity/
#     cfdp1_sensitivity_raw_scale.csv   per-estimator table, raw scale
#     cfdp1_per_iv_raw_scale.csv        per-IV Wald ratios, raw scale
#     cfdp1_sensitivity_r_session.txt   session/session provenance
# ---------------------------------------------------------------------------


suppressPackageStartupMessages({
  library(TwoSampleMR)
})

ROOT <- Sys.getenv("PHH_PROJECT_ROOT", unset = ".")
RES  <- file.path(ROOT, "results")
OUT  <- file.path(RES, "22_cfdp1_raw_sensitivity")
dir.create(OUT, showWarnings = FALSE)

IVF    <- file.path(RES, "05_mr", "iv_CFDP1_sah.csv")
CACHE  <- file.path(RES, "23_scale_audit_815", "eqtlgen_raw_815_cache.csv")
PROBE  <- "ENSG00000153774"          # CFDP1, eQTLGen Phase I
LEAD   <- "rs1017239"

cat("[38] TwoSampleMR", as.character(packageVersion("TwoSampleMR")), "\n")

iv <- read.csv(IVF, stringsAsFactors = FALSE)
stopifnot(all(iv$gene == "CFDP1"))
cat("[38] locked CFDP1 instruments:", paste(iv$SNP, collapse = ", "), "\n")

raw <- read.csv(CACHE, stringsAsFactors = FALSE)
raw <- raw[raw$Probe == PROBE, c("SNP", "A1", "A2", "Freq", "Orientation", "b", "SE")]
# drop_duplicates() was applied when the cache was written; guard anyway
raw <- raw[!duplicated(raw$SNP), ]
cat("[38] raw eQTLGen rows for probe:", nrow(raw), "\n")

m <- merge(iv, raw, by = "SNP", all.x = TRUE)
stopifnot(!any(is.na(m$b)))          # every instrument must be on the raw scale
m <- m[order(m$SNP), ]

# ---- allele-orientation check: eQTLGen b is per A1, so if the harmonised
#      effect allele of the locked IV file is not A1 the raw beta must be
#      sign-flipped. In this locked set all four are already aligned.
cat("[38] allele check (eQTLGen b is per A1; effect allele must equal A1):\n")
print(m[, c("SNP", "effect_allele.exposure", "other_allele.exposure", "A1", "A2",
            "Freq", "b", "SE")])
aligned <- m$A1 == m$effect_allele.exposure
cat("[38] all aligned:", all(aligned), "\n")
m$b  <- ifelse(aligned, m$b, -m$b)

# Build a TwoSampleMR exposure data object on the raw scale.
exposure_dat <- data.frame(
  SNP            = m$SNP,
  id.exposure    = "CFDP1_raw",
  beta.exposure  = m$b,
  se.exposure    = m$SE,
  effect_allele.exposure = m$effect_allele.exposure,
  other_allele.exposure  = m$other_allele.exposure,
  # eQTLGen EAF (Freq) is supplied for the three non-palindromic-ambiguity-free
  # instruments so that TwoSampleMR's harmonise_cleanup_variables finds the
  # column; all four CFDP1 instruments are non-palindromic and the screen
  # excludes palindromic instruments, so no EAF is imputed anywhere.
  eaf.exposure   = m$Freq,
  exposure       = "CFDP1_raw",
  stringsAsFactors = FALSE
)
outcome_dat <- data.frame(
  SNP           = m$SNP,
  id.outcome    = "sah_raw",
  beta.outcome  = m$beta.outcome,
  se.outcome    = m$se.outcome,
  effect_allele.outcome = m$effect_allele.outcome,
  other_allele.outcome  = m$other_allele.outcome,
  eaf.outcome   = m$Freq,
  outcome       = "sah_raw",
  stringsAsFactors = FALSE
)

dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
cat("[38] harmonised rows:", nrow(dat), "\n")

mr_res <- mr(dat, method_list = c("mr_ivw", "mr_weighted_median",
                                  "mr_weighted_mode", "mr_egger_regression"))
res <- mr_res[, c("exposure", "outcome", "method", "nsnp", "b", "se", "pval")]
res$OR      <- exp(res$b)
res$OR_lo   <- exp(res$b - 1.96 * res$se)
res$OR_hi   <- exp(res$b + 1.96 * res$se)
res$estimator <- ifelse(res$method == "Inverse variance weighted",
                        "mr_ivw (multiplicative random effects)", res$method)

# ---- Cochran Q and the MRE variance component, for the record
wald <- dat$beta.outcome / dat$beta.exposure
wse  <- abs(dat$se.outcome / dat$beta.exposure)
ww   <- 1 / wse^2
bw   <- sum(ww * wald) / sum(ww)
Q    <- sum(ww * (wald - bw)^2)
df   <- length(wald) - 1
qtab <- data.frame(
  exposure = "CFDP1_raw", outcome = "sah_raw", nsnp = length(wald),
  b_ivw_from_wald = bw, Q = Q, df = df, Q_p = pchisq(Q, df, lower.tail = FALSE),
  sigma2_mre = max(1, Q / df), se_fixed = sqrt(1 / sum(ww)),
  se_mre = sqrt(1 / sum(ww)) * sqrt(max(1, Q / df)))
cat("[38] 4-IV Wald/IVW diagnostics on the raw scale:\n")
print(qtab)

# ---- MR-PRESSO on the raw scale (same seed/simulations as the locked run)
presso <- tryCatch({
  if (requireNamespace("MRPRESSO", quietly = TRUE)) {
    suppressMessages(MRPRESSO::mr_presso(BetaOutcome = "beta.outcome",
                                        BetaExposure = "beta.exposure",
                                        SdOutcome = "se.outcome",
                                        SdExposure = "se.exposure",
                                        OUTLIERtest = TRUE,
                                        DISTORTIONtest = TRUE,
                                        data = dat,
                                        NbDistribution = 1000,
                                        SignifThreshold = 0.05,
                                        seed = 42))
  } else NULL
}, error = function(e) { message("[38] MR-PRESSO failed: ", conditionMessage(e)); NULL })

# ---- heterogeneity / directionality
het <- mr_heterogeneity(dat)

# ---- leave-one-IV-out on the raw scale
loo_rows <- list()
for (s in dat$SNP) {
  sub <- dat[dat$SNP != s, ]
  r <- mr(sub, method_list = "mr_ivw")
  loo_rows[[length(loo_rows) + 1L]] <- data.frame(
    dropped = s, nsnp = r$nsnp, b = r$b, se = r$se, pval = r$pval,
    OR = exp(r$b), OR_lo = exp(r$b - 1.96 * r$se),
    OR_hi = exp(r$b + 1.96 * r$se), stringsAsFactors = FALSE)
}
loo <- do.call(rbind, loo_rows)

# ---- Steiger directionality (same approximate method as the locked screen)
steg <- tryCatch(mr_steiger(dat), error = function(e) NULL)

write.csv(res, file.path(OUT, "cfdp1_sensitivity_raw_scale.csv"), row.names = FALSE)
write.csv(dat, file.path(OUT, "cfdp1_harmonised_raw_scale.csv"), row.names = FALSE)
write.csv(loo, file.path(OUT, "cfdp1_loo_raw_scale.csv"), row.names = FALSE)
write.csv(qtab, file.path(OUT, "cfdp1_ivw_diagnostics_raw_scale.csv"),
          row.names = FALSE)
write.csv(het, file.path(OUT, "cfdp1_heterogeneity_raw_scale.csv"), row.names = FALSE)
if (!is.null(steg)) write.csv(steg, file.path(OUT, "cfdp1_steiger_raw_scale.csv"),
                              row.names = FALSE)
if (!is.null(presso)) {
  capture.output(print(presso), file = file.path(OUT, "cfdp1_presso_raw_scale.txt"))
}

# ---- per-IV Wald table (for Figure 7 and A13)
pv <- data.frame(
  SNP = dat$SNP, exposure = "CFDP1", outcome = "sah",
  scale = "raw eQTLGen beta/SE",
  beta.exposure = dat$beta.exposure, se.exposure = dat$se.exposure,
  beta.outcome = dat$beta.outcome, se.outcome = dat$se.outcome,
  wald = wald, wald_se = wse, OR = exp(wald),
  OR_lo = exp(wald - 1.96 * wse), OR_hi = exp(wald + 1.96 * wse),
  stringsAsFactors = FALSE)
write.csv(pv, file.path(OUT, "cfdp1_per_iv_raw_scale.csv"), row.names = FALSE)

sink(file.path(OUT, "cfdp1_sensitivity_r_session.txt"))
cat("CFDP1->SAH sensitivity suite on the primary (raw eQTLGen) scale\n")
cat("=============================================================\n\n")
cat("R version:", R.version.string, "\n")
cat("TwoSampleMR:", as.character(packageVersion("TwoSampleMR")), "\n\n")
cat("Per-IV raw eQTLGen exposure (b is per eQTLGen A1):\n")
print(m[, c("SNP", "effect_allele.exposure", "A1", "Freq", "b", "SE")])
cat("\nEstimator table (raw scale):\n")
print(res)
cat("\nLeave-one-out (raw scale):\n")
print(loo)
cat("\nCochran Q / MRE diagnostics:\n")
print(qtab)
cat("\nHeterogeneity:\n")
print(het)
sink()

cat("[38] written to", OUT, "\n")