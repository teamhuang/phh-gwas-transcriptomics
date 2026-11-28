#!/usr/bin/env Rscript
# Independent SuSiE validation with signed effects, explicit allele/LD orientation,
# fixed LD regularisation, convergence/LD diagnostics and credible-set QC.
# Original fine-mapping outputs are preserved; no maximum-CS model selection.
suppressPackageStartupMessages({ library(data.table); library(susieR); library(BEDMatrix) })
set.seed(42)
ROOT <- "H:/脑积水11-13"
out_dir <- file.path(ROOT, "results/11_finemapping/validated_rerun")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ld <- BEDMatrix(file.path(ROOT, "results/01_data/g1000_eur/g1000_eur"), simple_names = TRUE)
bim <- fread(file.path(ROOT, "results/01_data/g1000_eur/g1000_eur.bim"),
             col.names = c("chr", "snp", "cm", "pos", "a1", "a2"))
eq <- fread(file.path(ROOT, "results/01_data/eqtlcat_brain/eqtlgen_full_targets.tsv"))
settings <- list(
  chr16 = list(chr = 16L, lead = "rs2738814", pos37 = 75516282L,
               code = "I9_SAH", N = 454456L, genes = c("RP11-252K23.2", "BCAR1")),
  chr22 = list(chr = 22L, lead = "rs4820308", pos37 = 38176216L,
               code = "G6_HYDROCEPH", N = 465926L,
               genes = c("TRIOBP", "GCAT", "H1F0")))
complement <- function(a) c(A = "T", T = "A", C = "G", G = "C")[toupper(a)]

fit_susie <- function(z, R, n, L, max_iter, tol, seed) {
  set.seed(seed)
  tryCatch(susie_rss(z = z, R = R, n = n, L = L, max_iter = max_iter,
                     tol = tol, estimate_residual_variance = FALSE,
                     estimate_prior_method = "EM", coverage = 0.95,
                     min_abs_corr = 0.5, check_prior = TRUE),
           error = function(e) structure(list(message = conditionMessage(e)), class = "fit_error"))
}
cs_table <- function(s, snps, R, locus, gene, side, model, L) {
  if (inherits(s, "fit_error") || is.null(s$sets$cs)) return(data.table())
  rbindlist(lapply(seq_along(s$sets$cs), function(i) {
    idx <- s$sets$cs[[i]]
    pip <- s$pip[idx]
    data.table(locus = locus, gene = gene, side = side, model = model, L = L,
      cs_index = i, n_snp = length(idx), singleton_cs = length(idx) == 1L,
      nominal_coverage = unique(s$sets$coverage),
      min_abs_corr = s$sets$purity$min.abs.corr[i],
      mean_abs_corr = s$sets$purity$mean.abs.corr[i],
      median_abs_corr = s$sets$purity$median.abs.corr[i],
      lead = snps[idx[which.max(pip)]], max_pip = max(pip),
      cs_snps = paste(snps[idx], collapse = ";"),
      purity_pass = length(idx) == 1L || s$sets$purity$min.abs.corr[i] >= 0.5)
  }))
}
regional_plot_data <- function(locus, gene, snps, z_eqtl, z_gwas, eq_dt, gw_dt) {
  rbind(data.table(locus = locus, gene = gene, side = "eQTL", snp = snps,
    pos37 = eq_dt$BP, z = z_eqtl, log10p = log10(2 * pnorm(abs(z_eqtl), lower.tail = FALSE)) / log(10)),
    data.table(locus = locus, gene = gene, side = "GWAS", snp = snps,
      pos38 = gw_dt$pos, z = z_gwas,
      log10p = log10(2 * pnorm(abs(z_gwas), lower.tail = FALSE)) / log(10)))
}
main_rows <- list(); fit_rows <- list(); cs_rows <- list(); input_rows <- list()
condition_rows <- list(); region_rows <- list(); k <- 0L
for (ln in names(settings)) {
  Lc <- settings[[ln]]
  gw <- fread(file.path(ROOT, "results/01_data", paste0("finngen_R12_", Lc$code, ".tsv")),
    select = c("snp", "#chrom", "pos", "ref", "alt", "pval", "beta", "sebeta", "af_alt"))
  ctr <- gw[snp == Lc$lead]$pos[1]
  gw <- gw[`#chrom` == Lc$chr & abs(pos - ctr) <= 1e6]
  gw <- gw[!duplicated(gw$snp)]
  for (g in Lc$genes) {
    ee <- eq[sym == g & abs(BP - Lc$pos37) <= 1e6]
    common <- intersect(ee$SNP, gw$snp)
    ee <- ee[match(common, ee$SNP)]
    gw2 <- gw[match(common, gw$snp)]
    same <- toupper(ee$A1) == toupper(gw2$alt) & toupper(ee$A2) == toupper(gw2$ref)
    flip <- toupper(ee$A1) == toupper(gw2$ref) & toupper(ee$A2) == toupper(gw2$alt)
    ok <- (same | flip) & !is.na(ee$p) & is.finite(ee$b) & ee$SE > 0 &
      !is.na(ee$Freq) & ee$Freq > 0 & ee$Freq < 1 &
      !is.na(gw2$pval) & is.finite(gw2$beta) & gw2$sebeta > 0 &
      !is.na(gw2$af_alt) & gw2$af_alt > 0 & gw2$af_alt < 1
    common <- common[ok]; ee <- ee[ok]; gw2 <- gw2[ok]
    flip <- flip[ok]; same <- same[ok]
    beq <- ifelse(flip, -ee$b, ee$b)  # Align both datasets to FinnGen ALT.
    z_eqtl <- beq / ee$SE
    z_gwas <- gw2$beta / gw2$sebeta
    p_log_error <- function(p, z) {
      ok <- p > 0 & is.finite(log(p))
      if (!any(ok)) return(NA_real_)
      max(abs(log(p[ok]) - (pnorm(abs(z[ok]), lower.tail = FALSE, log.p = TRUE) + log(2))))
    }
    idx <- match(common, bim$snp)
    present <- !is.na(idx)
    common <- common[present]; beq <- beq[present]
    ee <- ee[present]; gw2 <- gw2[present]
    z_eqtl <- z_eqtl[present]; z_gwas <- z_gwas[present]; idx <- idx[present]
    # BEDMatrix dosage is bim a1. Its allele order is not necessarily FinnGen ALT.
    ld_same <- toupper(bim$a1[idx]) == toupper(gw2$alt) & toupper(bim$a2[idx]) == toupper(gw2$ref)
    ld_swap <- toupper(bim$a1[idx]) == toupper(gw2$ref) & toupper(bim$a2[idx]) == toupper(gw2$alt)
    ld_comp <- complement(bim$a1[idx]) == toupper(gw2$alt) & complement(bim$a2[idx]) == toupper(gw2$ref)
    ld_comp_swap <- complement(bim$a1[idx]) == toupper(gw2$ref) & complement(bim$a2[idx]) == toupper(gw2$alt)
    ld_ok <- ld_same | ld_swap | ld_comp | ld_comp_swap
    stopifnot(!anyDuplicated(common), all(ld_ok), identical(common, ee$SNP),
              identical(common, gw2$snp), identical(common, colnames(ld)[idx]))
    ld_sign <- ifelse(ld_same | ld_comp, 1, -1)  # Convert reference correlations to FinnGen ALT.
    G <- as.matrix(ld[, idx])
    if (anyNA(G)) stop("Missing genotypes in LD reference: ", ln, "/", g)
    stopifnot(all(apply(G, 2, sd) > 0))
    Rraw <- crossprod(scale(G)) / (nrow(G) - 1)
    Rraw <- Rraw * tcrossprod(ld_sign)  # Eigenvalues unchanged; orientation affects fitted Z/LD compatibility.
    Rraw <- (Rraw + t(Rraw)) / 2
    ev <- eigen(Rraw, symmetric = TRUE)
    ridge <- 1e-6  # Fixed a priori; no gene/CS-count-dependent LD tuning.
    R <- Rraw + diag(ridge, nrow(Rraw))
    dimnames(R) <- list(common, common)
    attr(R, "eigen") <- list(values = ev$values + ridge, vectors = ev$vectors)
    s_eqtl <- estimate_s_rss(z_eqtl, R, 31684L)
    s_gwas <- estimate_s_rss(z_gwas, R, Lc$N)
    message(ln, " ", g, ": estimate_s_rss eQTL=", signif(s_eqtl, 4),
            " GWAS=", signif(s_gwas, 4))
    for (side in c("GWAS", "eQTL")) {
      z <- if (side == "GWAS") z_gwas else z_eqtl
      n <- if (side == "GWAS") Lc$N else 31684L
      s_rss <- if (side == "GWAS") s_gwas else s_eqtl
      k <- k + 1L
      input_rows[[k]] <- data.table(locus = ln, gene = g, side = side,
        outcome = Lc$code, n_shared_before_QC = length(same), n_same_eqtl_to_alt = sum(same),
        n_flip_eqtl_to_alt = sum(flip), n_ld_present = length(common),
        n_ld_same_allele = sum(ld_same), n_ld_swap_allele = sum(ld_swap),
        n_ld_strand_complement = sum(ld_comp | ld_comp_swap),
        max_logP_error_beta_se = p_log_error(if (side == "GWAS") gw2$pval else ee$p, z),
        max_abs_z = max(abs(z)), min_abs_z = min(abs(z)),
        ld_reference_n = nrow(ld), ld_min_eigenvalue_raw = min(ev$values),
        ld_fixed_ridge = ridge, ld_min_eigenvalue_used = min(ev$values) + ridge,
        max_ld_asymmetry = max(abs(R - t(R))),
        median_abs_EAF_diff_eqtl_ref = median(abs(ee$Freq - colMeans(G) / 2)),
        q95_abs_EAF_diff_eqtl_ref = unname(quantile(abs(ee$Freq - colMeans(G) / 2), 0.95)),
        max_abs_EAF_diff_eqtl_ref = max(abs(ee$Freq - colMeans(G) / 2)),
        median_abs_EAF_diff_gwas_ref = median(abs(gw2$af_alt - colMeans(G) / 2)),
        q95_abs_EAF_diff_gwas_ref = unname(quantile(abs(gw2$af_alt - colMeans(G) / 2), 0.95)),
        max_abs_EAF_diff_gwas_ref = max(abs(gw2$af_alt - colMeans(G) / 2)),
        estimate_s_rss = s_rss, ld_s_pass = s_rss <= 0.05,
        ld_diagnostic_threshold = 0.05,
        ld_s_note = "Descriptive summary-statistic/reference-LD inconsistency threshold defined before inspecting fitted CS; not a formal test")
      # Gaussian conditional moments use the eigen decomposition directly, avoiding
      # a dense precision-matrix inversion in kriging_rss (memory/time prohibitive here).
      z_adj <- sqrt((n - 1) / (z^2 + n - 2)) * z
      precision_diag_factor <- (1 - s_rss) * (ev$values + ridge) + s_rss
      cov_diag <- rowSums(ev$vectors^2 * rep(precision_diag_factor, each = length(z)))
      cov_z <- drop(ev$vectors %*% (precision_diag_factor * crossprod(ev$vectors, z_adj)))
      condvar <- 1 - cov_diag
      stopifnot(all(condvar > 0))
      condmean <- cov_z / cov_diag - z_adj
      cd <- data.table(locus = ln, gene = g, side = side, snp = common,
        z = z_adj, condmean = condmean, condvar = condvar,
        z_std_diff = (z_adj - condmean) / sqrt(condvar),
        diagnostic = "Gaussian conditional moments under (1-s)R+sI; full kriging mixture not run")
      condition_rows[[length(condition_rows) + 1L]] <- cd
      input_rows[[k]][, kriging_max_abs_z_std_diff := max(abs(cd$z_std_diff))]
      input_rows[[k]][, kriging_mixture_status := "Not run: dense precision inversion memory/time prohibitive; Gaussian conditional moments computed instead"]
      fits <- list()
      for (ll in 1:5) {
        # Primary diagnostic grid uses identical settings, not maximum-CS selection.
        s <- fit_susie(z, R, n, ll, 500L, 1e-4, 42L)
        if (inherits(s, "fit_error")) {
          fit_rows[[length(fit_rows) + 1L]] <- data.table(locus = ln, gene = g, side = side,
            model = "L_grid", L = ll, seed = 42L, max_iter = 500L, tol = 1e-4,
            converged = FALSE, error = s$message)
          next
        }
        elbo <- s$elbo
        fit_rows[[length(fit_rows) + 1L]] <- data.table(locus = ln, gene = g, side = side,
          model = "L_grid", L = ll, seed = 42L, max_iter = 500L, tol = 1e-4,
          converged = s$converged, niter = s$niter, n_cs = length(s$sets$cs),
          final_elbo = elbo[length(elbo)],
          final_elbo_change = if (length(elbo) >= 2L) elbo[length(elbo)] - elbo[length(elbo) - 1L] else NA_real_,
          n_singleton_cs = sum(lengths(s$sets$cs) == 1L),
          min_CS_purity = if (length(s$sets$purity$min.abs.corr)) min(s$sets$purity$min.abs.corr) else NA_real_,
          all_CS_purity_pass = if (length(s$sets$cs)) all(s$sets$purity$min.abs.corr >= 0.5 | lengths(s$sets$cs) == 1L) else TRUE)
        fits[[ll]] <- s
        cs_rows[[length(cs_rows) + 1L]] <- cs_table(s, common, R, ln, g, side, "L_grid", ll)
      }
      main <- fit_susie(z, R, n, 5L, 1000L, 1e-4, 42L)
      repeat_fit <- fit_susie(z, R, n, 5L, 1000L, 1e-4, 20261123L)
      if (inherits(main, "fit_error") || inherits(repeat_fit, "fit_error")) {
        main_rows[[length(main_rows) + 1L]] <- data.table(locus = ln, gene = g, side = side,
          model = "primary_L5", L = 5L, converged = FALSE, validated_cs = FALSE,
          exclusion_reason = "Fit error; see L_grid errors and fit object status")
        next
      }
      pip_diff <- max(abs(main$pip - repeat_fit$pip))
      repeat_pass <- isTRUE(repeat_fit$converged) && pip_diff < 1e-3 &&
        identical(length(main$sets$cs), length(repeat_fit$sets$cs))
      purity_pass <- if (length(main$sets$cs))
        all(main$sets$purity$min.abs.corr >= 0.5 | lengths(main$sets$cs) == 1L) else TRUE
      elbo <- main$elbo
      valid <- isTRUE(main$converged) && isTRUE(repeat_pass) && isTRUE(purity_pass) && s_rss <= 0.05
      reason <- paste(c(if (!main$converged) "primary fit did not converge",
        if (!repeat_pass) "repeat fit unstable or non-converged",
        if (!purity_pass) "credible-set purity <0.5",
        if (s_rss > 0.05) "summary-statistic/LD s_rss >0.05"), collapse = "; ")
      if (!nzchar(reason)) reason <- "All pre-specified numerical and CS-quality checks passed"
      main_rows[[length(main_rows) + 1L]] <- data.table(locus = ln, gene = g, side = side,
        model = "primary_L5", L = 5L, seed = 42L, repeat_seed = 20261123L,
        max_iter = 1000L, tol = 1e-4, converged = main$converged,
        repeat_converged = repeat_fit$converged, niter = main$niter,
        n_cs = length(main$sets$cs), repeat_n_cs = length(repeat_fit$sets$cs),
        repeat_max_abs_PIP_difference = pip_diff, repeat_stability_pass = repeat_pass,
        n_singleton_cs = sum(lengths(main$sets$cs) == 1L),
        min_CS_purity = if (length(main$sets$purity$min.abs.corr)) min(main$sets$purity$min.abs.corr) else NA_real_,
        purity_pass = purity_pass, estimate_s_rss = s_rss, ld_s_pass = s_rss <= 0.05,
        final_elbo = elbo[length(elbo)],
        final_elbo_change = if (length(elbo) >= 2L) elbo[length(elbo)] - elbo[length(elbo) - 1L] else NA_real_,
        validated_cs = valid, exclusion_reason = reason,
        interpretation = if (valid) "Validated numerical CS only; not signal-specific colocalization or effector-gene proof" else "No validated quantitative CS claim")
      saveRDS(list(main = main, repeat_fit = repeat_fit, snps = common, R = R,
                   z = z, sample_size = n, allele_sign_relative_to_bim = ld_sign),
              file.path(out_dir, paste0("fit_", ln, "_", g, "_", side, ".rds")))
      cs_rows[[length(cs_rows) + 1L]] <- cs_table(main, common, R, ln, g, side, "primary_L5", 5L)
    }
    region_rows[[length(region_rows) + 1L]] <- regional_plot_data(ln, g, common, z_eqtl, z_gwas, ee, gw2)
    saveRDS(list(snps = common, eqtl = ee, gwas = gw2, R = R,
                 ld_sign = ld_sign, z_eqtl = z_eqtl, z_gwas = z_gwas),
            file.path(out_dir, paste0("aligned_input_", ln, "_", g, ".rds")))
    # Write intermediate diagnostics so a failed long run is auditable.
    fwrite(rbindlist(input_rows, fill = TRUE), file.path(out_dir, "input_allele_ld_diagnostics.csv"))
    fwrite(rbindlist(fit_rows, fill = TRUE), file.path(out_dir, "L1_L5_fit_diagnostics.csv"))
    fwrite(rbindlist(main_rows, fill = TRUE), file.path(out_dir, "primary_L5_validation.csv"))
    fwrite(rbindlist(cs_rows, fill = TRUE), file.path(out_dir, "credible_set_QC.csv"))
  }
}
fwrite(rbindlist(condition_rows, fill = TRUE), file.path(out_dir, "summary_LD_conditional_diagnostics.csv"))
fwrite(rbindlist(region_rows, fill = TRUE), file.path(out_dir, "aligned_regional_association_data.csv"))
main_qc <- rbindlist(main_rows, fill = TRUE)
stopifnot(nrow(main_qc) == 10L, nrow(rbindlist(input_rows, fill = TRUE)) == 10L,
          nrow(rbindlist(fit_rows, fill = TRUE)) == 50L)
decision <- data.table(
  item = c("all_inputs_and_fits_pass", "validated_credible_sets_restored", "drop_CS_core_evidence_retained"),
  value = c(all(main_qc$validated_cs), all(main_qc$validated_cs), FALSE),
  reason = c("Requires every GWAS/eQTL primary L5 fit to converge, repeat stably, pass CS purity and s_rss<=0.05",
             "If FALSE, remove quantitative signal counts and original CS from core evidence",
             "Original drop-CS used unsigned Z and unvalidated signal sets; descriptive archive only regardless of new fit status"))
fwrite(decision, file.path(out_dir, "validation_decision.csv"))
print(main_qc[, .(locus, gene, side, converged, niter, n_cs, n_singleton_cs,
                  estimate_s_rss, repeat_stability_pass, validated_cs, exclusion_reason)])
print(decision)
