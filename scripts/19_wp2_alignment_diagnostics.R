#!/usr/bin/env Rscript
# WP2 diagnostic re-evaluation with explicit allele alignment and convergence logs.
# Does not modify the archived fine-mapping or coloc outputs.
suppressPackageStartupMessages({ library(data.table); library(susieR); library(coloc); library(BEDMatrix) })
set.seed(42)
ROOT <- "H:/脑积水11-13"
out_dir <- file.path(ROOT, "results/11_finemapping")
ld <- BEDMatrix(file.path(ROOT, "results/01_data/g1000_eur/g1000_eur"),
                simple_names = TRUE)
bim <- fread(file.path(ROOT, "results/01_data/g1000_eur/g1000_eur.bim"),
             col.names = c("chr", "snp", "cm", "pos", "a1", "a2"))
eq <- fread(file.path(ROOT, "results/01_data/eqtlcat_brain/eqtlgen_full_targets.tsv"))
settings <- list(
  chr16 = list(chr = 16L, lead = "rs2738814", pos37 = 75516282L,
               code = "I9_SAH", N = 454456L, genes = c("RP11-252K23.2", "BCAR1")),
  chr22 = list(chr = 22L, lead = "rs4820308", pos37 = 38176216L,
               code = "G6_HYDROCEPH", N = 465926L,
               genes = c("TRIOBP", "GCAT", "H1F0")))
rows <- list(); cs_rows <- list(); k <- kc <- 0L
for (ln in names(settings)) {
  L <- settings[[ln]]
  gw <- fread(file.path(ROOT, "results/01_data", paste0("finngen_R12_", L$code, ".tsv")),
    select = c("snp", "#chrom", "pos", "ref", "alt", "pval", "beta", "sebeta", "af_alt"))
  ctr <- gw[snp == L$lead]$pos[1]
  gw <- gw[`#chrom` == L$chr & abs(pos - ctr) <= 1e6]
  gw <- gw[!duplicated(gw$snp)]
  for (g in L$genes) {
    ee <- eq[sym == g & abs(BP - L$pos37) <= 1e6]
    common <- intersect(ee$SNP, gw$snp)
    ee <- ee[match(common, ee$SNP)]; gw2 <- gw[match(common, gw$snp)]
    same <- toupper(ee$A1) == toupper(gw2$alt) & toupper(ee$A2) == toupper(gw2$ref)
    flip <- toupper(ee$A1) == toupper(gw2$ref) & toupper(ee$A2) == toupper(gw2$alt)
    ok <- (same | flip) & !is.na(ee$p) & !is.na(ee$b) & ee$SE > 0 &
      !is.na(ee$Freq) & ee$Freq > 0 & ee$Freq < 1 &
      !is.na(gw2$pval) & gw2$sebeta > 0 & !is.na(gw2$af_alt) &
      gw2$af_alt > 0 & gw2$af_alt < 1
    common <- common[ok]; ee <- ee[ok]; gw2 <- gw2[ok]
    flip <- flip[ok]; same <- same[ok]
    beq <- ifelse(flip, -ee$b, ee$b)
    z_eqtl <- beq / ee$SE
    z_gwas <- gw2$beta / gw2$sebeta
    z_p_eqtl <- 2 * pnorm(-abs(z_eqtl))
    z_p_gwas <- 2 * pnorm(-abs(z_gwas))
    p_eqtl <- ee$p; p_gwas <- gw2$pval
    idx <- match(common, bim$snp)
    present <- !is.na(idx)
    common <- common[present]; beq <- beq[present]
    ee <- ee[present]; gw2 <- gw2[present]
    z_eqtl <- z_eqtl[present]; z_gwas <- z_gwas[present]
    z_p_eqtl <- z_p_eqtl[present]; z_p_gwas <- z_p_gwas[present]
    p_eqtl <- p_eqtl[present]; p_gwas <- p_gwas[present]
    idx <- idx[present]
    R <- suppressWarnings(cor(as.matrix(ld[, idx]), use = "pairwise.complete.obs"))
    R <- (R + t(R)) / 2
    ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
    ridge <- max(0, 1e-6 - min(ev) + 1e-8)
    R <- R + diag(ridge, nrow(R))
    dimnames(R) <- list(common, common)
    # The previous script reconstructed unsigned Z from P; retain signed Z here.
    s_gwas <- susie_rss(z = z_gwas, R = R, L = 5, n = L$N)
    s_eqtl <- susie_rss(z = z_eqtl, R = R, L = 5, n = 31684L)
    d1 <- list(snp = common, beta = beq, varbeta = ee$SE^2,
               MAF = pmin(ee$Freq, 1 - ee$Freq), N = 31684L, type = "quant")
    d2 <- list(snp = common, beta = gw2$beta, varbeta = gw2$sebeta^2,
               MAF = pmin(gw2$af_alt, 1 - gw2$af_alt), N = L$N, type = "quant")
    abf <- suppressMessages(suppressWarnings(coloc.abf(d1, d2)))
    k <- k + 1L
    rows[[k]] <- data.table(locus = ln, gene = g, outcome = L$code,
      n_matched_before_allele_qc = length(same),
      n_same = sum(same), n_flip = sum(flip), n_ld_present = length(common),
      max_abs_p_difference_eqtl = max(abs(p_eqtl - z_p_eqtl)),
      max_abs_p_difference_gwas = max(abs(p_gwas - z_p_gwas)),
      ld_min_eigenvalue_before_ridge = min(ev), ld_ridge = ridge,
      ld_reference_n = nrow(ld), gwas_converged = s_gwas$converged,
      eqtl_converged = s_eqtl$converged, gwas_n_cs = length(s_gwas$sets$cs),
      eqtl_n_cs = length(s_eqtl$sets$cs),
      PP0 = abf$summary[["PP.H0.abf"]], PP1 = abf$summary[["PP.H1.abf"]],
      PP2 = abf$summary[["PP.H2.abf"]], PP3 = abf$summary[["PP.H3.abf"]],
      PP4 = abf$summary[["PP.H4.abf"]],
      note = "Signed beta/SE and allele-aligned input; L=5 with documented convergence. Not signal-specific colocalization.")
    for (side in c("GWAS", "eQTL")) {
      s <- if (side == "GWAS") s_gwas else s_eqtl
      if (is.null(s$sets$cs)) next
      pip <- susie_get_pip(s)
      for (ci in seq_along(s$sets$cs)) {
        idx_cs <- s$sets$cs[[ci]]
        kc <- kc + 1L
        cs_rows[[kc]] <- data.table(locus = ln, gene = g, side = side,
          cs_index = ci, n_snp = length(idx_cs), coverage = s$sets$coverage[ci],
          min_abs_cor = if (length(idx_cs) > 1) min(abs(R[idx_cs, idx_cs])) else NA_real_,
          lead = common[idx_cs[which.max(pip[idx_cs])]], max_pip = max(pip[idx_cs]),
          cs_snps = paste(common[idx_cs], collapse = ";"))
      }
    }
    message(ln, " ", g, ": GWAS converged=", s_gwas$converged,
            " eQTL converged=", s_eqtl$converged, " PP4=", abf$summary[["PP.H4.abf"]])
  }
}
fwrite(rbindlist(rows), file.path(out_dir, "wp2_alignment_convergence_diagnostics.csv"))
fwrite(rbindlist(cs_rows), file.path(out_dir, "wp2_aligned_credible_set_diagnostics.csv"))
print(rbindlist(rows))
