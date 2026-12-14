# Targeted chromosome 16 analysis after the SAH screen

The phenotype is FinnGen R12 I9_SAH. The endpoint, region and three focal transcripts were already known. The working plan in plan.md predates the CKB variant checks, was committed after analysis and is not a public preregistration. The clumping sensitivity and LD exclusion analyses are exploratory. No new full screen was run.

## Reproduce the results

Use this directory as analysis/ with a fresh sibling inputs/ directory. Run commands from their parent. Set DATA_DIR to the source data directory used in the previous release. The required inputs are the unfiltered eQTLGen Phase I dense BESD export eQTLGen_full_eqtl_summary.tsv (SNP, Chr, BP, A1, A2, Freq, Probe, Probe_Chr, Probe_bp, Gene, Orientation, b, SE, p), eQTLGen_probe_symbol_map.csv (probeID, gene_symbol), the 503-person GRCh37 g1000_eur/g1000_eur PLINK reference and the FinnGen GRCh38 crossdz_I9_SAH_chr16.tsv extract described in ../sah_locus_followup. The anchor is rs2738814. Use Python with numpy, pandas, scipy, threadpoolctl, requests, pyarrow, bitarray and duckdb. R requires data.table and coloc 6.0.0.

    python analysis/extract.py
    python analysis/prepare.py
    python analysis/native_fetch.py
    python analysis/ld.py
    python analysis/regional.py
    python analysis/selection.py
    python analysis/link.py
    python analysis/independent_download.py
    Rscript analysis/endothelium.R
    python ../sah_locus_followup/catalogue_download.py
    Rscript analysis/native.R
    python analysis/ckb.py

The native files are public FinnGen R12 summary results. The indexed signed LD extract uses the 520,210-sample release with an r² reporting floor of 0.01. Nonreported pairs among represented markers are treated as zero only in the sparse sensitivity matrix. PLINK major-allele sign is oriented to ALT using FinnGen allele frequencies. This is a release-matched reference, not the exact covariance of the outcome subsample. The native fine mapping uses its own LD. Native and eQTL Catalogue component comparisons with eligible FALSE fail the required posterior coverage. The screened 94 variants cannot be reduced to the five tags from the earlier pruned analysis.

## Model checks

* region_picks.csv includes all 18 probes. Both 15-test BH and Bonferroni adjustments and an 18-test BH sensitivity are shown. Very small P values were stored as zero. Ranking by squared expression Z resolves these ties. region_tied.csv shows the consequence of ordering by reported P and then rsID. The latter ordering has no biological priority.
* joint.csv and ld_check.csv describe the 10-SNP joint model. The strictest cutoff left only three markers, without residual degrees of freedom. Conditional F uses no-intercept exposure regressions and a residual covariance quadratic form divided by k minus two. Exposure LD comes from 1000 Genomes. The base cross-exposure error correlation is zero and sensitivities use −0.3, 0.3 and 0.6. F_diagonal ignores LD. Estimates are exploratory where conditional strength is poor. mvmr.csv includes the less stringent LD grids.
* Both reverse MR entries used rs2738814. Exclusion of correlated markers tests reliance on the selected signal. It can also remove genuine biology and cannot estimate the magnitude of selection bias itself. The first-stage screen exclusions are in ../targeted_mvp_human_tissues/selection_sensitivity.csv. window_sensitivity.csv preserves the previous regional window results.
* link.py checks the digest of the upstream MR-link-2 implementation by van der Graaf et al., doi 10.1038/s41467-025-60868-1. Normalized coefficients use Z divided by the square root of N plus Z squared. The binary outcome uses effective N and total N as a sensitivity. Alpha is not an odds ratio. The weak residual LD below the Finnish reporting floor cannot be recovered, so the full European reference is used for the eigenanalysis.
* The non-GTEx eQTL checks use four lung endothelial classes from Natri et al., doi 10.1038/s41588-024-01702-0. These cell classes can share donors. No local data for RP11-252K23.2 were present. The coverage requirement in native.R is the minimum matched fraction of normalized Bayes factor mass on each side.
* CKB public PheWeb, https://pheweb.ckbiobank.org/about, Walters et al., doi 10.1016/j.xgen.2023.100361, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/. Ratios are derived from rounded public variant displays, assuming ALT coding. No encrypted genome-wide files are used. Only one of four fixed CFDP1 variants had an I60 estimate. The exploratory CKB ratios are not full replication. CKB contributed to the wider Bakker consortium but not the European-only comparator files used here. No individual-level overlap test was possible. No private data are distributed.
