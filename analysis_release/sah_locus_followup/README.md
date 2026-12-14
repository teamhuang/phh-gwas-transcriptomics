# Targeted follow-up at the chromosome 16 subarachnoid hemorrhage locus

These are exploratory analyses after the five-outcome screen. Only the SAH locus and two external aneurysm expression datasets are reanalyzed. The tissue analyses reuse FinnGen R12 I9_SAH. GTEx tissues can share donors. Neither the disease locus nor the genes were selected independently of the earlier study.

## Running the scripts

Use a fresh working directory with this folder named analysis and an empty inputs directory. Set DATA_DIR to the directory holding the following archived inputs from the main analysis.

* crossdz_I9_SAH_chr16.tsv contains the FinnGen R12 I9_SAH region centered on rs2738814 ±1 Mb in GRCh38, with tab-separated snp (rsID), pos, ref, alt, beta, sebeta, af_alt and pval. No outcome P filter is applied.
* eqtlcat_brain/eqtlgen_full_targets.tsv contains unfiltered eQTLGen Phase I whole-blood BESD records for CFDP1, RP11-252K23.2 and BCAR1. Required fields are SNP, BP (GRCh37), A1 (effect), A2, Freq (A1), b, SE and sym. Use full cis results, including nonsignificant variants.
* g1000_eur/g1000_eur.bed and .bim are the original GRCh37 1000 Genomes European PLINK reference with 503 samples in SNP-major format. Never reuse the cached offsets in inputs/chr16.tsv with another reference.

Use Python with numpy, scipy, pandas, requests and pyarrow, and R with data.table, susieR 0.14.2 and coloc 6.0.0. The tissue downloaders fetch selected row groups from eQTL Catalogue release 8 (GTEx v10 QTD000131, 136, 141 and 171). The bulk script uses curl and GEO series matrices GSE75436 and GSE26969. Probe mappings are fixed from GPL570.

    python analysis/region.py
    Rscript analysis/signals.R
    python analysis/tissue_download.py
    Rscript analysis/tissue.R
    python analysis/catalogue_download.py
    Rscript analysis/catalogue.R
    python analysis/bulk.py

## Interpretation

* metrics.csv, sets.csv and signal.csv describe two nested windows. The five SAH tags are conditional on marker selection. The blood expression fits fail the s ≤ 0.05 consistency rule. The 250 kb BCAR1 fit also fails to converge. Retained diagnostic outputs from failed fits must not be interpreted as credible fine mapping or evidence of sharing. zg denotes FinnGen SAH.
* abf.csv compares two shared-variant priors within ±500 kb. tissue.csv records the rs2738814-A effect on expression, single-instrument ratios on each tissue's own expression scale, and the ±250 kb LD checks. The lead is selected within matched variants by expression P only. q_sah uses the reported FinnGen association P with a 12-test denominator. An association alone can reflect linkage.
* tissue_signals.csv contains results when both SuSiE fits converged and returned sets. Only rows with eligible TRUE passed the LD screen. Blank estimates in the article mean a gate failed or there was no usable signal.
* catalogue.csv is a separate sensitivity check using released GTEx SuSiE log Bayes factors and one SAH Wakefield signal. mx and my are the shares of each normalized non-null Bayes factor distribution represented by matched variants. The required 95% coverage was not met for SAH. These calculations are diagnostic only. Cortex had no released set for the three genes.
* bulk.csv and probes.csv give contrasts on the submitted expression scales, with tests at gene level. GSE75436 has 15 matched pairs. GSE26969 has three unruptured aneurysms and three independent controls. Bulk tissue cannot reproduce a cell-specific endpoint directly. Both datasets use superficial temporal artery controls.
* Original arterial annotation results remain in ../targeted_mvp_human_tissues/regulatory.csv. No individual genotypes, raw expression matrices, figure code or manuscript files are redistributed.
