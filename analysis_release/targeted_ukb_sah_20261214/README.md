# Targeted UK Biobank SAH validation

This post hoc assessment fixes the original four CFDP1 instruments and the primary raw eQTLGen exposure coefficients before outcome extraction. The timestamped plan is included; this was not a prospective registration. The original outcome-informed candidate discovery remains a limitation.

## Data and eligibility

Outcome: Neale Lab round 2, both-sex hospital main ICD10 I60 subarachnoid haemorrhage. The fresh phenotype annotation reports 642 cases and 360,552 controls (361,194 total). The variant-level expected_case_minor_AC values imply a different case count (approximately 669 when divided by twice minor_AF); that source-field inconsistency is retained in the extract and not silently reconciled. We use the published phenotype annotation for descriptive counts and the released beta, SE and low_confidence_variant flag for estimation and eligibility. No count is used to rescale effects.

All four exact GRCh37 coordinate/allele matches were recovered. rs144287946 was excluded by its source low-confidence flag, in accordance with the plan. No proxies, outcome P-value filtering or new instruments were used. ALT-allele effects are aligned to the original exposure effect allele.

The UKB cohort is separate from the FinnGen discovery cohort. It is reused in the previously assessed UKB-FinnGen-BBJ meta-analysis; therefore this is not an additional independent cohort relative to that meta-analysis. UKB was not listed among the eQTLGen Phase I cohorts, but individual-level overlap cannot be verified from summary data.

## Estimation and result

Run `python validate_ukb_sah.py` to reproduce the results from the four-row extract. To download the same small region using HTTP Range requests, run `python extract_ukb_sah.py ukb_sah_inputs.csv ukb_sah_results.csv` (Python standard library and curl required). No full discovery pipeline is rerun.

Multiplicative random-effects IVW uses weights bx^2/se_y^2, beta=sum(w*by/bx)/sum(w), and SE=sqrt(max(1,Q/(K-1))/sum(w)). The GWAS used a linear model, so the estimate is a linear-probability coefficient, not a log odds ratio or odds ratio. The 95% CI is beta +/-1.96*SE and P is two-sided normal. Leave-one-out checks are included.

Three instruments: beta 0.0000757339, 95% CI -0.000525345 to 0.000676813, P=0.804944. rs1017239 contributes 92.9188% of precision. Excluding it yields P=0.509452. This external test does not corroborate CFDP1 and does not prove absence of an effect; the case count is limited and the phenotype is broader than aneurysmal SAH. It is not positive independent replication.

## Sources

- GWAS: https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/additive-tsvs/I60.gwas.imputed_v3.both_sexes.tsv.bgz
- Metadata: https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/annotations/phenotypes.both_sexes.tsv.bgz
- Source model: https://github.com/Nealelab/UK_Biobank_GWAS
- Citation and unrestricted public-use policy: https://www.nealelab.is/uk-biobank/faq
- eQTLGen cohort documentation: https://www.eqtlgen.org/phase1.html

Retrieved 14 December 2026 (Asia/Shanghai). Source object length 589397897 bytes, ETag 41864523db2b5c9b6e090c4363215600-71, Last-Modified 3 February 2021. Multipart ETag is not treated as an MD5 checksum. Only relevant range blocks were retrieved; no whole-object checksum is asserted. Four original exposure coefficients and coordinates were carried forward from the archived analysis, not re-estimated.
