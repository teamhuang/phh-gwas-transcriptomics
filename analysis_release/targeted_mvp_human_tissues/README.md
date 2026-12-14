# Targeted follow-up for the hemorrhage and hydrocephalus study

This directory contains analyses and their supporting tables only. The discovery pipeline was not rerun. All extensions are exploratory. plan.json records the targeted choices before variant extraction, not a preregistration. The initial reverse-MR selection used outcome information.

## Reproduction

Run with Python 3.10+, curl, NumPy, pandas, SciPy and statsmodels. Each script resolves paths relative to itself. The inputs directory is created beside this directory. From this folder run in order:

1. python fetch_inputs.py
2. python fetch_mvp.py
3. python validation.py
4. python regulatory.py
5. python vascular.py
6. python vascular_sensitivity.py
7. python plexus.py
8. python selection.py

The downloads use the public dbGaP GIA archive for phs002453.v1.p1, Neale Lab and BBJ inputs preserved in the earlier release, UCSC, GEO, GTEx and Ensembl. The MVP file is a single gzip member in the uncompressed CirculatorySystem batch 2 TAR. The range offset and member length are specific to that release. The extraction reads the member through its gzip CRC. Verify checksums for archived inputs in input_sha256.json. Network retries may be needed. The source GWAS and raw tissue matrices are not mirrored.

## Interpretation

- MVP SAH pha005813.1 has 737 cases and 449,997 controls. The stored OR is for ea. Its ref/alt labels must not be substituted for ea. Use the exact rsID and allele pair. Published rounded confidence limits give approximate standard errors. mvp_alignment.csv compares source and reconstructed P values. The lead GWAS variant rs2738814 is a regional check only. instrument_data.csv contains the aligned primary coefficients carried over from the original 815-pair analysis. MRE dispersion is bounded below by one. The external synthesis is exploratory and includes only MVP and BBJ. Ancestry, ascertainment and instrument coverage differ. The overlapping meta-analysis and UK Biobank linear coefficients are excluded. Shared eQTL uncertainty is not modeled. Power at OR 1.26 is a sensitivity scenario conditional on the observed SE, not evidence for the alternative. UKB conversion uses the first-order derivative of the logistic link at the published case fraction. The source expected allele count discrepancy remains documented in the prior release.
- GTEx v8 is queried for significant tissue-specific cis-eQTL pairs, with normalized effects per ALT. A blank indicates absence from the significant-pair list. The separate earlier GTEx v10 CNS analysis used eQTL Catalogue data. ENCODE cCRE overlap and GSE282557 H3K27ac contacts use GRCh38. The BED intervals are zero-based and half-open. The 5-kb peak anchors are used, not expanded contact neighborhoods. Coronary contacts do not imply cerebral or allele-specific effects.
- The UCSC Brain Aneurysm atlas contains 100,409 profiles of 16 donors. Use nonzero detection and equal donor weights. FB excludes activated fibroblasts. Modality is inferred by matching the unique sample partition to the counts in Wang et al., doi 10.1038/s41593-026-02326-9. Threshold and modality checks are exploratory. The 15 donor comparisons use exact, absolute-difference permutations and BH. Alternative thresholds have their own estimable families. Detection depends on depth, anatomy and sample processing. This comparison concerns unruptured aneurysms, not SAH.
- GSE315551 is a tissue comparison without a PHH label. Features are aligned by stable Ensembl ID. AC009054.2 and RP11-252K23.2 map to ENSG00000261783. Marker sets in plexus.py are exploratory. The reference represents a mixture of non-epithelial assigned nuclei. No individual nucleus is treated as a biological replicate.
- The two restricted testing families are post hoc sensitivity analyses with newly computed BH adjustments. Neither tests the excluded focal genes. No data-dependent instrument selection was used.
