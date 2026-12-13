# Fixed-instrument CFDP1 external assessment

This targeted post hoc assessment supplements the original manuscript release. The full analysis pipeline was not rerun. Four original exposure instruments and raw eQTLGen coefficients were fixed before inspecting the new outcome rows. No outcome-P selection or LD proxies were used.

## Bakker availability and overlap

Source DOI: https://doi.org/10.6084/m9.figshare.11303372
Study DOI: https://doi.org/10.1038/s41588-020-00725-7

The European aneurysmal-SAH release excluding UK Biobank (Figshare file 29146425) contains none of the four exact rsIDs. The original European SAH release (23235467) also contains none. Both MD5 checks match the author's README. Thus the fixed-instrument estimate is not estimable. This is missing variant coverage, not a negative association.

Bakker Supplementary Information section 5.2.3–5.2.4 and Supplementary Table 1 identify Finnish hospital cohorts and NFBC1966 controls. FinnGen explicitly lists NFBC1966 and Eastern Finland aneurysm samples among contributing legacy collections (https://www.finngen.fi/en/biobanks-role). Cohort-level overlap is therefore plausible; exact shared participant counts are unavailable. Excluding UK Biobank does not establish independence from FinnGen. European-only selection excludes the BBJ/CKB strata. Comparison with eQTLGen Phase I's cohort list (https://www.eqtlgen.org/phase1.html) does not establish participant-level independence: legacy control collections and recruitment overlap remain unquantified.

No non-Finnish SAH-only stratum file is provided in this Figshare deposit. Removing Finnish samples from the combined results requires stratum-level data or a consortium-provided reanalysis.

## Reproduce

Use Python 3 (standard library only). Download source files directly from Figshare:
- https://ndownloader.figshare.com/files/29146425
- https://ndownloader.figshare.com/files/23235467

Run:
python validate_bakker.py --gwas PATH_TO_29146425.gz --exposure fixed_exposure.csv --out output_noUKB
python validate_bakker.py --gwas PATH_TO_23235467.gz --exposure fixed_exposure.csv --out output_withUKB
python validate_bbj.py

The primary estimator is multiplicative random-effects IVW with dispersion max(1,Q/(k-1)). Both available BBJ matches are retained. Their raw-scale estimate is OR 1.33875 (95% CI 1.01830–1.76004), P=0.03662, with 99.91% of weight on rs1017239. This is nominal direction support with strong single-variant dependence. The second variant has minor-allele frequency about 0.00208 in BBJ. Candidate selection in the original study remains outcome-informed.

## Data-use conditions

Bakker's Data Access Policy prohibits secondary redistribution without approval. Source summary statistics and extracted outcome rows are therefore downloaded directly by the reproducer. Only availability records, code and derived aggregate results are published here. The policy requests notification of intended use to the consortium and acknowledgement/citation. No email has been sent by this automation. The manuscript acknowledges the ISGC Intracranial Aneurysm working group and accurately identifies Figshare as the access route.
