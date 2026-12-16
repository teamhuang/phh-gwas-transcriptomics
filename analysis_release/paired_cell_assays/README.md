# Paired assay calculations

Analysis code only. No source workbooks, donor records, figures or experimental claims are included. A match between computed and tabulated values checks numerical consistency only. It cannot authenticate laboratory provenance.

Run python paired.py INPUT OUTPUT with Python, numpy, pandas, scipy, openpyxl and statsmodels. INPUT contains CFDP1.xlsx with data_long as the first sheet and raw_data/ with the six assay workbooks. The script checks 20 donor-condition combinations for 13 readouts. INPUT and OUTPUT should be private directories outside version control.

The four within-donor conditions are control A, knockdowns B and C, and rescue of B in D. Each endpoint has four two-sided comparisons B-A, C-A, D-B and D-A with Holm correction within that endpoint. The repeated-measures omnibus P uses the Greenhouse-Geisser adjustment. No experiment-wide error control is claimed. Ratios for qPCR use log2 normalized abundance (equivalent to negative delta Ct up to a constant). Other estimates are paired mean differences. Confidence intervals are pointwise. The exact paired sign-flip P is unadjusted, with just 32 patterns for five donor labels. The analyses are exploratory.
