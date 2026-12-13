# Selection overlap and regional attribution

Run python check.py with Python 3 to cross-tabulate the frozen screen by the route of candidate selection. These are descriptive counts with the original Benjamini-Hochberg adjustment across 810 tests. No new multiplicity family, causal estimate, or independent data is implied. Five SNOU13 pairs lack the primary coefficients.

selection.csv joins the original candidate panel to 05_mr/reverse_mr_results.csv. Inclusion in the reverse screen was based on availability of a reverse estimate, irrespective of its significance. A reverse q value of zero denotes numerical underflow. screen.csv contains the relevant columns of 23_scale_audit_815/mr_815_raw_scale_mre.csv.

regional.csv matches gene and endpoint in 06_coloc_smr/eqtlgen_blood_unfiltered_coloc.csv, 06_coloc_smr/smr_heidi_summary.csv and 11_finemapping/coloc_sensitivity.csv. Primary counts and PP4 refer to the same gene-centered whole-blood window (500 kb on each side). Separate sensitivity columns show GWAS lead-centered half-widths. Blank sensitivity fields indicate no archived run for CFDP1. No brain-tissue maximum is used as a prefiltered blood comparator. The HEIDI variant count applies only to its own test. The previous fine-mapping input sizes are not primary colocalization counts.
