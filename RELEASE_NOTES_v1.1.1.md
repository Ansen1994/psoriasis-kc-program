# v1.1.1: submission package synchronization

This version synchronizes the analysis archive with the Scientific Reports submission package.

## Changes

- Added `49_missing_gene_sensitivity.R`, which compares the 30-gene program score with the 26-gene score after removing the four genes absent from GSE212476.
- The 26-gene score retained an AUC of 1.000 and a positive paired change in 28/28 donors in GSE14905; Spearman rho versus the 30-gene score was 0.990.
- Added `50_capture_session_info.R` and `sessionInfo_analysis_environment.txt` with exact R and package versions.
- Updated the README and Figure 3 documentation.

The scientific 30-gene signature, its selection rule, and all validation results are unchanged from v1.1.0.
