# Core4/GO4 confidence-interval reconciliation for BMC v15r11

Date: 2026-12-08

## Purpose

This report documents the provenance of the Core4 and GO4 incremental-AUC confidence intervals used in manuscript v15r11 and Additional file 1, Table S34. It resolves the prior mismatch between paragraph 107 and paragraph 116 by placing both comparison families on the same frozen out-of-fold predictions, patient-level bootstrap, replicate count and cohort-specific seed.

## Method

- No model was refitted.
- The analysis used frozen Core4 and A1 GO4 patient-level predictions.
- Each cohort used 2,000 patient-level bootstrap replicates.
- Percentile intervals were calculated with linear interpolation at 0.025 and 0.975.
- Before Core4 results were accepted, the GO4 point estimate and interval had to reproduce the frozen A1 result to six decimal places.

## Results used in the manuscript and Table S34

| Cohort | Family | Delta AUC | 95% CI |
|---|---|---:|---:|
| GSE14905 | Core4 | 0.386480 | 0.204082-0.565147 |
| GSE14905 | GO4 | 0.317602 | 0.165816-0.488552 |
| GSE41664 | Core4 | 0.164115 | 0.072268-0.269500 |
| GSE41664 | GO4 | 0.206479 | 0.134559-0.283749 |
| GSE6710 | Core4 | 0.000000 | 0.000000-0.000000 |
| GSE6710 | GO4 | 0.000000 | 0.000000-0.000000 |
| GSE154200 | Core4 | 0.002970 | -0.000129-0.007231 |
| GSE154200 | GO4 | 0.019370 | 0.007361-0.033707 |

The GSE6710 zero increments are classified as `not_evaluable_auc_ceiling`, not as evidence of equivalence or lack of support.

## Provenance boundary

The script and frozen result files are included under `analysis/68_reconcile_core4_go4_ci_20261208.mjs` and `DATA/integrated_validation/core4_go4_consistency_20261208/`. Earlier outputs are retained unchanged as historical provenance. This supplement repairs interval provenance only; it does not create new clinical claims or replace the primary GO4 analysis in A1.

## Release status

This report is included in the public v1.2.1 reproducibility release associated with GitHub release tag `v1.2.1` and its Zenodo version DOI. The concept DOI remains `10.5281/zenodo.24201583`.
