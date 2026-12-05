# Prior-formatting v13 exact-test revision

Date: 2026-11-30

## Purpose

This v13 code revision aligns the primary paired statistical inference with the manuscript's exact-test wording and resolves the inconsistency between complete directional separation and approximate Wilcoxon P values.

## Main results

| Cohort | Pairs | Positive | Negative | Zero | Tied absolute ranks | Exact two-sided P |
|---|---:|---:|---:|---:|---:|---:|
| GSE14905 | 28 | 28 | 0 | 0 | 0 | 7.45058059692384e-09 |
| GSE41664 | 53 | 53 | 0 | 0 | 0 | 2.22044604925031e-16 |
| GSE6710 | 13 | 13 | 0 | 0 | 0 | 0.000244140625 |
| GSE154200 | 88 | 88 | 0 | 0 | 0 | 6.46234853557052e-27 |

Total: 182 complete pairs and 364 samples. Cohort-specific effect sizes are not pooled because score scales differ.

## Supporting sensitivity checks

- GSE14905 missing-gene sensitivity: 26-gene score AUC 1.000, 28/28 positive paired changes, exact P 7.45058059692384e-09.
- All-cohort common-gene sensitivity retained 100% paired directional agreement in each external cohort.
- POSTN/ASPN 28-gene sensitivity retained 182/182 expected-direction patient changes; the v13 script replaces approximate paired tests with exact tests.
- All primary cohorts had zero zero-differences and zero tied absolute ranks, so the exact signed-rank calculation is unambiguous.

## Reporting boundary

This report documents a post-audit code revision. It is not a preregistration record and does not independently prove when analysis thresholds were first specified. No public registry identifier was located. The manuscript and response materials should describe the threshold and locked-score decisions without claiming preregistration unless a dated record is supplied.

## Files

- `RUN_MANIFEST_v13.csv`: script and primary-output hashes.
- `PARAMETER_FREEZE_v13.csv`: frozen analysis parameters and exact-test values.
- `DATA/*_exact_v13_2026-11-30/`: exact-test output tables.
- `ARCHIVE_MANIFEST.csv`: full package integrity manifest.
