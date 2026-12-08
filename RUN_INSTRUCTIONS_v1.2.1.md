# Run Instructions v1.2.1

## Environment

- R 4.4.2
- Node.js 24.22.3
- Recorded R packages include GEOquery 2.74.0, edgeR 4.4.2, limma 3.62.2, pROC 1.19.1, Seurat, harmony, data.table and ggplot2/patchwork/scales.
- See `SESSION_INFO/analysis_environment_sessionInfo.txt` for the recorded analysis-environment session information.

Run commands from a project root that follows the manuscript repository layout. On Windows, the archive's `DATA/` directory resolves against the repository's lowercase `data/` path. On a case-sensitive filesystem, map or rename `DATA/` to `data/` before running the scripts.

## Required inputs

1. Download the GEO series, platform and annotation files listed in `INPUT_DATA_MANIFEST_v1.2.1.csv`.
2. Download the MSigDB v2025.1 `c5.go` and `h.all` symbol GMT files listed in the manifest.
3. Place the locked signature at `data/signature/KC_proliferating_signature.csv`; compare its SHA256 with `PARAMETER_FREEZE_v1.2.1.csv`.
4. Place the frozen derived inputs listed in the manifest at their expected lowercase paths.
5. Confirm 30 unique genes: 15 up-regulated and 15 down-regulated.

Public GEO matrices, platform annotations and MSigDB resource files are not included. The archive includes frozen derived Route-A and A3 inputs, but script 67 requires an external download of the 33 GSE173706 CSV.GZ files to reconstruct the cell-level audit from raw data.

## Exact-test scripts

```text
Rscript analysis/52_integrated_kc_patient_effect_audit_exact_v13.R
Rscript analysis/51_old_kc_integrated_external_audit_exact_v13.R
Rscript analysis/49_missing_gene_sensitivity_exact_v13.R
Rscript analysis/postn_aspn_28gene_score_sensitivity_exact_v13.R
```

Expected primary checks:

- Four cohorts and 182 complete pairs; 364 samples.
- 182/182 patient-level differences in the expected direction.
- Zero zero-differences and zero tied absolute ranks in the four primary paired cohorts.
- Two-sided exact P values: GSE14905 7.45058059692384e-09; GSE41664 2.22044604925031e-16; GSE6710 0.000244140625; GSE154200 6.46234853557052e-27.

## Route-A, A3 and cell-cycle audits

```text
node analysis/58_route_a_composition_adjusted_benchmark.mjs
node analysis/61_route_a_a3_cohort_platform_specificity.mjs
Rscript analysis/62_route_a_a3_results_figure.R
Rscript analysis/67_gse173706_cellcycle_partial_correlation.R
```

- Script 58 uses the archived frozen score and cell-composition inputs to fit strict/broad composition-adjusted models.
- Script 61 uses archived A1 and external-cohort predictions plus the GSE121212 same-data AD contextual audit.
- Script 62 rebuilds the A3 figure and source data from script 61 outputs.
- Script 67 requires GSE173706 raw CSV.GZ matrices; the frozen cluster-level and cell-level outputs are included for verification without rerunning from raw data.

## Figure 2 layout script

`analysis/28_figure2_kc.R` contains the revised Figure 2 layout used for the v15 BMC Medical Genomics manuscript. It uses a three-row layout and requires the prepared single-cell objects and derived data described by the script. The revision changes layout and minimum text size only; it does not change the underlying calculations.

## Historical workflows

Earlier v3 metadata are preserved under `HISTORY/` for provenance only and are superseded by this v1.2.1 documentation. The `_exact_v13` script suffix identifies the historical exact-test revision implementation and should not be interpreted as the current archive version.

## Reporting boundary

The paired endpoint is lesional minus nonlesional within patient. The analysis does not test healthy-control diagnosis, severity prediction, treatment-response prediction or prospective clinical utility. The GSE121212 AD analysis is a same-data disease-context audit, not independent disease validation. Cohort-specific absolute differences are not pooled across scoring scales.


## Core4/GO4 interval reconciliation supplement

```text
node analysis/68_reconcile_core4_go4_ci_20261208.mjs
```

This script uses frozen out-of-fold prediction files and performs no model fitting. On a case-sensitive filesystem, map the archive's uppercase `DATA/` directory to the lowercase `data/` path expected by the script. Expected results are in `DATA/integrated_validation/core4_go4_consistency_20261208/core4_go4_bootstrap_results.csv`; the GO4 reproduction gate must report `reproduced=true` for all four cohorts.
