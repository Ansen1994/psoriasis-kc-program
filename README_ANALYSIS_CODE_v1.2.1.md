# Analysis Code v1.2.1 for the BMC Medical Genomics Manuscript

This archive accompanies the BMC Medical Genomics manuscript **A single-cell-informed proliferating-keratinocyte program provides a reproducible readout of psoriatic lesional state** (manuscript v15 BMC, finalized 2026-12-08).

Archive label: **v1.2.1**. The v1.2.1 release inherits the v1.2.0 analysis baseline and adds the Core4/GO4 interval reconciliation script and frozen outputs. The version DOI is assigned by Zenodo to GitHub release tag `v1.2.1`; the concept DOI remains 10.5281/zenodo.24201583.

## Archive contents and primary results

- The four primary paired cohorts retain two-sided exact paired Wilcoxon signed-rank tests with exact P values 7.45058059692384e-09, 2.22044604925031e-16, 0.000244140625 and 6.46234853557052e-27.
- Route-A cell-composition sensitivity, cohort/platform specificity, same-data AD disease-context and GSE173706 cell-cycle partial-correlation audits are included.
- Figure 2 uses the v15 BMC three-row layout. The layout revision changes presentation, not the underlying differential-expression, marker-identity or direction-concordance calculations.
- The exact-test script suffix `_exact_v13` remains as historical implementation provenance and is not the archive version.
- No gene was added, removed or reweighted in the locked 30-gene panel for the primary analyses.

## Primary exact-test results

| Cohort | Complete pairs | Positive pairs | Zero differences | Tied absolute ranks | Two-sided exact P |
|---|---:|---:|---:|---:|---:|
| GSE14905 | 28 | 28 | 0 | 0 | 7.45058059692384e-09 |
| GSE41664 | 53 | 53 | 0 | 0 | 2.22044604925031e-16 |
| GSE6710 | 13 | 13 | 0 | 0 | 0.000244140625 |
| GSE154200 | 88 | 88 | 0 | 0 | 6.46234853557052e-27 |

All 182 complete patient pairs changed in the expected direction. Continuous score differences are not pooled across cohorts because the scoring scales are not directly comparable.

## Package layout

- `analysis/`: analysis code, including the four-cohort exact-test scripts and the Route-A/A3/cell-cycle audit scripts.
- `DATA/`: frozen derived inputs and outputs. `DATA/` corresponds to the manuscript repository's lowercase `data/` tree on case-sensitive systems.
- `DATA/benchmark/signature_registry.csv`: frozen comparator-signature registry referenced by the benchmark scripts.
- `docs/`: protocols, amendments, implementation freezes, results and validation notes for the integrated and Route-A analyses.
- `REPORTS/`: human-readable analysis and revision reports.
- `HISTORY/`: superseded metadata retained for provenance only.
- `SESSION_INFO/`: available R session records.
- `SIGNATURE_DEFINITION.csv`: locked 30-gene panel definition.
- `INPUT_DATA_MANIFEST_v1.2.1.csv`: public inputs and frozen derived dependencies.
- `PARAMETER_FREEZE_v1.2.1.csv`: locked scoring, benchmark and audit parameters.
- `RUN_MANIFEST_v1.2.1.csv`: script hashes and primary frozen outputs.
- `ARCHIVE_MANIFEST.csv`: SHA-256 integrity manifest for every archive file except itself.

## Reproducibility boundary

Public GEO source matrices, platform annotations and MSigDB resource files are not redistributed. Download them using the accessions and expected paths in `INPUT_DATA_MANIFEST_v1.2.1.csv`. Frozen processed inputs and outputs are included so reported tables can be checked without downloading the full raw matrices.

The archive includes frozen upstream derived inputs for scripts 58 and 61. Script 67 requires the external GSE173706 raw matrices if the full cell-cycle reannotation is to be rebuilt from source. This archive does not permit the entire pipeline to be regenerated from raw public data without those external downloads.

This archive is a reproducibility package, not a preregistration record. It does not independently establish the calendar date at which analysis decisions were first fixed. No public preregistration identifier was located, and the manuscript must not be described as preregistered.

## Interpretation boundary

The locked score is a reproducible but task-limited program-level readout. It is not a unique gene-level diagnostic signature, a monotonic PASI substitute, a spot-level spatially validated classifier or a causal mechanism. The GSE121212 AD analysis is a same-data disease-context audit, not an independent AD validation cohort. No wet-lab, prospective or independent AD-cohort validation was performed. Incremental discrimination results retain the limitations stated in the manuscript and must be read cohort by cohort.

## BMC v15r11 interval reconciliation supplement

`analysis/68_reconcile_core4_go4_ci_20261208.mjs` recomputes Core4 and GO4 delta-AUC intervals from frozen out-of-fold predictions without refitting any model. It uses 2,000 patient-level bootstrap replicates per cohort and the same cohort-specific A1 seeds for both families. Before accepting Core4, the script asserts exact six-decimal reproduction of all four published GO4 point estimates and intervals.

Frozen outputs are under `DATA/integrated_validation/core4_go4_consistency_20261208/`. The report `REPORTS/core4_go4_ci_reconciliation_v15r11_2026-12-08.md` lists the values used in manuscript v15r11 and Table S34. This supplement repairs interval provenance only and does not replace the primary GO4 analysis or add clinical claims.