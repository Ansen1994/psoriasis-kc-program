# Psoriasis KC proliferating-program reproducibility release

Public analysis code and frozen derived resources for the manuscript:

**A single-cell-informed proliferating-keratinocyte program provides a reproducible readout of psoriatic lesional state**

Huiyu Zhang and Dongmei Shi

## Release

- Version: **v1.2.1**
- Release date: **2026-12-08**
- Repository: https://github.com/Ansen1994/psoriasis-kc-program
- Concept DOI: **10.5281/zenodo.24201583**
- Version DOI: the DOI displayed on the Zenodo record associated with GitHub release tag `v1.2.1`

This archive is the code-and-derived-results basis for the BMC Medical Genomics submission (`Additional file 15`). The version DOI is assigned by Zenodo to GitHub release tag `v1.2.1`; the concept DOI remains stable across releases. The archived code includes the locked 30-gene KC-proliferating program, four-cohort exact paired tests, GSE201827 exploratory audit, Route-A/A3 sensitivity analyses, cell-composition and cell-cycle audits, figure-generation scripts, frozen parameters, run manifests, and available R session records.

## Main contents

- `analysis/`: analysis and figure-generation code.
- `DATA/`: frozen derived inputs and outputs used by the reported audits.
- `DATA/benchmark/signature_registry.csv`: frozen registry of comparator signatures used by the benchmark scripts.
- `docs/`: protocols, amendments, implementation freezes, and validation notes.
- `REPORTS/`: human-readable analysis and revision reports.
- `SESSION_INFO/`: recorded analysis environments.
- `HISTORY/`: superseded metadata retained for provenance only.
- `SIGNATURE_DEFINITION.csv`: locked 30-gene panel definition.
- `INPUT_DATA_MANIFEST_v1.2.1.csv`: public inputs and frozen derived dependencies.
- `PARAMETER_FREEZE_v1.2.1.csv`: locked scoring, benchmark, and audit parameters.
- `RUN_MANIFEST_v1.2.1.csv`: script hashes and primary frozen outputs.
- `ARCHIVE_MANIFEST.csv`: SHA-256 integrity manifest.

## Reproducibility boundary

Public GEO source matrices, platform annotations, and MSigDB resource files are not redistributed. Download them using the accessions and expected paths in `INPUT_DATA_MANIFEST_v1.2.1.csv`. Frozen processed inputs and outputs are included so reported tables can be checked without downloading the full raw matrices. Script 67 requires external GSE173706 raw matrices for full cell-level reconstruction.

This is a reproducibility archive, not a preregistration record, diagnostic product, or clinical decision tool. The locked score is a reproducible program-level readout and is not a unique gene-level diagnostic signature, a causal mechanism, or a validated prospective clinical biomarker.

## License

MIT. See `LICENSE`.

## BMC v15r11 provenance supplement (2026-12-08)

- Added `analysis/68_reconcile_core4_go4_ci_20261208.mjs`.
- Added frozen predictions, bootstrap results, GO4 reproduction assertions and run summary under `DATA/integrated_validation/core4_go4_consistency_20261208/`.
- Added `REPORTS/core4_go4_ci_reconciliation_v15r11_2026-12-08.md`.
- The manuscript and Table S34 use one patient-level bootstrap stream per cohort for both Core4 and GO4 intervals.
- Historical interval files remain unchanged for provenance.
- This release includes the Core4/GO4 interval reconciliation supplement.