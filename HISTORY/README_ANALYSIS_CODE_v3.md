# Historical v3 metadata (superseded)

> Retained for provenance only; superseded by `README_ANALYSIS_CODE_v1.2.1.md`. Historical journal labels and titles may reflect an earlier manuscript version and are not current submission metadata.

This file records the v3 analysis-package milestone. It adds the four-cohort patient-level effect audit and its figure pipeline to the frozen analysis package. The primary endpoint is the within-patient lesional-minus-nonlesional score difference across 182 complete patient pairs and 364 samples.

## Added in version 3

| Path | Purpose |
|---|---|
| `analysis/52_integrated_kc_patient_effect_audit.R` | Calculate cohort-specific paired effects, patient-level bootstrap intervals, direction concordance and cross-checks across four cohorts |
| `analysis/54_integrated_kc_patient_effect_figure.R` | Rebuild the patient-level effect figure and companion display tables |
| `SESSION_INFO/step2_patient_effect_audit_session_info.txt` | R session record for the patient-level effect audit |
| `REPORTS/integrated-kc-patient-effect-audit-2026-11-19.md` | Human-readable audit report and result boundaries |

## Interpretation boundary

The locked score is a reproducible but task-limited program-level readout. It is not a unique gene-level diagnostic signature, a monotonic PASI substitute, a spot-level spatially validated classifier or a causal mechanism.

## Data and release boundary

Public GEO source data, platform annotations and MSigDB resources are not redistributed. The public repository is https://github.com/Ansen1994/psoriasis-kc-program. Historical public records do not certify inclusion of the later Route-A, A3, cell-cycle or exact-test archive contents.
