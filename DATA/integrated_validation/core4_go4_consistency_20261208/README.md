# Core4/GO4 consistency repair (2026-12-08)

This analysis does not refit any model. It joins the frozen Core4 out-of-fold predictions to the A1 frozen GO4 predictions, then applies one patient-level bootstrap stream per cohort using the exact A1 seed. Before accepting Core4, the script requires the GO4 point estimate and 95% interval to reproduce A1 to six decimal places for all four cohorts.

Outputs:

- `core4_go4_bootstrap_results.csv`: harmonized Core4 and GO4 point estimates, intervals, and support calls.
- `go4_reproduction_assertions.csv`: exact A1 reproduction gate.
- `core4_go4_patient_predictions.csv`: frozen predictions used in the bootstrap.
- `run_summary.json`: method, input SHA-256, seeds, and results.

This repairs interval provenance only; it does not replace the primary A1 GO4 analysis or create new clinical claims.
