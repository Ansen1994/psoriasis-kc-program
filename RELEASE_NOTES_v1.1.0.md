# v1.1.0 (2026-11-14)

- Corrected the signature selection rule: the two bulk discovery cohorts must
  agree with each other **and** with the single-cell `KC_proliferating`
  direction.
- Removed F3 (single-cell up, bulk down) and added CHI3L2 as the 15th
  up-regulated gene. The panel remains 30 genes (15 up / 15 down).
- Reran the full pipeline: held-out evaluation, state localization, robustness,
  severity, independent single-cell validation, spatial validation, bootstrap,
  permutation, gene-level concordance, reannotation, treatment response,
  head-to-head AUC, GSVA, sensitivity analysis and NNLS deconvolution.
- Updated `signature_definition.csv` to the CHI3L2 panel.
- Added scripts 41-44 (GSVA, sensitivity/BH, NNLS deconvolution).
