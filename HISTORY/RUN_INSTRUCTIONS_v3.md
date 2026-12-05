# Run Instructions v3

## Environment

- R 4.4.2
- Node.js 24.22.3 for `benchmark_kc_program_increment.mjs`
- R packages used by the original analyses include GEOquery 2.74.0, edgeR 4.4.2, limma 3.62.2 and pROC 1.19.1
- Figure packages include ggplot2, patchwork and scales

Run commands from a project root that follows the reported repository layout, so relative paths resolve consistently.

## Required public inputs

1. Download the GEO series, platform and annotation files listed in `INPUT_DATA_MANIFEST_v3.csv`.
2. Download the MSigDB 2025.1 GO C5 and Hallmark GMT files listed in the manifest.
3. Place the locked signature at `data/signature/KC_proliferating_signature.csv`.
4. Confirm 30 unique genes: 15 up-regulated and 15 down-regulated.

Raw public data are not included in this archive.

## Three additional external cohorts

1. Run `Rscript analysis/51_old_kc_integrated_external_audit.R`.
2. Confirm 154 complete pairs and 308 samples across GSE41664, GSE6710 and GSE154200.
3. Confirm 154/154 paired changes are direction-consistent.
4. Run `Rscript analysis/52_integrated_validation_figure.R`.
5. Run `Rscript analysis/53_build_integrated_submission_tables.R`.

Frozen outcomes are GSE41664 AUC 0.997864 with 53 pairs, GSE6710 AUC 1.000000 with 13 pairs and GSE154200 AUC 0.990702 with 88 pairs.

## Four-cohort patient-level effect audit

1. Run `Rscript analysis/52_integrated_kc_patient_effect_audit.R`.
2. Confirm four cohorts, 182 complete pairs and 364 samples.
3. Confirm 182/182 direction-concordant pairs.
4. Confirm 10,000 patient-level bootstrap resamples per cohort with fixed seeds.
5. Confirm that absolute score differences are summarized within cohort and are not pooled.
6. Run `Rscript analysis/54_integrated_kc_patient_effect_figure.R`.

The cohort-specific median differences are 4.647 for GSE14905, 4.024 for GSE41664, 2.464 for GSE6710 and 2.817 for GSE154200. These values use different score scales and should not be interpreted as a pooled absolute effect.

## Incremental workflow

1. Run `node analysis/benchmark_kc_program_increment.mjs`.
2. Confirm 182 complete pairs and 364 samples across four cohorts.
3. Confirm eight model comparisons and zero convergence failures.
4. Confirm 2000 patient-level bootstrap replicates.
5. Run `Rscript analysis/plot_kc_program_increment.R`.

The prespecified minimum meaningful increment is Delta AUC 0.03. Supported comparisons require a 95% CI lower bound at least 0.03; not-supported comparisons require an upper bound below 0.03; all others are uncertain.

## Frozen increment outcomes

- GSE14905 Core4: Delta AUC 0.386480 (95% CI 0.198948 to 0.574011), supported.
- GSE14905 GO4: Delta AUC 0.317602 (95% CI 0.161958 to 0.478316), supported.
- GSE41664 Core4: Delta AUC 0.164115 (95% CI 0.073683 to 0.265584), supported.
- GSE41664 GO4: Delta AUC 0.206479 (95% CI 0.134567 to 0.279824), supported.
- GSE6710 Core4 and GO4: Delta AUC 0.000000; AUC ceiling, not evaluable as positive evidence.
- GSE154200 Core4: Delta AUC 0.002970 (95% CI -0.000129 to 0.007619), not supported.
- GSE154200 GO4: Delta AUC 0.019370 (95% CI 0.007619 to 0.033578), uncertain.

## Notes

The paired endpoint is lesional minus nonlesional within patient. The analysis does not test healthy-control diagnosis, severity prediction, treatment-response prediction or prospective clinical utility.
