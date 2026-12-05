# Route A A3 implementation freeze

- Date: 2026-11-24
- Status: FROZEN_BEFORE_A3_OUTCOME_CALCULATION
- Parent amendment: `docs/route-a-a3-cohort-platform-specificity-amendment-2026-11-24.md`
- SHA256 of parent amendment: `1A2319B073E0B744E060F7E3877A8493A0EF8343B6A888EB7CAD09833644A825`

This note clarifies implementation before any A3 outcome calculation.

1. Frozen patient-level predictions are used for all psoriasis cohorts. A1 supplies GSE14905, GSE41664, GSE6710 and GSE154200; the existing external analyses supply GSE121212 PSO and GSE201827. No A1 model is refitted.
2. Leave-one-cohort-out summaries are descriptive influence summaries over independently fitted cohort predictions. They do not represent a jointly trained cross-cohort model.
3. For a descriptive pooled summary, cohort Delta AUC values are weighted by the number of complete paired patients. Pooled AUC values are not calculated. This restriction prevents mixing model probabilities with different scales.
4. Status is counted by cohort, not weighted. GSE6710 remains `not_evaluable_auc_ceiling` and is never classified as negative.
5. AD uses only GSE121212 AD, 27 complete lesional/chronic-lesional versus patient-matched nonlesional pairs. Its program coverage is based on measured program genes; the frozen gene-level coverage threshold is 80%.
6. AD uses the same nonnegative ridge logistic model, lambda 1, leave-one-patient-out, within-fold standardization, program directions/weights, GO4 definitions and Delta AUC threshold as the psoriasis analyses.
7. AD main analysis combines 21 acute lesional and 6 chronic lesional patients. The prespecified sensitivity analysis uses only the 21 acute patients.
8. AD program coverage is computed as 29/30 = 96.67%, above the 80% threshold. Missing CCL27 is not imputed.
9. A3 status is a benchmark result only. It does not establish diagnostic utility, mechanism, causality, a unique biomarker or independent cross-platform validation.
10. No queue, signature, weight, feature, threshold or endpoint may change after seeing A3 results.

The A3 implementation is `analysis/61_route_a_a3_cohort_platform_specificity.mjs`, with AD preprocessing from `analysis/60_prepare_gse121212_ad_route_a.R`.
