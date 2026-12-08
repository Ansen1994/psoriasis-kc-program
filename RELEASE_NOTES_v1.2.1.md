# v1.2.1: reproducibility release with Core4/GO4 interval reconciliation

Released 2026-12-08.

This release synchronizes the public GitHub archive with the BMC Medical Genomics submission package (`Additional file 15`) and includes the final Core4/GO4 interval reconciliation supplement.

## Included

- Locked 30-gene KC-proliferating program definition and scoring code.
- Four primary patient-paired cohorts with exact two-sided Wilcoxon tests (182 complete pairs).
- GSE201827 exploratory patient-paired audit (65 baseline pairs) reported separately from the primary hypothesis.
- Route-A, A3 platform-stratified, cell-composition, and cell-cycle partial-correlation sensitivity analyses.
- Core4/GO4 interval reconciliation using the same frozen predictions, patient-level bootstrap and cohort-specific seeds.
- Frozen comparator-signature registry used by the benchmark scripts.
- Frozen parameters, input manifests, script/output manifest, and available R session records.
- Figure-generation and refinement scripts, including the BMC three-row Figure 2 layout.

## Relationship to v1.2.0

v1.2.0 remains the public analysis baseline. v1.2.1 adds the 2026-12-08 Core4/GO4 interval reconciliation products and the comparator-signature registry, without refitting models, changing the locked genes, or adding clinical claims.

## Reporting boundary

This release is a reproducibility package. It does not establish preregistration, a unique gene-level diagnostic signature, causal mechanism, prospective clinical utility, or external diagnostic validation. Public raw GEO and MSigDB resources remain subject to their original access terms and are not redistributed.