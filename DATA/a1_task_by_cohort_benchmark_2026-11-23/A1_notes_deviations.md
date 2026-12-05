# A1 unified task-by-cohort benchmark: notes and deviations

Generated: 2026-11-23T12:28:00.694Z

## Prespecified comparison

- Endpoint: lesional versus patient-matched nonlesional skin.
- Unit: patient; leave-one-patient-out cross-validation keeps both samples of a patient together.
- Comparators: current 30-gene KC_program plus eight public signatures (RRDS, RiboSisRG, TRGS, IMscore, Ferroptosis8, Apoptosis5, m6A10, PLOS14).
- Shared baseline: GO4 = KC_pathway + Inflammatory + IFN_gamma + Proliferation.
- Increment: AUC(signature + shared GO4) - AUC(shared GO4).
- Support threshold: bootstrap 95% lower bound for Delta AUC >= 0.03.
- Coverage threshold: >= 80% of prespecified signature genes must be available.
- AUC ceiling: shared GO4 baseline AUC >= 0.999999 is not evaluable for incremental discrimination.

## Important deviations and interpretation limits

1. Previous program and public-signature analyses produced different GO4 baseline AUC values for GSE41664 (0.789249 versus 0.846209). A1 therefore refits one shared GO4 baseline, one model specification and one patient-level bootstrap for every comparator. Old Delta AUC values are not spliced into A1.
2. GSE14905 public-signature scores were recomputed from the raw series matrix and GPL570 annotation because no precomputed public-signature score table was available.
3. GSE41664 IMscore and Ferroptosis8 originate from models developed in GSE41662, a subseries of GSE41664. Their cells are retained but must not be described as fully independent validation.
4. GSE6710 has a GO4 baseline at the AUC ceiling for all comparators; every GSE6710 cell is therefore marked not evaluable rather than interpreted as a negative result.
5. Incomplete-coverage cells remain in the benchmark but are marked not evaluable if coverage is below 80%; complete gene-level coverage is reported separately.
6. A1 does not establish diagnostic accuracy, PASI substitution, spatial colocalization, causal mechanism or clinical utility. It tests incremental discrimination only.
7. No cross-cohort average AUC or pooled absolute score difference is computed.

## Operational checks

- 36/36 direct metric rows written.
- 3276/3,276 patient-prediction rows written.
- Total non-converged folds: 0.
- GSE6710 all cells at AUC ceiling: yes.
