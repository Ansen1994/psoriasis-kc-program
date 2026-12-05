# Route A A3 deviation record

- Date: 2026-11-24
- Parent amendment: `docs/route-a-a3-cohort-platform-specificity-amendment-2026-11-24.md`
- Parent amendment SHA256: `1A2319B073E0B744E060F7E3877A8493A0EF8343B6A888EB7CAD09833644A825`
- Implementation freeze: `docs/route-a-a3-implementation-freeze-2026-11-24.md`
- Implementation freeze SHA256: `AFC4804152483FE31AE2C3B127A23A8E0E57EAB4221BA98720550565909C04AE`

## Deviation 1: AD scoring transform

- Observed after initial A3 completion.
- The frozen amendment specified within-AD-cohort gene-wise z-scoring before the directional score.
- The first implementation directly averaged logCPM values without gene-wise z-scoring.
- Correction: restricted to the 54 AD samples, gene-wise means and sample SDs were estimated; zero or non-finite SDs were set to 1; genes were z-scored and the up-minus-down score was recalculated.
- The correction was made without changing genes, directions, weights, GO4 definitions, model, lambda, endpoint, bootstrap count, seeds or status threshold.
- Superseded output is archived at `data/route_a_a3_cohort_platform_specificity_2026-11-24/superseded_pre_zscore_correction_2026-11-24/` and is excluded from all final results.
- Post-correction AD all-pairs Delta AUC: `0.053497942386831254`; 95% CI `-0.002743484224965731` to `0.10699588477366262`; status `uncertain`.
- Post-correction AD acute sensitivity Delta AUC: `0.024943310657596363`; 95% CI `-0.013605442176870763` to `0.07482993197278909`; status `uncertain`.

## Deviation 2: AD prediction identifier

- The initial AD prediction table concatenated main and acute-sensitivity predictions without an `analysis_set` column.
- Correction: every prediction row now carries `analysis_set`; the final table has 54 all-pairs rows and 42 acute-sensitivity rows, uniquely identified by `analysis_set + patient_id + gsm`.
- No model or endpoint was changed.

## Decision impact

Neither correction changes the A3 route decision. Supported status remains confined to two GPL570 cohorts; independent patient-source and RNA-seq cohorts remain uncertain; GSE6710 remains an AUC ceiling; AD remains uncertain and is not an independent patient source.
