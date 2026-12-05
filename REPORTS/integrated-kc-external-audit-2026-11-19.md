# Integrated KC Program: Three-Cohort External Audit

- Date: 2026-11-19
- Status: frozen evidence for the integrated manuscript
- Analysis script: `analysis/51_old_kc_integrated_external_audit.R`
- Script SHA256: `FB54EDA8F08F2B19165C715C5B6A036BECDD743B4BBB2AD37E099AC2599258FC`
- Signature file: `data/signature/KC_proliferating_signature.csv`
- Signature SHA256: `EB4AF778144E53F510A5474C2FF59C104BCD739A38B0A601F3377248B76CFFF2`

## Purpose

This audit re-evaluated the locked 30-gene keratinocyte (KC) program score in three additional paired lesional/nonlesional cohorts. It did not reselect genes, alter the historical package, or change the discovery analysis. The objective was to determine whether the program-level readout reproduced directionally across independent patient sets and whether the result depended on any single gene.

The audit supports a program-level reproducibility claim. It does not establish a unique gene-level diagnostic signature, superiority over simpler KC or inflammatory scores, or clinical diagnostic utility.

## Cohort roles and scoring

| Cohort | Role | Scoring specification | Samples | Pairs |
|---|---|---|---:|---:|
| GSE41664 | Primary frozen-parameter evaluation | log2(pmax(intensity,1)); GSE13355 frozen means and standard deviations | 106 | 53 |
| GSE6710 | Cohort-internal evaluation | log2(pmax(intensity,1)); cohort gene-wise z-score | 26 | 13 |
| GSE154200 | Independent RNA-sequencing evaluation | edgeR TMM log-CPM with prior count 2; cohort gene-wise z-score | 176 | 88 |

The primary endpoint was lesional minus nonlesional score within patient. GSE41664 used parameters frozen from GSE13355. GSE6710 and GSE154200 required cohort-internal standardization because their platforms and preprocessing differed. No gene was selected or weighted using any of the three evaluation cohorts.

## Primary results

| Cohort | Genes used | AUC (95% CI) | Pairs in expected direction | Median paired difference | Paired Wilcoxon P |
|---|---:|---|---:|---:|---:|
| GSE41664 | 30 | 0.997864 (0.994094-1.000000) | 53/53 | 4.023788 | 2.456e-10 |
| GSE6710 | 26 | 1.000000 (1.000000-1.000000) | 13/13 | 2.464348 | 1.662e-3 |
| GSE154200 | 30 | 0.990702 (0.979188-1.000000) | 88/88 | 2.817406 | 3.797e-16 |

Across the three cohorts, 154/154 complete patient pairs changed in the expected direction. The total analyzed sample count was 308.

## Platform and scoring sensitivities

- GSE41664 under cohort-internal z-scoring: AUC 0.998576.
- GSE6710 under frozen GSE13355 parameters: AUC 1.000000 for the 26 available genes.
- GSE6710 lacked `SAA2`, `ST6GALNAC1`, `ANKRD33B`, and `PKIB`.
- The 26 genes shared by all three cohorts produced AUCs of 0.997508, 1.000000, and 0.990961 in GSE41664, GSE6710, and GSE154200, respectively.
- Leave-one-gene sensitivity ranges were 0.996440-0.997864 in GSE41664, 1.000000-1.000000 in GSE6710, and 0.989411-0.992510 in GSE154200.

The file `data/integrated_validation/missing_gene_sensitivity.csv` contains leave-one-gene-out results despite its legacy filename. The manuscript must describe the analysis as leave-one-gene sensitivity, not as missing-gene sensitivity.

## Interpretation boundaries

1. The near-perfect discrimination mostly reflects the strong tissue contrast between lesional and nonlesional skin. It is not evidence of clinical diagnostic accuracy in an undifferentiated population.
2. GSE6710 has only 13 pairs and reached the AUC ceiling. It cannot distinguish the panel from other lesion-associated programs.
3. GSE154200 provides the largest paired evaluation, but its cohort-internal z-score cannot be compared numerically with the frozen-parameter score or the treatment-response absolute scores.
4. Directional concordance across cohorts does not prove that the 30 genes are independent, reproducible biomarkers.
5. The audit does not compare the panel against all possible KC, inflammatory, interferon-gamma, or proliferation baselines. It therefore cannot support superiority or uniqueness.
6. No new sequencing data or samples were generated. All evidence comes from de-identified public data.

## Reproduction check

The run manifest records `run_status=completed`, 30 signature genes, the primary scoring method for each cohort, the paired endpoint, and package versions (`GEOquery` 2.74.0, `edgeR` 4.4.2, `pROC` 1.19.1). The session record is stored in `data/integrated_validation/audit_session_info.txt`.

## Code-archive status

The historical integrated manuscript's code DOI describes the earlier repository snapshot and does not establish that script 51 is present in that archived version. The new script must not be described as archived under the old DOI until a new release has been created and checked. Code archival remains `HOLD` pending author authorization.

