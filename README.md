# Single-cell-informed keratinocyte state remodeling and a 30-gene KC-proliferating program score in psoriasis

Analysis code accompanying the manuscript submitted to *Scientific Reports*.

Version 1.1.1 (2026-11-15): the locked panel uses **CHI3L2** instead of F3.
The selection rule now requires the bulk direction to be concordant with the
single-cell direction; F3 was excluded because it was up in the single-cell
state but down in all three bulk cohorts. The full pipeline was rerun, and the
two-cohort-locked 30-gene score has 15 up and 15 down genes.

Version 1.1.1 adds the missing-gene sensitivity analysis (script 49), the exact
R/package environment record (script 50 and `sessionInfo_analysis_environment.txt`),
and revised Figure 3 legends. The scientific 30-gene panel is unchanged from 1.1.0.

## Data sources (public)

GSE228421 (single-cell discovery), GSE13355 and GSE30999 (discovery bulk),
GSE14905 (held-out bulk), GSE173706 (independent single-cell validation),
GSE202011 (spatial validation), GSE78097 (severity boundary), GSE212476
(IL-17A treatment cohort).

Download the processed matrices from NCBI GEO into `sources/raw/<GSE>/`.

## Environment

- R 4.4.2
- Seurat 5.3.0/SeuratObject 5.1.0, Harmony 1.2.3, edgeR 4.4.2, limma 3.62.2
- pROC 1.19.1, GEOquery 2.74.0, GSVA 2.0.7, rhdf5 2.50.2, nnls 1.6
- ggplot2 4.0.3, patchwork 1.3.0, data.table 1.16.4
- The complete environment record is in `sessionInfo_analysis_environment.txt`.

## Script order

| Script | Purpose |
|---|---|
| 01-16 | feasibility, cohort metadata, bulk differential expression |
| 17-22 | GSE228421 single-cell processing, annotation, KC states, DC subset |
| 23 | 30-gene signature locked on GSE13355 + GSE30999, with single-cell direction concordance |
| 24-26 | state localization, robustness, Figure 3 |
| 27-31 | Figures 1-2, severity boundary, GSE173706 validation |
| 32-36 | spatial validation, permutation, gene-level concordance |
| 37 | GSE173706 de novo KC-state reannotation (Figure S10) |
| 38 | GSE212476 treatment response (Figure 4) |
| 40 | head-to-head AUC comparison (Figure S11) |
| 41 | GSVA Hallmark correlation (Figure S12) |
| 42 | relaxed-rule sensitivity and BH correction |
| 43-44 | deconvolution (NNLS; Figure S13) |
| 49 | 30-gene versus GSE212476-compatible 26-gene sensitivity analysis |
| 50 | capture the exact R and package environment |

## Signature

`signature_definition.csv` contains the locked 30 genes (15 up, 15 down),
their direction, weight, single-cell median log2FC, and supporting cohorts.
The up-regulated genes include CHI3L2; F3 is not in the locked panel.

## License

MIT (see LICENSE).
