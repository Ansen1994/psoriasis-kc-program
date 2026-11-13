# Single-cell-informed keratinocyte state remodeling and a 30-gene KC-proliferating program score in psoriasis

Analysis code accompanying the manuscript submitted to *Clinical, Cosmetic and Investigational Dermatology*.

## Data sources (public)

GSE228421 (single-cell discovery), GSE13355 and GSE30999 (discovery bulk),
GSE14905 (held-out bulk), GSE173706 (independent single-cell validation),
GSE202011 (spatial validation), GSE78097 (severity boundary), GSE212476
(IL-17A treatment cohort).

Download the processed matrices from NCBI GEO into `sources/raw/<GSE>/`.

## Environment

- R 4.4.2
- Seurat 5.3.0, harmony, edgeR, limma, pROC, GEOquery, data.table, ggplot2, patchwork, png

## Script order

| Script | Purpose |
|---|---|
| 01-16 | feasibility, cohort metadata, bulk differential expression |
| 17-22 | GSE228421 single-cell processing, annotation, KC states, DC subset |
| 23 | 30-gene signature locked on GSE13355 + GSE30999 only |
| 24-26 | state localization, robustness, Figure 3 |
| 27-31 | Figures 1-2, severity boundary, GSE173706 validation |
| 32-36 | spatial validation, permutation, gene-level concordance |
| 37 | GSE173706 de novo KC-state reannotation (Figure S10) |
| 38 | GSE212476 treatment response (Figure S11) |
| 39-40 | head-to-head AUC comparison (Figure S12) |

## Signature

`signature_definition.csv` contains the locked 30 genes (15 up, 15 down),
their direction, weight, single-cell median log2FC, and supporting cohorts.

## License

MIT (see LICENSE).
