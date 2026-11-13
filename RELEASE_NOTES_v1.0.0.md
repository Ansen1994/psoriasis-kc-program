# v1.0.0 — Analysis code for the psoriasis KC-proliferating program manuscript

First public release accompanying the manuscript:

> Single-cell-informed keratinocyte state remodeling and a 30-gene transcriptomic signature in psoriasis

## Contents

- Single-cell annotation and KC-state definitions (scripts 17–22)
- 30-gene signature locked on GSE13355 + GSE30999 only (script 23)
- Held-out evaluation, bootstrap and permutation (scripts 24–26, 33–34)
- Independent single-cell and spatial validation (scripts 31–32, 35, 37)
- Treatment-response analysis in GSE212476 (script 38)
- Head-to-head AUC comparison against TGM1, TCN1 and UBE2T (script 40)

## Data

Public data are not redistributed. Download the processed matrices from NCBI GEO:

- GSE228421 (single-cell discovery)
- GSE13355, GSE30999 (discovery bulk)
- GSE14905 (held-out bulk)
- GSE173706 (independent single-cell validation)
- GSE202011 (spatial validation)
- GSE78097 (severity boundary)
- GSE212476 (IL-17A treatment cohort)

Place them under `sources/raw/<GSE>/` before running the scripts.

## Environment

R 4.4.2; Seurat 5.3.0, harmony, edgeR, limma, pROC, GEOquery, data.table, ggplot2, patchwork, png.

## License

MIT. See `LICENSE`.
