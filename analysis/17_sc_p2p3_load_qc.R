# P2/P3 V1 baseline lesion/nonlesion: load, QC, doublet removal.
# Mirrors analysis/10_sc_p1_pilot.R exactly so the three patients are comparable.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Matrix); library(Seurat); library(SingleCellExperiment)
  library(scDblFinder); library(BiocParallel)
})
set.seed(20261112)
raw_gse  <- file.path('sources', 'raw', 'GSE228421')
out_data <- file.path('data', 'singlecell')
derived  <- file.path('data', 'derived')
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)
dir.create(derived,  recursive = TRUE, showWarnings = FALSE)

samples <- data.frame(
  gsm       = c('GSM7120453','GSM7120454','GSM7120457','GSM7120458'),
  sample    = c('P2_L','P2_NL','P3_L','P3_NL'),
  patient   = c('P2','P2','P3','P3'),
  condition = c('Lesion','Nonlesion','Lesion','Nonlesion'),
  stem      = c('GSM7120453_P2_V1_L','GSM7120454_P2_V1_NL',
                'GSM7120457_P3_V1_L','GSM7120458_P3_V1_NL'),
  stringsAsFactors = FALSE
)

load_filtered <- function(info) {
  gdir <- file.path(raw_gse, info$gsm)
  cat('\nLoading', info$sample, '...\n')
  con <- gzfile(file.path(gdir, paste0(info$stem, '.matrix.mtx.gz')), 'rt')
  m <- readMM(con); close(con)
  m <- as(m, 'CsparseMatrix')
  feat <- read.delim(gzfile(file.path(gdir, paste0(info$stem, '.features.tsv.gz'))),
                     header = FALSE, stringsAsFactors = FALSE)
  stopifnot(nrow(m) == nrow(feat))
  n_feat_raw  <- diff(m@p)
  n_count_raw <- Matrix::colSums(m)
  raw_cells <- ncol(m)
  keep <- which(n_feat_raw >= 500 & n_feat_raw <= 8000 & n_count_raw >= 500)
  m <- m[, keep, drop = FALSE]
  rownames(m) <- make.unique(feat$V2)
  colnames(m) <- paste0(info$sample, '_', keep)
  obj <- CreateSeuratObject(counts = m, project = info$sample, assay = 'RNA',
                            min.cells = 3, min.features = 200)
  obj$sample <- info$sample; obj$patient <- info$patient; obj$condition <- info$condition
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = '^MT-', assay = 'RNA')
  after_prefilter <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA >= 500 & nFeature_RNA <= 8000 & percent.mt <= 20)
  rm(m); gc()

  cat('Doublet detection for', info$sample, '...\n')
  sce <- SingleCellExperiment(list(counts = GetAssayData(obj, assay = 'RNA', layer = 'counts')))
  sce <- scDblFinder(sce, verbose = FALSE, BPPARAM = SerialParam())
  obj$doublet_class <- as.character(sce$scDblFinder.class)
  obj$doublet_score <- as.numeric(sce$scDblFinder.score)
  n_doublet <- sum(obj$doublet_class == 'doublet', na.rm = TRUE)
  cat('raw barcodes:', raw_cells, '; after gene/count prefilter:', after_prefilter,
      '; after MT/feature QC:', ncol(obj), '; doublets:', n_doublet, '\n')
  obj <- subset(obj, subset = doublet_class == 'singlet')

  qc <- data.frame(
    gsm = info$gsm, sample = info$sample, patient = info$patient, condition = info$condition,
    raw_barcodes = raw_cells,
    cells_after_prefilter = after_prefilter,
    cells_before_doublet = ncol(obj) + n_doublet,
    doublets_removed = n_doublet,
    doublet_rate = round(n_doublet / (ncol(obj) + n_doublet), 4),
    cells_retained = ncol(obj),
    median_nFeature = median(obj$nFeature_RNA),
    median_nCount = median(obj$nCount_RNA),
    median_percent_mt = round(median(obj$percent.mt), 3),
    stringsAsFactors = FALSE
  )
  list(obj = obj, qc = qc)
}

res <- lapply(seq_len(nrow(samples)), function(i) load_filtered(samples[i, ]))
names(res) <- samples$sample
qc <- do.call(rbind, lapply(res, `[[`, 'qc'))
write.csv(qc, file.path(out_data, 'P2P3_qc_summary.csv'), row.names = FALSE)
cat('\nQC summary:\n'); print(qc)

objs <- lapply(res, `[[`, 'obj')
for (nm in names(objs)) saveRDS(objs[[nm]], file.path(derived, paste0('GSE228421_', nm, '_qc.rds')))
obj <- merge(objs[[1]], y = objs[-1], add.cell.ids = names(objs), project = 'GSE228421_P2P3')
obj <- JoinLayers(obj)
saveRDS(obj, file.path(derived, 'GSE228421_P2P3_qc.rds'))
cat('\nMerged cells:', ncol(obj), '\n')
print(table(obj$sample))
cat('DONE\n')
