options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
  library(ggplot2)
  library(patchwork)
})

set.seed(20261112)
root <- '.'
raw_gse <- file.path(root, 'sources', 'raw', 'GSE228421')
out_data <- file.path(root, 'data', 'singlecell')
derived <- file.path(root, 'data', 'derived')
out_fig <- file.path(root, 'artifacts', 'singlecell')
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)
dir.create(derived, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

samples <- data.frame(
  gsm = c('GSM7120449','GSM7120450'),
  sample = c('P1_L','P1_NL'),
  patient = c('P1','P1'),
  condition = c('Lesion','Nonlesion'),
  stem = c('GSM7120449_P1_V1_L','GSM7120450_P1_V1_NL'),
  stringsAsFactors = FALSE
)

load_filtered <- function(info) {
  gdir <- file.path(raw_gse, info$gsm)
  cat('\nLoading', info$sample, '...\n')
  con <- gzfile(file.path(gdir, paste0(info$stem, '.matrix.mtx.gz')), 'rt')
  m <- readMM(con)
  close(con)
  m <- as(m, 'CsparseMatrix')
  feat <- read.delim(gzfile(file.path(gdir, paste0(info$stem, '.features.tsv.gz'))),
                     header = FALSE, stringsAsFactors = FALSE)
  stopifnot(nrow(m) == nrow(feat))
  nFeature_raw <- diff(m@p)
  nCount_raw <- Matrix::colSums(m)
  keep <- which(nFeature_raw >= 500 & nFeature_raw <= 8000 & nCount_raw >= 500)
  m <- m[, keep, drop = FALSE]
  rownames(m) <- make.unique(feat$V2)
  colnames(m) <- paste0(info$sample, '_', keep)
  obj <- CreateSeuratObject(counts = m, project = info$sample, assay = 'RNA',
                            min.cells = 3, min.features = 200)
  obj$sample <- info$sample
  obj$patient <- info$patient
  obj$condition <- info$condition
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = '^MT-', assay = 'RNA')
  obj <- subset(obj, subset = nFeature_RNA >= 500 & nFeature_RNA <= 8000 & percent.mt <= 20)
  rm(m); gc()

  cat('Doublet detection for', info$sample, '...\n')
  sce <- SingleCellExperiment(list(counts = GetAssayData(obj, assay = 'RNA', layer = 'counts')))
  sce <- scDblFinder(sce, verbose = FALSE, BPPARAM = SerialParam())
  obj$doublet_class <- as.character(sce$scDblFinder.class)
  obj$doublet_score <- as.numeric(sce$scDblFinder.score)
  cat('Cells after QC:', ncol(obj), '; doublets:', sum(obj$doublet_class == 'doublet', na.rm=TRUE), '\n')
  obj <- subset(obj, subset = doublet_class == 'singlet')
  obj
}

objs <- lapply(seq_len(nrow(samples)), function(i) load_filtered(samples[i, ]))
names(objs) <- samples$sample
obj <- merge(objs[[1]], y = objs[-1], add.cell.ids = names(objs), project = 'GSE228421_P1')
obj <- JoinLayers(obj)

qc <- data.frame(
  sample = samples$sample,
  cells_before_doublet = sapply(objs, ncol),
  median_nFeature = sapply(objs, function(x) median(x$nFeature_RNA)),
  median_nCount = sapply(objs, function(x) median(x$nCount_RNA)),
  median_percent_mt = sapply(objs, function(x) median(x$percent.mt)),
  doublet_rate = NA_real_,
  doublets_removed = NA_integer_,
  cells_retained = sapply(objs, ncol)
)
write.csv(qc, file.path(out_data, 'P1_qc_summary.csv'), row.names = FALSE)

cat('\nClustering major populations...\n')
obj <- NormalizeData(obj, normalization.method = 'LogNormalize', scale.factor = 10000, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = 'vst', nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.6, verbose = FALSE, random.seed = 20261112)
obj <- RunUMAP(obj, dims = 1:30, seed.use = 20261112, verbose = FALSE)

major_markers <- list(
  Keratinocyte = c('KRT5','KRT14','KRT1','KRT10','KRT6A','KRT16','KRT17','KRTDAP','DMKN'),
  Fibroblast = c('COL1A1','COL1A2','COL3A1','DCN','LUM','PDGFRA','COL6A1'),
  Endothelial = c('PECAM1','VWF','CDH5','KDR','EGFL7'),
  Lymphatic_endothelial = c('LYVE1','PROX1','CCL21','PDPN','FLT4'),
  T_NK = c('CD3D','CD3E','TRAC','IL7R','NKG7','GNLY','KLRD1'),
  Myeloid = c('LYZ','CD68','CD14','FCGR3A','HLA-DRA','C1QA','C1QB','ITGAX'),
  B_Plasma = c('MS4A1','CD79A','MZB1','JCHAIN','IGKC'),
  Mast = c('TPSAB1','TPSB2','CPA3','KIT','MS4A2'),
  Pericyte_SMC = c('ACTA2','RGS5','MYH11','TAGLN','NOTCH3'),
  Melanocyte = c('PMEL','MLANA','TYR','DCT','MITF')
)

annotate_from_markers <- function(object, marker_sets, cluster_col) {
  genes <- intersect(unique(unlist(marker_sets)), rownames(object))
  avg <- AverageExpression(object, assays = 'RNA', features = genes,
                           group.by = cluster_col, layer = 'data')$RNA
  avg <- as.matrix(avg)
  score_mat <- matrix(NA_real_, nrow = ncol(avg), ncol = length(marker_sets),
                      dimnames = list(colnames(avg), names(marker_sets)))
  for (nm in names(marker_sets)) {
    use <- intersect(marker_sets[[nm]], rownames(avg))
    if (length(use) < 2) next
    z <- t(scale(t(avg[use, , drop = FALSE])))
    z[!is.finite(z)] <- 0
    score_mat[, nm] <- colMeans(z, na.rm = TRUE)
  }
  lab <- colnames(score_mat)[max.col(score_mat, ties.method = 'first')]
  top_score <- apply(score_mat, 1, max, na.rm = TRUE)
  second_score <- apply(score_mat, 1, function(z) sort(z, decreasing = TRUE)[2])
  unclear <- !is.finite(top_score) | top_score < 0.5 | (top_score - second_score) < 0.15
  lab[unclear] <- 'Unclear'
  map <- data.frame(cluster = rownames(score_mat), label = lab,
                    top_score = top_score, margin = top_score - second_score,
                    score_mat, check.names = FALSE)
  map$cluster_raw <- sub('^[A-Za-z]+', '', map$cluster)
  list(map = map, scores = score_mat)
}

ann <- annotate_from_markers(obj, major_markers, 'seurat_clusters')
obj$major_cell_type <- ann$map$label[match(as.character(obj$seurat_clusters), ann$map$cluster_raw)]
obj$major_cell_type <- factor(obj$major_cell_type)
write.csv(ann$map, file.path(out_data, 'P1_major_cluster_annotation.csv'), row.names = FALSE)
cat('Major cell type counts:
'); print(table(obj$major_cell_type))

major_counts <- table(obj$major_cell_type)
major_keep <- names(major_counts)[major_counts >= 20]
if (length(major_keep) < 2) stop('Fewer than two major cell types with >=20 cells')
obj_test <- subset(obj, subset = major_cell_type %in% major_keep)
Idents(obj_test) <- 'major_cell_type'
major_markers_export <- FindAllMarkers(obj_test, assay = 'RNA', group.by = 'major_cell_type',
                                       only.pos = TRUE, min.pct = 0.25,
                                       logfc.threshold = 0.5, verbose = FALSE)
write.csv(major_markers_export, file.path(out_data, 'P1_major_celltype_markers.csv'), row.names = FALSE)
rm(obj_test); gc()
saveRDS(obj, file.path(derived, 'GSE228421_P1_major_checkpoint.rds'))

p_major <- DimPlot(obj, group.by = 'major_cell_type', label = TRUE, repel = TRUE, pt.size = 0.35) +
  ggtitle('P1 major cell types') + theme(legend.position = 'none')
p_cluster <- DimPlot(obj, group.by = 'seurat_clusters', label = TRUE, repel = TRUE, pt.size = 0.35) +
  ggtitle('P1 clusters') + theme(legend.position = 'none')
p_qc_list <- VlnPlot(obj, features = c('nFeature_RNA','nCount_RNA','percent.mt'),
                     group.by = 'sample', pt.size = 0, combine = FALSE)
p_qc <- patchwork::wrap_plots(p_qc_list)
ggsave(file.path(out_fig, '01_P1_major_UMAP.png'), p_major, width = 7, height = 6, dpi = 160)
ggsave(file.path(out_fig, '02_P1_clusters_UMAP.png'), p_cluster, width = 7, height = 6, dpi = 160)
ggsave(file.path(out_fig, '03_P1_QC.png'), p_qc, width = 9, height = 7, dpi = 160)
pdf(file.path(out_fig, '01_P1_major_UMAP.pdf'), width = 7, height = 6); print(p_major); dev.off()
pdf(file.path(out_fig, '02_P1_clusters_UMAP.pdf'), width = 7, height = 6); print(p_cluster); dev.off()
pdf(file.path(out_fig, '03_P1_QC.pdf'), width = 9, height = 7); print(p_qc); dev.off()

major_prop <- as.data.frame(prop.table(table(obj$major_cell_type, obj$sample), margin = 2))
colnames(major_prop) <- c('cell_type','sample','proportion')
write.csv(major_prop, file.path(out_data, 'P1_major_celltype_proportions.csv'), row.names = FALSE)

cat('\nSubclustering keratinocytes...\n')
kc <- subset(obj, subset = major_cell_type == 'Keratinocyte')
kc <- NormalizeData(kc, verbose = FALSE)
kc <- FindVariableFeatures(kc, selection.method = 'vst', nfeatures = 2000, verbose = FALSE)
kc <- ScaleData(kc, features = VariableFeatures(kc), verbose = FALSE)
kc <- RunPCA(kc, features = VariableFeatures(kc), npcs = 30, verbose = FALSE)
kc <- FindNeighbors(kc, dims = 1:30, verbose = FALSE)
kc <- FindClusters(kc, resolution = 0.6, verbose = FALSE, random.seed = 20261113)
kc <- RunUMAP(kc, dims = 1:30, seed.use = 20261113, verbose = FALSE)

kc_markers <- list(
  KC_basal = c('KRT5','KRT14','KRT15','COL17A1','ITGB4','TP63'),
  KC_spinous = c('KRT1','KRT10','KRTDAP','DMKN','KRT77'),
  KC_granular = c('FLG','FLG2','LOR','IVL','CDSN','SPRR1A','SPRR2D'),
  KC_hyperproliferative = c('KRT6A','KRT6B','KRT16','KRT17','S100A7','S100A8','S100A9','SERPINB3','SERPINB4'),
  KC_inflammatory = c('CXCL9','CXCL10','CXCL11','CCL20','IFI27','ISG15','MX1','OAS1','STAT1'),
  KC_hairfollicle = c('KRT7','KRT19','KRT81','KRT71','SOX9','KRT15','KRT6B')
)
kc_ann <- annotate_from_markers(kc, kc_markers, 'seurat_clusters')
kc$kc_state <- kc_ann$map$label[match(as.character(kc$seurat_clusters), kc_ann$map$cluster_raw)]
kc$kc_state <- factor(kc$kc_state)
write.csv(kc_ann$map, file.path(out_data, 'P1_KC_cluster_annotation.csv'), row.names = FALSE)
saveRDS(kc, file.path(derived, 'GSE228421_P1_KC_checkpoint.rds'))
cat('KC state counts:
'); print(table(kc$kc_state))

kc_counts <- table(kc$kc_state)
kc_keep <- names(kc_counts)[kc_counts >= 20]
if (length(kc_keep) < 2) stop('Fewer than two keratinocyte states with >=20 cells')
kc_test <- subset(kc, subset = kc_state %in% kc_keep)
Idents(kc_test) <- 'kc_state'
kc_markers_export <- FindAllMarkers(kc_test, assay = 'RNA', group.by = 'kc_state',
                                    only.pos = TRUE, min.pct = 0.25,
                                    logfc.threshold = 0.5, verbose = FALSE)
write.csv(kc_markers_export, file.path(out_data, 'P1_KC_state_markers.csv'), row.names = FALSE)
rm(kc_test); gc()

kc_prop <- as.data.frame(prop.table(table(kc$kc_state, kc$sample), margin = 2))
colnames(kc_prop) <- c('kc_state','sample','proportion')
write.csv(kc_prop, file.path(out_data, 'P1_KC_state_proportions.csv'), row.names = FALSE)

p_kc <- DimPlot(kc, group.by = 'kc_state', label = TRUE, repel = TRUE, pt.size = 0.45) +
  ggtitle('P1 keratinocyte states') + theme(legend.position = 'none')
p_kc_cluster <- DimPlot(kc, group.by = 'seurat_clusters', label = TRUE, repel = TRUE, pt.size = 0.45) +
  ggtitle('P1 keratinocyte clusters') + theme(legend.position = 'none')
ggsave(file.path(out_fig, '04_P1_KC_state_UMAP.png'), p_kc, width = 7, height = 6, dpi = 160)
ggsave(file.path(out_fig, '05_P1_KC_clusters_UMAP.png'), p_kc_cluster, width = 7, height = 6, dpi = 160)
pdf(file.path(out_fig, '04_P1_KC_state_UMAP.pdf'), width = 7, height = 6); print(p_kc); dev.off()
pdf(file.path(out_fig, '05_P1_KC_clusters_UMAP.pdf'), width = 7, height = 6); print(p_kc_cluster); dev.off()

meta <- obj@meta.data[, c('orig.ident','sample','patient','condition','nCount_RNA','nFeature_RNA',
                          'percent.mt','doublet_class','doublet_score','seurat_clusters','major_cell_type')]
write.csv(meta, file.path(out_data, 'P1_cell_metadata.csv'), row.names = TRUE)
saveRDS(obj, file.path(derived, 'GSE228421_P1_major_annotated.rds'))
saveRDS(kc, file.path(derived, 'GSE228421_P1_KC_annotated.rds'))

cat('\nMajor cell type counts by sample:\n'); print(table(obj$major_cell_type, obj$sample))
cat('\nKeratinocyte state counts by sample:\n'); print(table(kc$kc_state, kc$sample))
cat('\nDONE\n')
