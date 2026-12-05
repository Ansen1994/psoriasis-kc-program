# P1-P3 (6 samples, 3 patients) integration: harmony on patient only.
# Reports both uncorrected and harmony UMAP; annotates major types with frozen marker sets.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat); library(harmony); library(ggplot2); library(patchwork); library(Matrix)
})
set.seed(20261112)
out_data <- 'data/singlecell'; derived <- 'data/derived'; out_fig <- 'artifacts/singlecell'
dir.create(out_DATA <- out_data, recursive=TRUE, showWarnings=FALSE)

p1 <- readRDS('data/derived/GSE228421_P1_major_revised.rds')
p1$major_cell_type <- p1$major_cell_type_revised
p1$major_cell_type_revised <- NULL
p1$patient <- 'P1'; p1$sample <- as.character(p1$sample); p1$condition <- as.character(p1$condition)
p2p3 <- readRDS('data/derived/GSE228421_P2P3_qc.rds')

obj <- merge(p1, y = p2p3, add.cell.ids = c('P1','P2P3'), project = 'GSE228421_P1P3')
obj <- JoinLayers(obj)
obj$patient <- factor(obj$patient, levels = c('P1','P2','P3'))
obj$condition <- factor(obj$condition, levels = c('Nonlesion','Lesion'))
obj$sample <- factor(obj$sample, levels = c('P1_NL','P1_L','P2_NL','P2_L','P3_NL','P3_L'))
cat('merged cells:', ncol(obj), '\n'); print(table(obj$sample))

obj <- NormalizeData(obj, verbose=FALSE)
obj <- FindVariableFeatures(obj, selection.method='vst', nfeatures=2000, verbose=FALSE)
obj <- ScaleData(obj, features=VariableFeatures(obj), verbose=FALSE)
obj <- RunPCA(obj, features=VariableFeatures(obj), npcs=30, verbose=FALSE)
obj <- RunUMAP(obj, dims=1:30, seed.use=20261112, reduction.name='umap_un', verbose=FALSE)
obj <- FindNeighbors(obj, dims=1:30, verbose=FALSE)
obj <- FindClusters(obj, resolution=0.6, random.seed=20261112, verbose=FALSE)
obj$cluster_un <- obj$seurat_clusters
obj <- RunUMAP(obj, dims=1:30, seed.use=20261112, reduction.name='umap_un', verbose=FALSE)

cat('running harmony on patient...\n')
obj <- RunHarmony(obj, group.by.vars='patient', reduction='pca', dims.use=1:30,
                  reduction.save='harmony_patient', verbose=FALSE)
obj <- RunUMAP(obj, reduction='harmony_patient', dims=1:30, seed.use=20261112,
               reduction.name='umap_harmony', verbose=FALSE)
obj <- FindNeighbors(obj, reduction='harmony_patient', dims=1:30, verbose=FALSE)
obj <- FindClusters(obj, resolution=0.6, random.seed=20261112, verbose=FALSE)
obj$cluster_harmony <- obj$seurat_clusters
cat('harmony clusters:', nlevels(obj$cluster_harmony), '\n')

major_markers <- list(
  Keratinocyte = c('KRT5','KRT14','KRT1','KRT10','KRT6A','KRT16','KRT17','KRTDAP','DMKN','COL17A1'),
  Fibroblast = c('COL1A1','COL1A2','COL3A1','DCN','LUM','PDGFRA','COL6A1'),
  Endothelial = c('PECAM1','VWF','CDH5','KDR','EGFL7'),
  Lymphatic_endothelial = c('LYVE1','PROX1','CCL21','PDPN','FLT4'),
  T_NK = c('CD3D','CD3E','TRAC','IL7R','NKG7','GNLY','KLRD1'),
  Myeloid = c('LYZ','CD68','CD14','FCGR3A','HLA-DRA','C1QA','C1QB','ITGAX'),
  B_Plasma = c('MS4A1','CD79A','MZB1','JCHAIN','IGKC'),
  Mast = c('TPSAB1','TPSB2','CPA3','KIT','MS4A2'),
  Pericyte_SMC = c('ACTA2','RGS5','MYH11','TAGLN','NOTCH3'),
  Melanocyte = c('PMEL','MLANA','TYR','DCT','MITF'),
  Sweat_gland = c('DCD','SCGB2A2','KRT7','AQP5','CST6','MUCL1')
)

annotate_from_markers <- function(object, marker_sets, cluster_col, min_score=0.5, min_margin=0.15) {
  genes <- intersect(unique(unlist(marker_sets)), rownames(object))
  avg <- AverageExpression(object, assays='RNA', features=genes, group.by=cluster_col, layer='data')$RNA
  avg <- as.matrix(avg)
  sm <- matrix(NA_real_, nrow=ncol(avg), ncol=length(marker_sets),
               dimnames=list(colnames(avg), names(marker_sets)))
  for (nm in names(marker_sets)) {
    use <- intersect(marker_sets[[nm]], rownames(avg))
    if (length(use) < 2) next
    z <- t(scale(t(avg[use,,drop=FALSE]))); z[!is.finite(z)] <- 0
    sm[, nm] <- colMeans(z, na.rm=TRUE)
  }
  lab <- colnames(sm)[max.col(sm, ties.method='first')]
  top <- apply(sm, 1, max, na.rm=TRUE)
  sec <- apply(sm, 1, function(z) sort(z, decreasing=TRUE)[2])
  uncl <- !is.finite(top) | top < min_score | (top - sec) < min_margin
  lab[uncl] <- 'Unclear'
  m <- data.frame(cluster=rownames(sm), label=lab, top_score=round(top,3),
                  margin=round(top-sec,3), check.names=FALSE)
  m$cluster_raw <- sub('^[A-Za-z]+', '', m$cluster)
  list(map=m, scores=sm)
}

ann_h <- annotate_from_markers(obj, major_markers, 'cluster_harmony')
ann_u <- annotate_from_markers(obj, major_markers, 'cluster_un')
obj$major_harmony <- factor(ann_h$map$label[match(as.character(obj$cluster_harmony), ann_h$map$cluster_raw)])
obj$major_uncorrected <- factor(ann_u$map$label[match(as.character(obj$cluster_un), ann_u$map$cluster_raw)])
write.csv(ann_h$map, file.path(out_data,'P1P3_major_annotation_harmony.csv'), row.names=FALSE)
write.csv(ann_u$map, file.path(out_data,'P1P3_major_annotation_uncorrected.csv'), row.names=FALSE)
cat('\nharmony major counts:\n'); print(table(obj$major_harmony))
cat('\nuncorrected major counts:\n'); print(table(obj$major_uncorrected))
cat('\nharmony major x sample:\n'); print(table(obj$major_harmony, obj$sample))
cat('\nharmony major x patient:\n'); print(table(obj$major_harmony, obj$patient))

write.csv(as.data.frame.matrix(table(obj$major_harmony, obj$sample)),
          file.path(out_data,'P1P3_major_counts_harmony_by_sample.csv'))
write.csv(as.data.frame.matrix(table(obj$major_harmony, obj$patient)),
          file.path(out_data,'P1P3_major_counts_harmony_by_patient.csv'))
write.csv(as.data.frame.matrix(table(obj$major_uncorrected, obj$sample)),
          file.path(out_data,'P1P3_major_counts_uncorrected_by_sample.csv'))

# marker sanity: mean z-score per major type
mg <- intersect(unique(unlist(major_markers)), rownames(obj))
avg <- as.matrix(AverageExpression(obj, features=mg, group.by='major_harmony', layer='data')$RNA)
z <- t(scale(t(avg))); z[!is.finite(z)] <- 0
write.csv(round(z,2), file.path(out_data,'P1P3_major_marker_zscore.csv'))

meta <- obj@meta.data[, c('orig.ident','sample','patient','condition','nCount_RNA','nFeature_RNA',
                          'percent.mt','doublet_score','cluster_un','cluster_harmony',
                          'major_uncorrected','major_harmony')]
write.csv(meta, file.path(out_data,'P1P3_cell_metadata.csv'))
saveRDS(obj, 'data/derived/GSE228421_P1P3_major.rds')

p1p <- DimPlot(obj, reduction='umap_harmony', group.by='major_harmony', label=TRUE, repel=TRUE, pt.size=0.1) +
  ggtitle('P1-P3 major (harmony by patient)') + theme(legend.position='none')
p1p2 <- DimPlot(obj, reduction='umap_harmony', group.by='patient', pt.size=0.1) + ggtitle('patient')
p1p3 <- DimPlot(obj, reduction='umap_harmony', group.by='condition', pt.size=0.1) + ggtitle('condition')
pun <- DimPlot(obj, reduction='umap_un', group.by='patient', pt.size=0.1) + ggtitle('uncorrected: patient')
ggsave(file.path(out_fig,'10_P1P3_major_harmony_UMAP.png'), p1p, width=9, height=7, dpi=170)
ggsave(file.path(out_fig,'11_P1P3_patient_condition_UMAP.png'), p1p2 | p1p3, width=14, height=6, dpi=170)
ggsave(file.path(out_fig,'12_P1P3_uncorrected_patient_UMAP.png'), pun, width=8, height=6.5, dpi=170)
pdf(file.path(out_fig,'10_P1P3_major_harmony_UMAP.pdf'), width=9, height=7); print(p1p); dev.off()
pdf(file.path(out_fig,'11_P1P3_patient_condition_UMAP.pdf'), width=14, height=6); print(p1p2|p1p3); dev.off()
cat('DONE major\n')
