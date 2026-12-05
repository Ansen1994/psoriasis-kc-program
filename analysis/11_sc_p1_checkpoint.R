suppressPackageStartupMessages({library(Matrix); library(Seurat); library(SingleCellExperiment); library(scDblFinder); library(BiocParallel)})
set.seed(20261112)
root <- '.'
raw_gse <- file.path(root, 'sources', 'raw', 'GSE228421')
out_data <- file.path(root, 'data', 'singlecell')
derived <- file.path(root, 'data', 'derived')
samples <- data.frame(gsm=c('GSM7120449','GSM7120450'), sample=c('P1_L','P1_NL'), patient=c('P1','P1'), condition=c('Lesion','Nonlesion'), stem=c('GSM7120449_P1_V1_L','GSM7120450_P1_V1_NL'), stringsAsFactors=FALSE)
load_filtered <- function(info) {
  gdir <- file.path(raw_gse, info$gsm)
  con <- gzfile(file.path(gdir, paste0(info$stem, '.matrix.mtx.gz')), 'rt'); m <- readMM(con); close(con)
  m <- as(m, 'CsparseMatrix')
  feat <- read.delim(gzfile(file.path(gdir, paste0(info$stem, '.features.tsv.gz'))), header=FALSE, stringsAsFactors=FALSE)
  nFeature_raw <- diff(m@p); nCount_raw <- Matrix::colSums(m)
  keep <- which(nFeature_raw >= 500 & nFeature_raw <= 8000 & nCount_raw >= 500)
  m <- m[, keep, drop=FALSE]; rownames(m) <- make.unique(feat$V2); colnames(m) <- paste0(info$sample, '_', keep)
  obj <- CreateSeuratObject(counts=m, project=info$sample, assay='RNA', min.cells=3, min.features=200)
  obj$sample <- info$sample; obj$patient <- info$patient; obj$condition <- info$condition
  obj$percent.mt <- PercentageFeatureSet(obj, pattern='^MT-', assay='RNA')
  obj <- subset(obj, subset=nFeature_RNA >= 500 & nFeature_RNA <= 8000 & percent.mt <= 20)
  sce <- SingleCellExperiment(list(counts=GetAssayData(obj, assay='RNA', layer='counts')))
  sce <- scDblFinder(sce, verbose=FALSE, BPPARAM=SerialParam())
  obj$doublet_class <- as.character(sce$scDblFinder.class)
  obj$doublet_score <- as.numeric(sce$scDblFinder.score)
  obj <- subset(obj, subset=doublet_class == 'singlet')
  obj
}
objs <- lapply(seq_len(nrow(samples)), function(i) load_filtered(samples[i,]))
names(objs) <- samples$sample
obj <- merge(objs[[1]], y=objs[-1], add.cell.ids=names(objs), project='GSE228421_P1')
obj <- JoinLayers(obj)
obj <- NormalizeData(obj, verbose=FALSE); obj <- FindVariableFeatures(obj, nfeatures=2000, verbose=FALSE)
obj <- ScaleData(obj, features=VariableFeatures(obj), verbose=FALSE); obj <- RunPCA(obj, npcs=30, verbose=FALSE)
obj <- FindNeighbors(obj, dims=1:30, verbose=FALSE); obj <- FindClusters(obj, resolution=0.6, verbose=FALSE, random.seed=20261112); obj <- RunUMAP(obj, dims=1:30, seed.use=20261112, verbose=FALSE)
major_markers <- list(Keratinocyte=c('KRT5','KRT14','KRT1','KRT10','KRT6A','KRT16','KRT17','KRTDAP','DMKN'), Fibroblast=c('COL1A1','COL1A2','COL3A1','DCN','LUM','PDGFRA','COL6A1'), Endothelial=c('PECAM1','VWF','CDH5','KDR','EGFL7'), Lymphatic_endothelial=c('LYVE1','PROX1','CCL21','PDPN','FLT4'), T_NK=c('CD3D','CD3E','TRAC','IL7R','NKG7','GNLY','KLRD1'), Myeloid=c('LYZ','CD68','CD14','FCGR3A','HLA-DRA','C1QA','C1QB','ITGAX'), B_Plasma=c('MS4A1','CD79A','MZB1','JCHAIN','IGKC'), Mast=c('TPSAB1','TPSB2','CPA3','KIT','MS4A2'), Pericyte_SMC=c('ACTA2','RGS5','MYH11','TAGLN','NOTCH3'), Melanocyte=c('PMEL','MLANA','TYR','DCT','MITF'))
annotate_from_markers <- function(object, marker_sets, cluster_col) {
  genes <- intersect(unique(unlist(marker_sets)), rownames(object))
  avg <- AverageExpression(object, assays='RNA', features=genes, group.by=cluster_col, layer='data')$RNA
  avg <- as.matrix(avg)
  score_mat <- matrix(NA_real_, nrow=ncol(avg), ncol=length(marker_sets), dimnames=list(colnames(avg), names(marker_sets)))
  for(nm in names(marker_sets)){ use <- intersect(marker_sets[[nm]], rownames(avg)); if(length(use)<2) next; z <- t(scale(t(avg[use,,drop=FALSE]))); z[!is.finite(z)] <- 0; score_mat[,nm] <- colMeans(z, na.rm=TRUE) }
  lab <- colnames(score_mat)[max.col(score_mat, ties.method='first')]
  top_score <- apply(score_mat,1,max,na.rm=TRUE); second_score <- apply(score_mat,1,function(z) sort(z,decreasing=TRUE)[2])
  unclear <- !is.finite(top_score) | top_score < 0.5 | (top_score-second_score) < 0.15; lab[unclear] <- 'Unclear'
  map <- data.frame(cluster=rownames(score_mat), label=lab, top_score=top_score, margin=top_score-second_score, score_mat, check.names=FALSE)
  map$cluster_raw <- sub('^[A-Za-z]+','',map$cluster)
  list(map=map, scores=score_mat)
}
ann <- annotate_from_markers(obj, major_markers, 'seurat_clusters')
obj$major_cell_type <- ann$map$label[match(as.character(obj$seurat_clusters), ann$map$cluster_raw)]
obj$major_cell_type <- factor(obj$major_cell_type)
# 记录 Unclear cluster / 样本组成
unclear_clusters <- ann$map$cluster_raw[ann$map$label == 'Unclear']
cat('Unclear clusters:', paste(unclear_clusters, collapse=','), '\n')
cl_counts <- table(obj$seurat_clusters, obj$sample)
print(cl_counts[unclear_clusters,,drop=FALSE])
cat('Unclear total:', sum(obj$major_cell_type == 'Unclear'), '\n')
# 保存一个可载入的 checkpoint（临时文件 + 校验）
tmp <- file.path(derived, 'GSE228421_P1_major_checkpoint.tmp.rds')
saveRDS(obj, tmp)
if(file.exists(tmp)){ cat('tmp size:', file.info(tmp)$size, '\n'); file.rename(tmp, file.path(derived,'GSE228421_P1_major_checkpoint.rds')) }
cat('checkpoint size:', file.info(file.path(derived,'GSE228421_P1_major_checkpoint.rds'))$size, '\n')
# 保存 unclear cluster 组成
write.csv(as.data.frame.matrix(cl_counts), file.path(out_data,'P1_cluster_by_sample.csv'))
cat('DONE\n')
