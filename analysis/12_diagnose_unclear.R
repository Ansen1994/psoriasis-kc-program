suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(patchwork)})
obj <- readRDS('data/derived/GSE228421_P1_major_checkpoint.rds')
cat('cells:', ncol(obj), '\n')
print(table(obj$major_cell_type))
cat('reductions:', paste(Reductions(obj), collapse=','), '\n')
# Unclear cluster 的经典 KC / 其他谱系 marker 平均表达
unclear_ids <- names(which(table(obj$major_cell_type) > 0)) # placeholder
cl <- as.character(obj$seurat_clusters)
uc <- c('2','4','11','14','16','21','23')
genes <- c('KRT5','KRT14','COL17A1','KRT1','KRT10','KRT6A','KRT16','KRT17','S100A2','S100A7','FLG','LOR','IVL','COL1A1','PECAM1','PTPRC','LYZ','TPSAB1','PMEL','ACTA2')
genes <- intersect(genes, rownames(obj))
avg <- AverageExpression(obj, assays='RNA', features=genes, group.by='seurat_clusters', layer='data')$RNA
avg <- as.matrix(avg)
cols <- intersect(paste0('g',uc), colnames(avg)); if(length(cols)==0) cols <- intersect(uc,colnames(avg))
cat('\nUnclear cluster mean expression:\n')
print(round(avg[,cols,drop=FALSE],2))
# 每个 unclear cluster 的样本构成
cat('\nUnclear cluster x sample:\n')
print(table(obj$seurat_clusters[cl %in% uc], obj$sample[cl %in% uc]))
