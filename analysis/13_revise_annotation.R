suppressPackageStartupMessages({library(Seurat)})
obj <- readRDS('data/derived/GSE228421_P1_major_checkpoint.rds')
kc_clusters <- c('2','4','11','14','16','21','23')
v <- as.character(obj$major_cell_type)
v[as.character(obj$seurat_clusters) %in% kc_clusters] <- 'Keratinocyte'
v[v == 'B_Plasma'] <- 'Unclear_epithelial'
obj$major_cell_type_revised <- factor(v)
print(table(obj$major_cell_type_revised))
stopifnot(!any(is.na(obj$major_cell_type_revised)))
saveRDS(obj, 'data/derived/GSE228421_P1_major_revised.rds')
ann <- data.frame(cluster=levels(obj$seurat_clusters), major_cell_type=NA_character_, stringsAsFactors=FALSE)
for(i in seq_len(nrow(ann))){ cl <- ann$cluster[i]; cells <- which(as.character(obj$seurat_clusters)==cl); ann$major_cell_type[i] <- as.character(obj$major_cell_type_revised[cells[1]]) }
write.csv(ann, 'data/singlecell/P1_major_cluster_annotation_revised.csv', row.names=FALSE)
cat('OK\n')
