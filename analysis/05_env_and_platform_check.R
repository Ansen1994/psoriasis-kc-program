suppressPackageStartupMessages({library(GEOquery); library(Biobase)})
for (g in c('GSE14905','GSE78097')) {
  f <- file.path('sources/raw',g,paste0(g,'_series_matrix.txt.gz'))
  es <- getGEO(filename=f, getGPL=FALSE)
  cat(g, 'platform=', annotation(es), 'dim=', paste(dim(es),collapse='x'),
      'range=', paste(round(range(exprs(es)),3),collapse=' to '), '\n')
}
cat('\nInstalled relevant packages:\n')
pkgs <- c('Seurat','SeuratObject','Matrix','harmony','limma','glmnet','pROC','clusterProfiler','org.Hs.eg.db','GEOquery','Biobase','AnnotationDbi','SingleCellExperiment','scDblFinder','DoubletFinder','celldex','SingleR','decoupleR','progeny','UCell','AUCell','singscore','ggplot2','patchwork','ComplexHeatmap')
ip <- installed.packages()[,c('Package','Version')]
print(ip[ip[,'Package'] %in% pkgs,,drop=FALSE])
cat('\nMemory/CPU:\n'); print(gc()); cat('cores=',parallel::detectCores(),'\n')
