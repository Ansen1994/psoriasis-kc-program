# Refine major annotation for P1-P3 harmony clusters using cluster-level marker evidence.
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
out <- 'data/singlecell'; fig <- 'artifacts/singlecell'
obj <- readRDS('data/derived/GSE228421_P1P3_major.rds')

panel <- list(
  Keratinocyte          = c('KRT5','KRT14','KRT1','KRT10','KRT6A','KRT16','KRT17','KRTDAP','DMKN','COL17A1','S100A2'),
  Fibroblast            = c('COL1A1','COL1A2','COL3A1','DCN','LUM','PDGFRA','COL6A1','POSTN'),
  Endothelial           = c('PECAM1','VWF','CDH5','KDR','EGFL7'),
  Lymphatic_endothelial = c('LYVE1','PROX1','CCL21','PDPN','FLT4'),
  T_NK                  = c('CD3D','CD3E','TRAC','IL7R','NKG7','GNLY','KLRD1'),
  Myeloid               = c('LYZ','CD68','CD14','FCGR3A','C1QA','C1QB','ITGAX','CD163'),
  mregDC                = c('EBI3','CCL22','CCL17','LAMP3','CCR7','IDO1','CD274','IRF4','CD1B','MIR155HG'),
  Langerhans            = c('CD207','CD1A','CD1E','FCER1A','HLA-DQB2','CD1C'),
  cDC                   = c('CLEC9A','WDFY4','S100B','CPVL','DNASE1L3','HLA-DOB','CLEC10A'),
  Mast                  = c('TPSAB1','TPSB2','CPA3','KIT','MS4A2'),
  B_Plasma              = c('MS4A1','CD79A','MZB1','JCHAIN','IGKC'),
  Pericyte_SMC          = c('ACTA2','RGS5','MYH11','TAGLN','NOTCH3'),
  Melanocyte            = c('PMEL','MLANA','TYR','DCT','MITF','TYRP1'),
  Sweat_gland           = c('DCD','SCGB2A2','AQP5','KRT7','KRT19','MUCL1','AZGP1'),
  Hair_follicle         = c('SOX9','BARX2','HR','CALML5','DEFB1','SOSTDC1','KRT31','LRATD1')
)

score_clusters <- function(object, panels, cluster_col) {
  genes <- intersect(unique(unlist(panels)), rownames(object))
  avg <- as.matrix(AverageExpression(object, features=genes, group.by=cluster_col, layer='data')$RNA)
  sm <- matrix(NA_real_, nrow=ncol(avg), ncol=length(panels), dimnames=list(colnames(avg), names(panels)))
  for (nm in names(panels)) {
    use <- intersect(panels[[nm]], rownames(avg))
    if (length(use) < 2) next
    z <- t(scale(t(avg[use,,drop=FALSE]))); z[!is.finite(z)] <- 0
    sm[,nm] <- colMeans(z, na.rm=TRUE)
  }
  sm
}

sm <- score_clusters(obj, panel, 'cluster_harmony')
lab <- colnames(sm)[max.col(sm, ties.method='first')]
top <- apply(sm,1,max,na.rm=TRUE); sec <- apply(sm,1,function(z) sort(z,decreasing=TRUE)[2])
lab[top < 0.5 | (top-sec) < 0.15] <- 'Unclear'
ann <- data.frame(cluster=rownames(sm), label=lab, top=round(top,2), margin=round(top-sec,2),
                  round(sm,2), check.names=FALSE)
ann$cluster_raw <- sub('^[A-Za-z]+','',ann$cluster)
print(ann[,c('cluster','label','top','margin')])
write.csv(ann, file.path(out,'P1P3_major_annotation_refined.csv'), row.names=FALSE)

obj$major_refined <- factor(ann$label[match(as.character(obj$cluster_harmony), ann$cluster_raw)])
cat('\nrefined x sample:\n'); print(table(obj$major_refined, obj$sample))
cat('\nrefined x patient:\n'); print(table(obj$major_refined, obj$patient))

write.csv(as.data.frame.matrix(table(obj$major_refined, obj$sample)),
          file.path(out,'P1P3_major_counts_refined_by_sample.csv'))
write.csv(as.data.frame.matrix(table(obj$major_refined, obj$patient)),
          file.path(out,'P1P3_major_counts_refined_by_patient.csv'))

saveRDS(obj, 'data/derived/GSE228421_P1P3_annotated.rds')

p <- DimPlot(obj, reduction='umap_harmony', group.by='major_refined', label=TRUE, repel=TRUE, pt.size=0.1) +
  ggtitle('P1-P3 refined major types (harmony by patient)') + theme(legend.position='none')
ggsave(file.path(fig,'15_P1P3_major_refined_UMAP.png'), p, width=9.5, height=7, dpi=170)
pdf(file.path(fig,'15_P1P3_major_refined_UMAP.pdf'), width=9.5, height=7); print(p); dev.off()
cat('DONE refined\n')
