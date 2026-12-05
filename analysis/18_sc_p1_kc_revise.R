# Revise P1 KC state labels based on marker evidence; remove two non-KC/low-quality clusters.
# Audit trail: old label -> new label is written to CSV. No upstream re-run.
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
set.seed(20261113)
obj <- readRDS('data/derived/GSE228421_P1_KC_clean.rds')

old_new <- data.frame(
  seurat_clusters = c('0','1','2','3','4','5','6','7','9','10','11'),
  old_state = c('KC_granular','KC_hyperproliferative','KC_basal_activated','KC_cycling_low',
                'KC_stress','KC_proliferating','KC_hairfollicle','KC_proliferating_2',
                'KC_basal_quiescent','KC_terminal_differentiation','KC_proliferating_3'),
  new_state = c('KC_suprabasal','KC_hyperproliferative','KC_basal_activated','REMOVE_lowquality',
                'REMOVE_highmito','KC_proliferating','KC_hairfollicle','KC_proliferating',
                'KC_basal_quiescent','KC_granular','KC_proliferating'),
  evidence = c(
    'KRT1/KRT10/KRT2/DSC1/CASP14 high; FLG/FLG2/LOR/CDSN ~0 -> suprabasal, not granular',
    'KRT6A/B/16/17, S100A7/8/9, SERPINB3/4 high -> hyperproliferative/inflammatory',
    'KRT5/KRT14/COL17A1/ITGB4/TP63 high; KRT1/KRT10 lower -> basal',
    'nFeature median 738; VIM/CFD/LYZ/PECAM1/COL1A1/DCN mixed; no coherent KC program -> ambient/low-quality',
    'percent.mt median 13.6%; no lineage marker -> damaged cells',
    'MKI67/TOP2A/CCNB1/CDK1/UBE2C/BIRC5 high + KRT6/16/17 -> proliferating',
    'KRT15/COL17A1/KRT31 high, DCN high -> hair follicle/bulge',
    'MKI67/TOP2A/CCNB1/CDK1/UBE2C/BIRC5 high + basal markers -> proliferating',
    'KRT5/KRT14/TP63/KRT15 moderate, no cycling -> basal quiescent',
    'FLG/FLG2/LOR/IVL/CDSN/TGM1 high -> granular/terminal differentiation',
    'MKI67/TOP2A/CDK1 high, KRT1/KRT10 high, KRT19 high -> cycling, differentiation ambiguous'),
  stringsAsFactors = FALSE)

map <- setNames(old_new$new_state, old_new$seurat_clusters)
obj$kc_state_revised <- unname(map[as.character(obj$seurat_clusters)])
stopifnot(!any(is.na(obj$kc_state_revised)))
write.csv(old_new, 'data/singlecell/P1_KC_state_label_revision.csv', row.names = FALSE)

tab <- table(obj$kc_state_revised, obj$sample)
print(tab)
keep <- setdiff(unique(obj$kc_state_revised), c('REMOVE_lowquality','REMOVE_highmito'))
kc <- subset(obj, subset = kc_state_revised %in% keep)
kc$kc_state <- factor(kc$kc_state_revised, levels = c('KC_basal_quiescent','KC_basal_activated',
  'KC_suprabasal','KC_granular','KC_hyperproliferative','KC_proliferating','KC_hairfollicle'))
kc$kc_state_revised <- NULL
cat('\nAfter removal:', ncol(kc), 'KC\n'); print(table(kc$kc_state, kc$sample))

saveRDS(kc, 'data/derived/GSE228421_P1_KC_revised.rds')
prop <- as.data.frame(prop.table(table(kc$kc_state, kc$sample), margin = 2))
colnames(prop) <- c('kc_state','sample','proportion')
write.csv(prop, 'data/singlecell/P1_KC_state_proportions_revised.csv', row.names = FALSE)
print(prop)

Idents(kc) <- 'kc_state'
mk <- FindAllMarkers(kc, assay='RNA', only.pos=TRUE, min.pct=0.25, logfc.threshold=0.5, verbose=FALSE)
write.csv(mk, 'data/singlecell/P1_KC_state_markers_revised.csv', row.names = FALSE)

p <- DimPlot(kc, group.by='kc_state', label=TRUE, repel=TRUE, pt.size=0.35) +
  ggtitle('P1 keratinocyte states (marker-verified)') + theme(legend.position='none')
ggsave('artifacts/singlecell/09_P1_KC_state_revised_UMAP.png', p, width=8, height=6, dpi=180)
pdf('artifacts/singlecell/09_P1_KC_state_revised_UMAP.pdf', width=8, height=6); print(p); dev.off()
cat('DONE\n')
