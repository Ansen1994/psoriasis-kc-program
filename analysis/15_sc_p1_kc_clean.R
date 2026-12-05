suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(patchwork)})
set.seed(20261113)
obj <- readRDS('data/derived/GSE228421_P1_major_revised.rds')
kc <- subset(obj, subset = major_cell_type_revised == 'Keratinocyte')
# 重新聚类（与上一版一致）
kc <- NormalizeData(kc, verbose=FALSE)
kc <- FindVariableFeatures(kc, selection.method='vst', nfeatures=2000, verbose=FALSE)
kc <- ScaleData(kc, features=VariableFeatures(kc), verbose=FALSE)
kc <- RunPCA(kc, features=VariableFeatures(kc), npcs=30, verbose=FALSE)
kc <- FindNeighbors(kc, dims=1:30, verbose=FALSE)
kc <- FindClusters(kc, resolution=0.6, verbose=FALSE, random.seed=20261113)
kc <- RunUMAP(kc, dims=1:30, seed.use=20261113, verbose=FALSE)
# 注释状态（基于上述 marker 表）
state_map <- c(
 '0'='KC_granular',
 '1'='KC_hyperproliferative',
 '2'='KC_basal_activated',
 '3'='KC_cycling_low',
 '4'='KC_stress',
 '5'='KC_proliferating',
 '6'='KC_hairfollicle',
 '7'='KC_proliferating_2',
 '8'='Contaminant_myeloid',
 '9'='KC_basal_quiescent',
 '10'='KC_terminal_differentiation',
 '11'='KC_proliferating_3',
 '12'='KC_sweat_gland_like',
 '13'='KC_sweat_gland',
 '14'='KC_unclear'
)
kc$kc_state <- unname(state_map[as.character(kc$seurat_clusters)])
print(table(kc$kc_state, kc$sample))
# 只保留表皮 KC 状态（去掉免疫污染和汗腺）
keep <- c('KC_granular','KC_hyperproliferative','KC_basal_activated','KC_cycling_low','KC_stress','KC_proliferating','KC_hairfollicle','KC_proliferating_2','KC_basal_quiescent','KC_terminal_differentiation','KC_proliferating_3','KC_unclear')
kc2 <- subset(kc, subset = kc_state %in% keep)
cat('after removing contaminants:', ncol(kc2), '\n')
print(table(kc2$kc_state, kc2$sample))
# 保存
saveRDS(kc2, 'data/derived/GSE228421_P1_KC_clean.rds')
# 状态 marker 表
mk <- FindAllMarkers(kc2, assay='RNA', only.pos=TRUE, min.pct=0.25, logfc.threshold=0.5, verbose=FALSE)
write.csv(mk, 'data/singlecell/P1_KC_state_markers_clean.csv', row.names=FALSE)
# 比例表
prop <- as.data.frame(prop.table(table(kc2$kc_state, kc2$sample), margin=2))
colnames(prop) <- c('kc_state','sample','proportion')
write.csv(prop, 'data/singlecell/P1_KC_state_proportions_clean.csv', row.names=FALSE)
print(prop)
# 图
p1 <- DimPlot(kc2, group.by='kc_state', label=TRUE, repel=TRUE, pt.size=0.35) + ggtitle('P1 keratinocyte states') + theme(legend.position='none')
p2 <- DimPlot(kc2, group.by='seurat_clusters', label=TRUE, repel=TRUE, pt.size=0.35) + ggtitle('P1 KC clusters') + theme(legend.position='none')
ggsave('artifacts/singlecell/06_P1_KC_state_clean_UMAP.png', p1, width=8, height=6, dpi=180)
ggsave('artifacts/singlecell/07_P1_KC_clusters_clean_UMAP.png', p2, width=8, height=6, dpi=180)
cat('DONE\n')
