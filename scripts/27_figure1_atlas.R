# 27_figure1_atlas.R
# Draft Figure 1: single-cell atlas, KC states, composition, QC and stability.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')

fig <- 'artifacts/figures'
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
meta <- obj@meta.data
keep <- meta$major_final != 'LowQuality_lowFeature_highMT'
meta <- meta[keep, ]
umap <- as.data.frame(Embeddings(obj, 'umap_harmony')[keep, 1:2])
colnames(umap) <- c('UMAP1', 'UMAP2')
umap$major_final <- meta$major_final
umap$celltype_final <- meta$celltype_final

major_levels <- c(
  'Keratinocyte', 'Fibroblast', 'Endothelial', 'Myeloid', 'T_NK',
  'Melanocyte', 'Pericyte_SMC', 'Sweat_gland', 'Langerhans',
  'cDC', 'Myeloid_DC_mixed', 'Lymphatic_endothelial'
)
kc_levels <- c(
  'KC_suprabasal', 'KC_basal_quiescent', 'KC_terminal_differentiation',
  'KC_basal_activated', 'KC_hyperproliferative_inflammatory',
  'KC_hyperproliferative_lesional', 'KC_proliferating', 'KC_hair_follicle'
)

pA <- ggplot(umap, aes(x = UMAP1, y = UMAP2, colour = factor(major_final, levels = major_levels))) +
  geom_point(size = 0.16, alpha = 0.75) +
  scale_colour_manual(values = major_colors, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1)) +
  labs(x = 'UMAP1', y = 'UMAP2', colour = NULL, title = 'A  Major cell types') +
  theme_nature(base_size = 7) +
  theme(legend.key.height = unit(0.8, 'lines'))

umap_kc <- umap
umap_kc$state <- as.character(umap_kc$celltype_final)
umap_kc$state[is.na(umap_kc$state) | !umap_kc$state %in% kc_levels] <- 'Other'
pB <- ggplot(umap_kc, aes(x = UMAP1, y = UMAP2, colour = factor(state, levels = c('Other', kc_levels)))) +
  geom_point(size = 0.18, alpha = 0.78) +
  scale_colour_manual(values = c(
    Other = palette_11[['gray_light']],
    kc_state_colors
  ), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.5), ncol = 1)) +
  labs(x = 'UMAP1', y = 'UMAP2', title = 'B  KC states') +
  theme_nature(base_size = 7) +
  theme(legend.key.height = unit(0.8, 'lines'))

meta$sample <- factor(meta$sample, levels = c('P1_NL', 'P1_L', 'P2_NL', 'P2_L', 'P3_NL', 'P3_L'))
comp <- aggregate(n ~ sample + major_final, data = data.frame(
  sample = meta$sample,
  major_final = factor(meta$major_final, levels = major_levels),
  n = 1
), FUN = length)
comp$pct <- ave(comp$n, comp$sample, FUN = function(x) 100 * x / sum(x))
pC <- ggplot(comp, aes(x = sample, y = pct, fill = major_final)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = major_colors, name = NULL) +
  labs(x = NULL, y = 'Cells within sample (%)', title = 'C  Major composition') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.key.height = unit(0.75, 'lines'))

qc <- aggregate(
  cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ sample,
  data = meta,
  FUN = median
)
qc$n_cells <- as.numeric(table(meta$sample)[as.character(qc$sample)])
qc_long <- rbind(
  data.frame(sample = qc$sample, metric = 'Cells', value = qc$n_cells),
  data.frame(sample = qc$sample, metric = 'Median nFeature', value = qc$nFeature_RNA),
  data.frame(sample = qc$sample, metric = 'Median percent.mt', value = qc$percent.mt)
)
qc_long$metric <- factor(qc_long$metric, levels = c('Cells', 'Median nFeature', 'Median percent.mt'))
qc_long$z <- ave(qc_long$value, qc_long$metric, FUN = function(x) as.numeric(scale(x)))
pD <- ggplot(qc_long, aes(x = sample, y = metric, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']],
                       midpoint = 0, name = 'row z') +
  labs(x = NULL, y = NULL, title = 'D  Sample-level QC') +
  theme_nature(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

kc_comp <- aggregate(n ~ state + sample, data = data.frame(
  state = factor(meta$celltype_final[meta$celltype_final %in% kc_levels], levels = kc_levels),
  sample = meta$sample[meta$celltype_final %in% kc_levels],
  n = 1
), FUN = length)
kc_comp$pct <- ave(kc_comp$n, kc_comp$sample, FUN = function(x) 100 * x / sum(x))
pE <- ggplot(kc_comp, aes(x = sample, y = state, fill = pct)) +
  geom_tile() +
  geom_text(aes(label = sprintf('%.1f', pct)), size = 2.3, colour = 'black') +
  scale_fill_gradient(low = palette_11[['gray_light']], high = palette_11[['pink']], name = '% of KC') +
  labs(x = NULL, y = NULL, title = 'E  KC-state stability by sample') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

p <- (pA | pB) / (pC | pD) / pE + plot_layout(heights = c(1.15, 1.15, 0.75))
save_pub(p, file.path(fig, 'Figure1_publication'), width = 7.2, height = 7.2, dpi = 300)

cat('Cells shown:', nrow(meta), '\n')
cat('DONE 27 Figure 1 draft\n')
