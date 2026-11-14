# 27_figure1_atlas.R  (v2, 2026-11-14)
# Figure 1: atlas, KC states, composition and KC-state stability.
# QC panel moved out of the main figure and exported as a table.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
source('analysis/00_plot_style.R')

fig <- 'artifacts/figures'; dat <- 'data/singlecell'
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
dir.create(dat, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
meta <- obj@meta.data
keep <- meta$major_final != 'LowQuality_lowFeature_highMT'
meta <- meta[keep, ]
umap <- as.data.frame(Embeddings(obj, 'umap_harmony')[keep, 1:2])
colnames(umap) <- c('UMAP1', 'UMAP2')
umap$major_final <- meta$major_final
umap$celltype_final <- meta$celltype_final

major_levels <- c('Keratinocyte','Fibroblast','Endothelial','Myeloid','T_NK','Melanocyte',
                  'Pericyte_SMC','Sweat_gland','Langerhans','cDC','Myeloid_DC_mixed','Lymphatic_endothelial')
kc_levels <- c('KC_suprabasal','KC_basal_quiescent','KC_terminal_differentiation',
               'KC_basal_activated','KC_hyperproliferative_inflammatory',
               'KC_hyperproliferative_lesional','KC_proliferating','KC_hair_follicle')

# distinct, colour-blind-friendly palette for the eight KC states
kc_state_colors <- c(
  KC_suprabasal                    = '#4E79A7',
  KC_basal_quiescent               = '#A0CBE8',
  KC_terminal_differentiation      = '#B07AA1',
  KC_basal_activated               = '#FFBE7D',
  KC_hyperproliferative_inflammatory = '#F28E2B',
  KC_hyperproliferative_lesional   = '#E15759',
  KC_proliferating                 = '#59A14F',
  KC_hair_follicle                 = '#76B7B2'
)

pA <- ggplot(umap, aes(UMAP1, UMAP2, colour = factor(major_final, levels = major_levels))) +
  geom_point(size = 0.16, alpha = 0.75) +
  scale_colour_manual(values = major_colors, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.2), ncol = 2,
                               keywidth = unit(0.5,'lines'), keyheight = unit(0.7,'lines'))) +
  labs(x = 'UMAP1', y = 'UMAP2', title = 'A  Major cell types') +
  theme_nature(base_size = 7) +
  theme(legend.text = element_text(size = 5.2), legend.spacing.y = unit(0.1,'lines'))

umap_kc <- umap
umap_kc$state <- as.character(umap_kc$celltype_final)
umap_kc$state[is.na(umap_kc$state) | !umap_kc$state %in% kc_levels] <- 'Other'
pB <- ggplot(umap_kc, aes(UMAP1, UMAP2, colour = factor(state, levels = c('Other', kc_levels)))) +
  geom_point(size = 0.18, alpha = 0.8) +
  scale_colour_manual(values = c(Other = palette_11[['gray_light']], kc_state_colors), name = NULL,
                      labels = function(x) gsub('_', ' ', sub('^KC_', '', x))) +
  guides(colour = guide_legend(override.aes = list(size = 2.2), ncol = 1,
                               keywidth = unit(0.5,'lines'), keyheight = unit(0.72,'lines'))) +
  labs(x = 'UMAP1', y = 'UMAP2', title = 'B  KC states') +
  theme_nature(base_size = 7) +
  theme(legend.text = element_text(size = 5.2), legend.spacing.y = unit(0.05,'lines'))

meta$sample <- factor(meta$sample, levels = c('P1_NL','P1_L','P2_NL','P2_L','P3_NL','P3_L'))
comp <- aggregate(n ~ sample + major_final, data = data.frame(
  sample = meta$sample, major_final = factor(meta$major_final, levels = major_levels), n = 1), FUN = length)
comp$pct <- ave(comp$n, comp$sample, FUN = function(x) 100 * x / sum(x))
pC <- ggplot(comp, aes(sample, pct, fill = major_final)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = major_colors, name = NULL) +
  guides(fill = guide_legend(ncol = 1, keywidth = unit(0.5,'lines'), keyheight = unit(0.7,'lines'))) +
  labs(x = NULL, y = 'Cells within sample (%)', title = 'C  Major composition') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.text = element_text(size = 5.2))

# KC-state stability, complete grid, absent states shown as 0
kc_comp <- aggregate(n ~ state + sample, data = data.frame(
  state = factor(meta$celltype_final[meta$celltype_final %in% kc_levels], levels = kc_levels),
  sample = meta$sample[meta$celltype_final %in% kc_levels], n = 1), FUN = length)
kc_comp$pct <- ave(kc_comp$n, kc_comp$sample, FUN = function(x) 100 * x / sum(x))
grid <- expand.grid(state = kc_levels, sample = levels(meta$sample), stringsAsFactors = FALSE)
kd <- merge(grid, kc_comp[, c('state','sample','pct')], by = c('state','sample'), all.x = TRUE)
kd$pct[is.na(kd$pct)] <- 0
kd$sample <- factor(kd$sample, levels = levels(meta$sample))
kd$state <- factor(kd$state, levels = rev(kc_levels))
pD <- ggplot(kd, aes(sample, state, fill = pct)) +
  geom_tile(colour = 'white', linewidth = 0.6) +
  geom_text(aes(label = sprintf('%.1f', pct)), size = 2.2, colour = '#303030') +
  scale_fill_gradient(low = '#EDEDED', high = palette_11[['pink']], name = '% of KC') +
  scale_y_discrete(labels = function(x) gsub('_', ' ', sub('^KC_', '', x))) +
  labs(x = NULL, y = NULL, title = 'D  KC-state composition by sample') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), axis.text.y = element_text(size = 5.6))

p <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.0, 1.0), widths = c(1, 1))
save_pub(p, file.path(fig, 'Figure1_publication'), width = 7.4, height = 7.0, dpi = 300)

qc <- aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ sample, data = meta, FUN = median)
qc$n_cells <- as.numeric(table(meta$sample)[as.character(qc$sample)])
write.csv(qc, file.path(dat, 'GSE228421_sample_QC.csv'), row.names = FALSE)

cat('Cells shown:', nrow(meta), '\n')
cat('DONE 27 Figure 1 v2\n')
