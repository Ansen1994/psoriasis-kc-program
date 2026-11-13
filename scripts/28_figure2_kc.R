# 28_figure2_kc.R
# Draft Figure 2: KC-state composition, paired change, pseudobulk DE,
# marker identity and bulk concordance.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})
source('analysis/00_plot_style.R')

fig <- 'artifacts/figures'
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

kc_levels <- c(
  'KC_suprabasal', 'KC_basal_quiescent', 'KC_terminal_differentiation',
  'KC_basal_activated', 'KC_hyperproliferative_inflammatory',
  'KC_hyperproliferative_lesional', 'KC_proliferating', 'KC_hair_follicle'
)
sample_levels <- c('P1_NL', 'P1_L', 'P2_NL', 'P2_L', 'P3_NL', 'P3_L')
kc_colors <- kc_state_colors

comp <- read.csv('data/singlecell/KC_composition_by_sample.csv', check.names = FALSE)
comp$state <- factor(comp$state, levels = kc_levels)
comp$sample <- factor(comp$sample, levels = sample_levels)
comp$condition <- ifelse(grepl('_L$', comp$sample), 'Lesion', 'Nonlesion')
pA <- ggplot(comp, aes(x = sample, y = prop_within_kc * 100, fill = state)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = kc_colors, name = NULL) +
  labs(x = NULL, y = '% of KC compartment', title = 'A  KC-state composition') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.key.height = unit(0.75, 'lines'))

delta <- read.csv('data/singlecell/KC_composition_patient_delta.csv', check.names = FALSE)
delta$state <- factor(delta$state, levels = kc_levels)
delta$patient <- factor(delta$patient, levels = c('P1', 'P2', 'P3'))
delta$delta_pct_points <- delta$delta_prop * 100
pB <- ggplot(delta, aes(x = state, y = delta_pct_points, colour = patient)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = 'grey45') +
  geom_point(position = position_dodge(width = 0.5), size = 2.1) +
  scale_colour_manual(values = patient_colors, name = 'Patient') +
  labs(x = NULL, y = 'Lesion - nonlesion (% points)', title = 'B  Paired KC-state change') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

volcano_rows <- lapply(
  c('KC_proliferating', 'KC_hair_follicle'),
  function(st) {
    d <- read.csv(file.path('data/singlecell', paste0('KC_pseudobulk_DE_', st, '.csv')),
                  check.names = FALSE)
    d$analysis <- st
    d
  }
)
volcano <- do.call(rbind, volcano_rows)
volcano$analysis <- factor(volcano$analysis, levels = c('KC_proliferating', 'KC_hair_follicle'))
volcano <- volcano[
  !grepl('^RP[LS]', volcano$gene) &
  !grepl('^MT-', volcano$gene) &
  !grepl('TOTALSEQ', volcano$gene) &
  !grepl('^AHH', volcano$gene), ]
volcano$y <- pmin(-log10(pmax(volcano$adj.P.Val, 1e-20)), 20)
volcano$direction <- ifelse(volcano$logFC > 0, 'Up', 'Down')
volcano$highlight <- volcano$direction_consistent_3of3 & abs(volcano$median_log2FC) >= 1
lab_df <- do.call(rbind, lapply(split(volcano, volcano$analysis), function(d) {
  d <- d[d$highlight, , drop = FALSE]
  d <- d[order(-abs(d$logFC)), , drop = FALSE]
  head(d, 4)
}))
lab_df <- lab_df[!is.na(lab_df$gene), ]
pC <- ggplot(volcano, aes(x = logFC, y = y, colour = direction)) +
  geom_point(data = volcano[!volcano$highlight, ], size = 0.6, alpha = 0.35) +
  geom_point(data = volcano[volcano$highlight, ], size = 1.2, alpha = 0.85) +
  geom_vline(xintercept = 0, linewidth = 0.35, colour = 'grey55') +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', linewidth = 0.35, colour = 'grey55') +
  geom_text_repel(data = lab_df, aes(label = gene), size = 2.2, max.overlaps = 20, seed = 1) +
  facet_wrap(~ analysis, ncol = 2, scales = 'free') +
  scale_colour_manual(values = c(Up = palette_11[['pink']], Down = palette_11[['blue']]), guide = 'none') +
  labs(x = 'limma log2FC (lesion vs nonlesion)', y = '-log10 adjusted P',
       title = 'C  State-specific pseudobulk DE') +
  theme_nature(base_size = 7)

obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
meta <- obj@meta.data
kc_cells <- colnames(obj)[meta$celltype_final %in% kc_levels]
kc_obj <- subset(obj, cells = kc_cells)
markers <- c('KRT5','KRT14','KRT1','KRT10','KRT6A','S100A7','S100A8','MKI67','TOP2A')
markers <- intersect(markers, rownames(kc_obj))
pD <- DotPlot(kc_obj, features = markers, group.by = 'celltype_final', assay = 'RNA') +
  RotatedAxis() +
  scale_colour_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']], midpoint = 0, name = 'Avg exp') +
  labs(x = NULL, y = NULL, title = 'D  KC-state marker identity') +
  theme_nature(base_size = 6.5) +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1, size = 5.5),
    legend.position = 'right'
  )

bulk_long <- read.csv('data/singlecell/KC_bulk_intersection_long.csv', check.names = FALSE)
bulk_long <- bulk_long[
  bulk_long$analysis == 'KC_proliferating' &
  !grepl('^RP[LS]', bulk_long$gene) &
  !grepl('^MT-', bulk_long$gene) &
  !grepl('TOTALSEQ', bulk_long$gene) &
  !grepl('^AHH', bulk_long$gene), ]
wide_bulk <- reshape(
  bulk_long[, c('gene','bulk_cohort','bulk_sig_same_direction','logFC_bulk')],
  idvar = 'gene', timevar = 'bulk_cohort', direction = 'wide'
)
wide_bulk$both <- wide_bulk$bulk_sig_same_direction.GSE13355 &
  wide_bulk$bulk_sig_same_direction.GSE30999
wide_bulk <- merge(
  wide_bulk,
  unique(bulk_long[, c('gene','median_log2FC')]),
  by = 'gene'
)
eligible <- which(wide_bulk$both)
top_genes <- wide_bulk$gene[eligible][
  order(-abs(wide_bulk$median_log2FC[eligible]))[seq_len(min(12, length(eligible)))]
]
bulk_plot <- bulk_long[bulk_long$gene %in% top_genes, c('gene','bulk_cohort','logFC_bulk')]
sc_plot <- unique(bulk_long[bulk_long$gene %in% top_genes, c('gene','logFC_sc')])
sc_plot$bulk_cohort <- 'Single-cell'
names(sc_plot)[2] <- 'logFC_bulk'
bulk_plot <- rbind(sc_plot, bulk_plot)
bulk_plot$gene <- factor(bulk_plot$gene, levels = rev(top_genes))
bulk_plot$bulk_cohort <- factor(bulk_plot$bulk_cohort,
                                levels = c('Single-cell','GSE13355','GSE30999','GSE14905'))
pE <- ggplot(bulk_plot, aes(x = bulk_cohort, y = gene, fill = pmax(pmin(logFC_bulk, 6), -6))) +
  geom_tile() +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']], midpoint = 0,
                       limits = c(-6, 6), oob = scales::squish, name = 'log2FC') +
  labs(x = NULL, y = NULL, title = 'E  KC candidate direction concordance') +
  theme_nature(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

p <- (pA | pB) / (pC | pD) / pE + plot_layout(heights = c(1.15, 1.25, 0.75))
save_pub(p, file.path(fig, 'Figure2_publication'), width = 7.4, height = 8.0, dpi = 300)

cat('Volcano genes shown:', nrow(volcano), '\n')
cat('DONE 28 Figure 2 draft\n')
