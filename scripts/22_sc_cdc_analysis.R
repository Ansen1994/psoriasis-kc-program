# 22_sc_cdc_analysis.R -- cDC1-like / cDC2 / mregDC compartment analysis
# Reads the frozen object only; no QC, Harmony, annotation or upstream rerun.
options(stringsAsFactors = FALSE)
.libPaths(c('E:/R-4.4.2/library'))
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(patchwork)
})
set.seed(20261112)
out <- 'data/singlecell'; fig <- 'artifacts/singlecell'
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(fig, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
obj <- subset(obj, cells = colnames(obj)[obj$major_final != 'LowQuality_lowFeature_highMT'])
obj$sample <- factor(as.character(obj$sample), levels = c('P1_NL','P1_L','P2_NL','P2_L','P3_NL','P3_L'))
obj$patient <- factor(as.character(obj$patient), levels = c('P1','P2','P3'))
obj$condition <- factor(as.character(obj$condition), levels = c('Nonlesion','Lesion'))
cat('cells after low-quality exclusion:', ncol(obj), '\n')

# ---- 1. Unified display labels (derived in memory only; rds is never written)
is_cl16 <- as.character(obj@meta.data[['seurat_clusters']]) == '16'
stopifnot(sum(is_cl16) == 1200L)
ct <- as.character(obj$celltype_final)
c3 <- as.character(obj$cluster3_subtype)
c20 <- as.character(obj$cluster20_subtype)
revised <- ct
revised[is_cl16] <- 'DC_cDC1_like'
revised[!is.na(c3) & c3 == 'DC_CD1C'] <- 'DC_CD1C'
revised[!is.na(c3) & c3 == 'DC_LAMP3_CCR7'] <- 'DC_LAMP3_CCR7'
revised[!is.na(c20) & c20 == 'mregDC_like'] <- 'mregDC_like'
revised[!is.na(c20) & c20 == 'mregDC_activated'] <- 'mregDC_activated'
revised[!is.na(c20) & c20 == 'B_plasma_like'] <- 'B_plasma_like'
main_levels <- c('DC_cDC1_like','DC_CD1C','DC_LAMP3_CCR7','mregDC_like')
minor_levels <- c('mregDC_activated','Langerhans','B_plasma_like')
obj$dc_label_revised <- factor(revised, levels = c(main_levels, minor_levels,
                                                   setdiff(sort(unique(revised)), c(main_levels, minor_levels))))
print(table(obj$dc_label_revised, useNA='ifany'))

# ---- 2. Marker panels
panel <- list(
  cDC1 = c('XCR1','CLEC9A','WDFY4','BATF3','IRF8','CADM1','THBD'),
  cDC2 = c('CD1C','CD1B','CD1E','CLEC10A','FCER1A','ITGAX','IRF4'),
  mregDC = c('CCR7','LAMP3','IDO1','CD83','FSCN1','CCL19','CCL22','IL4I1'),
  Langerhans = c('CD207','CD1A','CD1E','CCR6','EPCAM'),
  pDC = c('LILRA4','IRF7','GZMB','TCF4','IL3RA','CLEC4C','SERPINF1'),
  macrophage = c('C1QA','C1QB','CD68','MRC1','APOE','CD163','MSR1','FOLR2'),
  monocyte = c('S100A8','S100A9','FCGR3A','CD14','LYZ','VCAN','FCN1','CSF1R'),
  KC_contam = c('KRT1','KRT10','KRT14','KRT5','KRT6A','KRT16','KRT17','S100A7','FLG','LOR'),
  T_contam = c('CD3D','CD3E','CD2','TRAC','IL7R','CD8A'),
  fibroblast = c('COL1A1','COL1A2','COL3A1','DCN','LUM','PDGFRA')
)
all_genes <- unique(unlist(panel))
avail <- all_genes[all_genes %in% rownames(obj)]
missing <- setdiff(all_genes, avail)
cat('markers available:', length(avail), ' missing:', paste(missing, collapse=','), '\n')

# ---- 3. Composition: four main + three minor groups, per sample
focus <- c(main_levels, minor_levels)
comp <- as.data.frame(table(label = as.character(obj$dc_label_revised), sample = as.character(obj$sample)),
                     stringsAsFactors = FALSE)
names(comp) <- c('label','sample','n_cells')
comp <- comp[comp$label %in% focus & comp$n_cells > 0, ]
comp$label_system <- 'dc_label_revised'
comp$patient <- sub('_.*$','',comp$sample)
comp$condition <- ifelse(grepl('_L$',comp$sample),'Lesion','Nonlesion')
tot <- table(obj$sample)
comp$total_cells_in_sample <- as.integer(tot[comp$sample])
comp$pct_of_sample <- 100 * comp$n_cells / comp$total_cells_in_sample
comp <- comp[,c('label','label_system','sample','patient','condition','n_cells','total_cells_in_sample','pct_of_sample')]
write.csv(comp, file.path(out,'DC_all_label_composition_by_sample.csv'), row.names = FALSE)

# Fill explicit zero counts so every patient has all three paired observations.
full <- expand.grid(label = focus, patient = c('P1','P2','P3'), condition = c('Nonlesion','Lesion'),
                    stringsAsFactors = FALSE)
full$sample <- paste0(full$patient, ifelse(full$condition == 'Lesion','_L','_NL'))
full$total_cells_in_sample <- as.integer(tot[full$sample])
full <- merge(full, comp[,c('label','patient','condition','n_cells')],
              by = c('label','patient','condition'), all.x = TRUE)
full$n_cells[is.na(full$n_cells)] <- 0L
full$pct_of_sample <- 100 * full$n_cells / full$total_cells_in_sample
full$label_system <- 'dc_label_revised'
full <- full[,c('label','label_system','sample','patient','condition','n_cells','total_cells_in_sample','pct_of_sample')]
full$label <- factor(full$label, levels = focus)

nl <- full[full$condition == 'Nonlesion', c('label','patient','n_cells','pct_of_sample')]
l  <- full[full$condition == 'Lesion',    c('label','patient','n_cells','pct_of_sample')]
names(nl)[3:4] <- c('n_cells.Nonlesion','pct_of_sample.Nonlesion')
names(l)[3:4]  <- c('n_cells.Lesion','pct_of_sample.Lesion')
piv <- merge(nl, l, by = c('label','patient'), all = TRUE, sort = FALSE)
piv$delta_n <- piv$n_cells.Lesion - piv$n_cells.Nonlesion
piv$delta_pct <- piv$pct_of_sample.Lesion - piv$pct_of_sample.Nonlesion
piv <- piv[,c('label','patient','n_cells.Nonlesion','n_cells.Lesion','delta_n','delta_pct')]
write.csv(piv, file.path(out,'DC_label_paired_delta.csv'), row.names = FALSE)
cat('\n=== DC paired deltas (NL -> L) ===\n'); print(piv, row.names = FALSE)

# Direction consistency is descriptive only: n=3, no significance tests.
dir_tab <- aggregate(delta_n ~ label, data = piv, FUN = function(x) c(
  n_up = sum(x > 0), n_down = sum(x < 0), n_zero = sum(x == 0),
  median_delta = median(x)))
write.csv(data.frame(label = dir_tab$label,
                     n_up = dir_tab$delta_n[,'n_up'],
                     n_down = dir_tab$delta_n[,'n_down'],
                     n_zero = dir_tab$delta_n[,'n_zero'],
                     median_delta_n = dir_tab$delta_n[,'median_delta']),
          file.path(out,'DC_label_direction_summary.csv'), row.names = FALSE)

# ---- 4. Identity: marker average expression + positive fractions inside cluster 16
id_markers <- c('XCR1','CLEC9A','WDFY4','CD1C','CD207','CD1A','CLEC10A','FCER1A','ITGAX')
id_markers <- intersect(id_markers, rownames(obj))
cl16 <- subset(obj, cells = colnames(obj)[is_cl16])
rna16 <- LayerData(cl16, assay = 'RNA', layer = 'data')
pos16 <- as.matrix(t(rna16[id_markers,,drop = FALSE]) > 0)
pos_df <- data.frame(gene = id_markers,
                     n_positive = as.integer(colSums(pos16)),
                     n_cells = nrow(pos16),
                     pct_positive = 100 * colMeans(pos16), row.names = NULL)
write.csv(pos_df, file.path(out,'DC_cDC1_like_marker_positive_fraction.csv'), row.names = FALSE)
print(pos_df)

# ---- 5. Marker-panel average expression across the unified labels
group_use <- c(main_levels, 'mregDC_activated','Langerhans','B_plasma_like')
group_use <- intersect(group_use, unique(as.character(obj$dc_label_revised)))
sub <- subset(obj, cells = colnames(obj)[as.character(obj$dc_label_revised) %in% group_use])
avg <- AverageExpression(sub, assays = 'RNA', features = avail, group.by = 'dc_label_revised', layer = 'data')$RNA
avg <- as.matrix(avg)
colnames(avg) <- gsub('-','_',colnames(avg))
write.csv(data.frame(gene = rownames(avg), avg, check.names = FALSE),
          file.path(out,'DC_identity_panel_average_expression.csv'), row.names = FALSE)
z <- t(scale(t(avg)))
z[is.na(z)] <- 0
write.csv(data.frame(gene = rownames(z), z, check.names = FALSE),
          file.path(out,'DC_identity_panel_zscore.csv'), row.names = FALSE)

# ---- 6. AddModuleScore per cell, then aggregate to group x sample
for (p in names(panel)) {
  g <- intersect(panel[[p]], rownames(obj))
  if (length(g) >= 2) {
    obj[[paste0('sc_',p)]] <- AddModuleScore(obj, features = list(g),
                                             name = paste0('sc_',p), assay = 'RNA')[[paste0('sc_',p,'1')]]
  }
}
score_cols <- grep('^sc_', colnames(obj@meta.data), value = TRUE)
sc_long <- do.call(rbind, lapply(score_cols, function(cc) {
  d <- aggregate(obj@meta.data[[cc]], by = list(group = as.character(obj$dc_label_revised),
                                                sample = as.character(obj$sample)), FUN = mean)
  names(d) <- c('group','sample','score'); d$panel <- sub('^sc_','',cc); d
}))
sc_long$patient <- sub('_.*$','',sc_long$sample)
sc_long$condition <- ifelse(grepl('_L$',sc_long$sample),'Lesion','Nonlesion')
sc_long <- sc_long[sc_long$group %in% group_use, ]
write.csv(sc_long, file.path(out,'DC_panel_scores_by_group_sample.csv'), row.names = FALSE)

# ---- 7. Figure 29: composition (3 panels, every patient visible)
plot_levels <- c(main_levels, 'mregDC_activated','Langerhans')
fd <- full[full$label %in% plot_levels, ]
fd$label <- factor(as.character(fd$label), levels = plot_levels)
fd$patient <- factor(fd$patient, levels = c('P1','P2','P3'))
fd$condition <- factor(fd$condition, levels = c('Nonlesion','Lesion'))
fd$panel_x <- as.numeric(fd$label) + ifelse(fd$condition == 'Lesion', 0.12, -0.12)
pA <- ggplot(fd, aes(x = panel_x, y = n_cells + 0.5, colour = patient)) +
  geom_line(aes(group = interaction(label, patient)), linewidth = 0.55, alpha = 0.65) +
  geom_point(aes(shape = condition), size = 2.7) +
  scale_y_log10() +
  scale_shape_manual(values = c(Nonlesion = 1, Lesion = 16), name = NULL) +
  scale_colour_manual(values = c(P1 = '#D55E00', P2 = '#0072B2', P3 = '#009E73')) +
  scale_x_continuous(breaks = seq_along(plot_levels), labels = plot_levels) +
  labs(x = NULL, y = 'Cells per sample (log10, +0.5)', colour = 'Patient',
       title = 'A  Paired NL -> lesion cell counts',
       subtitle = 'Open = nonlesion; filled = lesion; n=3 descriptive only') +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 32, hjust = 1),
                                  panel.grid.minor = element_blank())

pd <- piv[piv$label %in% plot_levels, ]
pd$label <- factor(as.character(pd$label), levels = plot_levels)
pd$patient <- factor(pd$patient, levels = c('P1','P2','P3'))
pB <- ggplot(pd, aes(x = label, y = delta_n, fill = patient)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = 'grey45') +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c(P1 = '#D55E00', P2 = '#0072B2', P3 = '#009E73')) +
  labs(x = NULL, y = 'Lesion - nonlesion cells', fill = 'Patient',
       title = 'B  Absolute change per patient') +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 32, hjust = 1),
                                  panel.grid.minor = element_blank())

fd$panel_x <- as.numeric(fd$label) + ifelse(fd$condition == 'Lesion', 0.12, -0.12)
pC <- ggplot(fd, aes(x = panel_x, y = pct_of_sample, colour = patient)) +
  geom_line(aes(group = interaction(label, patient)), linewidth = 0.55, alpha = 0.65) +
  geom_point(aes(shape = condition), size = 2.5) +
  scale_shape_manual(values = c(Nonlesion = 1, Lesion = 16), name = NULL) +
  scale_colour_manual(values = c(P1 = '#D55E00', P2 = '#0072B2', P3 = '#009E73')) +
  scale_x_continuous(breaks = seq_along(plot_levels), labels = plot_levels) +
  labs(x = NULL, y = '% of all cells in sample', colour = 'Patient',
       title = 'C  Within-sample fraction', subtitle = 'Open = nonlesion; filled = lesion') +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 32, hjust = 1),
                                  panel.grid.minor = element_blank())
p29 <- pA / (pB | pC) + plot_layout(heights = c(1.05, 1))
ggsave(file.path(fig,'29_DC_label_composition_paired.pdf'), p29, width = 12.5, height = 9)
png(file.path(fig,'29_DC_label_composition_paired.png'), width = 1875, height = 1350, res = 150, type = 'cairo')
print(p29); dev.off()

# ---- 8. Figure 30: identity heatmap + positive fractions (3 panels)
hm <- z[, intersect(group_use, colnames(z)), drop = FALSE]
gene_ord <- unique(unlist(panel[c('cDC1','cDC2','mregDC','Langerhans')]))
gene_ord <- intersect(gene_ord, rownames(hm))
hm <- hm[gene_ord,,drop = FALSE]
hm_df <- data.frame(gene = factor(rownames(hm), levels = rev(rownames(hm))), hm, check.names = FALSE)
hm_long <- reshape(hm_df, direction = 'long', varying = colnames(hm), v.names = 'z',
                   timevar = 'group', times = colnames(hm), idvar = 'gene')
hm_long$group <- factor(hm_long$group, levels = colnames(hm))
p30a <- ggplot(hm_long, aes(x = group, y = gene, fill = z)) +
  geom_tile(colour = 'white', linewidth = 0.15) +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B', midpoint = 0) +
  labs(x = NULL, y = NULL, fill = 'row z', title = 'A  Marker-panel identity') +
  guides(fill = guide_colourbar(order = 2)) +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 35, hjust = 1),
                                  panel.grid = element_blank())

pos_plot <- pos_df[pos_df$gene %in% c('XCR1','CLEC9A','WDFY4','CD1C','CD207'), ]
pos_plot$gene <- factor(pos_plot$gene, levels = c('XCR1','CLEC9A','WDFY4','CD1C','CD207'))
p30b <- ggplot(pos_plot, aes(x = gene, y = pct_positive)) +
  geom_col(fill = '#3B6EA8', width = 0.62) +
  geom_text(aes(label = sprintf('%d/%d', n_positive, n_cells)), vjust = -0.35, size = 2.6) +
  coord_cartesian(ylim = c(0, 82)) +
  labs(x = NULL, y = '% positive (expression > 0)', title = 'B  cluster 16 marker positivity',
       subtitle = sprintf('XCR1+ %d/%d; CLEC9A+ %d/%d; double+ %d/%d',
                          pos_df$n_positive[pos_df$gene=='XCR1'], 1200,
                          pos_df$n_positive[pos_df$gene=='CLEC9A'], 1200,
                          sum(pos16[,'XCR1'] & pos16[,'CLEC9A']), 1200)) +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())

# Patient-level positivity for transparency.
id_stats <- read.csv(file.path(out,'DC_cDC1_like_identity_stats.csv'), check.names = FALSE)
idp <- id_stats[id_stats$scope == 'cluster16_by_sample', ]
idp$sample_lab <- factor(paste0(idp$patient, ifelse(idp$condition == 'Lesion','_L','_NL')),
                         levels = c('P1_NL','P1_L','P2_NL','P2_L','P3_NL','P3_L'))
id_long <- rbind(
  data.frame(sample_lab = idp$sample_lab, marker = 'XCR1', pct = idp$XCR1_pos_pct),
  data.frame(sample_lab = idp$sample_lab, marker = 'CLEC9A', pct = idp$CLEC9A_pos_pct),
  data.frame(sample_lab = idp$sample_lab, marker = 'CD1C', pct = idp$CD1C_pos_pct)
)
id_long$marker <- factor(id_long$marker, levels = c('XCR1','CLEC9A','CD1C'))
p30c <- ggplot(id_long, aes(x = sample_lab, y = pct, colour = marker, group = marker)) +
  geom_line(linewidth = 0.55) + geom_point(size = 2) +
  scale_colour_manual(values = c(XCR1 = '#B2182B', CLEC9A = '#1B7837', CD1C = '#7570B3')) +
  labs(x = NULL, y = '% positive', colour = NULL, title = 'C  Positivity by patient/sample') +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 35, hjust = 1),
                                  panel.grid.minor = element_blank())
p30 <- p30a | (p30b / p30c) + plot_layout(widths = c(1.25, 1))
ggsave(file.path(fig,'30_DC_identity_heatmap.pdf'), p30, width = 13, height = 8.5)
png(file.path(fig,'30_DC_identity_heatmap.png'), width = 1950, height = 1275, res = 150, type = 'cairo')
print(p30); dev.off()

# ---- 9. Figure 31: program scores (3 panels)
ss <- sc_long[sc_long$group %in% group_use & sc_long$panel %in% c('cDC1','cDC2','mregDC','Langerhans'), ]
ss$group <- factor(ss$group, levels = group_use)
ss$panel <- factor(ss$panel, levels = c('cDC1','cDC2','mregDC','Langerhans'))
p31a <- ggplot(ss, aes(x = group, y = score, fill = condition)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, alpha = 0.6, position = position_dodge(width = 0.78)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.78), size = 1.4, alpha = 0.85) +
  facet_wrap(~panel, scales = 'free_y', ncol = 4) +
  scale_fill_manual(values = c(Nonlesion = '#9ECAE1', Lesion = '#C0392B'), name = NULL) +
  labs(x = NULL, y = 'Mean AddModuleScore', title = 'A  Program scores by group and condition') +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 40, hjust = 1),
                                  panel.grid.minor = element_blank())

main_sc <- ss[ss$group %in% main_levels & ss$panel %in% c('cDC1','cDC2','mregDC'), ]
delta_rows <- lapply(split(main_sc, list(main_sc$group, main_sc$panel), drop = TRUE), function(d) {
  nl <- d[d$condition == 'Nonlesion', c('patient','score')]; names(nl)[2] <- 'score_NL'
  l <- d[d$condition == 'Lesion', c('patient','score')]; names(l)[2] <- 'score_L'
  m <- merge(nl, l, by = 'patient')
  if (!nrow(m)) return(NULL)
  data.frame(group = d$group[1], panel = d$panel[1], patient = m$patient,
             score_NL = m$score_NL, score_L = m$score_L, delta_score = m$score_L - m$score_NL)
})
delta_sc <- do.call(rbind, delta_rows)
write.csv(delta_sc, file.path(out,'DC_main_panel_score_paired_delta.csv'), row.names = FALSE)
p31b <- ggplot(delta_sc, aes(x = interaction(group, panel, sep = ' | '), y = delta_score, fill = patient)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = 'grey45') +
  geom_col(position = position_dodge(width = 0.72), width = 0.68) +
  scale_fill_manual(values = c(P1 = '#D55E00', P2 = '#0072B2', P3 = '#009E73')) +
  labs(x = NULL, y = 'Lesion - nonlesion score', fill = 'Patient',
       title = 'B  Paired change in main groups') +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 40, hjust = 1),
                                  panel.grid.minor = element_blank())

# Panel C: mean score across the four main groups, per sample, as a compact heatmap.
sc_heat <- ss[ss$group %in% main_levels & ss$panel %in% c('cDC1','cDC2','mregDC'), ]
sc_heat$sample_lab <- factor(sc_heat$sample, levels = c('P1_NL','P1_L','P2_NL','P2_L','P3_NL','P3_L'))
sc_heat$cell_lab <- paste(sc_heat$group, sc_heat$panel, sep = ' | ')
sc_heat$z <- ave(sc_heat$score, sc_heat$cell_lab, FUN = function(x) as.numeric(scale(x)))
p31c <- ggplot(sc_heat, aes(x = sample_lab, y = cell_lab, fill = z)) +
  geom_tile(colour = 'white', linewidth = 0.25) +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B', midpoint = 0) +
  labs(x = NULL, y = NULL, fill = 'row z', title = 'C  Group x sample score landscape') +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 35, hjust = 1),
                                  panel.grid = element_blank())
p31 <- p31a / (p31b | p31c) + plot_layout(heights = c(1, 1))
ggsave(file.path(fig,'31_DC_panel_scores.pdf'), p31, width = 13, height = 9)
png(file.path(fig,'31_DC_panel_scores.png'), width = 1950, height = 1350, res = 150, type = 'cairo')
print(p31); dev.off()

writeLines(capture.output(sessionInfo()), file.path(out,'sessionInfo_DC_analysis.txt'))
cat('\nDONE 22 DC analysis\n')
