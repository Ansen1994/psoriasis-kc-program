# 29_figure3_dc.R
# Draft Figure 3: DC composition, paired change, identity and program scores.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')

fig <- 'artifacts/figures'
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
labels <- c(
  'DC_cDC1_like', 'DC_CD1C', 'DC_LAMP3_CCR7', 'mregDC_like',
  'mregDC_activated', 'Langerhans', 'B_plasma_like'
)
samples <- c('P1_NL', 'P1_L', 'P2_NL', 'P2_L', 'P3_NL', 'P3_L')

delta <- read.csv('data/singlecell/DC_label_paired_delta.csv', check.names = FALSE)
delta$label <- factor(delta$label, levels = labels)
delta$patient <- factor(delta$patient, levels = c('P1', 'P2', 'P3'))

long <- rbind(
  data.frame(label = delta$label, patient = delta$patient, condition = 'Nonlesion',
             n_cells = delta$n_cells.Nonlesion, stringsAsFactors = FALSE),
  data.frame(label = delta$label, patient = delta$patient, condition = 'Lesion',
             n_cells = delta$n_cells.Lesion, stringsAsFactors = FALSE)
)
long$condition <- factor(long$condition, levels = c('Nonlesion', 'Lesion'))
long$x <- as.numeric(long$label) + ifelse(long$condition == 'Lesion', 0.12, -0.12)
pA <- ggplot(long, aes(x = x, y = log10(n_cells + 1), colour = patient, shape = condition)) +
  geom_line(aes(group = interaction(label, patient)), linewidth = 0.5, alpha = 0.55) +
  geom_point(size = 2.3) +
  scale_shape_manual(values = c(Nonlesion = 1, Lesion = 16), name = NULL) +
  scale_colour_manual(values = patient_colors, name = 'Patient') +
  scale_x_continuous(breaks = seq_along(labels), labels = labels) +
  labs(x = NULL, y = 'Cells per sample (log10[n+1])', title = 'A  Paired DC counts') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

main_labels <- c('DC_cDC1_like', 'DC_CD1C', 'DC_LAMP3_CCR7', 'mregDC_like')
main_delta <- delta[delta$label %in% main_labels, ]
pB <- ggplot(main_delta, aes(x = label, y = delta_pct, fill = patient)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = 'grey45') +
  geom_col(position = position_dodge(width = 0.72), width = 0.68) +
  scale_fill_manual(values = patient_colors, name = 'Patient') +
  labs(x = NULL, y = 'Delta percentage points', title = 'B  Main DC composition change') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

z <- read.csv('data/singlecell/DC_identity_panel_zscore.csv', check.names = FALSE)
rownames(z) <- z$gene
z <- z[, setdiff(colnames(z), 'gene'), drop = FALSE]
marker_order <- c(
  'XCR1','CLEC9A','WDFY4','BATF3','IRF8','CADM1','THBD',
  'CD1C','CD1B','CD1E','CLEC10A','FCER1A','ITGAX','IRF4',
  'CCR7','LAMP3','IDO1','CD83','FSCN1','CCL19','CCL22','IL4I1',
  'CD207','CD1A','CCR6','EPCAM'
)
present_markers <- intersect(marker_order, rownames(z))
z <- z[present_markers, , drop = FALSE]
z_long <- data.frame(
  gene = rep(rownames(z), times = ncol(z)),
  label = rep(colnames(z), each = nrow(z)),
  z = as.vector(as.matrix(z))
)
z_long$gene <- factor(z_long$gene, levels = rev(present_markers))
z_long$label <- factor(z_long$label, levels = labels)
pC1 <- ggplot(z_long, aes(x = label, y = gene, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']], midpoint = 0, name = 'row z') +
  labs(x = NULL, y = NULL, title = 'C1  DC marker identity') +
  theme_nature(base_size = 6.2) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

pos <- read.csv('data/singlecell/DC_cDC1_like_marker_positive_fraction.csv', check.names = FALSE)
pos$marker_class <- ifelse(pos$gene %in% c('XCR1','CLEC9A','WDFY4'), 'cDC1',
                           ifelse(pos$gene %in% c('CD1C','CLEC10A','FCER1A'), 'cDC2', 'Other'))
pC2 <- ggplot(pos, aes(x = reorder(gene, pct_positive), y = pct_positive, fill = marker_class)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = sprintf('%.1f', pct_positive)), hjust = -0.1, size = 2.1) +
  coord_flip() +
  scale_fill_manual(values = c(cDC1 = palette_11[['pink']], cDC2 = palette_11[['blue']], Other = palette_11[['gray']]), guide = 'none') +
  scale_y_continuous(limits = c(0, 75)) +
  labs(x = NULL, y = '% positive in cluster16', title = 'C2  Identity-marker positivity') +
  theme_nature(base_size = 6.2)
pC <- pC1 | pC2

sc <- read.csv('data/singlecell/DC_panel_scores_by_group_sample.csv', check.names = FALSE)
sc <- sc[sc$panel %in% c('cDC1','cDC2','mregDC','Langerhans'), ]
sc$group <- factor(sc$group, levels = labels)
sc$panel <- factor(sc$panel, levels = c('cDC1','cDC2','mregDC','Langerhans'))
sc$sample <- factor(sc$sample, levels = samples)
sc$z <- ave(sc$score, interaction(sc$group, sc$panel), FUN = function(x) as.numeric(scale(x)))
pD <- ggplot(sc, aes(x = sample, y = group, fill = z)) +
  geom_tile() +
  facet_wrap(~ panel, ncol = 4) +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']], midpoint = 0, name = 'row z') +
  labs(x = NULL, y = NULL, title = 'D  DC program scores across samples') +
  theme_nature(base_size = 6.2) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

p <- (pA | pB) / pC / pD + plot_layout(heights = c(1.0, 1.55, 0.9))
save_pub(p, file.path(fig, 'FigureS1_DC_publication'), width = 7.2, height = 7.0, dpi = 300)

cat('DC labels:', length(labels), '\n')
cat('DONE 29 Figure 3 draft\n')
