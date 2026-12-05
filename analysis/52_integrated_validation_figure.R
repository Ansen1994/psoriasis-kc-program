# 52_integrated_validation_figure.R
# Build Figure 5 from the frozen three-cohort external audit.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})
source('analysis/00_plot_style.R')

input_dir <- 'data/integrated_validation'
signature_file <- 'data/signature/KC_proliferating_signature.csv'
out_dir <- 'artifacts/integrated_validation'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

score_summary <- read.csv(file.path(input_dir, 'cohort_score_summary.csv'),
                          check.names = FALSE)
paired <- read.csv(file.path(input_dir, 'paired_patient_scores.csv'),
                   check.names = FALSE)
leave_one_out <- read.csv(file.path(input_dir, 'missing_gene_sensitivity.csv'),
                          check.names = FALSE)
signature <- read.csv(signature_file, check.names = FALSE)

primary <- score_summary[grepl('primary', score_summary$score_method), , drop = FALSE]
primary$cohort <- factor(primary$cohort,
                         levels = c('GSE41664', 'GSE6710', 'GSE154200'))
primary <- primary[order(primary$cohort), ]

stopifnot(
  nrow(primary) == 3L,
  sum(primary$n_pairs) == 154L,
  sum(primary$n_samples) == 308L,
  all(primary$n_pairs_positive == primary$n_pairs)
)

paired_primary <- merge(
  paired,
  primary[, c('cohort', 'score_method')],
  by = c('cohort', 'score_method'),
  all = FALSE
)
paired_primary$cohort <- factor(paired_primary$cohort,
                                levels = levels(primary$cohort))
stopifnot(nrow(paired_primary) == 154L, all(paired_primary$delta > 0))

cohort_colors <- c(
  GSE41664 = palette_11[['slate']],
  GSE6710 = palette_11[['blue']],
  GSE154200 = palette_11[['pink']]
)

panel_a_df <- data.frame(
  x = c(0.50, 0.18, 0.50, 0.82),
  y = c(0.83, 0.42, 0.42, 0.42),
  label = c(
    'Locked 30-gene KC program\n15 up + 15 down',
    'GSE41664\n53 pairs | 106 samples\nFrozen parameters',
    'GSE6710\n13 pairs | 26 samples\n26-gene z-score',
    'GSE154200\n88 pairs | 176 samples\n30-gene z-score'
  )
)

segments_a <- data.frame(
  x = c(0.50, 0.50, 0.50),
  xend = c(0.18, 0.50, 0.82),
  y = c(0.74, 0.74, 0.74),
  yend = c(0.51, 0.51, 0.51)
)

pA <- ggplot() +
  geom_segment(data = segments_a,
               aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.45, colour = '#707070',
               arrow = arrow(length = unit(1.3, 'mm'), type = 'closed')) +
  geom_label(data = panel_a_df,
             aes(x = x, y = y, label = label),
             fill = c('#F3F6F8', rep('#F8FAFC', 3)),
             colour = '#202020', size = 1.95, lineheight = 0.92,
             label.padding = unit(1.1, 'mm'), label.r = unit(1.2, 'mm'),
             linewidth = 0.25) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.27, 0.95), clip = 'off') +
  labs(title = 'A  Three independent paired cohorts') +
  theme_void(base_size = 7) +
  theme_nature(base_size = 7, legend_position = 'none') +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank(),
        plot.title = element_text(size = 8, face = 'bold', hjust = 0))

forest_df <- primary
forest_df$label <- sprintf(
  '%s  %d pairs\nAUC %.3f (%.3f-%.3f)',
  forest_df$cohort,
  forest_df$n_pairs,
  forest_df$auc,
  forest_df$auc_ci_low,
  forest_df$auc_ci_high
)

pB <- ggplot(forest_df, aes(y = factor(cohort, levels = rev(levels(cohort))))) +
  geom_errorbarh(aes(xmin = auc_ci_low, xmax = auc_ci_high, colour = cohort),
                 height = 0.16, linewidth = 0.65) +
  geom_point(aes(x = auc, colour = cohort), size = 2.2) +
  geom_text(aes(x = 0.972, label = label), hjust = 0, size = 2.2,
            lineheight = 0.95, colour = '#202020') +
  scale_colour_manual(values = cohort_colors, guide = 'none') +
  scale_x_continuous(limits = c(0.968, 1.008),
                     breaks = c(0.975, 0.985, 0.995, 1.000)) +
  labs(x = 'AUC (95% CI)', y = NULL,
       title = 'B  Lesional versus nonlesional discrimination') +
  theme_nature(base_size = 7, legend_position = 'none') +
  theme(axis.text.y = element_text(face = 'bold'))

pC <- ggplot(paired_primary, aes(x = cohort, y = delta, colour = cohort)) +
  geom_hline(yintercept = 0, linewidth = 0.35, linetype = 'dashed',
             colour = '#808080') +
  geom_boxplot(width = 0.44, outlier.shape = NA, fill = NA,
               linewidth = 0.38, colour = '#505050') +
  geom_jitter(width = 0.12, height = 0, size = 0.95, alpha = 0.65) +
  stat_summary(fun = median, geom = 'point', shape = 23, size = 1.8,
               fill = 'white', colour = '#202020', stroke = 0.65) +
  scale_colour_manual(values = cohort_colors, guide = 'none') +
  labs(x = NULL, y = 'Paired delta score (lesion - nonlesion)',
       title = 'C  Within-patient direction in all 154 pairs') +
  theme_nature(base_size = 7, legend_position = 'none')

gene_order <- signature$gene
leave_one_out$cohort <- factor(leave_one_out$cohort, levels = levels(primary$cohort))
leave_one_out$removed_gene <- factor(leave_one_out$removed_gene,
                                     levels = rev(gene_order))

pD <- ggplot(leave_one_out, aes(x = auc, y = removed_gene, colour = cohort)) +
  geom_vline(data = primary, aes(xintercept = auc, colour = cohort),
             linewidth = 0.35, linetype = 'dotted', show.legend = FALSE) +
  geom_point(size = 0.85) +
  facet_wrap(~ cohort, nrow = 1) +
  scale_colour_manual(values = cohort_colors, guide = 'none') +
  scale_x_continuous(labels = number_format(accuracy = 0.001),
                     breaks = scales::breaks_pretty(n = 3)) +
  labs(x = 'AUC after removing one gene', y = NULL,
       title = 'D  Leave-one-gene sensitivity') +
  theme_nature(base_size = 7, legend_position = 'none') +
  theme(axis.text.y = element_text(size = 3.6),
        strip.text = element_text(size = 5.8, face = 'bold'),
        panel.spacing.x = unit(3, 'mm'))

figure <- (pA | pB) / (pC | pD) +
  plot_layout(heights = c(0.82, 1.18), widths = c(1, 1.12))

save_pub(figure, file.path(out_dir, 'Figure5_integrated_validation'),
         width = 8.2, height = 8.0, dpi = 300)

write.csv(
  data.frame(
    cohort = primary$cohort,
    n_samples = primary$n_samples,
    n_pairs = primary$n_pairs,
    auc = primary$auc,
    auc_ci_low = primary$auc_ci_low,
    auc_ci_high = primary$auc_ci_high,
    median_paired_delta = primary$median_paired_delta,
    n_pairs_positive = primary$n_pairs_positive
  ),
  file.path(out_dir, 'Figure5_source_data.csv'),
  row.names = FALSE
)

cat('DONE 52 integrated validation figure\n')
