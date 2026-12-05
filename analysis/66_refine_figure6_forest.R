# 66_refine_figure6_forest.R
# Rebuild the patient-level effect figure from frozen data, replacing the
# four one-point facets with a single compact forest plot while retaining
# cohort-specific native scales without pooling.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')

root <- '.'
input_dir <- file.path(root, 'data', 'integrated_validation', 'step2_effect_audit_2026-11-19')
out_dir <- file.path('artifacts', 'submission', 'BMC_MEDICAL_GENOMICS_v15_2026-11-30', 'QA', 'final_figures')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pairs <- read.csv(file.path(input_dir, 'patient_level_pairs.csv'), check.names = FALSE)
effects <- read.csv(file.path(input_dir, 'cohort_effect_summary.csv'), check.names = FALSE)

cohort_order <- c('GSE14905','GSE41664','GSE6710','GSE154200')
cohort_colors <- c(
  GSE14905 = '#4C78A8',
  GSE41664 = '#D9825B',
  GSE6710 = '#4F9D84',
  GSE154200 = '#9B6AA8'
)
stopifnot(nrow(pairs) == 182L, nrow(effects) == 4L, all(pairs$delta > 0))

pairs$cohort <- factor(pairs$cohort, levels = cohort_order)
effects$cohort <- factor(effects$cohort, levels = cohort_order)
effects <- effects[order(effects$cohort), ]
pairs$cohort_label <- factor(
  sprintf('%s\n%d patient pairs', pairs$cohort, effects$n_pairs[match(pairs$cohort, effects$cohort)]),
  levels = sprintf('%s\n%d patient pairs', cohort_order, effects$n_pairs[match(cohort_order, effects$cohort)])
)

pairs_long <- rbind(
  data.frame(cohort = pairs$cohort, cohort_label = pairs$cohort_label, patient_id = pairs$patient_id,
             condition = 'Nonlesional', score = pairs$score_nonlesional),
  data.frame(cohort = pairs$cohort, cohort_label = pairs$cohort_label, patient_id = pairs$patient_id,
             condition = 'Lesional', score = pairs$score_lesional)
)
pairs_long$condition <- factor(pairs_long$condition, levels = c('Nonlesional','Lesional'))

panel_a <- ggplot(pairs_long, aes(x = condition, y = score, group = patient_id)) +
  geom_line(colour = '#8A8A8A', linewidth = 0.25, alpha = 0.34) +
  geom_point(aes(colour = condition), size = 0.78, alpha = 0.78) +
  stat_summary(aes(group = condition, fill = condition), fun = median, geom = 'point', shape = 23,
               size = 2.2, stroke = 0.65, colour = '#202020', show.legend = FALSE) +
  facet_wrap(~cohort_label, ncol = 2, scales = 'free_y') +
  scale_colour_manual(values = c(Nonlesional = palette_11[['blue']], Lesional = palette_11[['pink']]), guide = 'none') +
  scale_fill_manual(values = c(Nonlesional = palette_11[['blue']], Lesional = palette_11[['pink']]), guide = 'none') +
  labs(x = NULL, y = 'Locked program score (native cohort scale)',
       title = 'A  Patient-level lesional versus nonlesional contrast',
       subtitle = 'Each line connects the two skin samples from one patient; diamonds indicate cohort medians.') +
  theme_nature(base_size = 7, legend_position = 'none') +
  theme(axis.text.x = element_text(size = 7.0),
        panel.spacing.x = unit(2.3, 'mm'),
        strip.text = element_text(size = 7.0, face = 'bold', lineheight = 0.95),
        plot.subtitle = element_text(size = 7.0, colour = '#505050'))

effects$cohort_row <- factor(
  sprintf('%s (%d pairs)', effects$cohort, effects$n_pairs),
  levels = rev(sprintf('%s (%d pairs)', effects$cohort, effects$n_pairs))
)
effects$effect_label <- sprintf('%.2f (%.2f-%.2f)', effects$median_delta,
                                effects$median_delta_boot_ci_low,
                                effects$median_delta_boot_ci_high)

panel_b <- ggplot(effects, aes(x = median_delta, y = cohort_row, colour = cohort)) +
  geom_vline(xintercept = 0, linewidth = 0.4, linetype = 'dashed', colour = '#666666') +
  geom_errorbar(aes(xmin = median_delta_boot_ci_low, xmax = median_delta_boot_ci_high),
                orientation = 'y', width = 0.16, linewidth = 0.7) +
  geom_point(size = 2.4) +
  geom_text(aes(label = effect_label, x = median_delta_boot_ci_high + 0.12), hjust = 0, size = 2.5,
            colour = '#303030', show.legend = FALSE) +
  scale_colour_manual(values = cohort_colors, guide = 'none') +
  scale_x_continuous(limits = c(0, 7.4), breaks = 0:6, expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = 'Median within-patient difference (native cohort score scale)', y = NULL,
       title = 'B  Cohort-specific median effects and 95% bootstrap intervals',
       subtitle = 'Rows remain on native cohort scales and are not pooled.') +
  theme_nature(base_size = 7, legend_position = 'none') +
  theme(axis.text.y = element_text(size = 7),
        axis.title.x = element_text(size = 7),
        panel.grid.major.y = element_blank(),
        plot.subtitle = element_text(size = 6.2, colour = '#505050'))

figure <- panel_a / panel_b + plot_layout(heights = c(1.8, 0.82))
save_pub(figure, file.path(out_dir, 'Fig6_v15'), width = 6.6, height = 8.4, dpi = 300)
cat('Refined patient effect figure written to', out_dir, '\n')

