# 25_signature_robustness.R
# Sensitivity checks for the locked 30-gene signature. No model is refitted
# and no gene is reselected; this script only audits the held-out scores.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(pROC)
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')

out <- 'data/signature'
fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

final_score <- read.csv(file.path(out, 'GSE14905_holdout_score.csv'), check.names = FALSE)
old_score <- read.csv('data/feasibility/proxy_score_GSE14905.csv', check.names = FALSE)
stopifnot(all(c('sample', 'subject', 'condition', 'score') %in% colnames(final_score)))
stopifnot(all(c('sample', 'subject', 'condition', 'score') %in% colnames(old_score)))

final_score <- final_score[final_score$condition %in% c('lesion', 'nonlesion'), ]
old_score <- old_score[old_score$condition %in% c('lesion', 'nonlesion'), ]
final_score$condition <- factor(final_score$condition, levels = c('nonlesion', 'lesion'))
old_score$condition <- factor(old_score$condition, levels = c('nonlesion', 'lesion'))

auc_from <- function(d, score_col = 'score') {
  y <- as.integer(d$condition == 'lesion')
  r <- roc(y, d[[score_col]], quiet = TRUE, direction = '<')
  ci <- as.numeric(ci.auc(r))
  data.frame(
    n = nrow(d),
    n_lesion = sum(y == 1),
    n_nonlesion = sum(y == 0),
    auc = as.numeric(auc(r)),
    ci_low = ci[1],
    ci_high = ci[3]
  )
}

full <- auc_from(final_score)
old <- auc_from(old_score, score_col = 'score')

# Remove one complete patient pair at a time. Lesion-only subjects remain in
# the evaluation set; this measures the influence of a paired patient without
# silently dropping lesion-only samples.
paired_subjects <- intersect(
  unique(final_score$subject[final_score$condition == 'lesion']),
  unique(final_score$subject[final_score$condition == 'nonlesion'])
)
loo_rows <- lapply(paired_subjects, function(s) {
  d <- final_score[final_score$subject != s, ]
  a <- auc_from(d)
  data.frame(left_out_subject = s, a)
})
loo <- do.call(rbind, loo_rows)
write.csv(loo, file.path(out, 'signature_leave_one_patient_out_auc.csv'), row.names = FALSE)

# Compare the locked signature with the earlier proxy score in the same
# held-out samples. These are correlated but not the same model.
cmp <- merge(
  final_score[, c('sample', 'subject', 'condition', 'score')],
  old_score[, c('sample', 'score')],
  by = 'sample', suffixes = c('_final', '_proxy')
)
sp <- cor.test(cmp$score_final, cmp$score_proxy, method = 'spearman', exact = FALSE)
write.csv(cmp, file.path(out, 'signature_vs_old_proxy_sample_scores.csv'), row.names = FALSE)

summary <- data.frame(
  n_samples = full$n,
  n_lesion = full$n_lesion,
  n_nonlesion = full$n_nonlesion,
  n_complete_pairs = length(paired_subjects),
  final_auc = full$auc,
  final_ci_low = full$ci_low,
  final_ci_high = full$ci_high,
  loo_min_auc = min(loo$auc, na.rm = TRUE),
  loo_median_auc = median(loo$auc, na.rm = TRUE),
  loo_max_auc = max(loo$auc, na.rm = TRUE),
  old_proxy_auc = old$auc,
  old_proxy_ci_low = old$ci_low,
  old_proxy_ci_high = old$ci_high,
  spearman_rho_final_vs_proxy = unname(sp$estimate),
  spearman_p_final_vs_proxy = sp$p.value
)
write.csv(summary, file.path(out, 'signature_robustness_summary.csv'), row.names = FALSE)

loo_summary_plot <- data.frame(
  label = 'Leave-one-patient-out',
  min_auc = summary$loo_min_auc,
  median_auc = summary$loo_median_auc,
  max_auc = summary$loo_max_auc
)
pA <- ggplot(loo_summary_plot, aes(x = label, y = median_auc)) +
  geom_col(fill = palette_11[['blue']], width = 0.45) +
  geom_errorbar(aes(ymin = min_auc, ymax = max_auc), width = 0.12, linewidth = 0.7) +
  geom_hline(yintercept = summary$final_auc, colour = '#C0392B', linewidth = 0.8, linetype = 'dashed') +
  coord_cartesian(ylim = c(0.995, 1.001)) +
  labs(
    x = NULL,
    y = 'Held-out AUC',
    title = 'A  Patient-influence check',
    subtitle = sprintf(
      'full AUC %.3f; LOO range %.5f-%.5f; n=%d pairs',
      summary$final_auc, summary$loo_min_auc, summary$loo_max_auc, length(paired_subjects)
    )
  ) +
  theme_nature(base_size = 7)

pB <- ggplot(cmp, aes(x = score_proxy, y = score_final, colour = condition)) +
  geom_point(size = 2.2, alpha = 0.8) +
  scale_colour_manual(values = condition_colors, name = NULL) +
  labs(
    x = 'Earlier proxy score',
    y = 'Locked 30-gene score',
    title = 'B  Locked signature vs earlier proxy',
    subtitle = sprintf('Spearman rho = %.3f', summary$spearman_rho_final_vs_proxy)
  ) +
  theme_nature(base_size = 6.5)

roc_df <- function(d, score_col, label) {
  y <- as.integer(d$condition == 'lesion')
  r <- roc(y, d[[score_col]], quiet = TRUE, direction = '<')
  data.frame(
    fpr = 1 - r$specificities,
    tpr = r$sensitivities,
    model = label
  )
}
roc_all <- rbind(
  roc_df(cmp, 'score_final', 'Locked 30-gene'),
  roc_df(cmp, 'score_proxy', 'Earlier proxy')
)
pC <- ggplot(roc_all, aes(x = fpr, y = tpr, colour = model)) +
  geom_abline(linetype = 'dashed', colour = 'grey60') +
  geom_path(linewidth = 0.8) +
  scale_colour_manual(values = c('Locked 30-gene' = palette_11[['pink']], 'Earlier proxy' = palette_11[['blue']]), name = NULL) +
  coord_equal() +
  labs(x = '1 - specificity', y = 'Sensitivity', title = 'C  Held-out ROC comparison') +
  theme_nature(base_size = 6.5)

p <- pA | (pB / pC)
save_pub(p, file.path(fig, 'FigureS3_robustness_publication'), width = 7.2, height = 4.6, dpi = 300)

cat('Full AUC:', summary$final_auc, '\n')
cat('LOO AUC range:', summary$loo_min_auc, '-', summary$loo_max_auc, '\n')
cat('Spearman final vs old proxy:', summary$spearman_rho_final_vs_proxy, '\n')
cat('DONE 25 signature robustness\n')
