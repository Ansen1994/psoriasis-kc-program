# 36_permutation_figure.R
# Render the permutation figure from the saved null distributions.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')

out <- 'data/signature'
fig <- 'artifacts/signature'
null <- read.csv(file.path(out, 'signature_permutation_null_auc.csv'))
summary <- read.csv(file.path(out, 'signature_permutation_summary.csv'))
observed <- summary$observed_auc[1]

pA <- ggplot(null, aes(x = global_null_auc)) +
  geom_histogram(bins = 30, fill = palette_11[['gray']], colour = 'white') +
  geom_vline(xintercept = observed, colour = palette_11[['pink']], linewidth = 0.9) +
  annotate('text', x = observed, y = Inf,
           label = sprintf('observed AUC = %.3f\nP = %.3g', observed, summary$global_empirical_p[1]),
           hjust = 1.05, vjust = 1.5, size = 2.5, colour = '#202020') +
  coord_cartesian(xlim = c(0.45, 1.0)) +
  labs(x = 'GSE14905 AUC', y = 'Permutations', title = 'A  Expression-matched null') +
  theme_nature(base_size = 7)

pB <- ggplot(null, aes(x = candidate_null_auc)) +
  geom_histogram(bins = 30, fill = palette_11[['blue']], colour = 'white') +
  geom_vline(xintercept = observed, colour = palette_11[['pink']], linewidth = 0.9) +
  annotate('text', x = observed, y = Inf,
           label = sprintf('observed AUC = %.3f\nP = %.3g', observed, summary$candidate_empirical_p[1]),
           hjust = 1.05, vjust = 1.5, size = 2.5, colour = '#202020') +
  coord_cartesian(xlim = c(0.45, 1.0)) +
  labs(x = 'GSE14905 AUC', y = 'Permutations',
       title = 'B  Candidate/direction/effect-matched null') +
  theme_nature(base_size = 7)

p <- pA | pB
save_pub(p, file.path(fig, 'FigureS8_signature_permutation'),
         width = 8.0, height = 3.6, dpi = 300)
cat('DONE 36 permutation figure\n')
