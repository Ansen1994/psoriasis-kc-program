# 26_figure4_signature.R
# Draft Figure 4: signature composition, discovery support, held-out score,
# paired change, and held-out expression heatmap.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
source('analysis/00_plot_style.R')

out <- 'data/signature'
fig <- 'artifacts/figures/v12r1'
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

sig <- read.csv(file.path(out, 'KC_proliferating_signature.csv'), check.names = FALSE)
sel <- read.csv(file.path(out, 'KC_signature_selection_log.csv'), check.names = FALSE)
score <- read.csv(file.path(out, 'GSE14905_holdout_score.csv'), check.names = FALSE)
pairs <- read.csv(file.path(out, 'GSE14905_holdout_paired_delta.csv'), check.names = FALSE)
metrics <- read.csv(file.path(out, 'GSE14905_holdout_metrics.csv'), check.names = FALSE)

score <- score[score$condition %in% c('nonlesion', 'lesion'), ]
score$condition <- factor(score$condition, levels = c('nonlesion', 'lesion'))
sig$direction <- factor(sig$direction, levels = c('up', 'down'))
sig <- sig[order(sig$direction, -abs(sig$median_log2FC)), ]
sig$gene <- factor(sig$gene, levels = rev(sig$gene))
sel <- sel[match(as.character(sig$gene), sel$gene), ]

# A: signed effect sizes in the single-cell discovery program.
pA <- ggplot(sig, aes(x = gene, y = median_log2FC, fill = direction)) +
  geom_col(width = 0.78) +
  geom_hline(yintercept = 0, linewidth = 0.35, colour = 'grey40') +
  coord_flip() +
  scale_fill_manual(values = c(up = palette_11[['pink']], down = palette_11[['blue']]), name = NULL) +
  labs(x = NULL, y = 'Median log2FC (single-cell)', title = 'A  Signature composition') +
  theme_nature(base_size = 7) +
  theme(legend.position = 'top')

# B: discovery-cohort direction support for the same locked genes.
hm_sel <- data.frame(
  gene = rep(as.character(sig$gene), 3),
  dataset = rep(c('Single-cell', 'GSE13355', 'GSE30999'), each = nrow(sig)),
  log2FC = c(
    sel$median_log2FC,
    sel$logFC_GSE13355,
    sel$logFC_GSE30999
  )
)
hm_sel$gene <- factor(hm_sel$gene, levels = levels(sig$gene))
hm_sel$dataset <- factor(hm_sel$dataset, levels = c('Single-cell', 'GSE13355', 'GSE30999'))
pB <- ggplot(hm_sel, aes(x = dataset, y = gene, fill = pmax(pmin(log2FC, 6), -6))) +
  geom_tile() +
  scale_fill_gradient2(
    low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']], midpoint = 0,
    limits = c(-6, 6), oob = squish, name = 'log2FC'
  ) +
  labs(x = NULL, y = NULL, title = 'B  Discovery support of locked genes') +
  theme_nature(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# C: held-out score distribution.
auc_row <- metrics[metrics$comparison == 'lesion_vs_nonlesion', ][1, ]
pC <- ggplot(score, aes(x = condition, y = score, fill = condition)) +
  geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.08, size = 1.5, alpha = 0.72) +
  scale_fill_manual(values = condition_colors, guide = 'none') +
  labs(
    x = NULL, y = 'Held-out score',
    title = 'C  GSE14905 lesion vs nonlesion',
    subtitle = sprintf('AUC %.4f (95%% CI %.4f-%.4f); n=%d', auc_row$AUC, auc_row$CI_low, auc_row$CI_high, auc_row$n)
  ) +
  theme_nature(base_size = 7)

# D: paired baseline-to-lesion change for every complete patient.
pair_long <- rbind(
  data.frame(subject = pairs$subject, condition = 'nonlesion', score = pairs$nonlesion),
  data.frame(subject = pairs$subject, condition = 'lesion', score = pairs$lesion)
)
pair_long$condition <- factor(pair_long$condition, levels = c('nonlesion', 'lesion'))
pD <- ggplot(pair_long, aes(x = condition, y = score, group = subject)) +
  geom_line(colour = 'grey65', linewidth = 0.35, alpha = 0.85) +
  geom_point(aes(colour = condition), size = 1.7) +
  scale_colour_manual(values = condition_colors, guide = 'none') +
  labs(x = NULL, y = 'Program score', title = 'D  Paired score change (n=28)') +
  theme_nature(base_size = 6.5)

# E: held-out expression heatmap for the locked genes.
read_series <- function(accession) {
  getGEO(
    filename = file.path('sources', 'raw', accession, paste0(accession, '_series_matrix.txt.gz')),
    GSEMatrix = TRUE,
    getGPL = FALSE
  )
}
collapse_to_gene <- function(eset, probe2gene) {
  e <- exprs(eset)
  storage.mode(e) <- 'numeric'
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  map <- probe2gene[probe2gene$probe %in% rownames(e), , drop = FALSE]
  map <- map[!is.na(map$gene) & map$gene != '', , drop = FALSE]
  probe_mean <- rowMeans(e[map$probe, , drop = FALSE], na.rm = TRUE)
  map <- map[order(probe_mean, decreasing = TRUE), , drop = FALSE]
  e <- e[map$probe, , drop = FALSE]
  keep <- !duplicated(map$gene)
  e <- e[keep, , drop = FALSE]
  rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2, , drop = FALSE]
  e[is.na(e)] <- 0
  e
}

gpl <- getGEO(
  filename = file.path('sources', 'raw', 'GPL570', 'GPL570.annot.gz'),
  GSEMatrix = FALSE
)
ann <- Table(gpl)
p2g <- data.frame(
  probe = as.character(ann[['ID']]),
  gene = sub('///.*$', '', as.character(ann[['Gene symbol']])),
  stringsAsFactors = FALSE
)
p2g$gene <- trimws(p2g$gene)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---', p2g$gene), ]
E149 <- collapse_to_gene(read_series('GSE14905'), p2g)

paired_ids <- intersect(
  unique(score$subject[score$condition == 'lesion']),
  unique(score$subject[score$condition == 'nonlesion'])
)
pair_samples <- do.call(rbind, lapply(paired_ids, function(id) {
  a <- score[score$subject == id & score$condition == 'nonlesion', ][1, ]
  b <- score[score$subject == id & score$condition == 'lesion', ][1, ]
  data.frame(
    subject = id,
    nonlesion_sample = a$sample,
    lesion_sample = b$sample,
    delta_score = b$score - a$score,
    stringsAsFactors = FALSE
  )
}))
pair_samples <- pair_samples[order(pair_samples$delta_score), ]
patient_order <- pair_samples$subject

# Use paired lesion-minus-nonlesion expression differences rather than the
# full 61-column sample matrix. This keeps the patient-level evidence while
# removing between-patient baseline variation and visual overplotting.
E149sig <- E149[intersect(as.character(sig$gene), rownames(E149)), , drop = FALSE]
delta_expr <- E149sig[, pair_samples$lesion_sample, drop = FALSE] -
  E149sig[, pair_samples$nonlesion_sample, drop = FALSE]
Ez <- t(scale(t(delta_expr)))
Ez[is.na(Ez)] <- 0
Ez <- pmax(pmin(Ez, 2), -2)
long <- data.frame(
  gene = rep(rownames(Ez), times = ncol(Ez)),
  patient = rep(patient_order, each = nrow(Ez)),
  z = as.vector(Ez),
  stringsAsFactors = FALSE
)
long$gene <- factor(long$gene, levels = rev(as.character(sig$gene)))
long$patient <- factor(long$patient, levels = patient_order)
pEtop <- ggplot(pair_samples, aes(x = factor(subject, levels = patient_order), y = delta_score)) +
  geom_hline(yintercept = 0, colour = 'grey55', linewidth = 0.3) +
  geom_col(fill = palette_11[['pink']], width = 0.82) +
  labs(x = NULL, y = 'Delta score', title = 'E  Per-patient paired expression change') +
  theme_nature(base_size = 5.8) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
pEheat <- ggplot(long, aes(x = patient, y = gene, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']],
                       midpoint = 0, limits = c(-2, 2), oob = scales::squish, name = 'row z') +
  labs(x = NULL, y = NULL, title = NULL) +
  scale_y_discrete(expand = expansion(add = 0.28)) +
  theme_nature(base_size = 6.2) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 6.15, face = 'italic', margin = margin(r = 3)),
    panel.grid = element_blank()
  )
pE <- pEtop / pEheat + plot_layout(heights = c(0.62, 5.0))

layout <- (pA | pB) / (pC | pD) / pE +
  plot_layout(heights = c(1.18, 0.92, 1.72))
save_pub(layout, file.path(fig, 'Fig3_refined'), width = 7.3, height = 8.5, dpi = 300)

cat('Signature genes:', nrow(sig), '\n')
cat('Held-out AUC:', auc_row$AUC, '\n')
cat('DONE 26 Figure 4 draft\n')
