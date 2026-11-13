# 30_final_signature_severity.R
# Evaluate the locked 30-gene signature in the GSE78097 severity cohort.
# This is a boundary evaluation, not a training or selection cohort.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(pROC)
  library(ggplot2)
})
source('analysis/00_plot_style.R')

out <- 'data/signature'
fig <- 'artifacts/signature'
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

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

gpl <- getGEO(filename = file.path('sources', 'raw', 'GPL570', 'GPL570.annot.gz'), GSEMatrix = FALSE)
ann <- Table(gpl)
p2g <- data.frame(
  probe = as.character(ann[['ID']]),
  gene = sub('///.*$', '', as.character(ann[['Gene symbol']])),
  stringsAsFactors = FALSE
)
p2g$gene <- trimws(p2g$gene)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---', p2g$gene), , drop = FALSE]

E133 <- collapse_to_gene(read_series('GSE13355'), p2g)
E780 <- collapse_to_gene(read_series('GSE78097'), p2g)
sig <- read.csv(file.path(out, 'KC_proliferating_signature.csv'), check.names = FALSE)
up <- intersect(sig$gene[sig$direction == 'up'], intersect(rownames(E133), rownames(E780)))
down <- intersect(sig$gene[sig$direction == 'down'], intersect(rownames(E133), rownames(E780)))
genes <- unique(c(up, down))
stopifnot(length(up) >= 5, length(down) >= 5)

mu <- rowMeans(E133[genes, , drop = FALSE], na.rm = TRUE)
sdv <- apply(E133[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
sdv[!is.finite(sdv) | sdv == 0] <- 1
z <- sweep(E780[genes, , drop = FALSE], 1, mu, '-')
z <- sweep(z, 1, sdv, '/')
score <- colMeans(z[up, , drop = FALSE], na.rm = TRUE) -
  colMeans(z[down, , drop = FALSE], na.rm = TRUE)

p780 <- pData(read_series('GSE78097'))
disease <- sub('^disease state:\\s*', '', as.character(p780[['characteristics_ch1.1']]))
meta <- data.frame(
  sample = p780$geo_accession,
  title = p780$title,
  condition = ifelse(grepl('^Mild', disease), 'mild',
              ifelse(grepl('^Severe', disease), 'severe',
              ifelse(grepl('^Normal', disease), 'normal', 'other'))),
  score = as.numeric(score),
  stringsAsFactors = FALSE
)
meta$condition <- factor(meta$condition, levels = c('normal','mild','severe'))
write.csv(meta, file.path(out, 'GSE78097_final_signature_score.csv'), row.names = FALSE)

groups <- c('normal','mild','severe')
summ <- do.call(rbind, lapply(groups, function(g) {
  s <- meta$score[meta$condition == g]
  data.frame(condition = g, n = length(s), median = median(s),
             IQR_low = as.numeric(quantile(s, 0.25)),
             IQR_high = as.numeric(quantile(s, 0.75)),
             mean = mean(s))
}))
write.csv(summ, file.path(out, 'GSE78097_final_signature_summary.csv'), row.names = FALSE)

pairwise <- list(c('normal','mild'), c('normal','severe'), c('mild','severe'))
pairwise_rows <- lapply(pairwise, function(gg) {
  a <- meta$score[meta$condition == gg[1]]
  b <- meta$score[meta$condition == gg[2]]
  w <- wilcox.test(b, a, exact = FALSE)
  data.frame(comparison = paste(gg, collapse = '_vs_'),
             median_diff = median(b) - median(a),
             wilcox_p = w$p.value)
})
pairwise_df <- do.call(rbind, pairwise_rows)
pairwise_df$BH <- p.adjust(pairwise_df$wilcox_p, method = 'BH')
ordinal3 <- as.integer(meta$condition) - 1
ps <- meta$condition %in% c('mild','severe')
ordinal2 <- as.integer(factor(meta$condition[ps], levels = c('mild','severe'))) - 1
sp3 <- cor.test(meta$score, ordinal3, method = 'spearman', exact = FALSE)
sp2 <- cor.test(meta$score[ps], ordinal2, method = 'spearman', exact = FALSE)
kw <- kruskal.test(score ~ condition, data = meta)
sev_auc <- roc(ifelse(meta$condition[ps] == 'severe', 1, 0), meta$score[ps],
               quiet = TRUE, direction = '<')
tests <- rbind(
  transform(pairwise_df, statistic = NA_real_, p_value = wilcox_p),
  data.frame(
    comparison = c('spearman_all_3_groups','spearman_mild_vs_severe','kruskal_3_groups','AUC_severe_vs_mild'),
    median_diff = NA_real_, wilcox_p = NA_real_, BH = NA_real_,
    statistic = c(unname(sp3$estimate), unname(sp2$estimate), unname(kw$statistic), as.numeric(auc(sev_auc))),
    p_value = c(sp3$p.value, sp2$p.value, kw$p.value, NA_real_)
  )
)
write.csv(tests, file.path(out, 'GSE78097_final_signature_tests.csv'), row.names = FALSE)

meta$condition <- factor(meta$condition, levels = c('normal','mild','severe'))
p <- ggplot(meta, aes(x = condition, y = score, fill = condition)) +
  geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.09, size = 1.9, alpha = 0.8) +
  scale_fill_manual(values = c(
    normal = palette_11[['gray_light']],
    mild = palette_11[['sky']],
    severe = palette_11[['pink']]
  ), guide = 'none') +
  labs(
    x = NULL, y = 'Locked 30-gene score',
    title = 'GSE78097 severity boundary evaluation',
    subtitle = sprintf(
      'mild vs severe: median diff %.2f; BH P=%.2g; Spearman rho=%.2f',
      pairwise_df$median_diff[3], pairwise_df$BH[3], sp2$estimate
    )
  ) +
  theme_nature(base_size = 7)
save_pub(p, file.path(fig, 'FigureS4_severity_publication'), width = 3.8, height = 3.1, dpi = 300)

cat('Signature genes used:', length(genes), '(', length(up), 'up,', length(down), 'down)\n')
cat('Mild-vs-severe median diff:', pairwise_df$median_diff[3], '\n')
cat('Mild-vs-severe BH P:', pairwise_df$BH[3], '\n')
cat('Spearman rho:', sp2$estimate, '\n')
cat('DONE 30 final signature severity\n')
