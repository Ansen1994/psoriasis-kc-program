options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(pROC)
})

root <- '.'
raw_dir <- file.path(root, 'sources', 'raw')
out_data <- file.path(root, 'data', 'feasibility')
out_fig <- file.path(root, 'artifacts', 'feasibility')
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

read_series <- function(accession) {
  getGEO(
    filename = file.path(raw_dir, accession, paste0(accession, '_series_matrix.txt.gz')),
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
  if (nrow(map) == 0) stop('No probe-to-gene mapping survived.')
  probe_mean <- rowMeans(e[map$probe, , drop = FALSE], na.rm = TRUE)
  ord <- order(probe_mean, decreasing = TRUE)
  map <- map[ord, , drop = FALSE]
  e <- e[map$probe, , drop = FALSE]
  keep <- !duplicated(map$gene)
  e <- e[keep, , drop = FALSE]
  rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2, , drop = FALSE]
  e[is.na(e)] <- 0
  e
}

make_meta <- function(accession, p) {
  p$sample <- rownames(p)
  p$dataset <- accession
  if (accession == 'GSE13355') {
    x <- as.character(p[['characteristics_ch1']])
    p$condition <- ifelse(grepl('uninvolved skin from cases', x, fixed = TRUE), 'nonlesion',
                   ifelse(grepl('involved skin from cases', x, fixed = TRUE), 'lesion',
                   ifelse(grepl('normal skin from controls', x, fixed = TRUE), 'normal', 'other')))
    p$subject <- sub('^Individual_([^_]+)_.*$', '\\1', as.character(p[['title']]))
  } else if (accession == 'GSE30999') {
    x <- as.character(p[['characteristics_ch1.3']])
    p$condition <- ifelse(grepl('psoriasis lesion', x, fixed = TRUE), 'lesion', 'nonlesion')
    p$subject <- sub('_[^_]+$', '', as.character(p[['title']]))
  } else {
    p$condition <- 'other'
    p$subject <- as.character(p[['title']])
  }
  p[, c('sample','dataset','title','subject','condition','platform_id')]
}

paired_subjects <- function(meta) {
  tab <- table(meta$subject, meta$condition)
  if (!all(c('lesion','nonlesion') %in% colnames(tab))) return(character(0))
  rownames(tab)[tab[, 'lesion'] > 0 & tab[, 'nonlesion'] > 0]
}

run_paired_deg <- function(E, meta) {
  meta <- meta[match(colnames(E), meta$sample), , drop = FALSE]
  keep_subjects <- paired_subjects(meta)
  meta <- meta[meta$subject %in% keep_subjects & meta$condition %in% c('lesion','nonlesion'), , drop = FALSE]
  X <- E[, meta$sample, drop = FALSE]
  group <- factor(meta$condition, levels = c('nonlesion','lesion'))
  subject <- factor(meta$subject)
  design <- model.matrix(~ subject + group)
  fit <- eBayes(lmFit(X, design))
  coef_name <- grep('group.*lesion$', colnames(design), value = TRUE)
  if (length(coef_name) != 1) stop(paste('Cannot identify group coefficient:', paste(colnames(design), collapse = ',')))
  tab <- topTable(fit, coef = coef_name, number = Inf, sort.by = 'P')
  tab$gene <- rownames(tab)
  tab <- tab[, c('gene','logFC','AveExpr','t','P.Value','adj.P.Val','B')]
  list(table = tab, meta = meta, design = design)
}

score_from_genes <- function(E_train, E_test, up, down, train_meta, test_meta) {
  up <- intersect(up, intersect(rownames(E_train), rownames(E_test)))
  down <- intersect(down, intersect(rownames(E_train), rownames(E_test)))
  genes <- unique(c(up, down))
  if (length(up) < 5 || length(down) < 5) return(NULL)
  mu <- rowMeans(E_train[genes, , drop = FALSE], na.rm = TRUE)
  sdv <- apply(E_train[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E_test[genes, , drop = FALSE], 1, mu, '-')
  z <- sweep(z, 1, sdv, '/')
  s <- colMeans(z, na.rm = TRUE)
  up_use <- intersect(up, genes)
  down_use <- intersect(down, genes)
  score <- colMeans(z[up_use, , drop = FALSE], na.rm = TRUE) -
           colMeans(z[down_use, , drop = FALSE], na.rm = TRUE)
  list(score = score, up = up_use, down = down_use)
}

auc_row <- function(meta, score, dataset, comparison) {
  m <- meta[match(names(score), meta$sample), , drop = FALSE]
  ok <- !is.na(m$condition) & m$condition %in% c('lesion','nonlesion')
  y <- ifelse(m$condition[ok] == 'lesion', 1, 0)
  r <- roc(y, as.numeric(score[ok]), quiet = TRUE)
  ci <- ci.auc(r)
  data.frame(dataset = dataset, comparison = comparison, n = length(y),
             n_lesion = sum(y == 1), n_nonlesion = sum(y == 0),
             auc = as.numeric(auc(r)), ci_low = as.numeric(ci[1]),
             ci_high = as.numeric(ci[3]), stringsAsFactors = FALSE)
}

pca_plot <- function(E, meta, title, file) {
  v <- apply(E, 1, var, na.rm = TRUE)
  genes <- names(sort(v, decreasing = TRUE))[seq_len(min(2000, length(v)))]
  pc <- prcomp(t(E[genes, , drop = FALSE]), scale. = TRUE)
  m <- meta[match(rownames(pc$x), meta$sample), , drop = FALSE]
  pdf(file, width = 6.5, height = 5)
  plot(pc$x[,1], pc$x[,2], pch = 19, col = factor(m$condition),
       xlab = 'PC1', ylab = 'PC2', main = title)
  legend('topright', legend = levels(factor(m$condition)), col = seq_along(levels(factor(m$condition))), pch = 19, bty = 'n')
  dev.off()
}

plot_volcano <- function(tab, title, file) {
  pdf(file, width = 6.2, height = 5)
  sig <- tab$adj.P.Val < 0.05 & abs(tab$logFC) >= 1
  plot(tab$logFC, -log10(pmax(tab$P.Value, 1e-300)),
       pch = 19, cex = 0.55,
       col = ifelse(sig, ifelse(tab$logFC > 0, 'red', 'blue'), 'grey70'),
       xlab = 'log2 fold change', ylab = '-log10(P)', main = title)
  abline(v = c(-1,1), lty = 2, col = 'grey40')
  abline(h = -log10(0.05), lty = 2, col = 'grey40')
  dev.off()
}

# platform annotation
gpl <- getGEO(filename = file.path(raw_dir, 'GPL570', 'GPL570.annot.gz'), GSEMatrix = FALSE)
ann <- Table(gpl)
probe2gene <- data.frame(
  probe = as.character(ann[['ID']]),
  gene = sub('///.*$', '', as.character(ann[['Gene symbol']])),
  stringsAsFactors = FALSE
)
probe2gene$gene <- trimws(probe2gene$gene)
probe2gene <- probe2gene[!is.na(probe2gene$gene) & probe2gene$gene != '' & !grepl('^---', probe2gene$gene), ]

esets <- list(
  GSE13355 = read_series('GSE13355'),
  GSE30999 = read_series('GSE30999')
)
metas <- lapply(names(esets), function(g) make_meta(g, pData(esets[[g]])))
names(metas) <- names(esets)
exprs_gene <- lapply(names(esets), function(g) collapse_to_gene(esets[[g]], probe2gene))
names(exprs_gene) <- names(esets)

for (g in names(esets)) {
  write.csv(metas[[g]], file.path(out_data, paste0('sample_audit_', g, '.csv')), row.names = FALSE)
  qc <- data.frame(dataset = g, sample = colnames(exprs_gene[[g]]),
                   mean = colMeans(exprs_gene[[g]]),
                   median = apply(exprs_gene[[g]], 2, median),
                   sd = apply(exprs_gene[[g]], 2, sd),
                   stringsAsFactors = FALSE)
  write.csv(qc, file.path(out_data, paste0('qc_', g, '.csv')), row.names = FALSE)
}

deg133 <- run_paired_deg(exprs_gene[['GSE13355']], metas[['GSE13355']])
deg309 <- run_paired_deg(exprs_gene[['GSE30999']], metas[['GSE30999']])
write.csv(deg133$table, file.path(out_data, 'deg_GSE13355_lesion_vs_nonlesion.csv'), row.names = FALSE)
write.csv(deg309$table, file.path(out_data, 'deg_GSE30999_lesion_vs_nonlesion.csv'), row.names = FALSE)

sig133 <- deg133$table[deg133$table$adj.P.Val < 0.05 & abs(deg133$table$logFC) >= 1, ]
sig309 <- deg309$table[deg309$table$adj.P.Val < 0.05 & abs(deg309$table$logFC) >= 1, ]
merge_all <- merge(deg133$table[, c('gene','logFC','P.Value','adj.P.Val')],
                   deg309$table[, c('gene','logFC','P.Value','adj.P.Val')],
                   by = 'gene', suffixes = c('_GSE13355','_GSE30999'))
merge_all$same_direction <- sign(merge_all$logFC_GSE13355) == sign(merge_all$logFC_GSE30999)
write.csv(merge_all, file.path(out_data, 'deg_overlap_all_genes.csv'), row.names = FALSE)

common_sig <- merge(sig133[, c('gene','logFC')], sig309[, c('gene','logFC')], by = 'gene', suffixes = c('_GSE13355','_GSE30999'))
common_sig$same_direction <- sign(common_sig$logFC_GSE13355) == sign(common_sig$logFC_GSE30999)
write.csv(common_sig, file.path(out_data, 'deg_overlap_significant.csv'), row.names = FALSE)

direction <- data.frame(
  n_common_all = nrow(merge_all),
  n_same_direction_all = sum(merge_all$same_direction),
  pct_same_direction_all = mean(merge_all$same_direction) * 100,
  n_significant_GSE13355 = nrow(sig133),
  n_significant_GSE30999 = nrow(sig309),
  n_common_significant = nrow(common_sig),
  n_same_direction_significant = sum(common_sig$same_direction),
  pct_same_direction_significant = ifelse(nrow(common_sig) > 0, mean(common_sig$same_direction) * 100, NA_real_),
  stringsAsFactors = FALSE
)
write.csv(direction, file.path(out_data, 'deg_direction_summary.csv'), row.names = FALSE)

# Discovery-derived proxy score
up <- head(sig133$gene[order(sig133$logFC, decreasing = TRUE)], 50)
down <- head(sig133$gene[order(sig133$logFC, decreasing = FALSE)], 50)
if (length(up) < 5 || length(down) < 5) {
  up <- head(deg133$table$gene[order(deg133$table$logFC, decreasing = TRUE)], 50)
  down <- head(deg133$table$gene[order(deg133$table$logFC, decreasing = FALSE)], 50)
}
proxy <- score_from_genes(exprs_gene[['GSE13355']], exprs_gene[['GSE30999']], up, down,
                          deg133$meta, deg309$meta)
if (is.null(proxy)) stop('Not enough genes for proxy score.')
write.csv(data.frame(gene = c(proxy$up, proxy$down),
                     direction = c(rep('up', length(proxy$up)), rep('down', length(proxy$down)))),
          file.path(out_data, 'proxy_score_genes.csv'), row.names = FALSE)
score_df <- data.frame(sample = names(proxy$score), proxy_score = as.numeric(proxy$score), stringsAsFactors = FALSE)
write.csv(score_df, file.path(out_data, 'proxy_score_GSE30999.csv'), row.names = FALSE)
metrics <- auc_row(metas[['GSE30999']], proxy$score, 'GSE30999', 'lesion_vs_nonlesion')
write.csv(metrics, file.path(out_data, 'proxy_score_metrics.csv'), row.names = FALSE)

# Training-cohort score for context
proxy_train <- score_from_genes(exprs_gene[['GSE13355']], exprs_gene[['GSE13355']], up, down,
                                deg133$meta, deg133$meta)
metrics_train <- auc_row(metas[['GSE13355']], proxy_train$score, 'GSE13355', 'lesion_vs_nonlesion')
write.csv(metrics_train, file.path(out_data, 'proxy_score_metrics_training.csv'), row.names = FALSE)

# Figures
pca_plot(exprs_gene[['GSE13355']], metas[['GSE13355']], 'GSE13355: lesion vs non-lesion', file.path(out_fig, '01_GSE13355_PCA.pdf'))
pca_plot(exprs_gene[['GSE30999']], metas[['GSE30999']], 'GSE30999: lesion vs non-lesion', file.path(out_fig, '02_GSE30999_PCA.pdf'))
plot_volcano(deg133$table, 'GSE13355 differential expression', file.path(out_fig, '03_GSE13355_volcano.pdf'))
plot_volcano(deg309$table, 'GSE30999 differential expression', file.path(out_fig, '04_GSE30999_volcano.pdf'))

pdf(file.path(out_fig, '05_proxy_score_external.pdf'), width = 6.5, height = 5)
m <- metas[['GSE30999']][match(names(proxy$score), metas[['GSE30999']]$sample), ]
boxplot(proxy$score ~ m$condition, col = c('grey80','tomato'), ylab = 'Proxy score', xlab = 'Condition', main = 'Discovery-derived proxy score in GSE30999')
r <- roc(ifelse(m$condition == 'lesion', 1, 0), as.numeric(proxy$score), quiet = TRUE)
plot(r, main = sprintf('GSE30999 external ROC (AUC=%.3f)', as.numeric(auc(r))), legacy.axes = TRUE)
dev.off()

report <- c(
  '# Bulk feasibility report',
  '',
  sprintf('- GSE13355 samples: %d; groups: %s', nrow(metas[['GSE13355']]), paste(names(table(metas[['GSE13355']]$condition)), table(metas[['GSE13355']]$condition), sep = '=', collapse = '; ')),
  sprintf('- GSE30999 samples: %d; groups: %s', nrow(metas[['GSE30999']]), paste(names(table(metas[['GSE30999']]$condition)), table(metas[['GSE30999']]$condition), sep = '=', collapse = '; ')),
  sprintf('- Gene-level features after probe collapsing: GSE13355=%d; GSE30999=%d', nrow(exprs_gene[['GSE13355']]), nrow(exprs_gene[['GSE30999']])),
  sprintf('- Significant DEGs (FDR<0.05, |log2FC|>=1): GSE13355=%d; GSE30999=%d', nrow(sig133), nrow(sig309)),
  sprintf('- Direction concordance across all common genes: %.1f%%', direction$pct_same_direction_all),
  sprintf('- Significant-gene overlap: %d; same direction: %.1f%%', nrow(common_sig), direction$pct_same_direction_significant),
  sprintf('- Discovery-derived proxy score external AUC: %.3f (95%% CI %.3f-%.3f)', metrics$auc, metrics$ci_low, metrics$ci_high),
  '',
  '## Initial interpretation',
  'Use the external AUC and direction concordance as a gate before proceeding to single-cell subclustering and LASSO. Do not treat the training AUC as external evidence.'
)
writeLines(report, file.path(out_data, 'feasibility_report_bulk.md'))
writeLines(capture.output(sessionInfo()), file.path(out_data, 'sessionInfo_bulk.txt'))

cat('\nDONE\n')
cat(paste(report, collapse = '\n'), '\n')


