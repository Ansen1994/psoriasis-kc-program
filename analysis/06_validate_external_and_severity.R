options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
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
  getGEO(filename = file.path(raw_dir, accession, paste0(accession, '_series_matrix.txt.gz')),
         GSEMatrix = TRUE, getGPL = FALSE)
}

collapse_to_gene <- function(eset, probe2gene) {
  e <- exprs(eset)
  storage.mode(e) <- 'numeric'
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  map <- probe2gene[probe2gene$probe %in% rownames(e), , drop = FALSE]
  map <- map[!is.na(map$gene) & map$gene != '', , drop = FALSE]
  if (!nrow(map)) stop('No probe-to-gene mapping survived')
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

score_external <- function(E_train, E_test, up, down) {
  up <- intersect(up, intersect(rownames(E_train), rownames(E_test)))
  down <- intersect(down, intersect(rownames(E_train), rownames(E_test)))
  genes <- unique(c(up, down))
  mu <- rowMeans(E_train[genes, , drop = FALSE], na.rm = TRUE)
  sdv <- apply(E_train[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E_test[genes, , drop = FALSE], 1, mu, '-')
  z <- sweep(z, 1, sdv, '/')
  score <- colMeans(z[up, , drop = FALSE], na.rm = TRUE) -
           colMeans(z[down, , drop = FALSE], na.rm = TRUE)
  list(score = score, up = up, down = down, genes = genes)
}

metric_row <- function(meta, score, dataset, comparison, positive, negative) {
  m <- meta[match(names(score), meta$sample), , drop = FALSE]
  keep <- m$condition %in% c(positive, negative)
  y <- ifelse(m$condition[keep] == positive, 1, 0)
  r <- roc(y, as.numeric(score[keep]), quiet = TRUE, direction = '<')
  ci <- as.numeric(ci.auc(r))
  data.frame(dataset = dataset, comparison = comparison,
             n = sum(keep), n_positive = sum(y == 1), n_negative = sum(y == 0),
             AUC = as.numeric(auc(r)), CI_low = ci[1], CI_high = ci[3],
             stringsAsFactors = FALSE)
}

# GPL570 official annotation and discovery expression used for fixed normalization
gpl <- getGEO(filename = file.path(raw_dir, 'GPL570', 'GPL570.annot.gz'), GSEMatrix = FALSE)
ann <- Table(gpl)
probe2gene <- data.frame(probe = as.character(ann[['ID']]),
                         gene = sub('///.*$', '', as.character(ann[['Gene symbol']])),
                         stringsAsFactors = FALSE)
probe2gene$gene <- trimws(probe2gene$gene)
probe2gene <- probe2gene[!is.na(probe2gene$gene) & probe2gene$gene != '' &
                         !grepl('^---', probe2gene$gene), , drop = FALSE]

cat('Loading discovery and validation matrices...\n')
E133 <- collapse_to_gene(read_series('GSE13355'), probe2gene)
E149 <- collapse_to_gene(read_series('GSE14905'), probe2gene)
E780 <- collapse_to_gene(read_series('GSE78097'), probe2gene)

proxy <- read.csv(file.path(out_data, 'proxy_score_genes.csv'), check.names = FALSE)
up <- proxy$gene[proxy$direction == 'up']
down <- proxy$gene[proxy$direction == 'down']

# ------------------------- GSE14905 external validation -------------------------
es149 <- read_series('GSE14905')
p149 <- pData(es149)
meta149 <- data.frame(
  sample = p149$geo_accession,
  title = p149$title,
  condition = ifelse(grepl('^Lesion Skin', p149$title), 'lesion',
              ifelse(grepl('^Uninvolved Skin', p149$title), 'nonlesion', 'normal')),
  subject = sub('.*-([0-9]+)$', '\\1', p149$title),
  stringsAsFactors = FALSE
)
score149 <- score_external(E133, E149, up, down)
stopifnot(identical(names(score149$score), meta149$sample))

metrics149 <- rbind(
  metric_row(meta149, score149$score, 'GSE14905', 'lesion_vs_nonlesion', 'lesion', 'nonlesion'),
  metric_row(meta149, score149$score, 'GSE14905', 'lesion_vs_normal', 'lesion', 'normal'),
  metric_row(meta149, score149$score, 'GSE14905', 'nonlesion_vs_normal', 'nonlesion', 'normal')
)
write.csv(metrics149, file.path(out_data, 'validation_GSE14905_metrics.csv'), row.names = FALSE)
write.csv(data.frame(sample = meta149$sample, title = meta149$title,
                     condition = meta149$condition, subject = meta149$subject,
                     score = as.numeric(score149$score)),
          file.path(out_data, 'proxy_score_GSE14905.csv'), row.names = FALSE)

# Paired differential expression in GSE14905 using its 28 complete pairs
paired_ids <- intersect(unique(meta149$subject[meta149$condition == 'lesion']),
                        unique(meta149$subject[meta149$condition == 'nonlesion']))
m149 <- meta149[meta149$subject %in% paired_ids & meta149$condition %in% c('lesion','nonlesion'), ]
m149 <- m149[order(m149$subject, factor(m149$condition, levels = c('nonlesion','lesion'))), ]
m149 <- m149[match(as.vector(rbind(paste0(m149$subject[m149$condition=='nonlesion']),
                                    paste0(m149$subject[m149$condition=='lesion']))), 
                    paste0(m149$subject, '')), ]
# safer explicit ordering: one nonlesion followed by one lesion per subject
m149 <- do.call(rbind, lapply(paired_ids, function(id) {
  a <- meta149[meta149$subject == id & meta149$condition == 'nonlesion', ][1, ]
  b <- meta149[meta149$subject == id & meta149$condition == 'lesion', ][1, ]
  rbind(a, b)
}))
X149 <- E149[, m149$sample, drop = FALSE]
group149 <- factor(m149$condition, levels = c('nonlesion','lesion'))
subject149 <- factor(m149$subject)
design149 <- model.matrix(~ subject149 + group149)
fit149 <- eBayes(lmFit(X149, design149))
coef149 <- grep('group149.*lesion$', colnames(design149), value = TRUE)
deg149 <- topTable(fit149, coef = coef149, number = Inf, sort.by = 'P')
deg149$gene <- rownames(deg149)
deg149 <- deg149[, c('gene','logFC','AveExpr','t','P.Value','adj.P.Val','B')]
write.csv(deg149, file.path(out_data, 'deg_GSE14905_lesion_vs_nonlesion.csv'), row.names = FALSE)

deg133 <- read.csv(file.path(out_data, 'deg_GSE13355_lesion_vs_nonlesion.csv'), check.names = FALSE)
common <- merge(deg133[, c('gene','logFC','adj.P.Val')], deg149[, c('gene','logFC','adj.P.Val')],
                by = 'gene', suffixes = c('_disc','_val'))
sig <- common[common$adj.P.Val_disc < 0.05 & abs(common$logFC_disc) >= 1 &
              common$adj.P.Val_val < 0.05 & abs(common$logFC_val) >= 1, ]
direction149 <- data.frame(
  n_common_all = nrow(common),
  pct_same_direction_all = 100 * mean(sign(common$logFC_disc) == sign(common$logFC_val)),
  n_significant_GSE14905 = sum(deg149$adj.P.Val < 0.05 & abs(deg149$logFC) >= 1),
  n_common_significant = nrow(sig),
  pct_same_direction_significant = if (nrow(sig)) 100 * mean(sign(sig$logFC_disc) == sign(sig$logFC_val)) else NA_real_
)
write.csv(direction149, file.path(out_data, 'deg_concordance_GSE14905.csv'), row.names = FALSE)

# Paired score change among complete pairs
wide_les <- score149$score[match(m149$sample[m149$condition == 'lesion'], names(score149$score))]
wide_non <- score149$score[match(m149$sample[m149$condition == 'nonlesion'], names(score149$score))]
paired_delta <- wide_les - wide_non
pw <- wilcox.test(paired_delta, mu = 0, exact = FALSE)
paired_test <- data.frame(n_pairs = length(paired_delta),
                          median_delta = median(paired_delta),
                          IQR_low = as.numeric(quantile(paired_delta, 0.25)),
                          IQR_high = as.numeric(quantile(paired_delta, 0.75)),
                          wilcox_p = pw$p.value)
write.csv(paired_test, file.path(out_data, 'proxy_score_GSE14905_paired_test.csv'), row.names = FALSE)

# ------------------------- GSE78097 severity validation -------------------------
es780 <- read_series('GSE78097')
p780 <- pData(es780)
disease <- sub('^disease state:\\s*', '', as.character(p780[['characteristics_ch1.1']]))
meta780 <- data.frame(
  sample = p780$geo_accession,
  title = p780$title,
  condition = ifelse(grepl('^Mild', disease), 'mild',
              ifelse(grepl('^Severe', disease), 'severe',
              ifelse(grepl('^Normal', disease), 'normal', 'other'))),
  stringsAsFactors = FALSE
)
score780 <- score_external(E133, E780, up, down)
stopifnot(identical(names(score780$score), meta780$sample))
meta780$score <- as.numeric(score780$score)
write.csv(meta780, file.path(out_data, 'proxy_score_GSE78097.csv'), row.names = FALSE)

groups <- c('normal','mild','severe')
summ <- do.call(rbind, lapply(groups, function(g) {
  s <- meta780$score[meta780$condition == g]
  data.frame(condition = g, n = length(s), median = median(s),
             IQR_low = as.numeric(quantile(s, 0.25)),
             IQR_high = as.numeric(quantile(s, 0.75)), mean = mean(s))
}))
write.csv(summ, file.path(out_data, 'severity_GSE78097_summary.csv'), row.names = FALSE)

pairwise <- list(c('normal','mild'), c('normal','severe'), c('mild','severe'))
pairwise_rows <- lapply(pairwise, function(gg) {
  a <- meta780$score[meta780$condition == gg[1]]
  b <- meta780$score[meta780$condition == gg[2]]
  w <- wilcox.test(b, a, exact = FALSE)
  data.frame(comparison = paste(gg, collapse = '_vs_'),
             median_diff = median(b) - median(a), wilcox_p = w$p.value)
})
pairwise_df <- do.call(rbind, pairwise_rows)
pairwise_df$BH <- p.adjust(pairwise_df$wilcox_p, method = 'BH')
ordinal3 <- as.integer(factor(meta780$condition, levels = groups)) - 1L
ps <- meta780$condition %in% c('mild','severe')
ordinal2 <- as.integer(factor(meta780$condition[ps], levels = c('mild','severe')))
sp3 <- cor.test(meta780$score, ordinal3, method = 'spearman', exact = FALSE)
sp2 <- cor.test(meta780$score[ps], ordinal2, method = 'spearman', exact = FALSE)
kw <- kruskal.test(score ~ factor(condition, levels = groups), data = meta780)
sev_auc <- roc(ifelse(meta780$condition[ps] == 'severe', 1, 0), meta780$score[ps], quiet = TRUE, direction = '<')
tests <- rbind(
  transform(pairwise_df, statistic = NA_real_, p_value = wilcox_p),
  data.frame(comparison = c('spearman_all_3_groups','spearman_mild_vs_severe','kruskal_3_groups','AUC_severe_vs_mild'),
             median_diff = NA_real_, wilcox_p = NA_real_, BH = NA_real_,
             statistic = c(unname(sp3$estimate), unname(sp2$estimate), unname(kw$statistic), as.numeric(auc(sev_auc))),
             p_value = c(sp3$p.value, sp2$p.value, kw$p.value, NA_real_),
             stringsAsFactors = FALSE)
)[, c('comparison','median_diff','statistic','wilcox_p','BH','p_value')]
write.csv(tests, file.path(out_data, 'severity_GSE78097_tests.csv'), row.names = FALSE)

# QC and expression summaries
qc <- rbind(
  data.frame(dataset='GSE14905', n_samples=ncol(E149), n_genes=nrow(E149),
             expr_min=min(E149), expr_median=median(E149), expr_max=max(E149)),
  data.frame(dataset='GSE78097', n_samples=ncol(E780), n_genes=nrow(E780),
             expr_min=min(E780), expr_median=median(E780), expr_max=max(E780))
)
write.csv(qc, file.path(out_data, 'qc_additional_cohorts.csv'), row.names = FALSE)

# PDF and PNG diagnostic plots
plot_cohort <- function(meta, score, title, file) {
  grp <- factor(meta$condition, levels = intersect(c('normal','nonlesion','mild','lesion','severe'), unique(meta$condition)))
  cols <- c(normal='grey75', nonlesion='steelblue', mild='goldenrod2', lesion='tomato', severe='darkred')[as.character(grp)]
  pdf(file, width = 6.5, height = 4.8)
  par(mar = c(4.5, 4.5, 3, 1))
  boxplot(score ~ grp, col = unique(cols[order(grp)]), outline = FALSE,
          xlab = 'Group', ylab = 'Discovery-derived signature score', main = title)
  set.seed(42)
  stripchart(score ~ grp, vertical = TRUE, method = 'jitter', add = TRUE,
             pch = 19, cex = 0.65, col = adjustcolor('black', 0.55))
  dev.off()
  png(sub('.pdf$', '.png', file), width = 1300, height = 960, res = 150)
  par(mar = c(4.5, 4.5, 3, 1))
  boxplot(score ~ grp, col = unique(cols[order(grp)]), outline = FALSE,
          xlab = 'Group', ylab = 'Discovery-derived signature score', main = title)
  set.seed(42)
  stripchart(score ~ grp, vertical = TRUE, method = 'jitter', add = TRUE,
             pch = 19, cex = 0.65, col = adjustcolor('black', 0.55))
  dev.off()
}
plot_cohort(meta149, as.numeric(score149$score), 'GSE14905 external validation', file.path(out_fig, '06_GSE14905_signature.pdf'))
plot_cohort(meta780, meta780$score, 'GSE78097 severity validation', file.path(out_fig, '07_GSE78097_severity.pdf'))

cat('\n=== GSE14905 external validation ===\n')
print(metrics149, row.names = FALSE)
cat('\nPaired score change:\n'); print(paired_test, row.names = FALSE)
cat('\nDE concordance:\n'); print(direction149, row.names = FALSE)
cat('\n=== GSE78097 severity validation ===\n')
print(summ, row.names = FALSE)
print(tests, row.names = FALSE)
cat('\nDONE\n')


