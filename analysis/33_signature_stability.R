# 33_signature_stability.R
# Paired-donor bootstrap stability of the locked KC signature.
# Discovery selection is performed before GSE14905 is read for scoring.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(limma)
  library(pROC)
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')
set.seed(20261112)

out <- 'data/signature'
fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
B <- 200L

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
make_meta <- function(accession, p) {
  p$sample <- rownames(p)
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
  }
  p[, c('sample','subject','condition')]
}

gpl <- getGEO(filename = file.path('sources','raw','GPL570','GPL570.annot.gz'),
              GSEMatrix = FALSE)
ann <- Table(gpl)
p2g <- data.frame(
  probe = as.character(ann[['ID']]),
  gene = sub('///.*$', '', as.character(ann[['Gene symbol']]))
)
p2g$gene <- trimws(p2g$gene)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---', p2g$gene), ]

E133 <- collapse_to_gene(read_series('GSE13355'), p2g)
E309 <- collapse_to_gene(read_series('GSE30999'), p2g)
meta133 <- make_meta('GSE13355', pData(read_series('GSE13355')))
meta309 <- make_meta('GSE30999', pData(read_series('GSE30999')))

paired_delta <- function(E, meta) {
  meta <- meta[match(colnames(E), meta$sample), , drop = FALSE]
  les <- meta[meta$condition == 'lesion', ]
  non <- meta[meta$condition == 'nonlesion', ]
  ids <- intersect(les$subject, non$subject)
  les <- les[match(ids, les$subject), ]
  non <- non[match(ids, non$subject), ]
  d <- E[, les$sample, drop = FALSE] - E[, non$sample, drop = FALSE]
  colnames(d) <- ids
  d
}
D133 <- paired_delta(E133, meta133)
D309 <- paired_delta(E309, meta309)
cat('Paired donors:', ncol(D133), 'and', ncol(D309), '\n')

cand_all <- read.csv('data/singlecell/KC_DE_3of3_consistent_genes.csv', check.names = FALSE)
cand <- cand_all[cand_all$analysis == 'KC_proliferating', ]
cand$gene <- toupper(trimws(cand$gene))
cand$direction <- ifelse(cand$median_log2FC > 0, 'up', 'down')
cand <- cand[!is.na(cand$gene) & cand$gene != '' & abs(cand$median_log2FC) >= 0.5, ]
cand <- cand[
  !grepl('^RP[LS]', cand$gene) & !grepl('^MT-', cand$gene) &
  !grepl('TOTALSEQ', cand$gene) & !grepl('^AHH', cand$gene) &
  abs(cand$median_log2FC) <= 6, ]
common <- intersect(rownames(D133), intersect(rownames(D309), cand$gene))
cand <- cand[cand$gene %in% common, ]
D133 <- D133[common, , drop = FALSE]
D309 <- D309[common, , drop = FALSE]
cat('Bootstrap candidate genes:', nrow(cand), '\n')

test_delta <- function(D, idx) {
  x <- D[, idx, drop = FALSE]
  design <- matrix(1, nrow = ncol(x), ncol = 1)
  fit <- eBayes(lmFit(x, design))
  tt <- topTable(fit, coef = 1, number = Inf, sort.by = 'none')
  tt$gene <- rownames(tt)
  tt[, c('gene','logFC','adj.P.Val')]
}

select_one <- function(idx133, idx309) {
  a <- test_delta(D133, idx133)
  b <- test_delta(D309, idx309)
  m <- merge(a, b, by = 'gene', suffixes = c('_133','_309'))
  m <- merge(cand[, c('gene','direction','median_log2FC')], m, by = 'gene')
  m <- m[
    !grepl('^RP[LS]', m$gene) & !grepl('^MT-', m$gene) &
    !grepl('TOTALSEQ', m$gene) & !grepl('^AHH', m$gene) &
    abs(m$median_log2FC) <= 6, ]
  m$same <- sign(m$logFC_133) == sign(m$logFC_309)
  m$concordant <- sign(m$median_log2FC) == sign(m$logFC_133)
  m$sig133 <- m$adj.P.Val_133 < 0.05 & abs(m$logFC_133) >= 0.5
  m$sig309 <- m$adj.P.Val_309 < 0.05 & abs(m$logFC_309) >= 0.5
  m$primary <- m$same & m$concordant & m$sig133 & m$sig309
  m$relaxed <- m$same & m$concordant & (m$sig133 | m$sig309) &
    abs(m$median_log2FC) >= 1
  choose_side <- function(dir) {
    x <- m[m$direction == dir, ]
    x <- x[order(-abs(x$median_log2FC)), ]
    a <- x[x$primary, ]
    if (nrow(a) >= 10) return(head(a, 15))
    head(x[x$relaxed, ], 15)
  }
  rbind(choose_side('up'), choose_side('down'))
}

selected_list <- vector('list', B)
overlap <- numeric(B)
jaccard <- numeric(B)
for (b in seq_len(B)) {
  idx133 <- sample(seq_len(ncol(D133)), replace = TRUE)
  idx309 <- sample(seq_len(ncol(D309)), replace = TRUE)
  s <- select_one(idx133, idx309)
  selected_list[[b]] <- s
  final_genes <- read.csv(file.path(out, 'KC_proliferating_signature.csv'))$gene
  overlap[b] <- length(intersect(s$gene, final_genes)) / length(final_genes)
  jaccard[b] <- length(intersect(s$gene, final_genes)) / length(union(s$gene, final_genes))
  if (b %% 25 == 0) cat('bootstrap', b, '/', B, '\n')
}

final_df <- read.csv(file.path(out, 'KC_proliferating_signature.csv'))
final_genes <- final_df$gene
all_selected <- unlist(lapply(selected_list, function(x) x$gene))
freq <- as.data.frame(table(all_selected), stringsAsFactors = FALSE)
names(freq) <- c('gene','n_selected')
freq$selection_frequency <- freq$n_selected / B
freq$in_final <- freq$gene %in% final_genes
freq <- freq[order(-freq$selection_frequency, freq$gene), ]
write.csv(freq, file.path(out, 'signature_bootstrap_selection_frequency.csv'), row.names = FALSE)

final_freq <- freq[freq$gene %in% final_genes, ]
final_freq <- final_freq[match(final_genes, final_freq$gene), ]
final_freq$gene <- final_genes
final_freq$in_final <- TRUE
write.csv(final_freq, file.path(out, 'signature_final_gene_bootstrap_frequency.csv'), row.names = FALSE)

# Read the held-out cohort only after all bootstrap selections are locked.
stopifnot(!exists('E149'))
E149 <- collapse_to_gene(read_series('GSE14905'), p2g)
p149 <- pData(read_series('GSE14905'))
meta149 <- data.frame(
  sample = p149$geo_accession,
  condition = ifelse(grepl('^Lesion Skin', p149$title), 'lesion',
              ifelse(grepl('^Uninvolved Skin', p149$title), 'nonlesion', 'normal')),
  stringsAsFactors = FALSE
)
meta149 <- meta149[meta149$condition %in% c('lesion','nonlesion'), ]
score_sig <- function(up, down) {
  up <- intersect(up, intersect(rownames(E133), rownames(E149)))
  down <- intersect(down, intersect(rownames(E133), rownames(E149)))
  if (length(up) < 5 || length(down) < 5) return(NA_real_)
  genes <- unique(c(up, down))
  mu <- rowMeans(E133[genes, , drop = FALSE], na.rm = TRUE)
  sdv <- apply(E133[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E149[genes, meta149$sample, drop = FALSE], 1, mu, '-')
  z <- sweep(z, 1, sdv, '/')
  score <- colMeans(z[up, , drop = FALSE], na.rm = TRUE) -
    colMeans(z[down, , drop = FALSE], na.rm = TRUE)
  y <- as.integer(meta149$condition == 'lesion')
  as.numeric(auc(roc(y, score, quiet = TRUE, direction = '<')))
}

bootstrap_auc <- sapply(selected_list, function(s) {
  score_sig(s$gene[s$direction == 'up'], s$gene[s$direction == 'down'])
})
final_auc <- score_sig(final_df$gene[final_df$direction == 'up'],
                       final_df$gene[final_df$direction == 'down'])
summary_df <- data.frame(
  n_bootstrap = B,
  n_candidate_genes = nrow(cand),
  n_final_genes = length(final_genes),
  final_gene_mean_selection_frequency = mean(final_freq$selection_frequency, na.rm = TRUE),
  final_gene_min_selection_frequency = min(final_freq$selection_frequency, na.rm = TRUE),
  final_gene_max_selection_frequency = max(final_freq$selection_frequency, na.rm = TRUE),
  mean_overlap_with_final = mean(overlap),
  median_overlap_with_final = median(overlap),
  mean_jaccard_with_final = mean(jaccard),
  median_jaccard_with_final = median(jaccard),
  final_signature_auc = final_auc,
  bootstrap_auc_median = median(bootstrap_auc, na.rm = TRUE),
  bootstrap_auc_min = min(bootstrap_auc, na.rm = TRUE),
  bootstrap_auc_max = max(bootstrap_auc, na.rm = TRUE)
)
write.csv(summary_df, file.path(out, 'signature_selection_stability_summary.csv'), row.names = FALSE)
write.csv(data.frame(bootstrap = seq_len(B), overlap = overlap, jaccard = jaccard, auc = bootstrap_auc),
          file.path(out, 'signature_bootstrap_iterations.csv'), row.names = FALSE)

top_freq <- head(freq, 40)
top_freq$gene <- factor(top_freq$gene, levels = rev(top_freq$gene))
pA <- ggplot(top_freq, aes(x = gene, y = selection_frequency, fill = in_final)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(values = c(`FALSE` = palette_11[['gray']], `TRUE` = palette_11[['pink']]),
                    name = 'In final') +
  labs(x = NULL, y = 'Selection frequency', title = 'A  Gene-selection stability') +
  theme_nature(base_size = 7)

pB <- ggplot(data.frame(overlap = overlap), aes(x = overlap)) +
  geom_histogram(bins = 18, fill = palette_11[['blue']], colour = 'white') +
  geom_vline(xintercept = mean(overlap), colour = palette_11[['pink']], linewidth = 0.7) +
  labs(x = 'Overlap with final signature', y = 'Bootstrap iterations',
       title = 'B  Signature overlap') +
  theme_nature(base_size = 7)

pC <- ggplot(data.frame(auc = bootstrap_auc), aes(x = auc)) +
  geom_histogram(bins = 18, fill = palette_11[['pink']], colour = 'white') +
  geom_vline(xintercept = final_auc, colour = palette_11[['blue']], linewidth = 0.7) +
  coord_cartesian(xlim = c(0.95, 1.0)) +
  labs(x = 'GSE14905 AUC', y = 'Bootstrap iterations',
       title = 'C  Bootstrap holdout AUC') +
  theme_nature(base_size = 7)

p <- pA / (pB | pC) + plot_layout(heights = c(1.45, 1))
save_pub(p, file.path(fig, 'FigureS7_signature_stability'), width = 8.0, height = 7.2, dpi = 300)

cat('Final genes:', length(final_genes), '\n')
cat('Mean final-gene selection frequency:', mean(final_freq$selection_frequency, na.rm = TRUE), '\n')
cat('Mean overlap with final:', mean(overlap), '\n')
cat('Final AUC:', final_auc, '\n')
cat('Bootstrap AUC range:', min(bootstrap_auc, na.rm = TRUE), '-', max(bootstrap_auc, na.rm = TRUE), '\n')
cat('DONE 33 signature stability\n')
