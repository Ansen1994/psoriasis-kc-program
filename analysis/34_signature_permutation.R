# 34_signature_permutation.R
# Expression-matched gene-set permutation test for the locked signature.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(pROC)
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')
set.seed(20261113)

out <- 'data/signature'
fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
B <- 1000L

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
E149 <- collapse_to_gene(read_series('GSE14905'), p2g)
sig <- read.csv(file.path(out, 'KC_proliferating_signature.csv'), check.names = FALSE)
up <- intersect(sig$gene[sig$direction == 'up'], intersect(rownames(E133), rownames(E149)))
down <- intersect(sig$gene[sig$direction == 'down'], intersect(rownames(E133), rownames(E149)))
stopifnot(length(up) >= 10, length(down) >= 10)

p149 <- pData(read_series('GSE14905'))
meta149 <- data.frame(
  sample = p149$geo_accession,
  condition = ifelse(grepl('^Lesion Skin', p149$title), 'lesion',
              ifelse(grepl('^Uninvolved Skin', p149$title), 'nonlesion', 'normal'))
)
meta149 <- meta149[meta149$condition %in% c('lesion','nonlesion'), ]

score_auc <- function(up_genes, down_genes) {
  genes <- unique(c(up_genes, down_genes))
  if (any(is.na(genes)) || !all(genes %in% rownames(E133))) {
    stop('Invalid permutation genes: ', paste(genes[!genes %in% rownames(E133)], collapse = ','))
  }
  mu <- rowMeans(E133[genes, , drop = FALSE], na.rm = TRUE)
  sdv <- apply(E133[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E149[genes, meta149$sample, drop = FALSE], 1, mu, '-')
  z <- sweep(z, 1, sdv, '/')
  score <- colMeans(z[up_genes, , drop = FALSE], na.rm = TRUE) -
    colMeans(z[down_genes, , drop = FALSE], na.rm = TRUE)
  y <- as.integer(meta149$condition == 'lesion')
  as.numeric(auc(roc(y, score, quiet = TRUE, direction = '<')))
}

common <- intersect(rownames(E133), rownames(E149))
expr_mean_all <- rowMeans(E133[common, , drop = FALSE], na.rm = TRUE)
bins_all <- cut(expr_mean_all,
                breaks = unique(quantile(expr_mean_all, probs = seq(0, 1, length.out = 11))),
                include.lowest = TRUE, labels = FALSE)
bin_of <- setNames(bins_all, common)
blacklist <- unique(c(sig$gene, grep('^RP[LS]', common, value = TRUE),
                      grep('^MT-', common, value = TRUE), grep('TOTALSEQ', common, value = TRUE),
                      grep('^AHH', common, value = TRUE)))
universe <- setdiff(common, blacklist)

cand_all <- read.csv('data/singlecell/KC_DE_3of3_consistent_genes.csv', check.names = FALSE)
cand_all <- cand_all[cand_all$analysis == 'KC_proliferating', ]
cand_all$gene <- toupper(trimws(cand_all$gene))
cand_all$direction <- ifelse(cand_all$median_log2FC > 0, 'up', 'down')
cand_all <- cand_all[!is.na(cand_all$gene) & cand_all$gene != '' &
                     abs(cand_all$median_log2FC) >= 0.5, ]
cand_all <- cand_all[
  !grepl('^RP[LS]', cand_all$gene) & !grepl('^MT-', cand_all$gene) &
  !grepl('TOTALSEQ', cand_all$gene) & !grepl('^AHH', cand_all$gene) &
  abs(cand_all$median_log2FC) <= 6, ]
cand_all <- cand_all[cand_all$gene %in% universe, ]
cand_all$expr_bin <- bin_of[cand_all$gene]
fc_bins <- cut(abs(cand_all$median_log2FC),
               breaks = unique(quantile(abs(cand_all$median_log2FC), probs = seq(0, 1, length.out = 6))),
               include.lowest = TRUE, labels = FALSE)
fc_of <- setNames(fc_bins, cand_all$gene)
cand_pool <- cand_all[!cand_all$gene %in% sig$gene, ]
cand_pool$fc_bin <- fc_of[cand_pool$gene]
cand_pool <- cand_pool[!is.na(cand_pool$expr_bin) & !is.na(cand_pool$fc_bin), ]

sample_matched <- function(target_genes, excluded) {
  selected <- character(0)
  for (g in target_genes) {
    b <- bin_of[[g]]
    pool <- universe[which(bin_of == b & !universe %in% c(excluded, selected))]
    pool <- pool[!is.na(pool)]
    if (length(pool) == 0) {
      pool <- universe[which(!universe %in% c(excluded, selected))]
      pool <- pool[!is.na(pool)]
    }
    if (length(pool) == 0) stop('No available genes for permutation bin')
    selected <- c(selected, sample(pool, 1))
  }
  selected
}

sample_candidate <- function(target_genes, excluded) {
  selected <- character(0)
  for (g in target_genes) {
    dir <- ifelse(sig$direction[match(g, sig$gene)] == 'up', 'up', 'down')
    b <- bin_of[[g]]
    f <- unname(fc_of[g])
    if (length(f) == 0) f <- NA_integer_
    pool <- cand_pool$gene[
      cand_pool$direction == dir &
      cand_pool$expr_bin == b &
      (is.na(f) | cand_pool$fc_bin == f) &
      !cand_pool$gene %in% c(excluded, selected)
    ]
    pool <- pool[!is.na(pool)]
    if (length(pool) == 0) {
      pool <- cand_pool$gene[
        cand_pool$direction == dir &
        cand_pool$expr_bin == b &
        !cand_pool$gene %in% c(excluded, selected)
      ]
      pool <- pool[!is.na(pool)]
    }
    if (length(pool) == 0) {
      pool <- cand_pool$gene[
        cand_pool$direction == dir &
        !cand_pool$gene %in% c(excluded, selected)
      ]
      pool <- pool[!is.na(pool)]
    }
    if (length(pool) == 0) stop('No available candidate genes for permutation')
    selected <- c(selected, sample(pool, 1))
  }
  selected
}

observed_auc <- score_auc(up, down)
null_auc_global <- numeric(B)
null_auc_candidate <- numeric(B)
for (b in seq_len(B)) {
  null_up <- sample_matched(up, character(0))
  null_down <- sample_matched(down, null_up)
  null_auc_global[b] <- score_auc(null_up, null_down)
  null_up_c <- sample_candidate(up, character(0))
  null_down_c <- sample_candidate(down, null_up_c)
  null_auc_candidate[b] <- score_auc(null_up_c, null_down_c)
  if (b %% 200 == 0) cat('permutation', b, '/', B, '\n')
}

empirical_p_global <- (1 + sum(null_auc_global >= observed_auc)) / (B + 1)
empirical_p_candidate <- (1 + sum(null_auc_candidate >= observed_auc)) / (B + 1)
summary_df <- data.frame(
  n_permutations = B,
  observed_auc = observed_auc,
  global_null_mean = mean(null_auc_global),
  global_null_median = median(null_auc_global),
  global_null_q95 = as.numeric(quantile(null_auc_global, 0.95)),
  global_null_q99 = as.numeric(quantile(null_auc_global, 0.99)),
  global_null_max = max(null_auc_global),
  global_empirical_p = empirical_p_global,
  candidate_null_mean = mean(null_auc_candidate),
  candidate_null_median = median(null_auc_candidate),
  candidate_null_q95 = as.numeric(quantile(null_auc_candidate, 0.95)),
  candidate_null_q99 = as.numeric(quantile(null_auc_candidate, 0.99)),
  candidate_null_max = max(null_auc_candidate),
  candidate_empirical_p = empirical_p_candidate
)
write.csv(summary_df, file.path(out, 'signature_permutation_summary.csv'), row.names = FALSE)
write.csv(data.frame(permutation = seq_len(B), global_null_auc = null_auc_global,
                     candidate_null_auc = null_auc_candidate),
          file.path(out, 'signature_permutation_null_auc.csv'), row.names = FALSE)

pA <- ggplot(data.frame(auc = null_auc_global), aes(x = auc)) +
  geom_histogram(bins = 30, fill = palette_11[['gray']], colour = 'white') +
  geom_vline(xintercept = observed_auc, colour = palette_11[['pink']], linewidth = 0.9) +
  annotate('text', x = observed_auc, y = Inf,
           label = sprintf('observed AUC = %.3f\nP = %.3g', observed_auc, empirical_p_global),
           hjust = 1.05, vjust = 1.5, size = 2.5, colour = '#202020') +
  coord_cartesian(xlim = c(0.45, 1.0)) +
  labs(x = 'GSE14905 AUC', y = 'Permutations',
       title = 'A  Expression-matched null') +
  theme_nature(base_size = 7)

pB <- ggplot(data.frame(auc = null_auc_candidate), aes(x = auc)) +
  geom_histogram(bins = 30, fill = palette_11[['blue']], colour = 'white') +
  geom_vline(xintercept = observed_auc, colour = palette_11[['pink']], linewidth = 0.9) +
  annotate('text', x = observed_auc, y = Inf,
           label = sprintf('observed AUC = %.3f\nP = %.3g', observed_auc, empirical_p_candidate),
           hjust = 1.05, vjust = 1.5, size = 2.5, colour = '#202020') +
  coord_cartesian(xlim = c(0.45, 1.0)) +
  labs(x = 'GSE14905 AUC', y = 'Permutations',
       title = 'B  KC-candidate / direction / effect-matched null') +
  theme_nature(base_size = 7)

p <- pA | pB
save_pub(p, file.path(fig, 'FigureS8_signature_permutation'), width = 8.0, height = 3.6, dpi = 300)

cat('Observed AUC:', observed_auc, '\n')
cat('Global null mean/q95:', mean(null_auc_global), '/', as.numeric(quantile(null_auc_global, 0.95)), '\n')
cat('Global empirical P:', empirical_p_global, '\n')
cat('Candidate null mean/q95:', mean(null_auc_candidate), '/', as.numeric(quantile(null_auc_candidate, 0.95)), '\n')
cat('Candidate empirical P:', empirical_p_candidate, '\n')
cat('DONE 34 signature permutation\n')
