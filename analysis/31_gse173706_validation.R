# 31_gse173706_validation.R
# Memory-efficient independent scRNA validation of the locked 30-gene
# KC signature in GSE173706. Only marker and signature genes are retained.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')

raw_dir <- 'sources/raw/GSE173706'
out <- 'data/validation'
fig <- 'artifacts/validation'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

files <- sort(list.files(raw_dir, pattern = '\\.csv\\.gz$', full.names = TRUE))
stopifnot(length(files) == 33)

first <- fread(files[1], data.table = FALSE)
gene_ids <- as.character(first[[1]])
sym <- suppressWarnings(mapIds(
  org.Hs.eg.db,
  keys = gene_ids,
  keytype = 'ENSEMBL',
  column = 'SYMBOL',
  multiVals = 'first'
))
gene_df <- data.frame(
  ensembl = gene_ids,
  symbol = as.character(sym),
  stringsAsFactors = FALSE
)
gene_df <- gene_df[!is.na(gene_df$symbol) & gene_df$symbol != '', ]

kc_markers <- c('KRT5','KRT14','KRT1','KRT10','KRT6A','KRT16','KRT17','KRT15')
immune_markers <- c('PTPRC','CD3D','CD3E','CD2','CD68','LYZ','CD14','FCGR3A')
fibro_markers <- c('COL1A1','COL1A2','DCN','LUM','PDGFRA')
endo_markers <- c('PECAM1','VWF','EMCN','CDH5')
mel_markers <- c('MLANA','PMEL','TYR','DCT')
prolif_markers <- c('MKI67','TOP2A','CCNB1','CDK1')
sig <- read.csv('data/signature/KC_proliferating_signature.csv', check.names = FALSE)
up <- sig$gene[sig$direction == 'up']
down <- sig$gene[sig$direction == 'down']
needed <- unique(c(kc_markers, immune_markers, fibro_markers, endo_markers,
                   mel_markers, prolif_markers, up, down))

process_sample <- function(file) {
  label <- sub('^[^_]+_', '', basename(file))
  label <- sub('\\.csv\\.gz$', '', label)
  prefix <- sub('-.*$', '', label)
  donor <- sub('^[^-]+-', '', label)
  condition <- ifelse(prefix == 'NS', 'healthy',
               ifelse(prefix == 'PN', 'nonlesion', 'lesion'))

  d <- fread(file, data.table = FALSE)
  ids <- as.character(d[[1]])
  counts <- as.matrix(d[, -1, drop = FALSE])
  mapped <- gene_df$symbol[match(ids, gene_df$ensembl)]

  n_count <- colSums(counts)
  n_feature <- colSums(counts > 0)
  mt_rows <- !is.na(mapped) & grepl('^MT-', mapped)
  mt_count <- if (any(mt_rows)) colSums(counts[mt_rows, , drop = FALSE]) else 0
  pct_mt <- ifelse(n_count > 0, 100 * mt_count / n_count, 0)
  keep <- n_feature >= 200 & pct_mt < 20

  row_keep <- !is.na(mapped) & mapped %in% needed
  small <- counts[row_keep, keep, drop = FALSE]
  rownames(small) <- mapped[row_keep]
  small <- rowsum(small, group = rownames(small), reorder = FALSE)
  small <- Matrix(small, sparse = TRUE)
  colnames(small) <- paste(label, colnames(small), sep = '_')

  list(
    matrix = small,
    libsize = n_count[keep],
    meta = data.frame(
      cell = colnames(small),
      sample = label,
      donor = donor,
      condition = condition,
      nFeature_RNA = n_feature[keep],
      nCount_RNA = n_count[keep],
      percent.mt = pct_mt[keep],
      stringsAsFactors = FALSE
    )
  )
}

pieces <- lapply(files, process_sample)
small <- do.call(cbind, lapply(pieces, `[[`, 'matrix'))
meta <- do.call(rbind, lapply(pieces, `[[`, 'meta'))
libsize <- unlist(lapply(pieces, `[[`, 'libsize'), use.names = FALSE)
stopifnot(ncol(small) == nrow(meta), length(libsize) == ncol(small))

# Log-normalize only the retained genes. The full count matrix is used for
# library size, nFeature and mitochondrial percentage before gene subsetting.
norm <- as.matrix(small)
norm <- sweep(norm, 2, libsize, '/')
norm <- log1p(norm * 1e4)
rownames(norm) <- rownames(small)
colnames(norm) <- colnames(small)

score_genes <- function(genes) {
  g <- intersect(genes, rownames(norm))
  if (length(g) == 0) return(rep(NA_real_, ncol(norm)))
  colMeans(norm[g, , drop = FALSE])
}

meta$kc_score <- score_genes(kc_markers)
meta$immune_score <- score_genes(immune_markers)
meta$fibro_score <- score_genes(fibro_markers)
meta$endo_score <- score_genes(endo_markers)
meta$mel_score <- score_genes(mel_markers)
meta$proliferation_score <- score_genes(prolif_markers)
meta$sig_up_score <- score_genes(up)
meta$sig_down_score <- score_genes(down)
meta$signature_score <- meta$sig_up_score - meta$sig_down_score
meta$is_kc <- meta$kc_score > pmax(meta$immune_score, meta$fibro_score,
                                   meta$endo_score, meta$mel_score)
meta$cell_class <- ifelse(meta$is_kc, 'KC', 'Non-KC')
meta$condition <- factor(meta$condition, levels = c('healthy','nonlesion','lesion'))

write.csv(meta[, c('sample','donor','condition','cell_class','nFeature_RNA',
                   'nCount_RNA','percent.mt','kc_score','immune_score',
                   'fibro_score','endo_score','mel_score','proliferation_score',
                   'signature_score')],
          gzfile(file.path(out, 'GSE173706_cell_scores.csv.gz')), row.names = FALSE)

kc_meta <- meta[meta$is_kc, ]
sample_scores <- as.data.frame(
  as.data.table(kc_meta)[,
    .(signature_score = mean(signature_score),
      proliferation_score = mean(proliferation_score),
      n_cells = .N),
    by = .(sample, donor, condition)
  ]
)
sample_scores$condition <- factor(sample_scores$condition,
                                  levels = c('healthy','nonlesion','lesion'))
write.csv(sample_scores, file.path(out, 'GSE173706_KC_signature_by_sample.csv'),
          row.names = FALSE)

nonkc_scores <- as.data.frame(
  as.data.table(meta[!meta$is_kc, ])[,
    .(signature_score = mean(signature_score),
      n_cells = .N),
    by = .(sample, donor, condition)
  ]
)
nonkc_scores$cell_class <- 'Non-KC'
sample_scores$cell_class <- 'KC'
class_scores <- rbind(
  sample_scores[, c('sample','donor','condition','signature_score','n_cells','cell_class')],
  nonkc_scores[, c('sample','donor','condition','signature_score','n_cells','cell_class')]
)
class_scores$condition <- factor(class_scores$condition, levels = c('healthy','nonlesion','lesion'))
class_scores$cell_class <- factor(class_scores$cell_class, levels = c('Non-KC','KC'))
write.csv(class_scores, file.path(out, 'GSE173706_signature_by_cell_class.csv'),
          row.names = FALSE)

pn <- sample_scores[sample_scores$condition == 'nonlesion', c('donor','signature_score')]
pp <- sample_scores[sample_scores$condition == 'lesion', c('donor','signature_score')]
names(pn)[2] <- 'nonlesion_score'
names(pp)[2] <- 'lesion_score'
paired <- merge(pn, pp, by = 'donor')
paired$delta_score <- paired$lesion_score - paired$nonlesion_score
write.csv(paired, file.path(out, 'GSE173706_paired_signature_delta.csv'), row.names = FALSE)

paired_test <- if (nrow(paired) >= 3) {
  wilcox.test(paired$delta_score, mu = 0, exact = FALSE)
} else NULL
group_test <- kruskal.test(signature_score ~ condition, data = sample_scores)
prolif_cor <- cor.test(sample_scores$signature_score,
                       sample_scores$proliferation_score,
                       method = 'spearman', exact = FALSE)
summary_df <- data.frame(
  n_samples = nrow(sample_scores),
  n_healthy = sum(sample_scores$condition == 'healthy'),
  n_nonlesion = sum(sample_scores$condition == 'nonlesion'),
  n_lesion = sum(sample_scores$condition == 'lesion'),
  n_paired = nrow(paired),
  paired_median_delta = if (nrow(paired) > 0) median(paired$delta_score) else NA_real_,
  paired_wilcox_p = if (!is.null(paired_test)) paired_test$p.value else NA_real_,
  kruskal_p = group_test$p.value,
  spearman_score_vs_proliferation = unname(prolif_cor$estimate),
  spearman_p = prolif_cor$p.value
)
write.csv(summary_df, file.path(out, 'GSE173706_validation_summary.csv'), row.names = FALSE)

pA <- ggplot(class_scores, aes(x = cell_class, y = signature_score, fill = cell_class)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(aes(colour = condition), width = 0.12, size = 1.6, alpha = 0.8) +
  scale_fill_manual(values = c('Non-KC' = palette_11[['gray_light']], KC = palette_11[['blue']]),
                    guide = 'none') +
  scale_colour_manual(values = condition_colors, name = NULL) +
  labs(x = NULL, y = 'Signature score per sample', title = 'A  Signature localization') +
  theme_nature(base_size = 7)

pB <- ggplot(sample_scores, aes(x = condition, y = signature_score, fill = condition)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) +
  geom_point(size = 1.7, alpha = 0.8) +
  geom_line(aes(group = donor), colour = 'grey45', linewidth = 0.3, alpha = 0.6) +
  scale_fill_manual(values = condition_colors, guide = 'none') +
  labs(x = NULL, y = 'KC signature score', title = 'B  KC score by group') +
  theme_nature(base_size = 7)

pC <- ggplot(paired, aes(x = delta_score, y = reorder(donor, delta_score))) +
  geom_vline(xintercept = 0, colour = 'grey55', linewidth = 0.35) +
  geom_point(colour = palette_11[['pink']], size = 2) +
  labs(x = 'Lesion - peripheral normal score', y = 'Paired donor',
       title = 'C  Paired donor change') +
  theme_nature(base_size = 6.8)

pD <- ggplot(sample_scores, aes(x = proliferation_score, y = signature_score, colour = condition)) +
  geom_point(size = 2, alpha = 0.85) +
  scale_colour_manual(values = condition_colors, name = NULL) +
  labs(x = 'KC proliferation score', y = 'KC signature score',
       title = 'D  Signature vs proliferation',
       subtitle = sprintf('Spearman rho=%.3f; P=%.2g',
                          summary_df$spearman_score_vs_proliferation,
                          summary_df$spearman_p)) +
  theme_nature(base_size = 7)

p <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.05, 1))
save_pub(p, file.path(fig, 'FigureS5_GSE173706_validation'),
         width = 8.0, height = 6.2, dpi = 300)

cat('Mapped genes:', length(unique(gene_df$symbol)), '\n')
cat('Cells after QC:', nrow(meta), '\n')
cat('KC cells:', sum(meta$is_kc), '/', nrow(meta), '\n')
cat('Samples:', nrow(sample_scores), '\n')
cat('Paired donors:', nrow(paired), '\n')
cat('Paired median delta:', if (nrow(paired) > 0) median(paired$delta_score) else NA_real_, '\n')
cat('Paired Wilcoxon P:', if (!is.null(paired_test)) paired_test$p.value else NA_real_, '\n')
cat('Kruskal P:', group_test$p.value, '\n')
cat('Spearman score vs proliferation:', unname(prolif_cor$estimate), '\n')
cat('DONE 31 GSE173706 validation\n')
