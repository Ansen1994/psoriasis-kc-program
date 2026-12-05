# 35_gse173706_gene_concordance.R
# Gene-level independent validation in GSE173706 KC cells.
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
ids <- as.character(first[[1]])
sym <- suppressWarnings(mapIds(org.Hs.eg.db, keys = ids, keytype = 'ENSEMBL',
                               column = 'SYMBOL', multiVals = 'first'))
gene_df <- data.frame(ensembl = ids, symbol = as.character(sym))
gene_df <- gene_df[!is.na(gene_df$symbol) & gene_df$symbol != '', ]

sig <- read.csv('data/signature/KC_proliferating_signature.csv', check.names = FALSE)
up <- sig$gene[sig$direction == 'up']
down <- sig$gene[sig$direction == 'down']
kc_markers <- c('KRT5','KRT14','KRT1','KRT10','KRT6A','KRT16','KRT17','KRT15')
immune_markers <- c('PTPRC','CD3D','CD3E','CD2','CD68','LYZ','CD14','FCGR3A')
fibro_markers <- c('COL1A1','COL1A2','DCN','LUM','PDGFRA')
endo_markers <- c('PECAM1','VWF','EMCN','CDH5')
mel_markers <- c('MLANA','PMEL','TYR','DCT')
needed <- unique(c(up, down, kc_markers, immune_markers, fibro_markers,
                   endo_markers, mel_markers))

score_genes <- function(norm, genes) {
  g <- intersect(genes, rownames(norm))
  if (length(g) == 0) return(rep(NA_real_, ncol(norm)))
  colMeans(norm[g, , drop = FALSE])
}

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
  norm <- as.matrix(small)
  norm <- log1p(sweep(norm, 2, n_count[keep], '/') * 1e4)
  rownames(norm) <- rownames(small)

  kc <- score_genes(norm, kc_markers)
  immune <- score_genes(norm, immune_markers)
  fibro <- score_genes(norm, fibro_markers)
  endo <- score_genes(norm, endo_markers)
  mel <- score_genes(norm, mel_markers)
  is_kc <- kc > pmax(immune, fibro, endo, mel)
  if (sum(is_kc) < 10) return(NULL)

  means <- rowMeans(norm[intersect(c(up, down), rownames(norm)), is_kc, drop = FALSE])
  data.frame(
    sample = label,
    donor = donor,
    condition = condition,
    gene = names(means),
    mean_expr = as.numeric(means),
    n_kc_cells = sum(is_kc),
    stringsAsFactors = FALSE
  )
}

pieces <- lapply(files, process_sample)
gene_sample <- do.call(rbind, pieces[!vapply(pieces, is.null, logical(1))])
gene_sample$condition <- factor(gene_sample$condition,
                                levels = c('healthy','nonlesion','lesion'))
write.csv(gene_sample, file.path(out, 'GSE173706_KC_gene_mean_by_sample.csv'), row.names = FALSE)

paired_check <- merge(
  gene_sample[gene_sample$condition == 'nonlesion', c('donor','gene','mean_expr')],
  gene_sample[gene_sample$condition == 'lesion', c('donor','gene','mean_expr')],
  by = c('donor','gene'), suffixes = c('_nonlesion','_lesion')
)
paired_check$delta_expr <- paired_check$mean_expr_lesion - paired_check$mean_expr_nonlesion
paired_check <- merge(paired_check, sig[, c('gene','direction')], by = 'gene')
paired_check$expected_direction <- ifelse(paired_check$direction == 'up', 1, -1)
paired_check$direction_ok <- sign(paired_check$delta_expr) == paired_check$expected_direction
write.csv(paired_check, file.path(out, 'GSE173706_signature_gene_paired_delta.csv'), row.names = FALSE)

gene_summary <- aggregate(
  cbind(delta_expr, direction_ok) ~ gene + direction,
  data = paired_check,
  FUN = function(x) c(mean = mean(x), n = length(x))
)
gene_summary <- do.call(data.frame, gene_summary)
names(gene_summary) <- c('gene','direction','delta_mean','delta_n','direction_n','direction_total')
gene_summary$direction_total <- NULL
gene_summary$direction_n <- NULL
gene_summary$direction_mean <- NULL
gene_summary$delta_n <- NULL
gene_summary$direction_fraction <- aggregate(
  direction_ok ~ gene + direction, data = paired_check, FUN = mean
)$direction_ok
gene_summary$n_donors <- aggregate(
  direction_ok ~ gene + direction, data = paired_check, FUN = length
)$direction_ok
gene_summary <- gene_summary[order(gene_summary$direction, gene_summary$gene), ]
write.csv(gene_summary, file.path(out, 'GSE173706_signature_gene_summary.csv'), row.names = FALSE)

n_ok <- sum(gene_summary$direction_fraction == 1)
binom <- binom.test(n_ok, nrow(gene_summary), p = 0.5)
summary_df <- data.frame(
  n_genes_tested = nrow(gene_summary),
  n_direction_ok_all_donors = n_ok,
  pct_direction_ok_all_donors = 100 * n_ok / nrow(gene_summary),
  binomial_p = binom$p.value,
  median_delta_up = median(gene_summary$delta_mean[gene_summary$direction == 'up']),
  median_delta_down = median(gene_summary$delta_mean[gene_summary$direction == 'down'])
)
write.csv(summary_df, file.path(out, 'GSE173706_gene_concordance_summary.csv'), row.names = FALSE)

heat <- paired_check
donor_order <- aggregate(delta_expr ~ donor, data = heat, FUN = mean)
donor_order <- donor_order$donor[order(donor_order$delta_expr)]
heat$donor <- factor(heat$donor, levels = donor_order)
heat$gene <- factor(heat$gene, levels = rev(sig$gene))
pA <- ggplot(heat, aes(x = donor, y = gene, fill = delta_expr)) +
  geom_tile() +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white',
                       high = palette_11[['pink']], midpoint = 0, name = 'Delta') +
  labs(x = 'Paired donor', y = NULL, title = 'A  Gene-level paired change') +
  theme_nature(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

pB <- ggplot(gene_summary, aes(x = factor(gene, levels = rev(sig$gene)),
                               y = direction_fraction, fill = direction)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(values = c(up = palette_11[['pink']], down = palette_11[['blue']]),
                    name = 'Expected') +
  labs(x = NULL, y = 'Fraction of donors with expected direction',
       title = 'B  Direction concordance') +
  theme_nature(base_size = 6.5)

p <- (pA | pB) + plot_layout(widths = c(1.5, 1))
save_pub(p, file.path(fig, 'FigureS9_GSE173706_gene_concordance'),
         width = 8.2, height = 5.5, dpi = 300)

cat('Genes tested:', nrow(gene_summary), '\n')
cat('All-donor direction concordant:', n_ok, '/', nrow(gene_summary), '\n')
cat('Binomial P:', binom$p.value, '\n')
cat('DONE 35 GSE173706 gene concordance\n')
