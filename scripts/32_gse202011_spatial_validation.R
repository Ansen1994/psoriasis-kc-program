# 32_gse202011_spatial_validation.R
# Low-memory spot-level spatial validation of the locked 30-gene KC signature.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(png)
})
source('analysis/00_plot_style.R')

cache <- Sys.getenv('GSE202011_DIR', unset = file.path('sources', 'raw', 'GSE202011'))
out <- 'data/validation'
fig <- 'artifacts/validation'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

meta <- read.csv(file.path(out, 'GSE202011_sample_metadata.csv'), check.names = FALSE)
sig <- read.csv('data/signature/KC_proliferating_signature.csv', check.names = FALSE)
up <- sig$gene[sig$direction == 'up']
down <- sig$gene[sig$direction == 'down']
kc_markers <- c('KRT5','KRT14','KRT1','KRT10','KRT6A','KRT16','KRT17','KRT15')
prolif_markers <- c('MKI67','TOP2A','CCNB1','CDK1')
needed <- unique(c(up, down, kc_markers, prolif_markers))

h5_files <- sort(list.files(cache, pattern = '\\.h5$', full.names = TRUE))
h5_labels <- sub('_filtered_feature_bc_matrix\\.h5$', '',
                 sub('^GSM[0-9]+_', '', basename(h5_files)))
stopifnot(length(h5_files) == 30, all(h5_labels %in% meta$sample_label))

pos_files <- list.files(file.path(cache, 'images'),
                        pattern = 'tissue_positions_list\\.csv(\\.gz)?$',
                        recursive = TRUE, full.names = TRUE)
pos_labels <- sub('_spatial$', '', basename(dirname(pos_files)))
pos_labels[pos_labels == 'ST_HM_R2'] <- 'ST_HM_1_R2'
pos_map <- data.frame(label = pos_labels, file = pos_files, stringsAsFactors = FALSE)
pos_map <- pos_map[!duplicated(pos_map$label), ]
stopifnot(all(h5_labels %in% pos_map$label))

read_positions <- function(file) {
  d <- if (grepl('\\.gz$', file)) {
    read.csv(gzfile(file), header = FALSE)
  } else {
    read.csv(file, header = FALSE)
  }
  colnames(d)[1:6] <- c('barcode', 'in_tissue', 'array_row', 'array_col',
                        'pxl_row_in_fullres', 'pxl_col_in_fullres')
  d
}

score_genes <- function(norm, genes) {
  g <- intersect(genes, rownames(norm))
  if (length(g) == 0) return(rep(NA_real_, ncol(norm)))
  colMeans(norm[g, , drop = FALSE])
}

read_sample <- function(file, label) {
  d <- h5read(file, '/matrix/data')
  i <- h5read(file, '/matrix/indices')
  p <- h5read(file, '/matrix/indptr')
  sh <- h5read(file, '/matrix/shape')
  features <- h5read(file, '/matrix/features/name')
  barcodes <- h5read(file, '/matrix/barcodes')

  mat <- sparseMatrix(
    i = as.integer(i) + 1L,
    p = as.integer(p),
    x = as.numeric(d),
    dims = as.integer(sh)
  )
  rownames(mat) <- make.unique(as.character(features))
  colnames(mat) <- as.character(barcodes)

  n_count <- colSums(mat)
  n_feature <- colSums(mat > 0)
  pos <- read_positions(pos_map$file[match(label, pos_map$label)])
  pos <- pos[pos$in_tissue == 1, ]
  keep <- colnames(mat) %in% pos$barcode & n_feature >= 100

  small <- mat[rownames(mat) %in% needed, keep, drop = FALSE]
  if (nrow(small) == 0) stop('No signature/marker genes found in ', label)
  small <- rowsum(as.matrix(small), group = rownames(small), reorder = FALSE)
  small <- Matrix(small, sparse = TRUE)
  lib <- n_count[keep]
  norm <- as.matrix(small)
  norm <- log1p(sweep(norm, 2, lib, '/') * 1e4)
  rownames(norm) <- rownames(small)
  colnames(norm) <- colnames(small)

  pos <- pos[match(colnames(norm), pos$barcode), ]
  spot <- data.frame(
    sample_label = label,
    barcode = colnames(norm),
    nCount_RNA = as.numeric(lib),
    nFeature_RNA = as.numeric(n_feature[keep]),
    array_row = pos$array_row,
    array_col = pos$array_col,
    pxl_row_in_fullres = pos$pxl_row_in_fullres,
    pxl_col_in_fullres = pos$pxl_col_in_fullres,
    kc_score = score_genes(norm, kc_markers),
    proliferation_score = score_genes(norm, prolif_markers),
    sig_up_score = score_genes(norm, up),
    sig_down_score = score_genes(norm, down),
    stringsAsFactors = FALSE
  )
  spot$signature_score <- spot$sig_up_score - spot$sig_down_score
  spot
}

spot_list <- lapply(seq_along(h5_files), function(j) {
  read_sample(h5_files[j], h5_labels[j])
})
spots <- do.call(rbind, spot_list)
spots <- merge(spots, meta, by = 'sample_label', all.x = TRUE)
spots$condition <- factor(spots$condition, levels = c('healthy','nonlesion','lesion'))
spots$group <- ifelse(spots$disease == 'healthy', 'healthy',
                      paste(spots$disease, spots$condition, sep = '_'))
spots$group <- factor(spots$group,
                      levels = c('healthy','PSO_nonlesion','PSO_lesion','PSA_nonlesion','PSA_lesion'))
write.csv(spots, gzfile(file.path(out, 'GSE202011_spot_scores.csv.gz')), row.names = FALSE)

sample_scores <- as.data.frame(
  as.data.table(spots)[,
    .(
      signature_score = mean(signature_score),
      kc_score = mean(kc_score),
      proliferation_score = mean(proliferation_score),
      n_spots = .N,
      kcrich_signature = mean(signature_score[kc_score >= quantile(kc_score, .75)]),
      other_signature = mean(signature_score[kc_score < quantile(kc_score, .75)])
    ),
    by = .(sample_label, disease, condition, donor, group)
  ]
)
write.csv(sample_scores, file.path(out, 'GSE202011_sample_summary.csv'), row.names = FALSE)
write.csv(sample_scores, file.path(out, 'GSE202011_sample_summary.csv'), row.names = FALSE)

# Average replicate sections per donor/condition, then compare paired donors.
donor_scores <- as.data.frame(
  as.data.table(sample_scores)[,
    .(
      signature_score = mean(signature_score),
      kc_score = mean(kc_score),
      proliferation_score = mean(proliferation_score),
      n_spots = sum(n_spots)
    ),
    by = .(disease, donor, condition)
  ]
)
les <- donor_scores[donor_scores$condition == 'lesion', c('disease','donor','signature_score')]
non <- donor_scores[donor_scores$condition == 'nonlesion', c('disease','donor','signature_score')]
names(les)[3] <- 'lesion_score'
names(non)[3] <- 'nonlesion_score'
paired <- merge(les, non, by = c('disease','donor'))
paired$delta_score <- paired$lesion_score - paired$nonlesion_score
write.csv(paired, file.path(out, 'GSE202011_paired_delta.csv'), row.names = FALSE)

paired_test <- wilcox.test(paired$delta_score, mu = 0, exact = FALSE)
spot_cor <- cor.test(spots$signature_score, spots$kc_score, method = 'spearman', exact = FALSE)
sample_cor <- cor.test(sample_scores$signature_score, sample_scores$kc_score,
                       method = 'spearman', exact = FALSE)
kcrich_delta <- sample_scores$kcrich_signature - sample_scores$other_signature
kcrich_test <- wilcox.test(kcrich_delta, mu = 0, exact = FALSE)
summary_df <- data.frame(
  n_samples = nrow(sample_scores),
  n_spots = nrow(spots),
  n_healthy = sum(sample_scores$disease == 'healthy'),
  n_PSO = sum(sample_scores$disease == 'PSO'),
  n_PSA = sum(sample_scores$disease == 'PSA'),
  n_paired = nrow(paired),
  paired_median_delta = median(paired$delta_score),
  paired_wilcox_p = paired_test$p.value,
  spot_spearman_signature_vs_KC = unname(spot_cor$estimate),
  spot_spearman_p = spot_cor$p.value,
  sample_spearman_signature_vs_KC = unname(sample_cor$estimate),
  sample_spearman_p = sample_cor$p.value,
  kcrich_median_delta = median(kcrich_delta),
  kcrich_wilcox_p = kcrich_test$p.value
)
write.csv(summary_df, file.path(out, 'GSE202011_validation_summary.csv'), row.names = FALSE)

pA <- ggplot(sample_scores, aes(x = group, y = signature_score, fill = group)) +
  geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.85) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_fill_manual(values = c(
    healthy = palette_11[['gray_light']],
    PSO_nonlesion = palette_11[['sky']],
    PSO_lesion = palette_11[['pink']],
    PSA_nonlesion = palette_11[['pale_bluegray']],
    PSA_lesion = palette_11[['pink_light']]
  ), guide = 'none') +
  labs(x = NULL, y = 'Mean spot signature score', title = 'A  Spatial score by group') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

pB <- ggplot(paired, aes(x = delta_score, y = reorder(paste(disease, donor), delta_score), colour = disease)) +
  geom_vline(xintercept = 0, colour = 'grey55', linewidth = 0.35) +
  geom_point(size = 2) +
  scale_colour_manual(values = c(PSO = palette_11[['pink']], PSA = palette_11[['blue']]), name = NULL) +
  labs(x = 'Lesion - nonlesion score', y = 'Paired donor', title = 'B  Paired spatial change') +
  theme_nature(base_size = 6.5)

pC <- ggplot(sample_scores, aes(x = kc_score, y = signature_score, colour = group)) +
  geom_point(size = 2, alpha = 0.85) +
  scale_colour_manual(values = c(
    healthy = palette_11[['gray_dark']],
    PSO_nonlesion = palette_11[['sky']],
    PSO_lesion = palette_11[['pink']],
    PSA_nonlesion = palette_11[['pale_bluegray']],
    PSA_lesion = palette_11[['pink_light']]
  ), name = NULL) +
  labs(x = 'Mean KC marker score', y = 'Mean signature score',
       title = 'C  Signature vs KC content',
       subtitle = sprintf('Spearman rho=%.3f; P=%.2g',
                          unname(sample_cor$estimate), sample_cor$p.value)) +
  theme_nature(base_size = 6.5)

representatives <- c(
  'ST_13_NL' = 'PSO nonlesion',
  'ST_13_L' = 'PSO lesion',
  'ST_HM_1' = 'healthy'
)

# D: overlay the program score on the H&E tissue image.
read_hires <- function(label) {
  dir <- file.path(cache, 'images', paste0(label, '_spatial'))
  gz <- file.path(dir, 'tissue_hires_image.png.gz')
  plain <- file.path(dir, 'tissue_hires_image.png')
  if (file.exists(gz)) {
    con <- gzfile(gz, 'rb')
    bytes <- readBin(con, 'raw', n = 1e9)
    close(con)
    tmp <- tempfile(fileext = '.png')
    writeBin(bytes, tmp)
    img <- png::readPNG(tmp)
    unlink(tmp)
  } else {
    img <- png::readPNG(plain)
  }
  sftxt <- readLines(gzfile(file.path(dir, 'scalefactors_json.json.gz')), warn = FALSE)
  sf <- as.numeric(sub('.*"tissue_hires_scalef":\\s*([0-9.]+).*', '\\1', sftxt))
  list(img = img, scale = sf)
}

spatial_panel <- function(label, title, show_legend = FALSE) {
  h <- read_hires(label)
  d <- spots[spots$sample_label == label, ]
  w <- dim(h$img)[2]; ht <- dim(h$img)[1]
  d$x <- d$pxl_col_in_fullres * h$scale
  d$y <- ht - d$pxl_row_in_fullres * h$scale
  p <- ggplot(d, aes(x = x, y = y, colour = signature_score)) +
    annotation_raster(h$img, xmin = 0, xmax = w, ymin = 0, ymax = ht) +
    geom_point(size = 0.28, alpha = 0.65) +
    scale_colour_gradient2(low = palette_11[['blue']], mid = 'white',
                           high = palette_11[['pink']], midpoint = 0, name = 'score') +
    coord_fixed(xlim = c(0, w), ylim = c(0, ht), expand = FALSE) +
    labs(title = title) +
    theme_void(base_size = 5.8) +
    theme(plot.title = element_text(size = 6.5, hjust = 0),
          legend.position = if (show_legend) 'right' else 'none',
          legend.key.height = unit(0.35, 'cm'),
          legend.key.width = unit(0.18, 'cm'),
          legend.title = element_text(size = 5.2),
          legend.text = element_text(size = 4.8),
          plot.margin = margin(2, 2, 2, 2))
  p
}

pD1 <- spatial_panel('ST_13_NL', representatives[['ST_13_NL']])
pD2 <- spatial_panel('ST_13_L', representatives[['ST_13_L']])
pD3 <- spatial_panel('ST_HM_1', representatives[['ST_HM_1']], show_legend = TRUE)
pD <- patchwork::wrap_elements(
  (pD1 | pD2 | pD3) +
    plot_annotation(title = 'D  Representative spatial maps (H&E)',
                    theme = theme(plot.title = element_text(size = 8, face = 'bold', hjust = 0)))
)

p <- pA / (pB | pC) / pD + plot_layout(heights = c(1.0, 1.0, 1.1))
save_pub(p, file.path(fig, 'FigureS6_GSE202011_spatial_validation'),
         width = 8.2, height = 7.0, dpi = 300)

cat('Samples:', nrow(sample_scores), '\n')
cat('Spots:', nrow(spots), '\n')
cat('Paired donors:', nrow(paired), '\n')
cat('Paired median delta:', median(paired$delta_score), '\n')
cat('Paired Wilcoxon P:', paired_test$p.value, '\n')
cat('Spot signature-vs-KC Spearman:', unname(spot_cor$estimate), '\n')
cat('Sample signature-vs-KC Spearman:', unname(sample_cor$estimate), '\n')
cat('DONE 32 GSE202011 spatial validation\n')
