# 65_refine_figure4_spatial_maps.R
# Rebuild the spatial validation figure from frozen spot-level data, with
# tissue-focused crops and stronger score contrast in panel D.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(png)
  library(scales)
})
source('analysis/00_plot_style.R')

root <- '.'
out <- file.path(root, 'data', 'validation')
fig <- file.path(root, 'artifacts', 'figures', 'v12r1')
cache <- '<GSE202011_CACHE>'
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

spots <- read.csv(gzfile(file.path(out, 'GSE202011_spot_scores.csv.gz')), check.names = FALSE)
sample_scores <- read.csv(file.path(out, 'GSE202011_sample_summary.csv'), check.names = FALSE)
paired <- read.csv(file.path(out, 'GSE202011_paired_delta.csv'), check.names = FALSE)
sample_cor <- cor.test(sample_scores$signature_score, sample_scores$kc_score, method = 'spearman', exact = FALSE)

spots$group <- factor(spots$group, levels = c('healthy','PSO_nonlesion','PSO_lesion','PSA_nonlesion','PSA_lesion'))
sample_scores$group <- factor(sample_scores$group, levels = levels(spots$group))
paired$disease <- factor(paired$disease, levels = c('PSO','PSA'))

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
       subtitle = sprintf('Spearman rho=%.3f; P=%.2g', unname(sample_cor$estimate), sample_cor$p.value)) +
  theme_nature(base_size = 6.5)

representatives <- c(
  'ST_13_NL' = 'PSO nonlesion',
  'ST_13_L' = 'PSO lesion',
  'ST_HM_1' = 'healthy'
)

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

representative_spots <- spots[spots$sample_label %in% names(representatives), ]
score_limit <- max(abs(quantile(representative_spots$signature_score, c(0.01, 0.99), na.rm = TRUE)))
score_limit <- max(score_limit, 0.15)

spatial_panel <- function(label, title, show_legend = FALSE) {
  h <- read_hires(label)
  d <- spots[spots$sample_label == label, ]
  w <- dim(h$img)[2]
  ht <- dim(h$img)[1]
  d$x <- d$pxl_col_in_fullres * h$scale
  d$y <- ht - d$pxl_row_in_fullres * h$scale
  x_pad <- max(diff(range(d$x)) * 0.10, 40)
  y_pad <- max(diff(range(d$y)) * 0.10, 40)
  xlim <- c(max(0, min(d$x) - x_pad), min(w, max(d$x) + x_pad))
  ylim <- c(max(0, min(d$y) - y_pad), min(ht, max(d$y) + y_pad))
  ggplot(d, aes(x = x, y = y, colour = signature_score)) +
    annotation_raster(h$img, xmin = 0, xmax = w, ymin = 0, ymax = ht) +
    geom_point(size = 0.46, alpha = 0.78, stroke = 0) +
    scale_colour_gradient2(
      low = '#2166AC', mid = '#F7F7F7', high = '#B2182B', midpoint = 0,
      limits = c(-score_limit, score_limit), oob = scales::squish, name = 'score'
    ) +
    coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(title = title) +
    theme_void(base_size = 6.2) +
    theme(
      plot.title = element_text(size = 7, face = 'bold', hjust = 0),
      legend.position = if (show_legend) 'right' else 'none',
      legend.key.height = unit(0.45, 'cm'),
      legend.key.width = unit(0.20, 'cm'),
      legend.title = element_text(size = 5.8),
      legend.text = element_text(size = 5.4),
      plot.margin = margin(2, 2, 2, 2)
    )
}

pD1 <- spatial_panel('ST_13_NL', representatives[['ST_13_NL']])
pD2 <- spatial_panel('ST_13_L', representatives[['ST_13_L']])
pD3 <- spatial_panel('ST_HM_1', representatives[['ST_HM_1']], show_legend = TRUE)
pD <- patchwork::wrap_elements(
  (pD1 | pD2 | pD3) +
    plot_annotation(title = 'D  Representative spatial maps (H&E, tissue-focused)',
                    theme = theme(plot.title = element_text(size = 8.5, face = 'bold', hjust = 0)))
)

p <- pA / (pB | pC) / pD + plot_layout(heights = c(0.92, 0.95, 1.32))
save_pub(p, file.path(fig, 'Fig4_spatial_refined'), width = 8.2, height = 7.3, dpi = 300)

cat('Refined spatial figure written to', fig, '\n')
