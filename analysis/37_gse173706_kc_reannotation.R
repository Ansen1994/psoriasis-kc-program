# 37_gse173706_kc_reannotation.R  (v2, memory-lean)
# Unsupervised KC-state reannotation in the independent GSE173706 cohort.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(harmony)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')
set.seed(20261113)

raw_dir <- 'sources/raw/GSE173706'
out <- 'data/validation'
fig <- 'artifacts/validation'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

step <- function(msg) {
  cat(sprintf('[%s] %s | R heap %.1f GB\n', format(Sys.time(), '%H:%M:%S'), msg,
              sum(gc()[, 2]) / 1024), flush = TRUE)
}

files <- sort(list.files(raw_dir, pattern = '\\.csv\\.gz$', full.names = TRUE))
stopifnot(length(files) == 33)
step('files found')

first <- fread(files[1], data.table = FALSE)
ids <- as.character(first[[1]])
rm(first); gc()
sym <- suppressWarnings(mapIds(org.Hs.eg.db, keys = ids, keytype = 'ENSEMBL',
                               column = 'SYMBOL', multiVals = 'first'))
gene_df <- data.frame(ensembl = ids, symbol = as.character(sym))
gene_df <- gene_df[!is.na(gene_df$symbol) & gene_df$symbol != '', ]
step(sprintf('mapped %d genes', nrow(gene_df)))

marker_panels <- list(
  KC_suprabasal = c('CRIP1','CCL27','CHP2','DSC1','CLDN1','KRT2','CASP14'),
  KC_basal_quiescent = c('FOXC1','ADGRL3','PTN','DACH1','FXYD6','KRT5','KRT14','TP63'),
  KC_basal_activated = c('ASS1','COL17A1','ITGB4','HTRA1','DST','KRT6A','KRT16','KRT17','S100A7'),
  KC_hyperproliferative = c('TCN1','SERPINB3','SERPINB4','KRT6B','KRT6C','AKR1B10','PI3','S100A7A','SLPI'),
  KC_proliferating = c('MKI67','STMN1','NUSAP1','BIRC5','TOP2A','CDK1','UBE2C','CCNB1'),
  KC_hair_follicle = c('POSTN','KRT15','SYT8','COL17A1','ASPN','KRT19','KRT31'),
  KC_terminal_differentiation = c('FLG','FLG2','LOR','IVL','CDSN','TGM1','TGM3')
)
immune_markers <- c('PTPRC','CD3D','CD3E','CD2','CD68','LYZ','CD14','FCGR3A')
fibro_markers <- c('COL1A1','COL1A2','DCN','LUM','PDGFRA')
endo_markers <- c('PECAM1','VWF','EMCN','CDH5')
mel_markers <- c('MLANA','PMEL','TYR','DCT')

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
  ids_s <- as.character(d[[1]])
  counts <- as.matrix(d[, -1, drop = FALSE])
  rm(d)
  mapped <- gene_df$symbol[match(ids_s, gene_df$ensembl)]

  n_count <- colSums(counts)
  n_feature <- colSums(counts > 0)
  mt_rows <- !is.na(mapped) & grepl('^MT-', mapped)
  mt_count <- if (any(mt_rows)) colSums(counts[mt_rows, , drop = FALSE]) else 0
  pct_mt <- ifelse(n_count > 0, 100 * mt_count / n_count, 0)
  keep <- n_feature >= 200 & pct_mt < 20

  small_rows <- !is.na(mapped) & mapped %in% c(unlist(marker_panels),
                                               immune_markers, fibro_markers,
                                               endo_markers, mel_markers)
  small <- counts[small_rows, keep, drop = FALSE]
  rownames(small) <- mapped[small_rows]
  small <- rowsum(small, group = rownames(small), reorder = FALSE)
  norm_small <- log1p(sweep(small, 2, n_count[keep], '/') * 1e4)

  kc_score <- score_genes(norm_small, unlist(marker_panels))
  immune_score <- score_genes(norm_small, immune_markers)
  fibro_score <- score_genes(norm_small, fibro_markers)
  endo_score <- score_genes(norm_small, endo_markers)
  mel_score <- score_genes(norm_small, mel_markers)
  kc_cells <- keep
  kc_cells[keep] <- kc_score > pmax(immune_score, fibro_score, endo_score, mel_score)
  rm(small, norm_small)

  # sparse, mapped-only gene x KC-cell matrix
  all_rows <- !is.na(mapped)
  full <- counts[all_rows, kc_cells, drop = FALSE]
  rownames(full) <- mapped[all_rows]
  full <- rowsum(full, group = rownames(full), reorder = FALSE)
  full <- Matrix(full, sparse = TRUE)
  colnames(full) <- paste(label, colnames(full), sep = '_')
  rm(counts); gc(verbose = FALSE)

  list(
    matrix = full,
    meta = data.frame(
      cell = colnames(full),
      sample = label,
      donor = donor,
      condition = condition,
      stringsAsFactors = FALSE
    ),
    n_qc = sum(keep)
  )
}

pieces <- vector('list', length(files))
for (j in seq_along(files)) {
  pieces[[j]] <- process_sample(files[j])
  cat(sprintf('  sample %02d/%d %s  KC cells %6d  qc %6d  heap %.1f GB\n', j,
              length(files), pieces[[j]]$meta$sample[1], ncol(pieces[[j]]$matrix),
              pieces[[j]]$n_qc, sum(gc()[, 2]) / 1024), flush = TRUE)
}
step('sample pass done')

combined <- do.call(cbind, lapply(pieces, `[[`, 'matrix'))
meta <- do.call(rbind, lapply(pieces, `[[`, 'meta'))
rm(pieces); gc()
stopifnot(identical(colnames(combined), meta$cell))
step(sprintf('combined %d genes x %d cells', nrow(combined), ncol(combined)))

keep_gene <- rowSums(combined > 0) >= 10
combined <- combined[keep_gene, , drop = FALSE]
gc()
step(sprintf('gene filter >=10 cells: %d genes kept', nrow(combined)))

obj <- CreateSeuratObject(counts = combined, project = 'GSE173706_KC',
                          min.cells = 3, min.features = 200)
rm(combined); gc()
step('Seurat object created')

obj@meta.data$sample <- meta$sample[match(rownames(obj@meta.data), meta$cell)]
obj@meta.data$donor <- meta$donor[match(rownames(obj@meta.data), meta$cell)]
obj@meta.data$condition <- meta$condition[match(rownames(obj@meta.data), meta$cell)]
obj <- NormalizeData(obj, verbose = FALSE)
step('normalized')
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
step('scaled')
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = 'donor', dims.use = 1:20, verbose = FALSE)
step('harmony done')
obj <- FindNeighbors(obj, reduction = 'harmony', dims = 1:20, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.6, verbose = FALSE)
step('clustered')
obj <- RunUMAP(obj, reduction = 'harmony', dims = 1:20, verbose = FALSE)

norm <- GetAssayData(obj, assay = 'RNA', layer = 'data')
state_scores <- sapply(marker_panels, function(g) score_genes(norm, g))
colnames(state_scores) <- names(marker_panels)
state_scores <- as.data.frame(state_scores)
state_scores$cluster <- obj@meta.data[['seurat_clusters']]
cluster_state_score <- aggregate(. ~ cluster, data = state_scores, FUN = mean)
state_cols <- names(marker_panels)
assigned <- state_cols[max.col(cluster_state_score[, state_cols], ties.method = 'first')]
names(assigned) <- as.character(cluster_state_score$cluster)
obj@meta.data[['kc_state_independent']] <- assigned[as.character(obj@meta.data[['seurat_clusters']])]

sig <- read.csv('data/signature/KC_proliferating_signature.csv', check.names = FALSE)
up <- intersect(sig$gene[sig$direction == 'up'], rownames(norm))
down <- intersect(sig$gene[sig$direction == 'down'], rownames(norm))
obj@meta.data[['signature_score']] <- score_genes(norm, up) - score_genes(norm, down)
step('scored')

meta_out <- obj@meta.data
meta_out$sample <- meta$sample[match(rownames(meta_out), meta$cell)]
meta_out$donor <- meta$donor[match(rownames(meta_out), meta$cell)]
meta_out$condition <- meta$condition[match(rownames(meta_out), meta$cell)]
write.csv(meta_out[, c('sample','donor','condition','seurat_clusters',
                       'kc_state_independent','signature_score')],
          gzfile(file.path(out, 'GSE173706_KC_state_cell_metadata.csv.gz')),
          row.names = FALSE)

state_sample <- as.data.frame(
  as.data.table(meta_out)[,
    .(n_cells = .N, mean_signature = mean(signature_score)),
    by = .(sample, donor, condition, kc_state_independent)
  ]
)
state_sample <- state_sample[order(state_sample$sample, state_sample$kc_state_independent), ]
write.csv(state_sample, file.path(out, 'GSE173706_KC_state_by_sample.csv'), row.names = FALSE)

state_summary <- as.data.frame(
  as.data.table(meta_out)[,
    .(n_cells = .N, mean_signature = mean(signature_score),
      median_signature = median(signature_score)),
    by = .(kc_state_independent, condition)
  ]
)
write.csv(state_summary, file.path(out, 'GSE173706_KC_state_signature_summary.csv'), row.names = FALSE)

cluster_table <- data.frame(
  cluster = cluster_state_score$cluster,
  assigned_state = assigned,
  cluster_state_score[, state_cols, drop = FALSE]
)
write.csv(cluster_table, file.path(out, 'GSE173706_KC_cluster_state_assignment.csv'), row.names = FALSE)

umap <- as.data.frame(Embeddings(obj, 'umap')[, 1:2])
colnames(umap) <- c('UMAP1','UMAP2')
umap$state <- obj@meta.data[['kc_state_independent']]
umap$condition <- meta$condition[match(rownames(umap), meta$cell)]
pA <- ggplot(umap, aes(UMAP1, UMAP2, colour = state)) +
  geom_point(size = 0.2, alpha = 0.75) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = 'UMAP1', y = 'UMAP2', colour = NULL,
       title = 'A  Independent KC-state atlas') +
  theme_nature(base_size = 7)

score_long <- reshape(
  cluster_table,
  varying = state_cols,
  v.names = 'score',
  timevar = 'state',
  times = state_cols,
  direction = 'long'
)
pB <- ggplot(score_long, aes(x = factor(state, levels = state_cols),
                             y = factor(cluster, levels = rev(cluster_table$cluster)),
                             fill = score)) +
  geom_tile() +
  scale_fill_gradientn(colours = c('white', palette_11[['pink_light']], palette_11[['pink']]),
                       limits = c(0, max(score_long$score, na.rm = TRUE)), name = 'score') +
  labs(x = NULL, y = 'Cluster', title = 'B  KC-state marker scores') +
  theme_nature(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

pC <- ggplot(meta_out, aes(x = kc_state_independent, y = signature_score,
                           colour = condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.75) +
  geom_jitter(width = 0.12, size = 0.3, alpha = 0.2) +
  scale_colour_manual(values = condition_colors, name = NULL) +
  labs(x = NULL, y = '30-gene program score',
       title = 'C  Program score by independent KC state') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

p <- (pA | pB) / pC + plot_layout(heights = c(1.15, 0.85))
save_pub(p, file.path(fig, 'FigureS10_GSE173706_KC_reannotation'),
         width = 9.0, height = 8.0, dpi = 300)

cat('KC cells:', ncol(obj), '\n')
cat('Clusters:', length(unique(obj@meta.data[['seurat_clusters']])), '\n')
cat('States:', paste(sort(unique(obj@meta.data[['kc_state_independent']])), collapse = ', '), '\n')
cat('DONE 37 GSE173706 KC reannotation\n')
