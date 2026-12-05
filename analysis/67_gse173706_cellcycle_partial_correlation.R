# 67_gse173706_cellcycle_partial_correlation.R (v1.2.0 archive)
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

# ---------------------------------------------------------------------------
# Exploratory cell-cycle partial-correlation audit
# Kept separate from the frozen reannotation script so that script 37 and its
# outputs remain unchanged. The same QC, gene filtering, Harmony parameters,
# clustering resolution and seed are used above.
# ---------------------------------------------------------------------------
cc <- cc.genes.updated.2019
s_features <- intersect(cc$s.genes, rownames(obj))
g2m_features <- intersect(cc$g2m.genes, rownames(obj))
stopifnot(length(s_features) >= 10, length(g2m_features) >= 10)
obj <- CellCycleScoring(obj, s.features = s_features, g2m.features = g2m_features,
                        set.ident = FALSE)
obj@meta.data[['cycling_score']] <- pmax(obj@meta.data[['S.Score']],
                                          obj@meta.data[['G2M.Score']])
step(sprintf('cell-cycle scored: %d S genes, %d G2M genes',
             length(s_features), length(g2m_features)))

cell_audit <- data.frame(
  cell = rownames(obj@meta.data),
  sample = obj@meta.data[['sample']],
  donor = obj@meta.data[['donor']],
  condition = obj@meta.data[['condition']],
  cluster = as.character(obj@meta.data[['seurat_clusters']]),
  kc_state_independent = obj@meta.data[['kc_state_independent']],
  signature_score = obj@meta.data[['signature_score']],
  s_score = obj@meta.data[['S.Score']],
  g2m_score = obj@meta.data[['G2M.Score']],
  cycling_score = obj@meta.data[['cycling_score']],
  phase = obj@meta.data[['Phase']],
  stringsAsFactors = FALSE
)

partial_spearman <- function(dat) {
  keep <- complete.cases(dat[, c('signature_score', 'cycling_score', 'donor')])
  dat <- dat[keep, , drop = FALSE]
  n <- nrow(dat)
  n_donor <- length(unique(dat$donor))
  if (n < 10 || n_donor < 3) {
    return(data.frame(n_cells = n, n_donors = n_donor, partial_rho = NA_real_,
                      t_statistic = NA_real_, df = NA_real_, p_value = NA_real_,
                      estimable = FALSE))
  }
  dat$signature_rank <- rank(dat$signature_score, ties.method = 'average')
  dat$cycling_rank <- rank(dat$cycling_score, ties.method = 'average')
  rx <- resid(lm(signature_rank ~ factor(donor), data = dat))
  ry <- resid(lm(cycling_rank ~ factor(donor), data = dat))
  if (sd(rx) == 0 || sd(ry) == 0) {
    return(data.frame(n_cells = n, n_donors = n_donor, partial_rho = NA_real_,
                      t_statistic = NA_real_, df = NA_real_, p_value = NA_real_,
                      estimable = FALSE))
  }
  rho <- cor(rx, ry)
  df <- n - n_donor - 1
  if (df <= 0 || abs(rho) >= 1) {
    p <- if (abs(rho) >= 1 && df > 0) 0 else NA_real_
    t_value <- if (abs(rho) < 1) rho * sqrt(df / (1 - rho^2)) else sign(rho) * Inf
  } else {
    t_value <- rho * sqrt(df / (1 - rho^2))
    p <- 2 * pt(-abs(t_value), df = df)
  }
  data.frame(n_cells = n, n_donors = n_donor, partial_rho = rho,
             t_statistic = t_value, df = df, p_value = p, estimable = TRUE)
}

cluster_results <- do.call(rbind, lapply(sort(unique(cell_audit$cluster)), function(cl) {
  dat <- cell_audit[cell_audit$cluster == cl, , drop = FALSE]
  cbind(data.frame(cluster = cl), partial_spearman(dat))
}))
cluster_results$fdr_bh <- p.adjust(cluster_results$p_value, method = 'BH')
cluster_results$n_samples <- vapply(cluster_results$cluster, function(cl) {
  length(unique(cell_audit$sample[cell_audit$cluster == cl]))
}, integer(1))
cluster_results$n_conditions <- vapply(cluster_results$cluster, function(cl) {
  length(unique(cell_audit$condition[cell_audit$cluster == cl]))
}, integer(1))
cluster_results$method <- 'Partial Spearman within KC cluster, controlling donor; ranks residualized on donor factor'
cluster_results$analysis_role <- 'Exploratory post hoc audit; not prespecified'
cluster_results <- cluster_results[, c('cluster','n_cells','n_samples','n_donors',
                                        'n_conditions','partial_rho','t_statistic',
                                        'df','p_value','fdr_bh','estimable',
                                        'method','analysis_role')]

out_dir <- 'data/validation/gse173706_cellcycle_partial_correlation_20261201'
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(cell_audit, gzfile(file.path(out_dir, 'GSE173706_KC_cellcycle_scores.csv.gz')),
          row.names = FALSE)
write.csv(cluster_results, file.path(out_dir, 'GSE173706_KC_cellcycle_partial_correlation.csv'),
          row.names = FALSE)
writeLines(c(
  sprintf('Generated: %s', format(Sys.time(), '%Y-%m-%d %H:%M:%S %Z')),
  sprintf('KC cells analysed: %d', nrow(cell_audit)),
  sprintf('Clusters: %d', nrow(cluster_results)),
  sprintf('S genes present: %d', length(s_features)),
  sprintf('G2M genes present: %d', length(g2m_features)),
  'Cycling score definition: max(S.Score, G2M.Score) from Seurat CellCycleScoring (cc.genes.updated.2019).',
  'Partial correlation method: within each cluster, rank-transform both scores, residualize ranks on donor factor, correlate residuals; t-test with df = n cells - n donors - 1.',
  'Analysis role: exploratory post hoc audit; not prespecified.'
), file.path(out_dir, 'ANALYSIS_NOTE.txt'))

cat('Cell-cycle partial-correlation audit complete\n')
print(cluster_results)
