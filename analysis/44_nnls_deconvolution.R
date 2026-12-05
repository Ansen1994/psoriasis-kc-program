# 44_nnls_deconvolution.R
# Profile-based non-negative least squares deconvolution of bulk cohorts
# using single-cell-derived cell-state profiles (MuSiC-style linear model).
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(nnls)
  library(GEOquery); library(Biobase); library(data.table); library(ggplot2); library(patchwork)
})
source('analysis/00_plot_style.R')
out <- 'data/signature'; fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
obj <- subset(obj, subset = major_final != 'LowQuality_lowFeature_highMT')
counts <- GetAssayData(obj, assay = 'RNA', layer = 'counts')
ct <- obj$celltype_final
# pseudo-bulk profile per cell state
prof <- sapply(split(seq_along(ct), ct), function(i) Matrix::rowMeans(counts[, i, drop = FALSE]))
prof <- prof / rep(colSums(prof), each = nrow(prof))
cat('profiles:', ncol(prof), ' cell states\n')

read_series <- function(acc) getGEO(filename = file.path('sources','raw',acc,paste0(acc,'_series_matrix.txt.gz')),
                                    GSEMatrix = TRUE, getGPL = FALSE)
ann <- Table(getGEO(filename = 'sources/raw/GPL570/GPL570.annot.gz', GSEMatrix = FALSE))
p2g <- data.frame(probe = as.character(ann[['ID']]),
                  gene = trimws(sub('///.*$', '', as.character(ann[['Gene symbol']]))))
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---', p2g$gene), ]
collapse <- function(eset) {
  e <- exprs(eset); storage.mode(e) <- 'numeric'
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  map <- p2g[p2g$probe %in% rownames(e), ]
  pm <- rowMeans(e[map$probe, , drop = FALSE], na.rm = TRUE)
  map <- map[order(pm, decreasing = TRUE), ]
  e <- e[map$probe, , drop = FALSE]; keep <- !duplicated(map$gene)
  e <- e[keep, , drop = FALSE]; rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2, , drop = FALSE]; e[is.na(e)] <- 0; e
}
cond <- list(
  GSE13355 = function(p) ifelse(grepl('uninvolved skin from cases', p[['characteristics_ch1']]), 'nonlesion',
                         ifelse(grepl('involved skin from cases', p[['characteristics_ch1']]), 'lesion', 'normal')),
  GSE30999 = function(p) ifelse(grepl('psoriasis lesion', p[['characteristics_ch1.3']]), 'lesion', 'nonlesion'),
  GSE14905 = function(p) ifelse(grepl('non-lesional', p[['source_name_ch1']]), 'nonlesion',
                         ifelse(grepl('lesional', p$source_name_ch1), 'lesion', 'normal'))
)
cohorts <- list()
for (nm in names(cond)) {
  eset <- read_series(nm); e <- collapse(eset); p <- pData(eset)
  cd <- cond[[nm]](p); keep <- cd %in% c('lesion','nonlesion')
  cohorts[[nm]] <- list(e = e[, keep, drop = FALSE], condition = cd[keep],
                        patient = sub('^.*?(\\d+).*$', '\\1', colnames(e)[keep]))
}
genes <- intersect(rownames(prof), Reduce(intersect, lapply(cohorts, function(x) rownames(x$e))))
A <- as.matrix(prof[genes, , drop = FALSE])
cat('shared genes:', length(genes), '\n')

est <- list()
for (nm in names(cohorts)) {
  e <- cohorts[[nm]]$e[genes, , drop = FALSE]
  b <- 2^e
  b <- limma::normalizeBetweenArrays(b, method = 'quantile')
  b <- sweep(b, 2, colSums(b), '/')
  w <- t(sapply(seq_len(ncol(b)), function(j) {
    fit <- nnls(A, b[, j])
    x <- fit$x; x / sum(x)
  }))
  rownames(w) <- colnames(b)
  colnames(w) <- colnames(A)
  est[[nm]] <- cbind(
    data.table(sample = rownames(w), cohort = nm,
               condition = cohorts[[nm]]$condition,
               patient = cohorts[[nm]]$patient),
    as.data.table(w)
  )
}
props <- rbindlist(est, fill = TRUE)
fwrite(props, file.path(out, 'NNLS_proportions_by_sample.csv'))
cat('estimated samples:', nrow(props), '\n')

sig <- read.csv('data/signature/KC_proliferating_signature.csv', check.names = FALSE)
up <- sig$gene[sig$direction == 'up']; down <- sig$gene[sig$direction == 'down']
score_of <- function(e) {
  z <- t(scale(t(e)))
  colMeans(z[intersect(up, rownames(z)), , drop = FALSE]) - colMeans(z[intersect(down, rownames(z)), , drop = FALSE])
}
sc <- rbindlist(lapply(names(cohorts), function(nm) {
  data.table(sample = colnames(cohorts[[nm]]$e), cohort = nm,
             score = score_of(cohorts[[nm]]$e))
}))
props <- merge(props, sc, by = c('sample', 'cohort'))

res <- rbindlist(lapply(split(props, props$cohort), function(d) {
  ct2 <- suppressWarnings(cor.test(d[['KC_proliferating']], d$score, method = 'spearman'))
  data.table(cohort = d$cohort[1], n = nrow(d), rho = unname(ct2$estimate), p = ct2$p.value,
             median_lesion = median(d[['KC_proliferating']][d$condition == 'lesion']),
             median_nonlesion = median(d[['KC_proliferating']][d$condition == 'nonlesion']))
}))
fwrite(res, file.path(out, 'NNLS_proliferating_vs_score.csv'))
print(res, digits = 4)

p <- ggplot(props, aes(x = KC_proliferating, y = score, colour = condition)) +
  geom_point(size = 1.2, alpha = 0.8) +
  facet_wrap(~ cohort, scales = 'free') +
  scale_colour_manual(values = condition_colors, name = NULL) +
  labs(x = 'Estimated KC_proliferating fraction', y = '30-gene program score',
       title = 'NNLS deconvolution of bulk cohorts') +
  theme_nature(base_size = 7)
save_pub(p, file.path(fig, 'FigureS14_NNLS_deconvolution'), width = 7.2, height = 3.2, dpi = 300)
cat('DONE 44 NNLS\n')
