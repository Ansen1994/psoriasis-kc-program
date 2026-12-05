# 43_music_deconvolution.R
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat); library(SingleCellExperiment); library(MuSiC)
  library(GEOquery); library(Biobase); library(data.table); library(ggplot2); library(patchwork)
})
source('analysis/00_plot_style.R')
set.seed(20261114)
out <- 'data/signature'; fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
obj <- subset(obj, subset = major_final != 'LowQuality_lowFeature_highMT')
cat('cells after QC:', ncol(obj), '\n')

meta <- obj@meta.data
idx <- unlist(lapply(split(seq_len(nrow(meta)), meta$celltype_final), function(i) {
  if (length(i) > 400) sample(i, 400) else i
}))
obj_sub <- subset(obj, cells = rownames(meta)[idx])
cat('reference cells:', ncol(obj_sub), '\n')

counts <- GetAssayData(obj_sub, assay = 'RNA', layer = 'counts')
sce <- SingleCellExperiment(
  assays = list(counts = counts),
  colData = DataFrame(cellType = obj_sub$celltype_final, sampleID = obj_sub$sample)
)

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
  cohorts[[nm]] <- list(e = e[, keep, drop = FALSE], condition = cd[keep])
}
genes <- intersect(rownames(sce), Reduce(intersect, lapply(cohorts, function(x) rownames(x$e))))
cat('shared genes:', length(genes), '\n')
bulk <- do.call(cbind, lapply(cohorts, function(x) x$e[genes, , drop = FALSE]))
meta_bulk <- data.frame(sample = colnames(bulk),
                        cohort = rep(names(cohorts), sapply(cohorts, function(x) ncol(x$e))),
                        condition = unlist(lapply(cohorts, function(x) x$condition)),
                        stringsAsFactors = FALSE)

prop <- music_prop(bulk.mtx = 2^bulk, sc.sce = sce[genes, ],
                   clusters = 'cellType', samples = 'sampleID',
                   normalize = TRUE, verbose = TRUE)
props <- as.data.frame(prop$Est.prop.weighted)
props$sample <- rownames(props)
props <- merge(props, meta_bulk, by = 'sample')
fwrite(props, file.path(out, 'MuSiC_proportions_by_sample.csv'))
cat('proportions estimated for', nrow(props), 'samples\n')

sig <- read.csv('data/signature/KC_proliferating_signature.csv', check.names = FALSE)
up <- sig$gene[sig$direction == 'up']; down <- sig$gene[sig$direction == 'down']
score_of <- function(e) {
  z <- t(scale(t(e)))
  colMeans(z[intersect(up, rownames(z)), , drop = FALSE]) - colMeans(z[intersect(down, rownames(z)), , drop = FALSE])
}
sc <- unlist(lapply(cohorts, function(x) score_of(x$e)))
props$score <- sc[props$sample]

res <- rbindlist(lapply(split(props, props$cohort), function(d) {
  ct <- suppressWarnings(cor.test(d[['KC_proliferating']], d$score, method = 'spearman'))
  data.table(cohort = d$cohort[1], n = nrow(d), rho = unname(ct$estimate), p = ct$p.value,
             median_prop_lesion = median(d[['KC_proliferating']][d$condition == 'lesion']),
             median_prop_nonlesion = median(d[['KC_proliferating']][d$condition == 'nonlesion']))
}))
fwrite(res, file.path(out, 'MuSiC_proliferating_vs_score.csv'))
print(res, digits = 4)

p <- ggplot(props, aes(x = KC_proliferating, y = score, colour = condition)) +
  geom_point(size = 1.2, alpha = 0.8) +
  facet_wrap(~ cohort, scales = 'free') +
  scale_colour_manual(values = condition_colors, name = NULL) +
  labs(x = 'Estimated KC_proliferating proportion', y = '30-gene program score',
       title = 'MuSiC deconvolution of bulk cohorts') +
  theme_nature(base_size = 7)
save_pub(p, file.path(fig, 'FigureS14_MuSiC_deconvolution'), width = 7.2, height = 3.2, dpi = 300)
cat('DONE 43 MuSiC\n')
