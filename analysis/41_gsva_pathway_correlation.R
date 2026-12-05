# 41_gsva_pathway_correlation.R
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(GSVA); library(msigdbr)
  library(data.table); library(ggplot2); library(patchwork)
})
source('analysis/00_plot_style.R')
out <- 'data/signature'; fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

read_series <- function(acc) getGEO(
  filename = file.path('sources','raw',acc,paste0(acc,'_series_matrix.txt.gz')),
  GSEMatrix = TRUE, getGPL = FALSE)

ann <- Table(getGEO(filename = 'sources/raw/GPL570/GPL570.annot.gz', GSEMatrix = FALSE))
p2g <- data.frame(probe = as.character(ann[['ID']]),
                  gene = trimws(sub('///.*$', '', as.character(ann[['Gene symbol']]))),
                  stringsAsFactors = FALSE)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---', p2g$gene), ]

collapse_to_gene <- function(eset) {
  e <- exprs(eset); storage.mode(e) <- 'numeric'
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  map <- p2g[p2g$probe %in% rownames(e), ]
  pm <- rowMeans(e[map$probe, , drop = FALSE], na.rm = TRUE)
  map <- map[order(pm, decreasing = TRUE), ]
  e <- e[map$probe, , drop = FALSE]
  keep <- !duplicated(map$gene)
  e <- e[keep, , drop = FALSE]; rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2, , drop = FALSE]; e[is.na(e)] <- 0
  e
}

cond133 <- function(p) ifelse(grepl('uninvolved skin from cases', p[['characteristics_ch1']]), 'nonlesion',
                       ifelse(grepl('involved skin from cases', p[['characteristics_ch1']]), 'lesion', 'normal'))
cond309 <- function(p) ifelse(grepl('psoriasis lesion', p[['characteristics_ch1.3']]), 'lesion', 'nonlesion')
cond149 <- function(p) ifelse(grepl('non-lesional', p[['source_name_ch1']]), 'nonlesion',
                       ifelse(grepl('lesional', p[['source_name_ch1']]), 'lesion', 'normal'))

load_cohort <- function(acc, cond_fun) {
  eset <- read_series(acc); e <- collapse_to_gene(eset); p <- pData(eset)
  cd <- cond_fun(p); keep <- cd %in% c('lesion','nonlesion')
  list(e = e[, keep, drop = FALSE], condition = factor(cd[keep], levels = c('nonlesion','lesion')))
}

cohorts <- list(GSE13355 = load_cohort('GSE13355', cond133),
                GSE30999 = load_cohort('GSE30999', cond309),
                GSE14905 = load_cohort('GSE14905', cond149))
cat('cohort sizes:', paste(names(cohorts), sapply(cohorts, function(x) ncol(x$e)), sep='=', collapse=' '), '\n')

sig <- read.csv('data/signature/KC_proliferating_signature.csv', check.names = FALSE)
up <- sig$gene[sig$direction == 'up']; down <- sig$gene[sig$direction == 'down']

score_cohort <- function(x) {
  z <- t(scale(t(x$e)))
  colMeans(z[intersect(up, rownames(z)), , drop = FALSE]) -
    colMeans(z[intersect(down, rownames(z)), , drop = FALSE])
}

h <- msigdbr(species = 'Homo sapiens', db_species = 'HS', collection = 'H')
sets <- split(h$gene_symbol, h$gs_name)

res <- list()
for (nm in names(cohorts)) {
  x <- cohorts[[nm]]
  s <- score_cohort(x)
  gs <- lapply(sets, function(g) intersect(unique(g), rownames(x$e)))
  gs <- gs[lengths(gs) >= 10]
  if (packageVersion('GSVA') >= '1.52.0') {
    sc <- gsva(gsvaParam(x$e, gs, kcdf = 'Gaussian'), verbose = FALSE)
  } else {
    sc <- gsva(x$e, gs, method = 'gsva', kcdf = 'Gaussian', verbose = FALSE)
  }
  rr <- rbindlist(lapply(rownames(sc), function(p) {
    ct <- suppressWarnings(cor.test(sc[p, ], s, method = 'spearman'))
    data.table(cohort = nm, pathway = p, rho = unname(ct$estimate), p = ct$p.value, n = ncol(sc))
  }))
  rr[, padj := p.adjust(p, 'BH')]
  res[[nm]] <- rr
  cat(nm, ': pathways', nrow(rr), '\n')
}

all <- rbindlist(res)
fwrite(all, file.path(out, 'GSVA_hallmark_correlation_by_cohort.csv'))
summ <- all[, .(median_rho = median(rho), min_padj = min(padj),
                n_sig = sum(padj < 0.05), n_cohort = .N), by = pathway][order(-abs(median_rho))]
fwrite(summ, file.path(out, 'GSVA_hallmark_correlation_summary.csv'))
print(head(summ, 12), digits = 3)

top <- head(summ, 15)$pathway
mat <- dcast(all[pathway %in% top], pathway ~ cohort, value.var = 'rho')
mat[, pathway := factor(pathway, levels = rev(top))]
long <- melt(mat, id.vars = 'pathway', variable.name = 'cohort', value.name = 'rho')
p <- ggplot(long, aes(cohort, pathway, fill = rho)) +
  geom_tile(colour = 'white', linewidth = 0.4) +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']],
                       midpoint = 0, name = 'Spearman rho') +
  labs(x = NULL, y = NULL, title = 'Hallmark pathway activity vs 30-gene program score') +
  theme_nature(base_size = 7) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pub(p, file.path(fig, 'FigureS13_GSVA_hallmark_correlation'), width = 6.4, height = 4.6, dpi = 300)
cat('DONE 41 GSVA\n')
