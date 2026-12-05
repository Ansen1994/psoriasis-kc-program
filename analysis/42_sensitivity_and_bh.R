# 42_sensitivity_and_bh.R
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(pROC); library(data.table) })
out <- 'data/signature'

h <- fread(file.path(out, 'GSE14905_head_to_head_auc.csv'))
h[, p_bh := p.adjust(p_vs_signature, 'BH')]
fwrite(h, file.path(out, 'GSE14905_head_to_head_auc_bh.csv'))
cat('DeLong BH:\n'); print(h[, .(model, auc, p_vs_signature, p_bh)], digits = 4)

cand_all <- fread('data/singlecell/KC_DE_3of3_consistent_genes.csv')
cand <- cand_all[analysis == 'KC_proliferating']
cand[, gene := toupper(trimws(gene))]
cand <- cand[!is.na(gene) & gene != '' & abs(median_log2FC) >= 0.5]
cand[, direction := ifelse(median_log2FC > 0, 'up', 'down')]
cand <- cand[!grepl('^RP[LS]', gene) & !grepl('^MT-', gene) &
             !grepl('TOTALSEQ', gene) & !grepl('^AHH', gene) & abs(median_log2FC) <= 6]

disc <- lapply(c('GSE13355','GSE30999'), function(a) {
  d <- fread(file.path('data/feasibility', paste0('deg_', a, '_lesion_vs_nonlesion.csv')))
  d[, gene := toupper(trimws(gene))]
  d <- d[!is.na(gene) & gene != '' & !is.na(logFC) & !is.na(adj.P.Val)]
  d[!duplicated(gene), .(gene, logFC, adj.P.Val)]
})
names(disc) <- c('GSE13355','GSE30999')
m <- merge(disc$GSE13355, disc$GSE30999, by = 'gene', suffixes = c('_133','_309'))
m[, same := sign(logFC_133) == sign(logFC_309)]
m[, sig133 := adj.P.Val_133 < 0.05 & abs(logFC_133) >= 0.5]
m[, sig309 := adj.P.Val_309 < 0.05 & abs(logFC_309) >= 0.5]
m[, both := same & sig133 & sig309]
m[, one := same & (sig133 | sig309)]
sel <- merge(cand[, .(gene, direction, median_log2FC)], m, by = 'gene')
sel[, concordant := sign(median_log2FC) == sign(logFC_133) &
                       sign(median_log2FC) == sign(logFC_309)]

pick <- function(dt, okcol) {
  x <- copy(dt); x <- x[get(okcol) == TRUE & concordant == TRUE]
  up <- head(x[direction == 'up'][order(-abs(median_log2FC))], 15)
  dn <- head(x[direction == 'down'][order(-abs(median_log2FC))], 15)
  unique(rbind(up, dn))[, .(gene, direction, median_log2FC)]
}
primary <- pick(sel, 'both')
relaxed <- pick(sel, 'one')
cat('primary genes:', nrow(primary), ' relaxed genes:', nrow(relaxed), '\n')
fwrite(relaxed, file.path(out, 'sensitivity_relaxed_gene_set.csv'))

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
e133 <- collapse(read_series('GSE13355'))
e149 <- collapse(read_series('GSE14905'))
p149 <- pData(read_series('GSE14905'))
cond <- ifelse(grepl('non-lesional', p149$source_name_ch1), 'nonlesion',
        ifelse(grepl('lesional', p149$source_name_ch1), 'lesion', 'normal'))
keep <- cond %in% c('lesion','nonlesion')
e149 <- e149[, keep, drop = FALSE]; y <- factor(cond[keep], levels = c('nonlesion','lesion'))
common <- intersect(rownames(e133), rownames(e149))
mu <- rowMeans(e133[common, , drop = FALSE]); sdv <- apply(e133[common, , drop = FALSE], 1, sd)
z149 <- (e149[common, , drop = FALSE] - mu) / sdv

score_set <- function(gs) {
  up <- intersect(gs$gene[gs$direction == 'up'], common)
  dn <- intersect(gs$gene[gs$direction == 'down'], common)
  colMeans(z149[up, , drop = FALSE]) - colMeans(z149[dn, , drop = FALSE])
}
res <- rbindlist(lapply(list(primary = primary, relaxed = relaxed), function(gs) {
  s <- score_set(gs); r <- roc(y, s, quiet = TRUE)
  data.table(n_genes = nrow(gs), n_up = sum(gs$direction == 'up'), n_down = sum(gs$direction == 'down'),
             auc = as.numeric(auc(r)), ci_low = as.numeric(ci.auc(r))[1], ci_high = as.numeric(ci.auc(r))[3])
}))
res[, set := c('primary','relaxed')]
fwrite(res, file.path(out, 'GSE14905_sensitivity_selection.csv'))
cat('sensitivity:\n'); print(res, digits = 4)
cat('DONE 42 sensitivity\n')
