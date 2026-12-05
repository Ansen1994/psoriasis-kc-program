# 40_head_to_head_auc.R
# Head-to-head comparison of the locked 30-gene program score against three
# published single-gene psoriasis markers in the GSE14905 held-out cohort.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(pROC); library(ggplot2); library(patchwork)
})
source('analysis/00_plot_style.R')
set.seed(20261113)

out <- 'data/signature'; fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

eset <- getGEO(filename = 'sources/raw/GSE14905/GSE14905_series_matrix.txt.gz',
               GSEMatrix = TRUE, getGPL = FALSE)
p <- pData(eset)
p$sample <- rownames(p)
p$condition <- ifelse(grepl('non-lesional', p$source_name_ch1), 'nonlesion',
               ifelse(grepl('lesional', p$source_name_ch1), 'lesion', 'normal'))
keep <- p$condition %in% c('lesion', 'nonlesion')
e <- exprs(eset)[, keep, drop = FALSE]
p <- p[keep, ]
storage.mode(e) <- 'numeric'
if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)

ann <- Table(getGEO(filename = 'sources/raw/GPL570/GPL570.annot.gz', GSEMatrix = FALSE))
p2g <- data.frame(probe = as.character(ann[['ID']]),
                  gene = trimws(sub('///.*$', '', as.character(ann[['Gene symbol']]))),
                  stringsAsFactors = FALSE)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---', p2g$gene), ]

genes <- c('TGM1', 'TCN1', 'UBE2T')
score_mat <- matrix(NA_real_, nrow = length(genes), ncol = ncol(e),
                    dimnames = list(genes, colnames(e)))
for (g in genes) {
  probes <- p2g$probe[p2g$gene == g]
  probes <- intersect(probes, rownames(e))
  if (!length(probes)) next
  v <- if (length(probes) == 1) e[probes, ] else {
    x <- e[probes, , drop = FALSE]
    x[which.max(rowMeans(x, na.rm = TRUE)), ]
  }
  score_mat[g, ] <- as.numeric(scale(as.numeric(v)))
}

sig <- read.csv('data/signature/GSE14905_holdout_score.csv', check.names = FALSE)
sig <- sig[sig$condition %in% c('lesion', 'nonlesion'), ]
sig <- sig[match(colnames(e), sig$sample), ]
stopifnot(!anyNA(sig$sample))

y <- factor(p$condition, levels = c('nonlesion', 'lesion'))
roc_sig <- roc(y, sig$score, quiet = TRUE)
res <- data.frame(model = '30-gene program score',
                  auc = as.numeric(auc(roc_sig)),
                  ci_low = as.numeric(ci.auc(roc_sig))[1],
                  ci_high = as.numeric(ci.auc(roc_sig))[3],
                  p_vs_signature = NA_real_,
                  stringsAsFactors = FALSE)
roc_list <- list(`30-gene program score` = roc_sig)
for (g in genes) {
  if (all(is.na(score_mat[g, ]))) next
  r <- roc(y, as.numeric(score_mat[g, ]), quiet = TRUE)
  tt <- roc.test(roc_sig, r, method = 'delong')
  res <- rbind(res, data.frame(model = g, auc = as.numeric(auc(r)),
                               ci_low = as.numeric(ci.auc(r))[1],
                               ci_high = as.numeric(ci.auc(r))[3],
                               p_vs_signature = tt$p.value, stringsAsFactors = FALSE))
  roc_list[[g]] <- r
}
res$direction <- c('higher in lesion', 'higher in lesion', 'higher in lesion', 'higher in lesion')[seq_len(nrow(res))]
write.csv(res, file.path(out, 'GSE14905_head_to_head_auc.csv'), row.names = FALSE)
print(res, digits = 4)

roc_df <- do.call(rbind, lapply(names(roc_list), function(nm) {
  r <- roc_list[[nm]]
  data.frame(model = nm, fpr = 1 - r$specificities, tpr = r$sensitivities)
}))
roc_df$model <- factor(roc_df$model, levels = names(roc_list))
cols <- c(`30-gene program score` = palette_11[['pink']], TGM1 = palette_11[['blue']],
          TCN1 = palette_11[['sky']], UBE2T = palette_11[['slate']])
p1 <- ggplot(roc_df, aes(fpr, tpr, colour = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = 'dashed', colour = 'grey70', linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = cols, name = NULL) +
  coord_equal() +
  labs(x = '1 - specificity', y = 'Sensitivity', title = 'A  ROC in GSE14905') +
  theme_nature(base_size = 7)

res$label <- res$model
p2 <- ggplot(res, aes(x = auc, y = reorder(label, auc),
                      colour = model == '30-gene program score')) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.18, linewidth = 0.45) +
  geom_point(size = 2.2) +
  geom_text(aes(label = sprintf('%.3f', auc)), vjust = -0.95, size = 2.1, show.legend = FALSE) +
  scale_colour_manual(values = c('TRUE' = palette_11[['pink']], 'FALSE' = palette_11[['blue']]),
                      guide = 'none') +
  scale_x_continuous(limits = c(0.5, 1.05)) +
  labs(x = 'AUC (95% CI)', y = NULL, title = 'B  Head-to-head AUC') +
  theme_nature(base_size = 7)

p <- p1 | p2
save_pub(p, file.path(fig, 'FigureS12_GSE14905_head_to_head'), width = 7.0, height = 3.4, dpi = 300)
cat('DONE 40 head-to-head AUC\n')
