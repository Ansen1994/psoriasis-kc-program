# 23_kc_signature.R -- leak-free KC proliferating signature and GSE14905 holdout
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma); library(pROC); library(ggplot2); library(patchwork)
})
set.seed(20261112)
out <- 'data/signature'
fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Candidate universe: single-cell only.
# Use the 3/3-patient direction-consistent KC_proliferating genes. Do NOT use
# the old 969-gene table here: that table was itself filtered using all three
# bulk cohorts, including GSE14905, so it would leak held-out information into
# the final signature even if its bulk columns were subsequently discarded.
# ---------------------------------------------------------------------------
cand_all <- read.csv('data/singlecell/KC_DE_3of3_consistent_genes.csv', check.names = FALSE)
stopifnot(all(c('analysis','gene','median_log2FC','min_abs_log2FC') %in% colnames(cand_all)))
cand <- cand_all[cand_all$analysis == 'KC_proliferating', ]
cand$gene <- toupper(trimws(cand$gene))
cand$direction <- ifelse(cand$median_log2FC > 0, 'up', 'down')
cand <- cand[!is.na(cand$gene) & cand$gene != '' &
             abs(cand$median_log2FC) >= 0.5, ]
stopifnot(nrow(cand) > 0L)
stopifnot(!any(cand$gene %in% c('GSE14905')))  # sentinel: no cohort identifier in gene list
cat('Candidate universe source: data/singlecell/KC_DE_3of3_consistent_genes.csv (single-cell only)\n')
cat('KC_proliferating 3/3 direction-consistent |FC|>=0.5:', nrow(cand), '\n')
cat('Discovery bulk cohorts: GSE13355, GSE30999; GSE14905 excluded from selection\n')

# ---------------------------------------------------------------------------
# 2. Discovery-stage bulk evidence: ONLY GSE13355 and GSE30999.
# GSE14905 is intentionally not read in this block.
# ---------------------------------------------------------------------------
discovery_files <- c(
  GSE13355 = 'data/feasibility/deg_GSE13355_lesion_vs_nonlesion.csv',
  GSE30999 = 'data/feasibility/deg_GSE30999_lesion_vs_nonlesion.csv'
)
stopifnot(!any(grepl('14905', discovery_files)))
disc <- lapply(discovery_files, function(f) {
  d <- read.csv(f, check.names = FALSE)
  d$gene <- toupper(trimws(d$gene))
  d <- d[!is.na(d$gene) & d$gene != '' & !is.na(d$logFC) & !is.na(d$adj.P.Val), ]
  d <- d[!duplicated(d$gene), ]
  d
})
merge_disc <- Reduce(function(a,b) merge(a[,c('gene','logFC','adj.P.Val')], b[,c('gene','logFC','adj.P.Val')],
                                         by='gene', suffixes=c('_GSE13355','_GSE30999')),
                     disc)
merge_disc$same_direction <- sign(merge_disc$logFC_GSE13355) == sign(merge_disc$logFC_GSE30999)
merge_disc$sig_GSE13355 <- merge_disc$adj.P.Val_GSE13355 < 0.05 & abs(merge_disc$logFC_GSE13355) >= 0.5
merge_disc$sig_GSE30999 <- merge_disc$adj.P.Val_GSE30999 < 0.05 & abs(merge_disc$logFC_GSE30999) >= 0.5
merge_disc$both_sig_same <- merge_disc$same_direction & merge_disc$sig_GSE13355 & merge_disc$sig_GSE30999
merge_disc$one_sig_same <- merge_disc$same_direction & (merge_disc$sig_GSE13355 | merge_disc$sig_GSE30999)

sel <- merge(cand[,c('gene','direction','median_log2FC')], merge_disc, by='gene')
sel <- sel[!grepl('^RP[LS]', sel$gene) & !grepl('^MT-', sel$gene) &
           !grepl('TOTALSEQ', sel$gene) & !grepl('^AHH', sel$gene) &
           abs(sel$median_log2FC) <= 6, ]
# The two bulk cohorts must agree with each other AND with the single-cell
# direction. The original rule omitted the second check, which allowed F3
# (single-cell up, bulk down) into the panel.
sel$concordant_single_cell <-
  sign(sel$median_log2FC) == sign(sel$logFC_GSE13355) &
  sign(sel$median_log2FC) == sign(sel$logFC_GSE30999)
sel$primary_eligible <- sel$both_sig_same & sel$concordant_single_cell
sel$relaxed_eligible <- sel$one_sig_same & sel$concordant_single_cell &
  abs(sel$median_log2FC) >= 1

cat('Candidate universe after technical/saturation filters:', nrow(sel), '\n')
cat('Both-cohort significant same direction:', sum(sel$primary_eligible), '\n')
cat('Relaxed eligible (one cohort, |FC|>=1):', sum(sel$relaxed_eligible), '\n')

# Select up/down top 15 in each direction under the primary rule; if either side
# has fewer than 10, use the relaxed rule for that side and log the change.
select_side <- function(direction_name) {
  x <- sel[sel$direction == direction_name, ]
  x <- x[order(-abs(x$median_log2FC)), ]
  a <- x[x$primary_eligible, ]
  b <- x[x$relaxed_eligible, ]
  if (nrow(a) >= 10) {
    chosen <- head(a, 15); rule <- 'both_cohorts_significant_and_single_cell_concordant'
  } else {
    chosen <- head(b, 15); rule <- 'relaxed_one_cohort_significant_and_single_cell_concordant_absFC_ge1'
  }
  chosen$selection_rule <- rule
  chosen
}
up_sel <- select_side('up')
down_sel <- select_side('down')
sig <- rbind(up_sel, down_sel)
# De-duplicate, preserve direction; cap at 30.
sig <- sig[!duplicated(sig$gene), ]
if (nrow(sig) > 30) sig <- sig[seq_len(30), ]
sig$weight <- 1 / nrow(sig)
sig$n_bulk_sig_2cohort <- as.integer(sig$sig_GSE13355) + as.integer(sig$sig_GSE30999)
sig$cohorts <- ifelse(sig$sig_GSE13355 & sig$sig_GSE30999, 'GSE13355;GSE30999',
               ifelse(sig$sig_GSE13355, 'GSE13355', ifelse(sig$sig_GSE30999, 'GSE30999', 'none')))
sig_out <- sig[,c('gene','direction','weight','median_log2FC','n_bulk_sig_2cohort','cohorts')]
stopifnot(nrow(sig_out) >= 10, nrow(sig_out) <= 30,
          sum(sig_out$direction == 'up') >= 5, sum(sig_out$direction == 'down') >= 5)
write.csv(sig_out, file.path(out,'KC_proliferating_signature.csv'), row.names = FALSE)
sel_log <- sig[,c('gene','direction','median_log2FC','logFC_GSE13355','adj.P.Val_GSE13355',
                  'logFC_GSE30999','adj.P.Val_GSE30999','same_direction','sig_GSE13355',
                  'sig_GSE30999','concordant_single_cell','selection_rule','weight','cohorts')]
write.csv(sel_log, file.path(out,'KC_signature_selection_log.csv'), row.names = FALSE)
print(sig_out)

# ---------------------------------------------------------------------------
# 3. Expression matrices for scoring. The scoring script uses GSE13355 for
# normalization and GSE14905 only for held-out evaluation. It never merges the
# GSE14905 DEG table into selection.
# ---------------------------------------------------------------------------
read_series <- function(accession) {
  getGEO(filename=file.path('sources','raw',accession,paste0(accession,'_series_matrix.txt.gz')),
         GSEMatrix=TRUE, getGPL=FALSE)
}
collapse_to_gene <- function(eset, probe2gene) {
  e <- exprs(eset); storage.mode(e) <- 'numeric'
  if (max(e, na.rm=TRUE) > 50) e <- log2(e + 1)
  map <- probe2gene[probe2gene$probe %in% rownames(e), , drop=FALSE]
  map <- map[!is.na(map$gene) & map$gene != '', , drop=FALSE]
  probe_mean <- rowMeans(e[map$probe,,drop=FALSE], na.rm=TRUE)
  map <- map[order(probe_mean, decreasing=TRUE),,drop=FALSE]
  e <- e[map$probe,,drop=FALSE]
  keep <- !duplicated(map$gene)
  e <- e[keep,,drop=FALSE]; rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2,,drop=FALSE]
  e[is.na(e)] <- 0
  e
}
gpl <- getGEO(filename=file.path('sources','raw','GPL570','GPL570.annot.gz'), GSEMatrix=FALSE)
ann <- Table(gpl)
p2g <- data.frame(probe=as.character(ann[['ID']]),
                  gene=sub('///.*$','',as.character(ann[['Gene symbol']])), stringsAsFactors=FALSE)
p2g$gene <- trimws(p2g$gene)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---',p2g$gene),,drop=FALSE]

cat('Loading GSE13355 and GSE14905 expression matrices...\n')
E133 <- collapse_to_gene(read_series('GSE13355'), p2g)
E149 <- collapse_to_gene(read_series('GSE14905'), p2g)

score_holdout <- function(E_train, E_test, up, down) {
  up <- intersect(up, intersect(rownames(E_train), rownames(E_test)))
  down <- intersect(down, intersect(rownames(E_train), rownames(E_test)))
  genes <- unique(c(up,down))
  mu <- rowMeans(E_train[genes,,drop=FALSE], na.rm=TRUE)
  sdv <- apply(E_train[genes,,drop=FALSE], 1, sd, na.rm=TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E_test[genes,,drop=FALSE], 1, mu, '-')
  z <- sweep(z, 1, sdv, '/')
  score <- colMeans(z[up,,drop=FALSE], na.rm=TRUE) - colMeans(z[down,,drop=FALSE], na.rm=TRUE)
  list(score=score, up=up, down=down, genes=genes)
}
up <- sig_out$gene[sig_out$direction == 'up']
down <- sig_out$gene[sig_out$direction == 'down']
sc <- score_holdout(E133, E149, up, down)
stopifnot(length(sc$up) >= 5, length(sc$down) >= 5)

es149 <- read_series('GSE14905')
p149 <- pData(es149)
meta149 <- data.frame(
  sample=p149$geo_accession, title=p149$title,
  condition=ifelse(grepl('^Lesion Skin',p149$title),'lesion',
             ifelse(grepl('^Uninvolved Skin',p149$title),'nonlesion','normal')),
  subject=sub('.*-([0-9]+)$','\\1',p149$title), stringsAsFactors=FALSE
)
stopifnot(identical(names(sc$score), meta149$sample))
out149 <- data.frame(sample=meta149$sample, title=meta149$title,
                     condition=meta149$condition, subject=meta149$subject,
                     score=as.numeric(sc$score), stringsAsFactors=FALSE)
write.csv(out149, file.path(out,'GSE14905_holdout_score.csv'), row.names=FALSE)

# AUCs, including a lesion vs nonlesion comparison and lesion vs normal.
metric <- function(pos, neg, label) {
  m <- out149[out149$condition %in% c(pos,neg),]
  y <- as.integer(m$condition == pos)
  r <- roc(y, m$score, quiet=TRUE, direction='<')
  ci <- as.numeric(ci.auc(r))
  data.frame(comparison=label, n=nrow(m), n_positive=sum(y==1), n_negative=sum(y==0),
             AUC=as.numeric(auc(r)), CI_low=ci[1], CI_high=ci[3])
}
metrics <- rbind(metric('lesion','nonlesion','lesion_vs_nonlesion'),
                 metric('lesion','normal','lesion_vs_normal'),
                 metric('nonlesion','normal','nonlesion_vs_normal'))
write.csv(metrics, file.path(out,'GSE14905_holdout_metrics.csv'), row.names=FALSE)

# Complete pairs: lesion - nonlesion.
pairs <- do.call(rbind, lapply(intersect(meta149$subject[meta149$condition=='lesion'],
                                          meta149$subject[meta149$condition=='nonlesion']), function(id) {
  a <- out149[out149$subject==id & out149$condition=='nonlesion',][1,]
  b <- out149[out149$subject==id & out149$condition=='lesion',][1,]
  data.frame(subject=id, nonlesion=a$score, lesion=b$score, delta=b$score-a$score)
}))
write.csv(pairs, file.path(out,'GSE14905_holdout_paired_delta.csv'), row.names=FALSE)
pw <- wilcox.test(pairs$delta, mu=0, exact=FALSE)
paired_summary <- data.frame(n_pairs=nrow(pairs), median_delta=median(pairs$delta),
                             wilcox_p=pw$p.value)
write.csv(paired_summary, file.path(out,'GSE14905_holdout_paired_test.csv'), row.names=FALSE)

# Direction concordance of signature genes in held-out GSE14905.
stopifnot(!exists('d149'))  # enforce: holdout DEG table was not loaded during selection
d149 <- read.csv('data/feasibility/deg_GSE14905_lesion_vs_nonlesion.csv', check.names=FALSE)
d149$gene <- toupper(trimws(d149$gene))
d149 <- d149[!duplicated(d149$gene),]
hold <- merge(sig_out[,c('gene','direction')], d149[,c('gene','logFC','adj.P.Val')], by='gene')
hold$same_direction <- sign(hold$logFC) == ifelse(hold$direction=='up',1,-1)
hold$holdout_significant <- !is.na(hold$adj.P.Val) & hold$adj.P.Val < 0.05
concord <- data.frame(n_signature_genes=nrow(hold), n_significant=sum(hold$holdout_significant, na.rm=TRUE),
                      n_same_direction=sum(hold$same_direction, na.rm=TRUE),
                      pct_same_direction=100*mean(hold$same_direction, na.rm=TRUE),
                      n_direction_discordant=sum(!hold$same_direction, na.rm=TRUE))
write.csv(hold, file.path(out,'GSE14905_signature_gene_concordance.csv'), row.names=FALSE)
write.csv(concord, file.path(out,'GSE14905_signature_concordance_summary.csv'), row.names=FALSE)

# ---------------------------------------------------------------------------
# 4. Figure 32: holdout score, paired delta, signature heatmap.
# ---------------------------------------------------------------------------
out149$condition <- factor(out149$condition, levels=c('normal','nonlesion','lesion'))
pA <- ggplot(out149[out149$condition!='normal',], aes(x=condition,y=score,fill=condition)) +
  geom_boxplot(outlier.shape=NA, width=.6) +
  geom_jitter(width=.08, size=1.3, alpha=.7) +
  scale_fill_manual(values=c(nonlesion='#9ECAE1', lesion='#C0392B')) +
  labs(x=NULL,y='Holdout score',title='A  GSE14905: lesion vs nonlesion',
       subtitle=sprintf('AUC %.3f (95%% CI %.3f-%.3f); n=%d', metrics$AUC[1], metrics$CI_low[1], metrics$CI_high[1], metrics$n[1])) +
  theme_bw(base_size=10) + theme(legend.position='none', panel.grid.minor=element_blank())
pB <- ggplot(pairs, aes(x=delta, y=reorder(subject,delta))) +
  geom_vline(xintercept=0, colour='grey45') +
  geom_segment(aes(x=0,xend=delta,yend=subject), colour='grey55') +
  geom_point(colour='#C0392B', size=2) +
  labs(x='Lesion - nonlesion score',y='Patient',title='B  Paired change',
       subtitle=sprintf('median %.2f; Wilcoxon P=%.2g; n=%d', paired_summary$median_delta, paired_summary$wilcox_p, paired_summary$n_pairs)) +
  theme_bw(base_size=9) + theme(panel.grid.minor=element_blank())
# Heatmap: fixed signature genes, GSE14905 lesion/nonlesion mean z.
E149sig <- E149[intersect(sig_out$gene, rownames(E149)),,drop=FALSE]
mm <- meta149[match(colnames(E149sig),meta149$sample),]
keep <- mm$condition %in% c('nonlesion','lesion')
Ez <- t(scale(t(E149sig[,keep,drop=FALSE])))
Ez[is.na(Ez)] <- 0
plot_df <- data.frame(gene=rownames(Ez), Ez, check.names=FALSE)
long <- reshape(plot_df, direction='long', varying=colnames(Ez), v.names='z',
                times=colnames(Ez), timevar='sample', idvar='gene')
long$group <- factor(ifelse(mm$condition[match(long$sample,mm$sample)]=='lesion','Lesion','Nonlesion'),
                     levels=c('Nonlesion','Lesion'))
long$sample_group <- interaction(long$group, long$sample, drop=TRUE, lex.order=TRUE)
pC <- ggplot(long, aes(x=sample_group,y=factor(gene,levels=rev(rownames(Ez))),fill=z)) +
  geom_tile() + scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',midpoint=0) +
  labs(x=NULL,y=NULL,fill='row z',title='C  Signature genes in GSE14905') +
  theme_bw(base_size=6) + theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),panel.grid=element_blank())
p32 <- pA / pB / pC + plot_layout(heights=c(1.1,1.0,1.8))
ggsave(file.path(fig,'32_KC_signature_holdout.pdf'), p32, width=11, height=12)
png(file.path(fig,'32_KC_signature_holdout.png'), width=1650, height=1800, res=150, type='cairo')
print(p32); dev.off()

writeLines(capture.output(sessionInfo()), file.path(out,'sessionInfo_KC_signature.txt'))
cat('\nSignature genes:', nrow(sig_out), '\n')
cat('Holdout AUC:', metrics$AUC[1], '\n')
cat('Paired Wilcoxon P:', pw$p.value, '\n')
cat('DONE 23 KC signature\n')
