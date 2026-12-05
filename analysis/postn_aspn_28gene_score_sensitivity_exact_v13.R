suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(data.table)
  library(pROC)
  library(edgeR)
})

root <- getwd()
outdir <- file.path(root, 'data', 'integrated_validation', 'postn_aspn_28gene_sensitivity_exact_v13_2026-11-30')
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
sig30 <- fread(file.path(root, 'data/signature/KC_proliferating_signature.csv'))
sig30[, gene := toupper(trimws(gene))]
up30 <- sig30[direction == 'up', gene]
down30 <- sig30[direction == 'down', gene]
drop <- c('POSTN','ASPN')
up28 <- setdiff(up30, drop)
down28 <- setdiff(down30, drop)
stopifnot(length(up28) == 15L, length(down28) == 13L)
fwrite(data.table(gene=up28, direction='up', weight=1/28), file.path(outdir,'KC_program_28gene_up.csv'))
fwrite(data.table(gene=down28, direction='down', weight=1/28), file.path(outdir,'KC_program_28gene_down.csv'))

read_series <- function(acc) {
  getGEO(filename = file.path(root, 'sources/raw', acc, paste0(acc, '_series_matrix.txt.gz')), GSEMatrix = TRUE, getGPL = FALSE)
}
read_platform <- function(path) {
  getGEO(filename = file.path(root, path), GSEMatrix = FALSE)
}
collapse_to_gene <- function(eset, platform) {
  e <- exprs(eset); storage.mode(e) <- 'numeric'
  if (max(e, na.rm=TRUE) > 50) e <- log2(e + 1)
  ann <- Table(platform)
  symbol_col <- which(tolower(colnames(ann)) == 'gene symbol')
  if (!length(symbol_col)) symbol_col <- grep('symbol', colnames(ann), ignore.case=TRUE)[1]
  p2g <- data.frame(probe=as.character(ann[['ID']]), gene=sub('///.*$','',as.character(ann[[symbol_col]])), stringsAsFactors=FALSE)
  p2g$gene <- trimws(p2g$gene)
  p2g <- p2g[!is.na(p2g$gene) & p2g$gene != '' & !grepl('^---',p2g$gene),,drop=FALSE]
  map <- p2g[p2g$probe %in% rownames(e),,drop=FALSE]
  probe_mean <- rowMeans(e[map$probe,,drop=FALSE], na.rm=TRUE)
  map <- map[order(probe_mean, decreasing=TRUE),,drop=FALSE]
  e <- e[map$probe,,drop=FALSE]
  keep <- !duplicated(map$gene)
  e <- e[keep,,drop=FALSE]; rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2,,drop=FALSE]
  e[is.na(e)] <- 0
  e
}
score_from_reference <- function(E_test, E_ref, up, down) {
  up <- intersect(up, intersect(rownames(E_test), rownames(E_ref)))
  down <- intersect(down, intersect(rownames(E_test), rownames(E_ref)))
  genes <- unique(c(up,down))
  mu <- rowMeans(E_ref[genes,,drop=FALSE], na.rm=TRUE)
  sdv <- apply(E_ref[genes,,drop=FALSE], 1, sd, na.rm=TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E_test[genes,,drop=FALSE], 1, mu, '-')
  z <- sweep(z, 1, sdv, '/')
  colMeans(z[up,,drop=FALSE], na.rm=TRUE) - colMeans(z[down,,drop=FALSE], na.rm=TRUE)
}
score_internal <- function(E, up, down) score_from_reference(E, E, up, down)

# GSE13355 reference and GSE14905 held-out scoring
gpl570 <- read_platform('sources/raw/GPL570/GPL570.annot.gz')
E133 <- collapse_to_gene(read_series('GSE13355'), gpl570)
E149 <- collapse_to_gene(read_series('GSE14905'), gpl570)
s149_30 <- score_from_reference(E149, E133, up30, down30)
s149_28 <- score_from_reference(E149, E133, up28, down28)
meta149 <- fread(file.path(root,'data/signature/GSE14905_holdout_score.csv'))
meta149 <- meta149[condition %in% c('lesion','nonlesion')]
meta149[, score_30 := as.numeric(s149_30[match(sample, names(s149_30))])]
meta149[, score_28 := as.numeric(s149_28[match(sample, names(s149_28))])]
fwrite(meta149[, .(cohort='GSE14905', gsm=sample, patient_id=paste0('GSE14905_',subject), pair_id=paste0('GSE14905_D2_',sprintf('%03d',as.integer(subject))), tissue=fifelse(condition=='lesion','lesional','nonlesional'), score_30, score_28)], file.path(outdir,'GSE14905_sample_scores.csv'))

score_microarray <- function(acc, platform_file, metadata_file, E_ref=NULL) {
  E <- collapse_to_gene(read_series(acc), read_platform(platform_file))
  meta <- fread(file.path(root, metadata_file))[analysis_role %in% c('D2_lesional','D2_nonlesional')]
  meta[, tissue := fifelse(tissue == 'lesional','lesional','nonlesional')]
  idx <- match(meta$gsm, colnames(E)); stopifnot(!anyNA(idx))
  Esub <- E[,idx,drop=FALSE]
  if (is.null(E_ref)) {
    s30 <- score_internal(Esub, up30, down30)
    s28 <- score_internal(Esub, up28, down28)
  } else {
    s30 <- score_from_reference(Esub, E_ref, up30, down30)
    s28 <- score_from_reference(Esub, E_ref, up28, down28)
  }
  out <- data.table(cohort=acc, gsm=meta$gsm, patient_id=meta$patient_id, pair_id=meta$pair_id, tissue=meta$tissue, score_30=as.numeric(s30), score_28=as.numeric(s28))
  attr(out, 'genes_present') <- if (is.null(E_ref)) rownames(Esub) else intersect(rownames(Esub), rownames(E_ref))
  out
}
s41664 <- score_microarray('GSE41664','sources/raw/GPL570/GPL570.annot.gz','data/benchmark/score_stage/GSE41664/sample_metadata_and_scores.csv', E_ref=E133)
s6710 <- score_microarray('GSE6710','sources/raw/GPL96/GPL96_full.txt','data/benchmark/score_stage/GSE6710/sample_metadata_and_scores.csv')
fwrite(s41664, file.path(outdir,'GSE41664_sample_scores.csv'))
fwrite(s6710, file.path(outdir,'GSE6710_sample_scores.csv'))

meta154 <- fread(file.path(root,'data/benchmark/score_stage_independent/GSE154200/D2_sample_metadata.csv'))
count_raw <- fread(file.path(root,'sources/raw/GSE154200/GSE154200_countMat.txt.gz'), data.table=FALSE, check.names=FALSE)
gene_ids <- toupper(trimws(as.character(count_raw[[1]])))
counts154 <- as.matrix(count_raw[,-1,drop=FALSE]); storage.mode(counts154) <- 'numeric'
keep_rows <- !is.na(gene_ids) & gene_ids != ''
counts154 <- counts154[keep_rows,,drop=FALSE]; gene_ids <- gene_ids[keep_rows]
if (anyDuplicated(gene_ids)) counts154 <- rowsum(counts154, group=gene_ids, reorder=FALSE) else rownames(counts154) <- gene_ids
dge154 <- DGEList(counts=counts154)
dge154 <- calcNormFactors(dge154, method='TMM')
logcpm154 <- cpm(dge154, log=TRUE, prior.count=2)
rownames(logcpm154) <- toupper(trimws(rownames(logcpm154)))
idx154 <- match(meta154$title, colnames(logcpm154)); stopifnot(!anyNA(idx154))
E154 <- logcpm154[,idx154,drop=FALSE]
s154_30 <- score_internal(E154, up30, down30)
s154_28 <- score_internal(E154, up28, down28)
s154 <- data.table(cohort='GSE154200', gsm=meta154$gsm, patient_id=meta154$patient_id, pair_id=meta154$pair_id, tissue=fifelse(meta154$label==1,'lesional','nonlesional'), score_30=as.numeric(s154_30), score_28=as.numeric(s154_28))
attr(s154, 'genes_present') <- rownames(E154)
fwrite(s154, file.path(outdir,'GSE154200_sample_scores.csv'))

all_scores <- rbindlist(list(meta149[,.(cohort='GSE14905',gsm=sample,patient_id=paste0('GSE14905_',subject),pair_id=paste0('GSE14905_D2_',sprintf('%03d',as.integer(subject))),tissue=fifelse(condition=='lesion','lesional','nonlesional'),score_30,score_28)],s41664,s6710,s154), use.names=TRUE)
fwrite(all_scores,file.path(outdir,'all_sample_scores_30_vs_28.csv'))

# Patient-level deltas, paired tests and patient-cluster bootstrap for Delta AUC
set.seed(20261127)
auc_scores <- function(cases, controls) {
  cases <- cases[is.finite(cases)]; controls <- controls[is.finite(controls)]
  if (!length(cases) || !length(controls)) return(NA_real_)
  cmp <- outer(cases, controls, '-')
  mean(cmp > 0) + 0.5 * mean(cmp == 0)
}
effect_size_dz <- function(x) {
  sx <- sd(x, na.rm=TRUE)
  if (!is.finite(sx) || sx == 0) return(NA_real_)
  mean(x, na.rm=TRUE) / sx
}
summary_rows <- list()
delta_rows <- list()
coverage_rows <- list()
paired_test_qc_rows <- list()
make_coverage <- function(cohort, genes_present) data.table(cohort=cohort, genes_30_used=length(intersect(unique(c(up30,down30)), genes_present)), genes_28_used=length(intersect(unique(c(up28,down28)), genes_present)), POSTN_present='POSTN' %in% genes_present, ASPN_present='ASPN' %in% genes_present)
coverage_rows[[1]] <- make_coverage('GSE14905', rownames(E149))
coverage_rows[[2]] <- make_coverage('GSE41664', intersect(rownames(E133), attr(s41664,'genes_present')))
coverage_rows[[3]] <- make_coverage('GSE6710', attr(s6710,'genes_present'))
coverage_rows[[4]] <- make_coverage('GSE154200', attr(s154,'genes_present'))
score_by_cohort <- split(all_scores, by='cohort')
for (cohort in names(score_by_cohort)) {
  d <- copy(score_by_cohort[[cohort]])
  d[, label := fifelse(tissue=='lesional',1L,0L)]
  wide <- dcast(d, patient_id + pair_id ~ tissue, value.var=c('score_30','score_28'))
  wide <- wide[complete.cases(wide[, .(score_30_lesional, score_30_nonlesional, score_28_lesional, score_28_nonlesional)])]
  d <- d[pair_id %in% wide$pair_id]
  wide[, delta_30 := score_30_lesional - score_30_nonlesional]
  wide[, delta_28 := score_28_lesional - score_28_nonlesional]
  delta_rows[[cohort]] <- wide[,.(cohort=cohort,patient_id,pair_id,delta_30,delta_28)]
  r30 <- roc(d$label,d$score_30,quiet=TRUE,direction='<'); r28 <- roc(d$label,d$score_28,quiet=TRUE,direction='<')
  auc30 <- as.numeric(auc(r30)); auc28 <- as.numeric(auc(r28))
  ci30 <- suppressWarnings(as.numeric(ci.auc(r30))); ci28 <- suppressWarnings(as.numeric(ci.auc(r28)))
  cm <- cor(d$score_30,d$score_28,method='spearman',use='complete.obs')
  dm <- cor(wide$delta_30,wide$delta_28,method='spearman',use='complete.obs')
  direction_agree <- sum(sign(wide$delta_30)==sign(wide$delta_28))
  boot_delta <- replicate(2000, {
    ii <- sample.int(nrow(wide), nrow(wide), replace=TRUE)
    auc_scores(wide$score_28_lesional[ii], wide$score_28_nonlesional[ii]) - auc_scores(wide$score_30_lesional[ii], wide$score_30_nonlesional[ii])
  })
  wx30 <- wilcox.test(wide$score_30_lesional, wide$score_30_nonlesional, paired=TRUE, exact=TRUE, correct=TRUE)
  wx28 <- wilcox.test(wide$score_28_lesional, wide$score_28_nonlesional, paired=TRUE, exact=TRUE, correct=TRUE)
  paired_test_qc_rows[[cohort]] <- data.table(cohort=cohort,n_pairs=nrow(wide),delta30_positive=sum(wide$delta_30>0),delta30_negative=sum(wide$delta_30<0),delta30_zero=sum(wide$delta_30==0),delta30_tied_absolute_ranks=sum(duplicated(abs(wide$delta_30[wide$delta_30!=0]))),delta28_positive=sum(wide$delta_28>0),delta28_negative=sum(wide$delta_28<0),delta28_zero=sum(wide$delta_28==0),delta28_tied_absolute_ranks=sum(duplicated(abs(wide$delta_28[wide$delta_28!=0]))),wilcox_p_30=wx30$p.value,wilcox_p_28=wx28$p.value)
  summary_rows[[cohort]] <- data.table(cohort=cohort,pairs=nrow(wide),samples=nrow(d),sample_spearman=cm,delta_spearman=dm,direction_agree_pairs=direction_agree,delta_auc=auc28-auc30,delta_auc_boot_low=as.numeric(quantile(boot_delta,0.025,na.rm=TRUE)),delta_auc_boot_high=as.numeric(quantile(boot_delta,0.975,na.rm=TRUE)),auc_30=auc30,auc_30_low=ci30[1],auc_30_high=ci30[3],auc_28=auc28,auc_28_low=ci28[1],auc_28_high=ci28[3],delta30_positive=sum(wide$delta_30>0),delta28_positive=sum(wide$delta_28>0),median_delta30=median(wide$delta_30),median_delta28=median(wide$delta_28),dz_30=effect_size_dz(wide$delta_30),dz_28=effect_size_dz(wide$delta_28),wilcox_p_30=wx30$p.value,wilcox_p_28=wx28$p.value)
}
summary_dt <- rbindlist(summary_rows); delta_dt <- rbindlist(delta_rows)
coverage_dt <- rbindlist(coverage_rows)
paired_test_qc_dt <- rbindlist(paired_test_qc_rows)
fwrite(paired_test_qc_dt,file.path(outdir,'paired_test_qc_exact.csv'))
fwrite(summary_dt,file.path(outdir,'cohort_30_vs_28_summary.csv'))
fwrite(delta_dt,file.path(outdir,'patient_deltas_30_vs_28.csv'))
fwrite(coverage_dt,file.path(outdir,'gene_coverage_30_vs_28.csv'))
paired_keys <- paste(delta_dt$cohort, delta_dt$pair_id, sep='|')
paired_samples <- all_scores[paste(cohort, pair_id, sep='|') %in% paired_keys]
fwrite(paired_samples,file.path(outdir,'paired_sample_scores_30_vs_28.csv'))
writeLines(capture.output(sessionInfo()),file.path(outdir,'sessionInfo_28gene.txt'))
print(summary_dt)