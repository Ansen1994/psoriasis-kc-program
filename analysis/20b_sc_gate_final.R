# 20b: patient-level stability gate for final frozen annotation (P1-P3).
# No QC, integration, or re-annotation is performed here.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2)})
set.seed(20261112)
out <- 'data/singlecell'; fig <- 'artifacts/singlecell'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create(fig, recursive=TRUE, showWarnings=FALSE)

obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
stopifnot(ncol(obj) == 56060)
need <- c('sample','patient','condition','major_final','celltype_final',
          'cluster20_subtype','cluster3_subtype','cluster18_subtype')
stopifnot(all(need %in% colnames(obj@meta.data)))
obj$condition <- factor(obj$condition, levels=c('Nonlesion','Lesion'))
obj$sample <- factor(obj$sample, levels=c('P1_NL','P1_L','P2_NL','P2_L','P3_NL','P3_L'))
obj$patient <- factor(obj$patient, levels=c('P1','P2','P3'))
cat('cells:', ncol(obj), 'genes:', nrow(obj), '\n')

lq <- obj$major_final == 'LowQuality_lowFeature_highMT'
cat('low-quality cluster excluded from biological gate:', sum(lq), '\n')
bio <- subset(obj, cells=colnames(obj)[!lq])
rm(obj); gc(FALSE)

by_patient <- function(meta, field) {
  d <- as.data.frame(table(meta[[field]], meta$patient), stringsAsFactors=FALSE)
  names(d) <- c('category','patient','n_cells')
  d
}

summarise_presence <- function(long, category_col='category') {
  long$present_ge20 <- long$n_cells >= 20
  pres <- aggregate(present_ge20 ~ long[[category_col]], data=long, FUN=sum)
  names(pres) <- c(category_col, 'n_patients_ge20cells')
  tot <- aggregate(n_cells ~ long[[category_col]], data=long, FUN=sum)
  names(tot) <- c(category_col, 'total_cells')
  denom <- tapply(long$n_cells, long$patient, sum)
  long$proportion <- long$n_cells / denom[as.character(long$patient)]
  mn <- aggregate(proportion ~ long[[category_col]], data=long, FUN=min)
  mx <- aggregate(proportion ~ long[[category_col]], data=long, FUN=max)
  names(mn) <- c(category_col, 'min_prop'); names(mx) <- c(category_col, 'max_prop')
  s <- Reduce(function(a,b) merge(a,b,by=category_col), list(pres,tot,mn,mx))
  s$pass_3of3 <- s$n_patients_ge20cells >= 3
  s <- s[order(-s$total_cells),]
  list(long=long, summary=s)
}

# 1. Major types
major_long <- by_patient(bio@meta.data, 'major_final')
names(major_long)[1] <- 'cell_type'
major <- summarise_presence(major_long, 'cell_type')
write.csv(major$long, file.path(out,'GATE_major_final_by_patient.csv'), row.names=FALSE)
write.csv(major$summary, file.path(out,'GATE_major_final_summary.csv'), row.names=FALSE)
cat('\n=== MAJOR FINAL GATE ===\n'); print(major$summary)

# 2. KC states, frozen celltype_final
kc_meta <- droplevels(bio@meta.data[bio$major_final == 'Keratinocyte',])
kc_long <- by_patient(kc_meta, 'celltype_final')
names(kc_long)[1] <- 'kc_state'
kc_pres <- aggregate(n_cells >= 20 ~ kc_state, data=kc_long, FUN=sum)
names(kc_pres)[2] <- 'n_patients_ge20cells'
kc_tot <- aggregate(n_cells ~ kc_state, data=kc_long, FUN=sum)
kc_denom <- tapply(kc_long$n_cells, kc_long$patient, sum)
kc_long$proportion <- kc_long$n_cells / kc_denom[as.character(kc_long$patient)]
kc_min <- aggregate(proportion ~ kc_state, data=kc_long, FUN=min); names(kc_min)[2] <- 'min_prop'
kc_max <- aggregate(proportion ~ kc_state, data=kc_long, FUN=max); names(kc_max)[2] <- 'max_prop'
kc_sum <- Reduce(function(a,b) merge(a,b,by='kc_state'), list(kc_pres,kc_tot,kc_min,kc_max))
kc_sum$pass_3of3 <- kc_sum$n_patients_ge20cells >= 3
kc_sum <- kc_sum[order(-kc_sum[['n_cells']]),]
write.csv(kc_long, file.path(out,'GATE_KC_state_by_patient.csv'), row.names=FALSE)
write.csv(kc_sum, file.path(out,'GATE_KC_state_summary.csv'), row.names=FALSE)
cat('\n=== KC STATE GATE ===\n'); print(kc_sum)

# 3. Sample composition audit
for (field in c('major_final','celltype_final','cluster20_subtype','cluster3_subtype','cluster18_subtype')) {
  d <- as.data.frame(table(bio@meta.data[[field]], bio$sample), stringsAsFactors=FALSE)
  names(d) <- c('category','sample','n_cells')
  write.csv(d[d$n_cells > 0,], file.path(out, paste0('GATE_', field, '_by_sample.csv')), row.names=FALSE)
}

# 4. Subtype stability
subtype_specs <- list(
  cluster20_subtype = c('mregDC_like','mregDC_activated','B_plasma_like','Plasma_highIGKC','Mast_like'),
  cluster3_subtype = c('Macrophage_C1Q','DC_CD1C','Macrophage_MRC1','Mono_macrophage',
                       'Monocyte_S100A8high','Macrophage_APOE_C1Q','DC_LAMP3_CCR7','Myeloid_other'),
  cluster18_subtype = c('T_CD4_CXCL13','T_CD4_resting','T_mixed','T_GZMK_memory',
                        'T_activated','NK_cytotoxic','T_proliferating')
)
sub_all <- list()
for (field in names(subtype_specs)) {
  m <- bio@meta.data[!is.na(bio@meta.data[[field]]),]
  d <- by_patient(m, field); names(d)[1] <- 'subtype'
  d$subtype_group <- field
  parent <- switch(field, cluster20_subtype='Myeloid_DC_mixed', cluster3_subtype='Myeloid', cluster18_subtype='T_NK')
  d$parent_major <- parent
  parent_n <- table(bio@meta.data$patient[bio@meta.data$major_final == parent])
  d$parent_total_in_patient <- as.integer(parent_n[as.character(d$patient)])
  d$fraction_of_parent <- d$n_cells / d$parent_total_in_patient
  d$patient_share_of_subtype <- ave(d$n_cells, d$subtype, FUN=function(x) x/sum(x))
  sub_all[[field]] <- d
}
sub_all <- do.call(rbind, sub_all)
write.csv(sub_all, file.path(out,'GATE_subtype_by_patient.csv'), row.names=FALSE)
sub_sum <- do.call(rbind, lapply(split(sub_all, sub_all$subtype_group), function(d) {
  a <- aggregate(n_cells >= 20 ~ subtype, data=d, FUN=sum); names(a)[2] <- 'n_patients_ge20cells'
  b <- aggregate(n_cells ~ subtype, data=d, FUN=sum); names(b)[2] <- 'total_cells'
  c <- aggregate(patient_share_of_subtype ~ subtype, data=d, FUN=max); names(c)[2] <- 'max_patient_share'
  s <- Reduce(function(x,y) merge(x,y,by='subtype'), list(a,b,c))
  s$subtype_group <- unique(d$subtype_group); s$parent_major <- unique(d$parent_major)
  s$pass_3of3 <- s$n_patients_ge20cells >= 3
  s$single_patient_driven <- s$max_patient_share > 0.8
  s
}))
sub_sum <- sub_sum[order(sub_sum$subtype_group, -sub_sum$total_cells),]
write.csv(sub_sum, file.path(out,'GATE_subtype_summary.csv'), row.names=FALSE)
cat('\n=== SUBTYPE GATE ===\n'); print(sub_sum)

# 5. Marker pseudobulk: one cached matrix per broad compartment
markers <- list(
  KC_inflammatory = c('KRT6A','KRT6B','KRT16','KRT17','S100A7','S100A8','S100A9','SERPINB3','SERPINB4'),
  KC_differentiation = c('KRT1','KRT10','KRT2','FLG','LOR','IVL','TGM1'),
  cDC = c('CD1C','FCER1A','CLEC10A','HLA-DRA','CD74'),
  Langerhans = c('CD207','CD1A','CD1E','HLA-DRA'),
  mregDC = c('LAMP3','CCR7','CCL17','CCL22','IDO1','FSCN1'),
  B_plasma = c('IGKC','JCHAIN','MZB1','MS4A1','CD79A'),
  Mast = c('TPSB2','TPSAB1','CPA3','KIT','MS4A2'),
  Myeloid = c('C1QA','C1QB','C1QC','CD68','LYZ','CD14','FCGR3A'),
  T_NK = c('CD3D','CD3E','TRAC','IL7R','NKG7','GNLY','KLRD1')
)
marker_comp <- c(KC_inflammatory='Keratinocyte', KC_differentiation='Keratinocyte',
                 cDC='cDC', Langerhans='Langerhans', mregDC='Myeloid_DC_mixed',
                 B_plasma='Myeloid_DC_mixed', Mast='Myeloid_DC_mixed',
                 Myeloid='Myeloid', T_NK='T_NK')
pb_cache <- new.env(parent=emptyenv())
get_pb <- function(comp) {
  if (exists(comp, envir=pb_cache, inherits=FALSE)) return(get(comp, envir=pb_cache))
  sub <- subset(bio, cells=colnames(bio)[bio$major_final == comp])
  if (ncol(sub) == 0) return(NULL)
  pb <- AverageExpression(sub, assays='RNA', group.by='sample', layer='data')$RNA
  pb <- as.matrix(pb)
  # Seurat replaces '_' with '-' in group names; map back explicitly.
  colnames(pb) <- sub('^(P[123])-NL$', '\\1_NL', colnames(pb))
  colnames(pb) <- sub('^(P[123])-L$', '\\1_L', colnames(pb))
  pb <- pb[, intersect(c('P1_NL','P1_L','P2_NL','P2_L','P3_NL','P3_L'), colnames(pb)), drop=FALSE]
  assign(comp, pb, envir=pb_cache)
  rm(sub); gc(FALSE)
  pb
}

marker_rows <- list()
for (nm in names(markers)) {
  comp <- marker_comp[[nm]]; pb <- get_pb(comp)
  if (is.null(pb)) next
  genes <- intersect(markers[[nm]], rownames(pb))
  cat(nm, 'compartment', comp, 'genes used', length(genes), '/', length(markers[[nm]]), '\n')
  for (pt in c('P1','P2','P3')) {
    l <- paste0(pt,'_L'); nl <- paste0(pt,'_NL')
    if (!all(c(l,nl) %in% colnames(pb))) next
    marker_rows[[length(marker_rows)+1]] <- data.frame(
      marker_set=nm, compartment=comp, patient=pt, gene=genes,
      lesion=as.numeric(pb[genes,l]), nonlesion=as.numeric(pb[genes,nl]),
      diff=as.numeric(pb[genes,l]-pb[genes,nl]), stringsAsFactors=FALSE)
  }
}
marker_dir <- do.call(rbind, marker_rows)
write.csv(marker_dir, file.path(out,'GATE_key_marker_pseudobulk.csv'), row.names=FALSE)
marker_sum <- do.call(rbind, lapply(split(marker_dir, list(marker_dir$marker_set, marker_dir$gene), drop=TRUE), function(d) {
  data.frame(marker_set=unique(d$marker_set), gene=unique(d$gene),
             n_up=sum(d$diff > 0), n_down=sum(d$diff < 0), n_patients=nrow(d),
             median_diff=median(d$diff), stringsAsFactors=FALSE)
}))
marker_sum$direction_2of3 <- ifelse(marker_sum$n_up >= 2, 'up', ifelse(marker_sum$n_down >= 2, 'down', 'inconsistent'))
marker_sum <- marker_sum[order(marker_sum$marker_set, -marker_sum$n_up, marker_sum$gene),]
write.csv(marker_sum, file.path(out,'GATE_key_marker_summary.csv'), row.names=FALSE)

# 6. Bulk concordance, GSE13355 fixed DEG list
bulk <- read.csv('data/feasibility/deg_GSE13355_lesion_vs_nonlesion.csv')
sig_bulk <- bulk[bulk$adj.P.Val < 0.05 & abs(bulk$logFC) > 1, c('gene','logFC')]
sig_bulk <- sig_bulk[!duplicated(sig_bulk$gene),]
cat('bulk significant genes:', nrow(sig_bulk), '\n')
conc_rows <- list()
for (comp in unique(marker_comp)) {
  pb <- get_pb(comp)
  if (is.null(pb) || ncol(pb) < 2) next
  common <- intersect(sig_bulk$gene, rownames(pb))
  if (length(common) == 0) next
  for (pt in c('P1','P2','P3')) {
    l <- paste0(pt,'_L'); nl <- paste0(pt,'_NL')
    if (!all(c(l,nl) %in% colnames(pb))) next
    d <- pb[common,l]-pb[common,nl]
    b <- sig_bulk$logFC[match(common, sig_bulk$gene)]
    conc_rows[[length(conc_rows)+1]] <- data.frame(
      compartment=comp, patient=pt, gene=common, bulk_logFC=b, sc_diff=d,
      same_dir=sign(b)==sign(d) & d != 0, stringsAsFactors=FALSE)
  }
}
conc <- do.call(rbind, conc_rows)
write.csv(conc, file.path(out,'GATE_bulk_concordance_per_patient.csv'), row.names=FALSE)
conc_sum <- do.call(rbind, lapply(split(conc, list(conc$compartment, conc$patient), drop=TRUE), function(d) {
  data.frame(compartment=unique(d$compartment), patient=unique(d$patient),
             n_overlap=nrow(d), n_same_dir=sum(d$same_dir),
             concordance_pct=round(100*mean(d$same_dir),2), stringsAsFactors=FALSE)
}))
conc_sum <- conc_sum[order(conc_sum$compartment, conc_sum$patient),]
write.csv(conc_sum, file.path(out,'GATE_bulk_concordance_summary.csv'), row.names=FALSE)
cat('\n=== BULK CONCORDANCE ===\n'); print(conc_sum)

# 7. Flags
flag_rows <- list()
mk <- function(level, item, value, note) data.frame(level=level,item=item,value=value,note=note,stringsAsFactors=FALSE)
flag_rows[[1]] <- mk('info','cells_total',ncol(bio),'final object after low-quality exclusion')
flag_rows[[2]] <- mk('warn','low_quality_cluster_removed',sum(lq),'cluster 19; nearly all nonlesion; excluded from biological gate')
for (i in seq_len(nrow(major$summary))) {
  r <- major$summary[i,]
  if (!r$pass_3of3) flag_rows[[length(flag_rows)+1]] <- mk('warn',r$cell_type,r$n_patients_ge20cells,'major type fails >=20 cells in all 3 patients')
}
for (i in seq_len(nrow(sub_sum))) {
  r <- sub_sum[i,]
  if (r$single_patient_driven) flag_rows[[length(flag_rows)+1]] <- mk('fallback',r$subtype,round(r$max_patient_share,3),'single-patient share >80%; exploratory only')
}
flags <- do.call(rbind, flag_rows)
write.csv(flags, file.path(out,'GATE_flags.csv'), row.names=FALSE)
cat('\n=== FLAGS ===\n'); print(flags)

# 8. Figures
theme_set(theme_bw(base_size=10))
major_plot <- major$long; major_plot$category <- factor(major_plot$cell_type, levels=major$summary$cell_type)
p1 <- ggplot(major_plot, aes(x=patient, y=proportion, fill=category)) +
  geom_col(width=0.72) + scale_y_continuous(labels=scales::percent_format(accuracy=1)) +
  labs(x=NULL,y='Proportion of cells',fill=NULL,title='Major cell types by patient') +
  theme(legend.position='right', legend.key.size=unit(0.35,'cm'))
ggsave(file.path(fig,'22_GATE_major_by_patient.png'), p1, width=8.2, height=5.2, dpi=180)
pdf(file.path(fig,'22_GATE_major_by_patient.pdf'), width=8.2, height=5.2); print(p1); dev.off()

kc_plot <- kc_long; kc_plot$kc_state <- factor(kc_plot$kc_state, levels=kc_sum$kc_state)
p2 <- ggplot(kc_plot, aes(x=patient, y=proportion, fill=kc_state)) +
  geom_col(width=0.72) + scale_y_continuous(labels=scales::percent_format(accuracy=1)) +
  labs(x=NULL,y='Proportion of keratinocytes',fill=NULL,title='KC states by patient') +
  theme(legend.position='right', legend.key.size=unit(0.35,'cm'))
ggsave(file.path(fig,'23_GATE_KC_states_by_patient.png'), p2, width=8.2, height=5.2, dpi=180)
pdf(file.path(fig,'23_GATE_KC_states_by_patient.pdf'), width=8.2, height=5.2); print(p2); dev.off()

key_sub <- c('mregDC_like','mregDC_activated','B_plasma_like','Plasma_highIGKC','Mast_like',
             'Macrophage_C1Q','DC_CD1C','Macrophage_MRC1','T_CD4_CXCL13','T_mixed','T_GZMK_memory')
p3 <- ggplot(sub_all[sub_all$subtype %in% key_sub,], aes(x=patient, y=fraction_of_parent, fill=subtype)) +
  geom_col(width=0.72) + facet_wrap(~subtype_group, scales='free_y', ncol=2) +
  scale_y_continuous(labels=scales::percent_format(accuracy=1)) +
  labs(x=NULL,y='Fraction of parent compartment',fill=NULL,title='Key subtype stability by patient') +
  theme(legend.position='none')
ggsave(file.path(fig,'24_GATE_key_subtypes_by_patient.png'), p3, width=9, height=6, dpi=180)
pdf(file.path(fig,'24_GATE_key_subtypes_by_patient.pdf'), width=9, height=6); print(p3); dev.off()

cat('\nDONE 20b gate\n')




