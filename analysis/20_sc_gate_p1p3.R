# Patient-level stability gate for P1-P3 (3 patients). Bulk direction concordance check.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2)})
out <- 'data/singlecell'; fig <- 'artifacts/singlecell'

obj <- readRDS('data/derived/GSE228421_P1P3_major.rds')
cat('cells:', ncol(obj), '\n')
print(table(obj$major_harmony, obj$patient))

# ---------- 1. major cell type: presence and abundance per patient ----------
ct <- as.data.frame.matrix(table(obj$major_harmony, obj$patient))
ct$total <- rowSums(ct)
ct_long <- as.data.frame(as.table(as.matrix(table(obj$major_harmony, obj$patient))))
colnames(ct_long) <- c('cell_type','patient','n_cells')
prop_long <- as.data.frame(prop.table(as.matrix(table(obj$major_harmony, obj$patient)), margin=2))
colnames(prop_long) <- c('cell_type','patient','proportion')
gate_major <- merge(ct_long, prop_long, by=c('cell_type','patient'))
gate_major$present_ge20 <- gate_major$n_cells >= 20
agg <- aggregate(cbind(n_cells, present_ge20) ~ cell_type, data=gate_major, FUN=function(x) if(is.logical(x)) sum(x) else NA)
presence <- aggregate(present_ge20 ~ cell_type, data=gate_major, FUN=sum)
total_n <- aggregate(n_cells ~ cell_type, data=gate_major, FUN=sum)
minprop <- aggregate(proportion ~ cell_type, data=gate_major, FUN=min)
maxprop <- aggregate(proportion ~ cell_type, data=gate_major, FUN=max)
gate_major_summary <- Reduce(function(a,b) merge(a,b,by='cell_type'),
  list(presence, total_n, minprop, maxprop))
colnames(gate_major_summary) <- c('cell_type','n_patients_ge20cells','total_cells',
                                  'min_prop','max_prop')
gate_major_summary$pass_3of3 <- gate_major_summary$n_patients_ge20cells >= 3
gate_major_summary <- gate_major_summary[order(-gate_major_summary$total_cells),]
write.csv(gate_major, file.path(out,'GATE_major_cells_by_patient.csv'), row.names=FALSE)
write.csv(gate_major_summary, file.path(out,'GATE_major_summary.csv'), row.names=FALSE)
cat('\n=== MAJOR CELL TYPE GATE ===\n'); print(gate_major_summary)

# ---------- 2. KC substates across patients ----------
kc <- subset(obj, subset = major_harmony == 'Keratinocyte')
cat('\nKC cells:', ncol(kc), '\n')

# score-based assignment using frozen signature genes (P1-revised states)
sig <- list(
  KC_basal_quiescent   = c('KRT5','KRT14','KRT15','COL17A1','ITGB4','TP63'),
  KC_basal_activated   = c('KRT5','KRT14','COL17A1','LAMB3','ITGA2','ITGA3','S100A2','WNT3','WNT4','FOXQ1'),
  KC_suprabasal        = c('KRT1','KRT10','KRT2','DSC1','CASP14','KRTDAP','DMKN'),
  KC_granular          = c('FLG','FLG2','LOR','IVL','CDSN','TGM1','SPRR1A','SPRR2D'),
  KC_hyperproliferative= c('KRT6A','KRT6B','KRT16','KRT17','S100A7','S100A8','S100A9','SERPINB3','SERPINB4'),
  KC_proliferating     = c('MKI67','TOP2A','CCNB1','CDK1','UBE2C','BIRC5','PLK1','AURKB'),
  KC_hairfollicle      = c('KRT15','KRT31','KRT81','KRT71','SOX9','COL17A1')
)
kc <- NormalizeData(kc, verbose=FALSE)
for (nm in names(sig)) {
  use <- intersect(sig[[nm]], rownames(kc))
  cat(nm, ': using', length(use), 'genes\n')
  kc <- AddModuleScore(kc, features=list(use), name=paste0('sig_', nm), seed=20261112)
}
sc_cols <- paste0('sig_', names(sig))
sc <- kc@meta.data[, sc_cols, drop=FALSE]
colnames(sc) <- names(sig)
kc$kc_state_gate <- factor(names(sig)[max.col(as.matrix(sc), ties.method='first')], levels=names(sig))
kc$kc_state_gate <- factor(as.character(kc$kc_state_gate))
write.csv(cbind(cell=colnames(kc), kc@meta.data[,c('sample','patient','condition','kc_state_gate')]),
          file.path(out,'GATE_KC_state_assignment.csv'), row.names=FALSE)

kc_tab <- table(kc$kc_state_gate, kc$patient)
print(kc_tab)
write.csv(as.data.frame.matrix(kc_tab), file.path(out,'GATE_KC_state_by_patient.csv'))
write.csv(as.data.frame.matrix(table(kc$kc_state_gate, kc$sample)), file.path(out,'GATE_KC_state_by_sample.csv'))

kc_long <- as.data.frame(as.table(kc_tab)); colnames(kc_long) <- c('kc_state','patient','n_cells')
kc_prop <- as.data.frame(prop.table(as.matrix(kc_tab), margin=2)); colnames(kc_prop) <- c('kc_state','patient','proportion')
kc_sum <- merge(kc_long, kc_prop, by=c('kc_state','patient'))
kc_sum$present_ge20 <- kc_sum$n_cells >= 20
p <- aggregate(present_ge20 ~ kc_state, data=kc_sum, FUN=sum); colnames(p)[2] <- 'n_patients_ge20cells'
t <- aggregate(n_cells ~ kc_state, data=kc_sum, FUN=sum)
kc_summary <- merge(p, t, by='kc_state'); kc_summary <- kc_summary[order(-kc_summary$n_cells),]
kc_summary$pass_3of3 <- kc_summary$n_patients_ge20cells >= 3
write.csv(kc_summary, file.path(out,'GATE_KC_state_summary.csv'), row.names=FALSE)
cat('\n=== KC STATE GATE ===\n'); print(kc_summary)

# ---------- 3. lesion vs nonlesion direction per patient (pseudobulk) ----------
cat('\n=== KC pseudobulk lesion vs nonlesion, per patient ===\n')
kc$group <- paste(kc$patient, kc$condition, sep='_')
pb <- AverageExpression(kc, assays='RNA', group.by='group', layer='data')$RNA
pb <- as.matrix(pb)
write.csv(round(pb,3), file.path(out,'GATE_KC_pseudobulk_by_group.csv'))

key_genes <- c('KRT16','KRT17','KRT6A','S100A7','S100A8','S100A9','SERPINB3','SERPINB4',
               'DEFB4A','DEFB4B','PI3','KRT15','KRT1','KRT10','FLG','LOR','IVL','TGM1',
               'MKI67','TOP2A','CCL20','CXCL8','IL36G','IL19','TNFRSF21')
key_genes <- intersect(key_genes, rownames(pb))
res <- do.call(rbind, lapply(c('P1','P2','P3'), function(pt){
  l <- paste0(pt,'_Lesion'); nl <- paste0(pt,'_Nonlesion')
  if (!(l %in% colnames(pb) && nl %in% colnames(pb))) return(NULL)
  data.frame(patient=pt, gene=key_genes,
             lesion=pb[key_genes,l], nonlesion=pb[key_genes,nl],
             diff=pb[key_genes,l]-pb[key_genes,nl])
}))
write.csv(res, file.path(out,'GATE_KC_lesion_vs_nonlesion_per_patient.csv'), row.names=FALSE)
w <- reshape(res[,c('patient','gene','diff')], idvar='gene', timevar='patient', direction='wide')
colnames(w) <- sub('diff.','',colnames(w))
w$n_patients_up <- rowSums(w[,c('P1','P2','P3')] > 0, na.rm=TRUE)
cat('\nUp in lesion in >=2/3 patients:\n')
print(w[order(-w$n_patients_up),][1:40,])
write.csv(w, file.path(out,'GATE_KC_direction_by_patient.csv'), row.names=FALSE)

# ---------- 4. concordance with bulk DEG ----------
bulk <- read.csv('data/feasibility/deg_GSE13355_lesion_vs_nonlesion.csv')
sig_bulk <- bulk[bulk$adj.P.Val < 0.05 & abs(bulk$logFC) > 1, c('gene','logFC')]
cat('\nbulk significant genes:', nrow(sig_bulk), '\n')
common <- intersect(sig_bulk$gene, rownames(pb))
cat('overlap with KC pseudobulk:', length(common), '\n')

conc <- do.call(rbind, lapply(c('P1','P2','P3'), function(pt){
  l <- paste0(pt,'_Lesion'); nl <- paste0(pt,'_Nonlesion')
  if (!(l %in% colnames(pb) && nl %in% colnames(pb))) return(NULL)
  d <- pb[common,l]-pb[common,nl]
  b <- sig_bulk$logFC[match(common, sig_bulk$gene)]
  data.frame(patient=pt, gene=common, bulk_logFC=b, sc_diff=d,
             same_dir=sign(b)==sign(d))
}))
conc_sum <- aggregate(same_dir ~ patient, data=conc, FUN=function(x) c(n=length(x), same=sum(x), pct=round(100*mean(x),2)))
print(conc_sum)
write.csv(conc, file.path(out,'GATE_bulk_concordance_per_patient.csv'), row.names=FALSE)
cs <- do.call(data.frame, conc_sum)
write.csv(cs, file.path(out,'GATE_bulk_concordance_summary.csv'), row.names=FALSE)

# ---------- 5. figures ----------
kc_p <- DimPlot(kc, reduction='umap_harmony', group.by='kc_state_gate', label=TRUE, repel=TRUE, pt.size=0.15) +
  ggtitle('KC states (P1-P3, harmony)') + theme(legend.position='none')
ggsave(file.path(fig,'13_P1P3_KC_state_UMAP.png'), kc_p, width=9, height=7, dpi=170)
km <- DimPlot(kc, reduction='umap_harmony', group.by='kc_state_gate', split.by='patient', ncol=3, pt.size=0.15) +
  ggtitle('KC states by patient')
ggsave(file.path(fig,'14_P1P3_KC_state_split_patient.png'), km, width=16, height=5.5, dpi=170)
pdf(file.path(fig,'13_P1P3_KC_state_UMAP.pdf'), width=9, height=7); print(kc_p); dev.off()
pdf(file.path(fig,'14_P1P3_KC_state_split_patient.pdf'), width=16, height=5.5); print(km); dev.off()

saveRDS(kc, 'data/derived/GSE228421_P1P3_KC_gate.rds')
cat('\nDONE gate\n')
