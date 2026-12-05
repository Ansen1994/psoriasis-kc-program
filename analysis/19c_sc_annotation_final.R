# Final frozen annotation for GSE228421 P1-P3.
# Cluster labels are assigned from marker evidence (AverageExpression + FindMarkers),
# not from panel-score argmax. Cluster 19 is low-quality and flagged, not removed.
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
out <- "data/singlecell"; fig <- "artifacts/singlecell"
obj <- readRDS("data/derived/GSE228421_P1P3_annotated.rds")
cl <- as.character(obj$cluster_harmony)

major_map <- c(
  "0"="Endothelial", "2"="Fibroblast", "3"="Myeloid", "6"="Fibroblast", "7"="Pericyte_SMC",
  "11"="Fibroblast", "12"="Pericyte_SMC", "14"="Melanocyte", "15"="Fibroblast",
  "16"="cDC", "18"="T_NK", "20"="Myeloid_DC_mixed", "21"="Sweat_gland",
  "22"="Lymphatic_endothelial", "23"="Langerhans",
  "1"="Keratinocyte", "4"="Keratinocyte", "5"="Keratinocyte", "8"="Keratinocyte",
  "9"="Keratinocyte", "10"="Keratinocyte", "13"="Keratinocyte", "17"="Keratinocyte",
  "19"="LowQuality_lowFeature_highMT"
)
kc_map <- c(
  "1"="KC_suprabasal", "4"="KC_basal_activated", "5"="KC_hyperproliferative_inflammatory",
  "8"="KC_proliferating", "9"="KC_basal_quiescent", "10"="KC_hyperproliferative_lesional",
  "13"="KC_terminal_differentiation", "17"="KC_hair_follicle"
)
mreg_map <- c(
  "0"="mregDC_like", "1"="mregDC_like", "5"="mregDC_activated", "2"="B_plasma_like",
  "3"="Mast_like", "4"="Plasma_highIGKC"
)

obj$major_final <- factor(unname(major_map[cl]))
obj$celltype_final <- as.character(obj$major_final)
kc_idx <- !is.na(kc_map[cl])
obj$celltype_final[kc_idx] <- unname(kc_map[cl[kc_idx]])
obj$celltype_final <- factor(obj$celltype_final)

obj$cluster20_subtype <- NA_character_
sub20 <- readRDS("data/derived/GSE228421_P1P3_cluster20_sub.rds")
s20 <- as.character(sub20$seurat_clusters); names(s20) <- colnames(sub20)
obj$cluster20_subtype[colnames(sub20)] <- unname(mreg_map[s20])
obj$cluster20_subtype <- factor(obj$cluster20_subtype)

obj$cluster3_subtype <- NA_character_
sub3 <- readRDS("data/derived/GSE228421_P1P3_cluster3_sub.rds")
s3 <- as.character(sub3$seurat_clusters); names(s3) <- colnames(sub3)
myeloid_map <- c("0"="Mono_macrophage","1"="Macrophage_C1Q","2"="DC_CD1C","3"="Macrophage_MRC1",
                 "4"="Monocyte_S100A8high","5"="DC_LAMP3_CCR7","6"="Macrophage_APOE_C1Q",
                 "7"="Monocyte_S100A8high","8"="Myeloid_other")
obj$cluster3_subtype[colnames(sub3)] <- unname(myeloid_map[s3])
obj$cluster3_subtype <- factor(obj$cluster3_subtype)

obj$cluster18_subtype <- NA_character_
sub18 <- readRDS("data/derived/GSE228421_P1P3_cluster18_sub.rds")
s18 <- as.character(sub18$seurat_clusters); names(s18) <- colnames(sub18)
tnk_map <- c("0"="T_CD4_CXCL13","1"="T_CD4_resting","2"="T_mixed","3"="T_GZMK_memory","4"="T_activated",
             "5"="NK_cytotoxic","6"="T_proliferating")
obj$cluster18_subtype[colnames(sub18)] <- unname(tnk_map[s18])
obj$cluster18_subtype <- factor(obj$cluster18_subtype)

write.csv(as.data.frame.matrix(table(obj$major_final, obj$sample)), file.path(out,"P1P3_major_final_by_sample.csv"))
write.csv(as.data.frame.matrix(table(obj$major_final, obj$patient)), file.path(out,"P1P3_major_final_by_patient.csv"))
write.csv(as.data.frame.matrix(table(obj$celltype_final, obj$sample)), file.path(out,"P1P3_celltype_final_by_sample.csv"))
write.csv(as.data.frame.matrix(table(obj$celltype_final, obj$patient)), file.path(out,"P1P3_celltype_final_by_patient.csv"))
write.csv(data.frame(cluster=names(major_map), major_final=unname(major_map)),
          file.path(out,"P1P3_cluster_to_major_final.csv"), row.names=FALSE)
write.csv(data.frame(cluster=names(kc_map), kc_state=unname(kc_map)),
          file.path(out,"P1P3_cluster_to_KC_state.csv"), row.names=FALSE)

cat("=== major_final x patient ===\n"); print(table(obj$major_final, obj$patient))
cat("\n=== major_final x sample ===\n"); print(table(obj$major_final, obj$sample))
cat("\n=== celltype_final x patient ===\n"); print(table(obj$celltype_final, obj$patient))
cat("\n=== cluster20_subtype x patient ===\n"); print(table(obj$cluster20_subtype, obj$patient, useNA="ifany"))
cat("\n=== cluster18_subtype x patient ===\n"); print(table(obj$cluster18_subtype, obj$patient, useNA="ifany"))

saveRDS(obj, "data/derived/GSE228421_P1P3_final.rds")

p <- DimPlot(obj, reduction="umap_harmony", group.by="major_final", label=TRUE, repel=TRUE, pt.size=0.1) +
  ggtitle("P1-P3 final major types (harmony by patient)") + theme(legend.position="none")
ggsave(file.path(fig,"20_P1P3_major_final_UMAP.png"), p, width=9.5, height=7, dpi=170)
pdf(file.path(fig,"20_P1P3_major_final_UMAP.pdf"), width=9.5, height=7); print(p); dev.off()
p2 <- DimPlot(subset(obj, cells=colnames(obj)[!is.na(kc_map[cl])]), reduction="umap_harmony",
              group.by="celltype_final", label=TRUE, repel=TRUE, pt.size=0.15) +
  ggtitle("P1-P3 KC states (harmony)") + theme(legend.position="none")
ggsave(file.path(fig,"21_P1P3_KC_state_UMAP.png"), p2, width=9.5, height=7, dpi=170)
pdf(file.path(fig,"21_P1P3_KC_state_UMAP.pdf"), width=9.5, height=7); print(p2); dev.off()
cat("\nDONE final annotation\n")
