# 24_signature_state_localization.R
# Descriptive localization of the locked 30-gene signature in the frozen
# single-cell object. The object is read-only; no RDS is written.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
source('analysis/00_plot_style.R')
set.seed(20261112)

out <- 'data/signature'
fig <- 'artifacts/signature'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS('data/derived/GSE228421_P1P3_final.rds')
sig <- read.csv(file.path(out, 'KC_proliferating_signature.csv'), check.names = FALSE)
up <- intersect(sig$gene[sig$direction == 'up'], rownames(obj))
down <- intersect(sig$gene[sig$direction == 'down'], rownames(obj))
stopifnot(length(up) >= 10, length(down) >= 10)

# Low-quality cluster 19 is excluded from biological visualization, matching
# the frozen Gate and KC analyses. This is an in-memory subset only.
meta0 <- obj@meta.data
keep_cells <- colnames(obj)[meta0$major_final != 'LowQuality_lowFeature_highMT']
obj <- subset(obj, cells = keep_cells)

obj <- AddModuleScore(
  obj,
  features = list(up = up, down = down),
  name = 'KC_sig',
  assay = 'RNA',
  nbin = 24,
  ctrl = 100,
  seed = 20261112
)
meta <- obj@meta.data
meta$signature_score <- meta$KC_sig1 - meta$KC_sig2

kc_states <- c(
  'KC_suprabasal',
  'KC_basal_quiescent',
  'KC_terminal_differentiation',
  'KC_basal_activated',
  'KC_hyperproliferative_inflammatory',
  'KC_hyperproliferative_lesional',
  'KC_proliferating',
  'KC_hair_follicle'
)
kc_meta <- meta[meta$celltype_final %in% kc_states, ]

# Sample-level means keep the patient as the descriptive unit rather than
# treating thousands of cells as independent biological replicates.
by_major <- aggregate(
  signature_score ~ major_final + patient + condition,
  data = meta,
  FUN = mean
)
by_major$n_cells <- aggregate(
  signature_score ~ major_final + patient + condition,
  data = meta,
  FUN = length
)$signature_score
write.csv(by_major, file.path(out, 'KC_signature_score_by_major_sample.csv'), row.names = FALSE)

by_kc <- aggregate(
  signature_score ~ celltype_final + patient + condition,
  data = kc_meta,
  FUN = mean
)
by_kc$n_cells <- aggregate(
  signature_score ~ celltype_final + patient + condition,
  data = kc_meta,
  FUN = length
)$signature_score
write.csv(by_kc, file.path(out, 'KC_signature_score_by_KC_state_sample.csv'), row.names = FALSE)

kc_summary <- aggregate(
  signature_score ~ celltype_final + condition,
  data = kc_meta,
  FUN = function(x) c(mean = mean(x), median = median(x), n = length(x))
)
kc_summary <- do.call(data.frame, kc_summary)
names(kc_summary) <- c('celltype_final', 'condition', 'mean_score', 'median_score', 'n_cells')
write.csv(kc_summary, file.path(out, 'KC_signature_score_by_KC_state_summary.csv'), row.names = FALSE)

# Paired lesion-minus-nonlesion difference for each KC state.
wide <- reshape(
  by_kc[, c('celltype_final', 'patient', 'condition', 'signature_score')],
  idvar = c('celltype_final', 'patient'),
  timevar = 'condition',
  direction = 'wide'
)
wide$delta_score <- wide$signature_score.Lesion - wide$signature_score.Nonlesion
write.csv(wide, file.path(out, 'KC_signature_score_paired_delta.csv'), row.names = FALSE)

by_major$major_final <- factor(
  by_major$major_final,
  levels = c(
    'Keratinocyte', 'Fibroblast', 'Endothelial', 'Myeloid', 'T_NK',
    'Melanocyte', 'Pericyte_SMC', 'Sweat_gland', 'Langerhans',
    'cDC', 'Myeloid_DC_mixed', 'Lymphatic_endothelial'
  )
)
by_major$condition <- factor(by_major$condition, levels = c('Nonlesion', 'Lesion'))
by_kc$celltype_final <- factor(by_kc$celltype_final, levels = kc_states)
by_kc$condition <- factor(by_kc$condition, levels = c('Nonlesion', 'Lesion'))
by_kc$sample <- factor(
  paste0(by_kc$patient, ifelse(by_kc$condition == 'Lesion', '_L', '_NL')),
  levels = c('P1_NL', 'P1_L', 'P2_NL', 'P2_L', 'P3_NL', 'P3_L')
)

pA <- ggplot(by_major, aes(x = major_final, y = signature_score, colour = condition)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.55)) +
  geom_line(
    aes(group = interaction(major_final, patient)),
    position = position_dodge(width = 0.55), linewidth = 0.4, alpha = 0.45
  ) +
  scale_colour_manual(values = condition_colors, name = NULL) +
  labs(x = NULL, y = 'Mean signature score', title = 'A  Signature localization by major cell type') +
  theme_nature(base_size = 7) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

hm <- by_kc
hm$sample <- factor(
  paste0(hm$patient, ifelse(hm$condition == 'Lesion', '_L', '_NL')),
  levels = c('P1_NL', 'P1_L', 'P2_NL', 'P2_L', 'P3_NL', 'P3_L')
)
hm$z <- ave(hm$signature_score, hm$celltype_final, FUN = function(x) as.numeric(scale(x)))
pB <- ggplot(hm, aes(x = sample, y = celltype_final, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = palette_11[['blue']], mid = 'white', high = palette_11[['pink']], midpoint = 0) +
  labs(x = NULL, y = NULL, fill = 'row z', title = 'B  KC-state signature score by sample') +
  theme_nature(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

wide$celltype_final <- factor(wide$celltype_final, levels = kc_states)
pC <- ggplot(wide[is.finite(wide$delta_score), ], aes(x = celltype_final, y = delta_score, fill = patient)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = 'grey45') +
  geom_col(position = position_dodge(width = 0.72), width = 0.7) +
  scale_fill_manual(values = patient_colors, name = 'Patient') +
  labs(x = NULL, y = 'Lesion - nonlesion score', fill = 'Patient',
       title = 'C  Paired signature-score change across KC states') +
  theme_nature(base_size = 6.5) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

p <- pA / (pB | pC) + plot_layout(heights = c(1, 1.15))
save_pub(p, file.path(fig, 'FigureS2_localization_publication'), width = 7.2, height = 5.2, dpi = 300)

cat('Signature genes used: up=', length(up), '; down=', length(down), '\n')
cat('KC cells analyzed:', nrow(kc_meta), '\n')
cat('DONE 24 signature state localization\n')
