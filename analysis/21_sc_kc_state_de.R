# 21_sc_kc_state_de.R
# KC state composition + patient-paired pseudobulk DE + bulk intersection.
# Reads the frozen final object; does NOT rerun QC, Harmony, or annotation.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(ggrepel)
})

set.seed(20261112)
out <- "data/singlecell"
fig <- "artifacts/singlecell"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS("data/derived/GSE228421_P1P3_final.rds")
stopifnot(ncol(obj) == 56060)
stopifnot("RNA" %in% names(obj@assays))
stopifnot(all(c("sample","patient","condition","major_final","celltype_final") %in% colnames(obj@meta.data)))

# Remove the technical low-quality cluster before all biological analyses.
keep <- obj$major_final != "LowQuality_lowFeature_highMT"
obj <- subset(obj, cells = colnames(obj)[keep])
obj$sample <- factor(as.character(obj$sample), levels = c("P1_NL","P1_L","P2_NL","P2_L","P3_NL","P3_L"))
obj$patient <- factor(as.character(obj$patient), levels = c("P1","P2","P3"))
obj$condition <- factor(as.character(obj$condition), levels = c("Nonlesion","Lesion"))
obj$major_final <- factor(as.character(obj$major_final))
obj$celltype_final <- factor(as.character(obj$celltype_final))

kc <- subset(obj, cells = colnames(obj)[obj$major_final == "Keratinocyte"])
kc$celltype_final <- droplevels(kc$celltype_final)
counts <- LayerData(kc[["RNA"]], layer = "counts")
stopifnot(identical(colnames(counts), colnames(kc)))

samples <- levels(kc$sample)
patients <- levels(kc$patient)
states <- levels(kc$celltype_final)
cat("KC cells:", ncol(kc), "genes:", nrow(kc), "\n")
cat("KC states:", paste(states, collapse = ", "), "\n")
print(table(kc$celltype_final, kc$sample))

# ---------------------------------------------------------------------------
# 1. KC state composition, paired by patient
# ---------------------------------------------------------------------------
meta <- kc@meta.data
grid <- expand.grid(state = states, sample = samples, stringsAsFactors = FALSE)
tab <- as.data.frame(table(state = meta$celltype_final, sample = meta$sample), stringsAsFactors = FALSE)
names(tab) <- c("state", "sample", "n_cells")
tab <- merge(grid, tab, by = c("state", "sample"), all.x = TRUE)
tab$n_cells[is.na(tab$n_cells)] <- 0L
tab$patient <- sub("_.*$", "", tab$sample)
tab$condition <- ifelse(grepl("_L$", tab$sample), "Lesion", "Nonlesion")
total_kc <- table(meta$sample)
total_all <- table(obj$sample)
tab$total_kc <- as.integer(total_kc[tab$sample])
tab$total_all_cells <- as.integer(total_all[tab$sample])
tab$prop_within_kc <- tab$n_cells / tab$total_kc
tab$prop_all_cells <- tab$n_cells / tab$total_all_cells

# Paired lesional/nonlesional table.
nl <- tab[tab$condition == "Nonlesion", c("state","patient","n_cells","total_kc","prop_within_kc")]
l  <- tab[tab$condition == "Lesion",    c("state","patient","n_cells","total_kc","prop_within_kc")]
names(nl) <- c("state","patient","n_NL","total_kc_NL","prop_NL")
names(l)  <- c("state","patient","n_L","total_kc_L","prop_L")
pair <- merge(nl, l, by = c("state","patient"), all = TRUE)
pair$delta_prop <- pair$prop_L - pair$prop_NL
# Odds of this state versus all other KC cells, with 0.5 pseudocount.
pair$log2_odds_ratio <- log2((pair$n_L + 0.5) / (pair$total_kc_L - pair$n_L + 0.5)) -
  log2((pair$n_NL + 0.5) / (pair$total_kc_NL - pair$n_NL + 0.5))

comp_sum <- do.call(rbind, lapply(split(pair, pair$state), function(d) {
  data.frame(
    state = d$state[1],
    total_NL = sum(d$n_NL),
    total_L = sum(d$n_L),
    mean_prop_NL = mean(d$prop_NL),
    mean_prop_L = mean(d$prop_L),
    median_delta_prop = median(d$delta_prop),
    median_log2_odds_ratio = median(d$log2_odds_ratio),
    n_patients_up = sum(d$delta_prop > 0),
    n_patients_down = sum(d$delta_prop < 0),
    direction = ifelse(all(d$delta_prop > 0), "up_in_lesion",
                       ifelse(all(d$delta_prop < 0), "down_in_lesion", "mixed")),
    all_abs_log2_odds_ratio_ge_0.5 = all(abs(d$log2_odds_ratio) >= 0.5),
    stringsAsFactors = FALSE
  )
}))
comp_sum <- comp_sum[order(-abs(comp_sum$median_delta_prop)), ]
write.csv(tab, file.path(out, "KC_composition_by_sample.csv"), row.names = FALSE)
write.csv(pair, file.path(out, "KC_composition_patient_delta.csv"), row.names = FALSE)
write.csv(comp_sum, file.path(out, "KC_composition_summary.csv"), row.names = FALSE)
cat("\n=== KC COMPOSITION ===\n"); print(comp_sum)

state_order <- comp_sum$state
tab$state <- factor(tab$state, levels = state_order)
pair$state <- factor(pair$state, levels = state_order)
pair$patient <- factor(pair$patient, levels = patients)
comp_pal <- setNames(hcl.colors(length(state_order), "Dark 3"), state_order)

p_stack <- ggplot(tab, aes(x = sample, y = prop_within_kc, fill = state)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = comp_pal) +
  labs(x = NULL, y = "Fraction of KC cells", fill = "KC state",
       title = "A  KC-state composition by sample") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "right", panel.grid.minor = element_blank())

p_delta <- ggplot(pair, aes(x = state, y = delta_prop, group = patient, colour = patient)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey45") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.2) +
  coord_flip() +
  scale_colour_manual(values = c(P1 = "#D55E00", P2 = "#0072B2", P3 = "#009E73")) +
  labs(x = NULL, y = "Lesion - nonlesion fraction", colour = "Patient",
       title = "B  Paired change within the KC compartment") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

p_comp <- patchwork::wrap_plots(p_stack, p_delta, ncol = 2, widths = c(1.15, 1)) +
  patchwork::plot_annotation(title = "KC-state composition shift in psoriasis lesions",
                  subtitle = "P1-P3; low-quality cluster 19 excluded; descriptive paired analysis (n=3 patients)",
                  theme = theme(plot.title = element_text(face = "bold")))
ggsave(file.path(fig, "25_KC_composition_shift.pdf"), p_comp, width = 13, height = 6.2)
png(file.path(fig, "25_KC_composition_shift.png"), width = 1950, height = 930, res = 150, type = "cairo")
print(p_comp); dev.off()

# ---------------------------------------------------------------------------
# 2. Pseudobulk aggregation and DE
# ---------------------------------------------------------------------------
aggregate_by_sample <- function(mat, groups, sample_levels = samples) {
  res <- lapply(sample_levels, function(s) {
    idx <- which(groups == s)
    if (length(idx) == 0) return(Matrix::Matrix(0, nrow = nrow(mat), ncol = 1, sparse = TRUE))
    Matrix::rowSums(mat[, idx, drop = FALSE])
  })
  res <- do.call(cbind, res)
  colnames(res) <- sample_levels
  rownames(res) <- rownames(mat)
  as(res, "matrix")
}

run_pb_de <- function(pb, label, composition_confounded = FALSE) {
  cond <- factor(ifelse(grepl("_L$", colnames(pb)), "Lesion", "Nonlesion"),
                 levels = c("Nonlesion", "Lesion"))
  pat <- factor(sub("_.*$", "", colnames(pb)), levels = patients)
  design <- model.matrix(~ pat + cond)
  colnames(design) <- make.names(colnames(design))
  coef_name <- grep("^condLesion$", colnames(design), value = TRUE)
  stopifnot(length(coef_name) == 1)
  y <- DGEList(counts = pb)
  keep_expr <- filterByExpr(y, design = design, min.count = 10, min.total.count = 15)
  y <- y[keep_expr, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  v <- voom(y, design, plot = FALSE)
  fit <- lmFit(v, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = coef_name, n = Inf, sort.by = "P")
  tt$gene <- rownames(tt)
  logcpm <- cpm(y, log = TRUE, prior.count = 1)
  fc <- sapply(patients, function(p) {
    logcpm[, paste0(p, "_L")] - logcpm[, paste0(p, "_NL")]
  })
  colnames(fc) <- patients
  fc <- fc[rownames(tt), , drop = FALSE]
  tt$n_up <- rowSums(fc > 0)
  tt$n_down <- rowSums(fc < 0)
  tt$direction_consistent_3of3 <- tt$n_up == 3 | tt$n_down == 3
  tt$median_log2FC <- apply(fc, 1, median)
  tt$min_abs_log2FC <- apply(abs(fc), 1, min)
  tt$max_abs_log2FC <- apply(abs(fc), 1, max)
  tt$mean_logCPM <- rowMeans(logcpm)
  # Paired analysis on the 3 per-patient log2FCs (patient is the unit of replication).
  # This is the primary statistic for a 3-paired-patient design; the 6-sample limma fit
  # above has only 2 residual degrees of freedom and is reported as a ranking aid.
  mu <- rowMeans(fc)
  sdv <- apply(fc, 1, stats::sd)
  denom <- sdv / sqrt(ncol(fc))
  tstat <- ifelse(is.finite(denom) & denom > 0, mu / denom, NA_real_)
  tt$paired_log2FC <- mu
  tt$paired_t <- tstat
  tt$paired_P <- 2 * stats::pt(-abs(tstat), df = ncol(fc) - 1)
  tt$paired_adjP <- stats::p.adjust(tt$paired_P, method = "BH")
  tt$analysis <- label
  tt$composition_confounded <- composition_confounded
  list(tt = tt, y = y, logcpm = logcpm, fc = fc, design = design)
}

all_pb <- aggregate_by_sample(counts, kc$sample, samples)
de_all <- run_pb_de(all_pb, "All_KC_compartment", composition_confounded = TRUE)

# State-specific DE is only valid where both conditions have adequate cells in every patient.
state_counts <- table(kc$celltype_final, kc$sample)
eligible_states <- states[
  apply(state_counts[, c("P1_NL","P2_NL","P3_NL")], 1, min) >= 20 &
  apply(state_counts[, c("P1_L","P2_L","P3_L")], 1, min) >= 20
]
cat("\nEligible state-specific pseudobulk comparisons:", paste(eligible_states, collapse = ", "), "\n")

de_results <- list(All_KC_compartment = de_all)
for (st in eligible_states) {
  idx <- which(kc$celltype_final == st)
  pb <- aggregate_by_sample(counts[, idx, drop = FALSE], kc$sample[idx], samples)
  de_results[[st]] <- run_pb_de(pb, st, composition_confounded = FALSE)
}

skipped <- data.frame(
  state = setdiff(states, eligible_states),
  min_cells_NL = apply(state_counts[setdiff(states, eligible_states), c("P1_NL","P2_NL","P3_NL"), drop = FALSE], 1, min),
  min_cells_L = apply(state_counts[setdiff(states, eligible_states), c("P1_L","P2_L","P3_L"), drop = FALSE], 1, min),
  reason = "At least one condition has <20 cells in at least one patient; state-specific pseudobulk DE not valid",
  stringsAsFactors = FALSE
)
write.csv(skipped, file.path(out, "KC_DE_skipped_states.csv"), row.names = FALSE)

de_all_long <- do.call(rbind, lapply(names(de_results), function(nm) de_results[[nm]]$tt))
write.csv(de_all_long, file.path(out, "KC_pseudobulk_DE_all_results.csv"), row.names = FALSE)

# State-specific core tables.
write.csv(de_results[["All_KC_compartment"]]$tt,
          file.path(out, "KC_pseudobulk_DE_allKC_compartment.csv"), row.names = FALSE)
for (st in eligible_states) {
  write.csv(de_results[[st]]$tt, file.path(out, paste0("KC_pseudobulk_DE_", st, ".csv")), row.names = FALSE)
}

# 3/3 direction consistency table.
consistency <- do.call(rbind, lapply(names(de_results), function(nm) {
  tt <- de_results[[nm]]$tt
  core <- tt[tt$direction_consistent_3of3 & abs(tt$median_log2FC) >= 0.5, ]
  if (nrow(core) == 0) return(NULL)
  data.frame(
    analysis = nm,
    gene = core$gene,
    median_log2FC = core$median_log2FC,
    min_abs_log2FC = core$min_abs_log2FC,
    max_abs_log2FC = core$max_abs_log2FC,
    n_up = core$n_up,
    n_down = core$n_down,
    limma_logFC = core$logFC,
    limma_adjP = core$adj.P.Val,
    paired_t = core$paired_t,
    paired_adjP = core$paired_adjP,
    mean_logCPM = core$mean_logCPM,
    composition_confounded = core$composition_confounded,
    stringsAsFactors = FALSE
  )
}))
write.csv(consistency, file.path(out, "KC_DE_3of3_consistent_genes.csv"), row.names = FALSE)
cat("\n3/3 direction-consistent genes (|median log2FC| >= 0.5):\n")
print(table(consistency$analysis))

# ---------------------------------------------------------------------------
# 3. Bulk intersection
# ---------------------------------------------------------------------------
bulk_files <- c(
  GSE13355 = "data/feasibility/deg_GSE13355_lesion_vs_nonlesion.csv",
  GSE30999 = "data/feasibility/deg_GSE30999_lesion_vs_nonlesion.csv",
  GSE14905 = "data/feasibility/deg_GSE14905_lesion_vs_nonlesion.csv"
)
bulk <- lapply(bulk_files, function(f) {
  d <- read.csv(f, check.names = FALSE)
  d$gene <- toupper(trimws(d$gene))
  d <- d[!grepl("TOTALSEQ|^AHH[0-9]+-", d$gene), ]
  d <- d[!is.na(d$gene) & d$gene != "" & !is.na(d$logFC) & !is.na(d$adj.P.Val), ]
  d <- d[!duplicated(d$gene), ]
  d
})
stopifnot(all(c("gene","logFC","adj.P.Val") %in% colnames(bulk[[1]])))

bulk_sig <- lapply(bulk, function(d) d[d$adj.P.Val < 0.05 & abs(d$logFC) >= 0.5, ])
cat("\nBulk significant genes (adj.P<0.05, |logFC|>=0.5):\n")
print(sapply(bulk_sig, nrow))

intersection_long <- list()
summary_rows <- list()
for (nm in names(de_results)) {
  tt <- de_results[[nm]]$tt
  tt$gene <- toupper(tt$gene)
  # Candidate universe: 3/3 direction consistent and median |log2FC| >= 0.5.
  cand <- tt[tt$direction_consistent_3of3 & abs(tt$median_log2FC) >= 0.5 &
               !grepl("TOTALSEQ|^AHH[0-9]+-", toupper(tt$gene)), ]
  for (bn in names(bulk)) {
    b <- bulk[[bn]][, c("gene","logFC","adj.P.Val")]
    m <- merge(cand[, c("gene","median_log2FC","min_abs_log2FC","n_up","n_down","logFC","adj.P.Val","mean_logCPM")],
               b, by = "gene", suffixes = c("_sc","_bulk"))
    m$same_direction <- sign(m$median_log2FC) == sign(m$logFC_bulk)
    m$bulk_significant <- m$adj.P.Val_bulk < 0.05 & abs(m$logFC_bulk) >= 0.5
    m$bulk_sig_same_direction <- m$bulk_significant & m$same_direction
    m$analysis <- nm
    m$bulk_cohort <- bn
    intersection_long[[paste(nm, bn, sep = "__")]] <- m
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      analysis = nm,
      bulk_cohort = bn,
      n_sc_3of3_absFC_ge_0.5 = nrow(cand),
      n_overlap_tested = nrow(m),
      n_bulk_sig = sum(m$bulk_significant, na.rm = TRUE),
      n_bulk_sig_same_direction = sum(m$bulk_sig_same_direction, na.rm = TRUE),
      pct_same_direction_among_bulk_sig = ifelse(sum(m$bulk_significant, na.rm = TRUE) > 0,
        100 * sum(m$bulk_sig_same_direction, na.rm = TRUE) / sum(m$bulk_significant, na.rm = TRUE), NA_real_),
      stringsAsFactors = FALSE
    )
  }
}
intersection_long <- do.call(rbind, intersection_long)
bulk_summary <- do.call(rbind, summary_rows)
write.csv(intersection_long, file.path(out, "KC_bulk_intersection_long.csv"), row.names = FALSE)
write.csv(bulk_summary, file.path(out, "KC_bulk_intersection_summary.csv"), row.names = FALSE)

# Consensus candidate table: require same-direction significant evidence in >=2 of 3 bulk cohorts.
cand_rows <- list()
for (nm in names(de_results)) {
  tt <- de_results[[nm]]$tt
  tt$gene <- toupper(tt$gene)
  cand <- tt[tt$direction_consistent_3of3 & abs(tt$median_log2FC) >= 0.5 &
               !grepl("TOTALSEQ|^AHH[0-9]+-", toupper(tt$gene)), ]
  if (nrow(cand) == 0) next
  for (g in cand$gene) {
    sub <- intersection_long[intersection_long$analysis == nm & intersection_long$gene == g, ]
    n_same <- sum(sub$bulk_sig_same_direction, na.rm = TRUE)
    n_sig <- sum(sub$bulk_significant, na.rm = TRUE)
    cohorts <- paste(sub$bulk_cohort[sub$bulk_sig_same_direction], collapse = ";")
    row <- cand[cand$gene == g, ][1, ]
    cand_rows[[length(cand_rows) + 1]] <- data.frame(
      analysis = nm,
      gene = g,
      median_log2FC = row$median_log2FC,
      min_abs_log2FC = row$min_abs_log2FC,
      n_up = row$n_up,
      n_down = row$n_down,
      limma_logFC = row$logFC,
      limma_adjP = row$adj.P.Val,
      paired_t = row$paired_t,
      paired_adjP = row$paired_adjP,
      mean_logCPM = row$mean_logCPM,
      n_bulk_sig = n_sig,
      n_bulk_sig_same_direction = n_same,
      bulk_cohorts_same_direction = cohorts,
      bulk_consensus_ge2 = n_same >= 2,
      composition_confounded = row$composition_confounded,
      stringsAsFactors = FALSE
    )
  }
}
candidates <- do.call(rbind, cand_rows)
write.csv(candidates, file.path(out, "KC_candidate_genes.csv"), row.names = FALSE)

core <- candidates[candidates$bulk_consensus_ge2 & !candidates$composition_confounded, ]
core <- core[order(-core$n_bulk_sig_same_direction, -abs(core$median_log2FC)), ]
write.csv(core, file.path(out, "KC_candidate_genes_state_specific_core.csv"), row.names = FALSE)

cat("\nBulk intersection summary:\n"); print(bulk_summary)
cat("\nState-specific consensus candidates (>=2 bulk cohorts, same direction):", nrow(core), "\n")
if (nrow(core) > 0) print(head(core, 30))

# ---------------------------------------------------------------------------
# 4. Figures
# ---------------------------------------------------------------------------
# Volcano panels: all KC + eligible state-specific comparisons.
de_plot <- do.call(rbind, lapply(names(de_results), function(nm) {
  d <- de_results[[nm]]$tt
  d$analysis <- nm
  d
}))
de_plot$analysis <- factor(de_plot$analysis, levels = c("All_KC_compartment", eligible_states))
de_plot$dir_class <- ifelse(de_plot$direction_consistent_3of3 & abs(de_plot$median_log2FC) >= 0.5,
                            "3/3 consistent, |median FC| >= 0.5", "other")
de_plot$neglog10 <- -log10(pmax(de_plot$adj.P.Val, 1e-300))

p_volcano <- ggplot(de_plot, aes(x = logFC, y = neglog10, colour = dir_class)) +
  geom_point(size = 0.55, alpha = 0.7) +
  scale_colour_manual(values = c("other" = "grey72", "3/3 consistent, |median FC| >= 0.5" = "#C0392B")) +
  facet_wrap(~analysis, scales = "free", ncol = 2) +
  labs(x = "limma log2 fold-change (lesion vs nonlesion)", y = "-log10 adjusted P",
       colour = "Direction rule",
       title = "KC pseudobulk differential expression",
       subtitle = "Patient is a blocking factor; n=3 paired patients; exploratory effect-size ranking") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(fig, "26_KC_pseudobulk_DE_volcano.pdf"), p_volcano, width = 10, height = 8)
png(file.path(fig, "26_KC_pseudobulk_DE_volcano.png"), width = 1500, height = 1200, res = 150, type = "cairo")
print(p_volcano); dev.off()

# Bulk concordance tile plot.
bulk_summary$analysis <- factor(bulk_summary$analysis, levels = c("All_KC_compartment", eligible_states))
p_bulk <- ggplot(bulk_summary, aes(x = bulk_cohort, y = analysis, fill = n_bulk_sig_same_direction)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = paste0(n_bulk_sig_same_direction, "/", n_bulk_sig)), size = 3.2) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08519C") +
  labs(x = "Bulk cohort", y = NULL, fill = "Same-direction\nsignificant genes",
       title = "Single-cell KC candidates validated in bulk cohorts",
       subtitle = "Candidate universe: 3/3 direction-consistent, |median log2FC| >= 0.5; bulk adj.P < 0.05 and |logFC| >= 0.5") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 25, hjust = 1))
ggsave(file.path(fig, "27_KC_bulk_concordance.pdf"), p_bulk, width = 9, height = 4.8)
png(file.path(fig, "27_KC_bulk_concordance.png"), width = 1350, height = 720, res = 150, type = "cairo")
print(p_bulk); dev.off()

# Candidate heatmap: top state-specific genes across patients and bulk cohorts.
top_core <- head(core, 30)
if (nrow(top_core) > 0) {
  heat_rows <- list()
  for (i in seq_len(nrow(top_core))) {
    r <- top_core[i, ]
    d <- de_results[[r$analysis]]
    row_match <- match(toupper(r$gene), toupper(rownames(d$fc)))
    if (is.na(row_match)) next
    fc <- d$fc[row_match, , drop = FALSE]
    for (p in patients) {
      heat_rows[[length(heat_rows) + 1]] <- data.frame(
        gene = r$gene, analysis = r$analysis, source = p,
        log2FC = fc[1, p], stringsAsFactors = FALSE
      )
    }
    for (bn in names(bulk)) {
      b <- bulk[[bn]]
      z <- b$logFC[b$gene == r$gene]
      if (length(z) == 1) {
        heat_rows[[length(heat_rows) + 1]] <- data.frame(
          gene = r$gene, analysis = r$analysis, source = bn,
          log2FC = z, stringsAsFactors = FALSE
        )
      }
    }
  }
  heat <- do.call(rbind, heat_rows)
  heat$row_label <- paste0(heat$gene, " [", sub("^KC_", "", heat$analysis), "]")
  label_order <- unique(heat$row_label[order(match(heat$gene, top_core$gene))])
  heat$row_label <- factor(heat$row_label, levels = rev(label_order))
  heat$source <- factor(heat$source, levels = c("P1","P2","P3","GSE13355","GSE30999","GSE14905"))
  p_heat <- ggplot(heat, aes(x = source, y = row_label, fill = log2FC)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "log2FC",
         title = "State-specific KC candidate genes",
         subtitle = "Patient-level pseudobulk log2FC and bulk cohort logFC; only genes with >=2 same-direction bulk validations") +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1))
  ggsave(file.path(fig, "28_KC_candidate_heatmap.pdf"), p_heat, width = 10, height = max(5, 0.35 * nrow(top_core) + 2))
  png(file.path(fig, "28_KC_candidate_heatmap.png"), width = 1500,
      height = max(750, as.integer(150 * (max(5, 0.35 * nrow(top_core) + 2)))), res = 150, type = "cairo")
  print(p_heat); dev.off()
}

# ---------------------------------------------------------------------------
# 5. Flags and session info
# ---------------------------------------------------------------------------
flags <- data.frame(
  flag = c(
    "kc_state_composition_is_primary",
    "state_specific_de_limited",
    "all_kc_pseudobulk_composition_confounded",
    "three_patients_no_population_inference",
    "bulk_threshold",
    "bulk_intersection_not_causal",
    "low_quality_cluster19_excluded"
  ),
  detail = c(
    "KC states are strongly condition-associated; composition is the primary KC finding.",
    paste0("State-specific pseudobulk DE was restricted to states with >=20 cells in both conditions in every patient: ",
           paste(eligible_states, collapse = ", "), "."),
    "All-KC pseudobulk mixes cell-state composition with cell-intrinsic expression; do not call it cell-intrinsic DE.",
    "Only 3 paired patients; report direction consistency and effect sizes, not population-level P values as proof.",
    "Bulk DEG: adj.P.Val < 0.05 and |logFC| >= 0.5.",
    "Bulk intersection supports tissue-level relevance, not causality or a specific cellular origin.",
    "Cluster 19 (798 low-feature/high-MT cells, almost all nonlesional) was excluded before biological analysis."
  ),
  stringsAsFactors = FALSE
)
write.csv(flags, file.path(out, "KC_analysis_flags.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_KC_analysis.txt"))
cat("\nDONE 21 KC analysis\n")

