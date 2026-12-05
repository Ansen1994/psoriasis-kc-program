# 51_old_kc_integrated_external_audit_exact_v13.R
# Re-evaluate the locked 30-gene KC score in three independent paired cohorts.
# This script does not alter manuscript or submission files.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(edgeR)
  library(pROC)
})

root <- "."
raw_dir <- file.path(root, "sources", "raw")
out_dir <- file.path(root, "data", "integrated_validation", "step2_leave_one_gene_exact_v13_2026-11-30")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

signature_file <- file.path(root, "data", "signature", "KC_proliferating_signature.csv")
signature <- read.csv(signature_file, check.names = FALSE)
signature$gene <- trimws(signature$gene)
signature$direction <- tolower(trimws(signature$direction))
stopifnot(
  nrow(signature) == 30L,
  sum(signature$direction == "up") == 15L,
  sum(signature$direction == "down") == 15L,
  !anyDuplicated(signature$gene)
)

signature_genes <- signature$gene
up_all <- signature$gene[signature$direction == "up"]
down_all <- signature$gene[signature$direction == "down"]

clean_symbol <- function(x) {
  x <- sub(" ?///.*$", "", as.character(x))
  toupper(trimws(x))
}

read_series <- function(accession) {
  getGEO(
    filename = file.path(raw_dir, accession, paste0(accession, "_series_matrix.txt.gz")),
    GSEMatrix = TRUE,
    getGPL = FALSE
  )
}

read_platform_map <- function(path) {
  gpl <- getGEO(filename = path, GSEMatrix = FALSE)
  annotation <- Table(gpl)
  symbol_column <- intersect(c("Gene symbol", "Gene Symbol"), names(annotation))
  if (length(symbol_column) != 1L) stop("Could not identify gene-symbol column: ", path)
  result <- data.frame(
    probe = trimws(as.character(annotation[["ID"]])),
    gene = clean_symbol(annotation[[symbol_column]]),
    stringsAsFactors = FALSE
  )
  result <- result[
    !is.na(result$probe) & result$probe != "" &
      !is.na(result$gene) & result$gene != "" & !grepl("^---", result$gene),
    ,
    drop = FALSE
  ]
  result[!duplicated(result$probe), , drop = FALSE]
}

collapse_probes_to_genes <- function(expression_matrix, probe_map, accession, transform) {
  expression_matrix <- as.matrix(expression_matrix)
  storage.mode(expression_matrix) <- "numeric"
  if (transform == "log2_floor_1") {
    expression_matrix <- log2(pmax(expression_matrix, 1))
  } else if (transform != "none") {
    stop("Unknown transform: ", transform)
  }

  candidate_map <- probe_map[probe_map$probe %in% rownames(expression_matrix), , drop = FALSE]
  if (!nrow(candidate_map)) stop("No platform probes matched expression rows for ", accession)
  candidate_map$probe_mean <- rowMeans(
    expression_matrix[candidate_map$probe, , drop = FALSE],
    na.rm = TRUE
  )
  candidate_map <- candidate_map[order(candidate_map$gene, -candidate_map$probe_mean), , drop = FALSE]
  candidate_map$probe_rank_for_gene <- ave(
    seq_len(nrow(candidate_map)),
    candidate_map$gene,
    FUN = seq_along
  )
  candidate_map$retained <- candidate_map$probe_rank_for_gene == 1L

  retained <- candidate_map[candidate_map$retained, , drop = FALSE]
  collapsed <- expression_matrix[retained$probe, , drop = FALSE]
  rownames(collapsed) <- retained$gene
  keep <- rowMeans(is.na(collapsed)) < 0.2
  collapsed <- collapsed[keep, , drop = FALSE]
  retained <- retained[keep, , drop = FALSE]

  list(
    expression = collapsed,
    probe_map = candidate_map,
    retained = retained,
    transform = transform,
    accession = accession
  )
}

fit_frozen_reference <- function(expression_matrix, genes) {
  present <- intersect(genes, rownames(expression_matrix))
  values <- expression_matrix[present, , drop = FALSE]
  mu <- rowMeans(values, na.rm = TRUE)
  sigma <- apply(values, 1, sd, na.rm = TRUE)
  sigma[!is.finite(sigma) | sigma == 0] <- 1
  data.frame(gene = present, reference_mean = as.numeric(mu),
             reference_sd = as.numeric(sigma), stringsAsFactors = FALSE)
}

select_directional_genes <- function(up, down, available) {
  list(up = intersect(up, available), down = intersect(down, available))
}

frozen_score <- function(expression_matrix, reference, up, down) {
  selected <- select_directional_genes(up, down, rownames(expression_matrix))
  genes <- intersect(unique(c(selected$up, selected$down)), reference$gene)
  selected <- select_directional_genes(up, down, genes)
  stats <- reference[match(genes, reference$gene), , drop = FALSE]
  values <- expression_matrix[genes, , drop = FALSE]
  z <- sweep(values, 1, stats$reference_mean, "-")
  z <- sweep(z, 1, stats$reference_sd, "/")
  score <- colMeans(z[selected$up, , drop = FALSE], na.rm = TRUE) -
    colMeans(z[selected$down, , drop = FALSE], na.rm = TRUE)
  score <- as.numeric(score)
  names(score) <- colnames(expression_matrix)
  list(score = score, up = selected$up, down = selected$down)
}

cohort_score <- function(expression_matrix, up, down) {
  selected <- select_directional_genes(up, down, rownames(expression_matrix))
  genes <- unique(c(selected$up, selected$down))
  values <- expression_matrix[genes, , drop = FALSE]
  mu <- rowMeans(values, na.rm = TRUE)
  sigma <- apply(values, 1, sd, na.rm = TRUE)
  sigma[!is.finite(sigma) | sigma == 0] <- 1
  z <- sweep(values, 1, mu, "-")
  z <- sweep(z, 1, sigma, "/")
  score <- colMeans(z[selected$up, , drop = FALSE], na.rm = TRUE) -
    colMeans(z[selected$down, , drop = FALSE], na.rm = TRUE)
  score <- as.numeric(score)
  names(score) <- colnames(expression_matrix)
  list(score = score, up = selected$up, down = selected$down)
}

paired_table <- function(metadata) {
  metadata <- metadata[metadata$label %in% c(0L, 1L) & is.finite(metadata$score), , drop = FALSE]
  lesion <- metadata[metadata$label == 1L, c("pair_id", "score"), drop = FALSE]
  nonlesion <- metadata[metadata$label == 0L, c("pair_id", "score"), drop = FALSE]
  names(lesion) <- c("pair_id", "score_lesion")
  names(nonlesion) <- c("pair_id", "score_nonlesion")
  paired <- merge(lesion, nonlesion, by = "pair_id", all = FALSE)
  paired$delta <- paired$score_lesion - paired$score_nonlesion
  paired
}

evaluate_score <- function(cohort, method, metadata, score_object) {
  score_values <- score_object$score
  metadata$score <- as.numeric(score_values[match(metadata$sample_id, names(score_values))])
  paired <- paired_table(metadata)
  if (nrow(paired) < 2L) stop("Too few complete score pairs for ", cohort, "/", method)

  labels <- metadata$label[metadata$label %in% c(0L, 1L)]
  predictors <- metadata$score[metadata$label %in% c(0L, 1L)]
  roc_object <- roc(
    response = labels,
    predictor = predictors,
    levels = c(0L, 1L),
    direction = "<",
    quiet = TRUE
  )
  ci <- as.numeric(ci.auc(roc_object, method = "delong"))
  paired_test <- wilcox.test(paired$delta, mu = 0, exact = TRUE, correct = TRUE)
  sd_delta <- sd(paired$delta)

  summary <- data.frame(
    cohort = cohort,
    score_method = method,
    n_samples = nrow(metadata),
    n_lesional = sum(metadata$label == 1L),
    n_nonlesional = sum(metadata$label == 0L),
    n_pairs = nrow(paired),
    n_up_used = length(score_object$up),
    n_down_used = length(score_object$down),
    n_genes_used = length(unique(c(score_object$up, score_object$down))),
    auc = as.numeric(auc(roc_object)),
    auc_ci_low = ci[1],
    auc_ci_high = ci[3],
    median_paired_delta = median(paired$delta),
    mean_paired_delta = mean(paired$delta),
    paired_wilcox_p = paired_test$p.value,
    n_pairs_positive = sum(paired$delta > 0),
    paired_direction_pct = 100 * mean(paired$delta > 0),
    paired_dz = if (is.finite(sd_delta) && sd_delta > 0) mean(paired$delta) / sd_delta else NA_real_,
    stringsAsFactors = FALSE
  )
  list(summary = summary, paired = paired, roc = roc_object,
       score_object = score_object)
}

cat("Loading platform annotations and Affymetrix cohorts...\n")
gpl570 <- read_platform_map(file.path(raw_dir, "GPL570", "GPL570.annot.gz"))
gpl96 <- read_platform_map(file.path(raw_dir, "GPL96", "GPL96_full.txt"))

gse13355 <- collapse_probes_to_genes(
  exprs(read_series("GSE13355")), gpl570, "GSE13355", "none"
)
gse41664 <- collapse_probes_to_genes(
  exprs(read_series("GSE41664")), gpl570, "GSE41664", "log2_floor_1"
)
gse6710 <- collapse_probes_to_genes(
  exprs(read_series("GSE6710")), gpl96, "GSE6710", "log2_floor_1"
)

reference <- fit_frozen_reference(gse13355$expression, signature_genes)
write.csv(reference, file.path(out_dir, "frozen_GSE13355_reference_parameters.csv"), row.names = FALSE)

metadata41664 <- read.csv(
  file.path(root, "data", "benchmark", "score_stage", "GSE41664", "sample_metadata_and_scores.csv"),
  check.names = FALSE
)
metadata41664 <- metadata41664[metadata41664$analysis_role %in% c("D2_lesional", "D2_nonlesional"), , drop = FALSE]
metadata41664$label <- ifelse(metadata41664$tissue == "lesional", 1L, 0L)
metadata41664$sample_id <- metadata41664$gsm
stopifnot(
  all(metadata41664$gsm %in% colnames(gse41664$expression)),
  !anyNA(metadata41664$gsm),
  !anyDuplicated(metadata41664$pair_id[metadata41664$label == 1L])
)
gse41664$expression <- gse41664$expression[, metadata41664$gsm, drop = FALSE]

metadata6710 <- read.csv(
  file.path(root, "data", "benchmark", "score_stage", "GSE6710", "sample_metadata_and_scores.csv"),
  check.names = FALSE
)
metadata6710 <- metadata6710[metadata6710$analysis_role %in% c("D2_lesional", "D2_nonlesional"), , drop = FALSE]
metadata6710$label <- ifelse(metadata6710$tissue == "lesional", 1L, 0L)
metadata6710$sample_id <- metadata6710$gsm
stopifnot(
  all(metadata6710$gsm %in% colnames(gse6710$expression)),
  !anyNA(metadata6710$gsm),
  !anyDuplicated(metadata6710$pair_id[metadata6710$label == 1L])
)
gse6710$expression <- gse6710$expression[, metadata6710$gsm, drop = FALSE]

cat("Loading and normalizing GSE154200 RNA-seq counts...\n")
count_path <- file.path(raw_dir, "GSE154200", "GSE154200_countMat.txt.gz")
count_table <- read.delim(
  gzfile(count_path),
  row.names = NULL,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
gene_ids <- toupper(trimws(as.character(count_table[[1]])))
counts <- as.matrix(count_table[, -1, drop = FALSE])
storage.mode(counts) <- "numeric"
rownames(counts) <- gene_ids
keep_rows <- !is.na(gene_ids) & gene_ids != ""
counts <- counts[keep_rows, , drop = FALSE]
gene_ids <- gene_ids[keep_rows]
if (anyDuplicated(gene_ids)) {
  counts <- rowsum(counts, group = gene_ids, reorder = FALSE)
}
dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge, method = "TMM")
logcpm <- cpm(dge, log = TRUE, prior.count = 2)
rownames(logcpm) <- toupper(trimws(rownames(logcpm)))

metadata154200 <- read.csv(
  file.path(root, "data", "benchmark", "score_stage_independent", "GSE154200", "D2_sample_metadata.csv"),
  check.names = FALSE
)
metadata154200$gsm <- as.character(metadata154200$gsm)
metadata154200$sample_title <- as.character(metadata154200$title)
metadata154200$label <- as.integer(metadata154200$label)
if (!all(metadata154200$title %in% colnames(logcpm))) {
  stop("GSE154200 metadata titles do not all match count-matrix columns")
}
logcpm <- logcpm[, metadata154200$title, drop = FALSE]
metadata154200$sample_id <- metadata154200$title

cohort_datasets <- list(
  GSE41664 = gse41664,
  GSE6710 = gse6710,
  GSE154200 = list(
    expression = logcpm,
    transform = "edgeR_TMM_logCPM_prior_2",
    accession = "GSE154200"
  )
)

metadata_by_cohort <- list(
  GSE41664 = metadata41664,
  GSE6710 = metadata6710,
  GSE154200 = metadata154200
)

cat("Scoring cohorts...\n")
results <- list()
results[["GSE41664_frozen_reference"]] <- {
  fit <- frozen_score(gse41664$expression, reference, up_all, down_all)
  evaluation <- evaluate_score("GSE41664", "frozen_reference_primary", metadata41664, fit)
  evaluation$summary$score_transform <- "log2(pmax(intensity, 1)); GSE13355 frozen means/SDs"
  evaluation
}
results[["GSE41664_cohort_z"]] <- {
  fit <- cohort_score(gse41664$expression, up_all, down_all)
  evaluation <- evaluate_score("GSE41664", "cohort_z_sensitivity", metadata41664, fit)
  evaluation$summary$score_transform <- "log2(pmax(intensity, 1)); cohort gene-wise z"
  evaluation
}
results[["GSE6710_cohort_z"]] <- {
  fit <- cohort_score(gse6710$expression, up_all, down_all)
  evaluation <- evaluate_score("GSE6710", "cohort_z_primary", metadata6710, fit)
  evaluation$summary$score_transform <- "log2(pmax(intensity, 1)); cohort gene-wise z"
  evaluation
}
results[["GSE6710_frozen_reference"]] <- {
  fit <- frozen_score(gse6710$expression, reference, up_all, down_all)
  evaluation <- evaluate_score("GSE6710", "frozen_reference_sensitivity", metadata6710, fit)
  evaluation$summary$score_transform <- "log2(pmax(intensity, 1)); GSE13355 frozen means/SDs"
  evaluation
}
results[["GSE154200_cohort_z"]] <- {
  fit <- cohort_score(logcpm, up_all, down_all)
  evaluation <- evaluate_score("GSE154200", "cohort_z_primary", metadata154200, fit)
  evaluation$summary$score_transform <- "edgeR TMM log-CPM prior.count=2; cohort gene-wise z"
  evaluation
}

score_summary <- do.call(rbind, lapply(results, `[[`, "summary"))
write.csv(score_summary, file.path(out_dir, "cohort_score_summary.csv"), row.names = FALSE)

paired_output <- do.call(rbind, lapply(names(results), function(result_name) {
  paired <- results[[result_name]]$paired
  paired$cohort <- results[[result_name]]$summary$cohort
  paired$score_method <- results[[result_name]]$summary$score_method
  paired[, c("cohort", "score_method", "pair_id", "score_lesion",
             "score_nonlesion", "delta")]
}))
write.csv(paired_output, file.path(out_dir, "paired_patient_scores.csv"), row.names = FALSE)

coverage_rows <- lapply(names(cohort_datasets), function(cohort) {
  dataset <- cohort_datasets[[cohort]]
  expression_genes <- rownames(dataset$expression)
  if (cohort == "GSE154200") {
    data.frame(
      cohort = cohort,
      gene = signature_genes,
      direction = signature$direction[match(signature_genes, signature$gene)],
      present = signature_genes %in% expression_genes,
      n_mapped_probes = ifelse(signature_genes %in% expression_genes, 1L, 0L),
      probe_used = ifelse(signature_genes %in% expression_genes, signature_genes, NA_character_),
      stringsAsFactors = FALSE
    )
  } else {
    retained <- dataset$retained
    do.call(rbind, lapply(signature_genes, function(gene) {
      gene_rows <- retained[retained$gene == gene, , drop = FALSE]
      data.frame(
        cohort = cohort,
        gene = gene,
        direction = signature$direction[match(gene, signature$gene)],
        present = nrow(gene_rows) == 1L,
        n_mapped_probes = nrow(dataset$probe_map[dataset$probe_map$gene == gene, , drop = FALSE]),
        probe_used = if (nrow(gene_rows)) gene_rows$probe[1] else NA_character_,
        stringsAsFactors = FALSE
      )
    }))
  }
})
coverage <- do.call(rbind, coverage_rows)
coverage <- merge(
  coverage,
  reference[, c("gene", "reference_mean", "reference_sd")],
  by = "gene",
  all.x = TRUE,
  sort = FALSE
)
write.csv(coverage, file.path(out_dir, "gene_probe_coverage.csv"), row.names = FALSE)

cat("Running leave-one-gene-out and common-gene sensitivity analyses...\n")
common_genes <- Reduce(intersect, lapply(cohort_datasets, function(dataset) {
  intersect(signature_genes, rownames(dataset$expression))
}))
common_up <- intersect(up_all, common_genes)
common_down <- intersect(down_all, common_genes)

common_rows <- lapply(names(cohort_datasets), function(cohort) {
  dataset <- cohort_datasets[[cohort]]
  metadata <- metadata_by_cohort[[cohort]]
  method <- if (cohort == "GSE41664") "frozen_reference_primary" else "cohort_z_primary"
  fit <- if (cohort == "GSE41664") {
    frozen_score(dataset$expression, reference, common_up, common_down)
  } else {
    cohort_score(dataset$expression, common_up, common_down)
  }
  evaluation <- evaluate_score(cohort, "all_cohort_common_genes", metadata, fit)
  evaluation$summary$n_common_genes_total <- length(common_genes)
  evaluation$summary$score_transform <- if (cohort == "GSE41664") {
    "log2(pmax(intensity, 1)); GSE13355 frozen means/SDs"
  } else if (cohort == "GSE6710") {
    "log2(pmax(intensity, 1)); cohort gene-wise z"
  } else {
    "edgeR TMM log-CPM prior.count=2; cohort gene-wise z"
  }
  evaluation$summary
})
common_summary <- do.call(rbind, common_rows)
write.csv(common_summary, file.path(out_dir, "common_gene_sensitivity.csv"), row.names = FALSE)

loo_rows <- list()
loo_pair_audit <- list()
for (cohort in names(cohort_datasets)) {
  dataset <- cohort_datasets[[cohort]]
  metadata <- metadata_by_cohort[[cohort]]
  available <- intersect(signature_genes, rownames(dataset$expression))
  method <- if (cohort == "GSE41664") "frozen_reference_primary" else "cohort_z_primary"
  for (removed_gene in available) {
    use_genes <- setdiff(available, removed_gene)
    up_use <- intersect(up_all, use_genes)
    down_use <- intersect(down_all, use_genes)
    fit <- if (cohort == "GSE41664") {
      frozen_score(dataset$expression, reference, up_use, down_use)
    } else {
      cohort_score(dataset$expression, up_use, down_use)
    }
    evaluation <- evaluate_score(cohort, method, metadata, fit)
    audit_pairs <- evaluation$paired
    audit_pairs$cohort <- cohort
    audit_pairs$removed_gene <- removed_gene
    loo_pair_audit[[length(loo_pair_audit) + 1L]] <- audit_pairs[, c("cohort", "removed_gene", "pair_id", "delta"), drop = FALSE]
    loo_rows[[length(loo_rows) + 1L]] <- data.frame(
      cohort = cohort,
      score_method = method,
      removed_gene = removed_gene,
      removed_direction = signature$direction[match(removed_gene, signature$gene)],
      n_genes_used = evaluation$summary$n_genes_used,
      auc = evaluation$summary$auc,
      auc_ci_low = evaluation$summary$auc_ci_low,
      auc_ci_high = evaluation$summary$auc_ci_high,
      paired_wilcox_p = evaluation$summary$paired_wilcox_p,
      n_pairs_positive = evaluation$summary$n_pairs_positive,
      stringsAsFactors = FALSE
    )
  }
}
loo_summary <- do.call(rbind, loo_rows)
write.csv(loo_summary, file.path(out_dir, "missing_gene_sensitivity.csv"), row.names = FALSE)

loo_pair_audit <- do.call(rbind, loo_pair_audit)
write.csv(loo_pair_audit, file.path(out_dir, "leave_one_gene_patient_deltas.csv"), row.names = FALSE)
loo_pair_groups <- split(loo_pair_audit, interaction(loo_pair_audit$cohort, loo_pair_audit$removed_gene, drop = TRUE))
loo_qc <- do.call(rbind, lapply(loo_pair_groups, function(d) {
  nonzero_abs <- abs(d$delta[d$delta != 0])
  data.frame(
    cohort = d$cohort[1], removed_gene = d$removed_gene[1], n_pairs = nrow(d),
    n_positive = sum(d$delta > 0), n_negative = sum(d$delta < 0),
    n_zero_delta = sum(d$delta == 0), n_tied_absolute_ranks = sum(duplicated(nonzero_abs)),
    exact_wilcox_p = wilcox.test(d$delta, mu = 0, exact = TRUE, correct = TRUE)$p.value,
    stringsAsFactors = FALSE
  )
}))
write.csv(loo_qc, file.path(out_dir, "leave_one_gene_exact_qc.csv"), row.names = FALSE)

hash_algorithm <- if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5"
hash_file <- function(path) {
  if (hash_algorithm == "sha256") {
    as.character(digest::digest(file = path, algo = "sha256"))
  } else {
    unname(tools::md5sum(path))
  }
}

manifest <- data.frame(
  item = c(
    "run_status", "analysis_version", "wilcox_method", "signature_genes", "signature_up", "signature_down",
    "primary_GSE41664", "primary_GSE6710", "primary_GSE154200",
    "GSE41664_transform", "GSE6710_transform", "GSE154200_transform",
    "paired_endpoint", "signature_file", "signature_hash_algorithm",
    "signature_hash", "GEOquery_version", "edgeR_version", "pROC_version"
  ),
  value = c(
    "completed", "step2_v3_exact_leave_one_gene", "two-sided exact Wilcoxon signed-rank test", "30", "15", "15",
    "frozen_reference_primary", "cohort_z_primary", "cohort_z_primary",
    "log2(pmax(intensity, 1)); GSE13355 frozen means/SDs",
    "log2(pmax(intensity, 1)); cohort gene-wise z",
    "edgeR TMM log-CPM(prior.count=2); cohort gene-wise z",
    "lesional minus non-lesional within patient",
    signature_file, hash_algorithm, hash_file(signature_file),
    as.character(packageVersion("GEOquery")),
    as.character(packageVersion("edgeR")),
    as.character(packageVersion("pROC"))
  ),
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(out_dir, "audit_run_manifest.csv"), row.names = FALSE)

session_lines <- capture.output({
  cat(R.version.string, "\n")
  print(sessionInfo())
})
writeLines(session_lines, file.path(out_dir, "audit_session_info.txt"), useBytes = TRUE)

cat("\nPrimary score summaries:\n")
print(score_summary[grepl("primary", score_summary$score_method), ], digits = 6)
cat("\nAll-cohort common genes:", length(common_genes), "\n")
cat("Common-gene AUCs:", paste(sprintf("%s=%.6f", common_summary$cohort, common_summary$auc), collapse = ", "), "\n")
cat("DONE 51 old KC integrated external audit\n")
