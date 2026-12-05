#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(edgeR))

root <- Sys.getenv("SKIN_LITERATURE_PROJECT_ROOT", unset = getwd())
if (root == "") root <- getwd()
root <- gsub("\\\\", "/", root)
count_file <- file.path(root, "sources/raw/GSE154200/GSE154200_countMat.txt.gz")
sample_file <- file.path(root, "data/benchmark/GSE154200_cohort_screening.csv")
registry_file <- file.path(root, "data/benchmark/signature_registry.csv")
out_dir <- file.path(root, "data/benchmark/score_stage_independent/GSE154200")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

baseline_defs <- data.frame(
  gene_set_id = c("KC", "Inflammatory", "IFN_gamma", "Proliferation"),
  file = c(
    "sources/raw/msigdb/c5.go.v2025.1.Hs.symbols.gmt",
    "sources/raw/msigdb/h.all.v2025.1.Hs.symbols.gmt",
    "sources/raw/msigdb/h.all.v2025.1.Hs.symbols.gmt",
    "sources/raw/msigdb/h.all.v2025.1.Hs.symbols.gmt"
  ),
  term = c(
    "GOBP_KERATINOCYTE_DIFFERENTIATION",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_E2F_TARGETS"
  ),
  stringsAsFactors = FALSE
)

read_gmt_term <- function(relative_path, term) {
  lines <- readLines(file.path(root, relative_path), warn = FALSE)
  hit <- lines[startsWith(lines, paste0(term, "\t"))]
  if (length(hit) != 1) stop("Expected exactly one GMT term: ", term)
  fields <- strsplit(hit, "\t", fixed = TRUE)[[1]]
  unique(fields[-(1:2)])
}

samples <- read.csv(sample_file, stringsAsFactors = FALSE, check.names = FALSE)
samples <- samples[samples$inclusion_status == "included_D2", , drop = FALSE]
if (nrow(samples) != 176) stop("Expected 176 included D2 samples, found ", nrow(samples))
if (any(samples$tissue != "lesional" & samples$tissue != "nonlesional")) stop("Unexpected tissue label")
if (any(samples$treatment != "no treatment")) stop("Unexpected treatment annotation")

samples <- samples[order(samples$patient_id, samples$tissue == "lesional"), , drop = FALSE]
patient_ids <- sort(unique(samples$patient_id))
if (length(patient_ids) != 88) stop("Expected 88 patients, found ", length(patient_ids))
pair_for_patient <- setNames(sprintf("GSE154200_D2_%03d", seq_along(patient_ids)), patient_ids)
samples$label <- ifelse(samples$tissue == "lesional", 1L, 0L)
samples$pair_id <- unname(pair_for_patient[match(as.character(samples$patient_id), names(pair_for_patient))])
if (anyNA(samples$pair_id)) stop("Failed to assign a pair_id to every included sample")

pair_counts <- table(samples$patient_id)
if (any(pair_counts != 2)) stop("Every included patient must contribute exactly two samples")
pair_shapes <- tapply(
  samples$tissue,
  samples$patient_id,
  function(values) paste(sort(values), collapse = ";")
)
if (any(pair_shapes != "lesional;nonlesional")) stop("Every included patient must have one lesion and one non-lesion sample")

meta_out <- samples[, c("gsm", "title", "patient_id", "tissue", "label", "pair_id", "treatment", "batch_id")]
write.csv(meta_out, file.path(out_dir, "D2_sample_metadata.csv"), row.names = FALSE, quote = TRUE)

counts_raw <- read.delim(
  gzfile(count_file),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)
missing_titles <- setdiff(samples$title, colnames(counts_raw))
if (length(missing_titles) > 0) stop("Selected sample titles missing from count matrix: ", paste(missing_titles, collapse = ", "))

gene_symbols <- trimws(counts_raw[[1]])
count_matrix <- as.matrix(counts_raw[, samples$title, drop = FALSE])
storage.mode(count_matrix) <- "double"
if (anyNA(count_matrix)) stop("Selected count matrix contains missing or non-numeric values")
if (any(count_matrix < 0)) stop("Selected count matrix contains negative counts")

valid_gene <- !is.na(gene_symbols) & gene_symbols != ""
gene_symbols <- gene_symbols[valid_gene]
count_matrix <- count_matrix[valid_gene, , drop = FALSE]
if (anyDuplicated(gene_symbols)) {
  count_matrix <- rowsum(count_matrix, group = gene_symbols, reorder = FALSE)
} else {
  rownames(count_matrix) <- gene_symbols
}

gene_total <- rowSums(count_matrix)
nonzero_gene <- gene_total > 0
count_matrix <- count_matrix[nonzero_gene, , drop = FALSE]
if (nrow(count_matrix) < 10000) stop("Suspiciously few non-zero genes after count filtering")

dge <- DGEList(counts = count_matrix, samples = meta_out)
dge <- calcNormFactors(dge, method = "TMM")
log_cpm <- cpm(dge, log = TRUE, prior.count = 2)
if (any(!is.finite(log_cpm))) stop("Non-finite values in TMM log-CPM matrix")

normalization <- data.frame(
  gsm = colnames(dge$counts),
  title = meta_out$title,
  patient_id = meta_out$patient_id,
  tissue = meta_out$tissue,
  pair_id = meta_out$pair_id,
  library_size = dge$samples$lib.size,
  norm_factor = dge$samples$norm.factors,
  effective_library_size = dge$samples$lib.size * dge$samples$norm.factors,
  stringsAsFactors = FALSE
)
write.csv(normalization, file.path(out_dir, "TMM_normalization.csv"), row.names = FALSE, quote = TRUE)

registry <- read.csv(registry_file, stringsAsFactors = FALSE, check.names = FALSE)
registry <- registry[grepl("D2", registry$compatible_endpoints, fixed = TRUE), , drop = FALSE]
registry <- registry[!(registry$signature_id %in% c("HKG34", "Epidermal10")), , drop = FALSE]
registry <- registry[order(registry$signature_id), , drop = FALSE]
if (nrow(registry) != 8) stop("Expected 8 D2-compatible signatures, found ", nrow(registry))

baseline_genes <- setNames(lapply(seq_len(nrow(baseline_defs)), function(index) {
  read_gmt_term(baseline_defs$file[index], baseline_defs$term[index])
}), baseline_defs$gene_set_id)

coverage_rows <- list()
for (index in seq_len(nrow(registry))) {
  signature_id <- registry$signature_id[index]
  genes <- unique(trimws(strsplit(registry$genes[index], ";", fixed = TRUE)[[1]]))
  missing <- setdiff(genes, rownames(log_cpm))
  coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
    feature_type = "signature",
    feature_id = signature_id,
    genes_declared = length(genes),
    genes_used = length(intersect(genes, rownames(log_cpm))),
    coverage_percent = 100 * length(intersect(genes, rownames(log_cpm))) / length(genes),
    complete = ifelse(length(missing) == 0, "yes", "no"),
    missing_genes = paste(missing, collapse = ";"),
    stringsAsFactors = FALSE
  )
}
for (gene_set_id in names(baseline_genes)) {
  genes <- unique(baseline_genes[[gene_set_id]])
  missing <- setdiff(genes, rownames(log_cpm))
  coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
    feature_type = "baseline",
    feature_id = gene_set_id,
    genes_declared = length(genes),
    genes_used = length(intersect(genes, rownames(log_cpm))),
    coverage_percent = 100 * length(intersect(genes, rownames(log_cpm))) / length(genes),
    complete = ifelse(length(missing) == 0, "yes", "no"),
    missing_genes = paste(missing, collapse = ";"),
    stringsAsFactors = FALSE
  )
}
coverage <- do.call(rbind, coverage_rows)
write.csv(coverage, file.path(out_dir, "gene_coverage.csv"), row.names = FALSE, quote = TRUE)

target_genes <- unique(c(
  unlist(lapply(seq_len(nrow(registry)), function(index) {
    trimws(strsplit(registry$genes[index], ";", fixed = TRUE)[[1]])
  })),
  unlist(baseline_genes, use.names = FALSE)
))
target_genes <- intersect(target_genes, rownames(log_cpm))
if (length(target_genes) < 300) stop("Suspiciously few target genes present in log-CPM matrix")

target_expression <- data.frame(
  gene = target_genes,
  log_cpm[target_genes, , drop = FALSE],
  check.names = FALSE,
  stringsAsFactors = FALSE
)
write.csv(target_expression, file.path(out_dir, "target_gene_logcpm.csv"), row.names = FALSE, quote = TRUE)

unaggregated_rows <- length(gene_symbols)
aggregated_rows <- nrow(dge$counts)
filtered_rows <- sum(!nonzero_gene)
summary_lines <- c(
  "parameter,value",
  paste0("included_samples,", ncol(log_cpm)),
  paste0("included_pairs,", length(patient_ids)),
  paste0("raw_gene_rows,", nrow(counts_raw)),
  paste0("valid_named_gene_rows,", unaggregated_rows),
  paste0("duplicate_symbol_rows_removed_by_sum,", unaggregated_rows - aggregated_rows),
  paste0("all_zero_genes_removed,", filtered_rows),
  paste0("normalized_genes,", nrow(log_cpm)),
  paste0("target_genes_written,", length(target_genes)),
  "normalization,edgeR_TMM",
  "expression_transform,logCPM_prior_count_2",
  "duplicate_gene_rule,sum_raw_counts_by_gene_symbol",
  "pre_gene_filter,row_sum_counts_gt_0",
  "gene_filter_after_normalization,none"
)
writeLines(summary_lines, file.path(out_dir, "preprocessing_summary.csv"), useBytes = TRUE)

cat(paste(summary_lines, collapse = "\n"), "\n")
