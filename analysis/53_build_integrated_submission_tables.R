# 53_build_integrated_submission_tables.R
# Rebuild corrected holdout tables and add the frozen three-cohort audit tables.

options(stringsAsFactors = FALSE)

package_tables <- file.path(
  'artifacts', 'submission', 'Integrated_KC_2026-11-19',
  '03_Supplementary', 'Tables'
)
dir.create(package_tables, recursive = TRUE, showWarnings = FALSE)

copy_table <- function(source, target) {
  stopifnot(file.exists(source))
  if (!file.copy(source, target, overwrite = TRUE)) {
    stop('Failed to copy ', source, ' to ', target)
  }
}

# Replace legacy holdout and treatment summaries with the corrected frozen files.
copy_table(
  'data/signature/GSE14905_holdout_metrics.csv',
  file.path(package_tables, 'TableS4_GSE14905_holdout_metrics.csv')
)
copy_table(
  'data/signature/GSE14905_holdout_paired_test.csv',
  file.path(package_tables, 'TableS5_GSE14905_paired_test.csv')
)
copy_table(
  'data/signature/GSE14905_signature_gene_concordance.csv',
  file.path(package_tables, 'TableS6_GSE14905_concordance.csv')
)
copy_table(
  'data/validation/GSE212476_paired_tests.csv',
  file.path(package_tables, 'TableS26_GSE212476_paired_tests.csv')
)

# Table S7 combines score-level robustness metrics with the 30-versus-26-gene test.
robustness <- read.csv('data/signature/signature_robustness_summary.csv',
                       check.names = FALSE)
gene_set_sensitivity <- read.csv(
  'data/signature/GSE14905_missing_gene_sensitivity.csv',
  check.names = FALSE
)

robustness_long <- data.frame(
  table_section = 'score_level_robustness',
  metric = names(robustness),
  value = vapply(robustness[1, , drop = FALSE], as.character, character(1)),
  check.names = FALSE,
  row.names = NULL
)

gene_set_long <- do.call(rbind, lapply(seq_len(nrow(gene_set_sensitivity)), function(i) {
  data.frame(
    table_section = '30_vs_26_gene_sensitivity',
    metric = paste(gene_set_sensitivity$score_set[i],
                   names(gene_set_sensitivity)[-1], sep = '.'),
    value = as.character(unlist(gene_set_sensitivity[i, -1],
                                use.names = FALSE)),
    check.names = FALSE,
    row.names = NULL
  )
}))

table_s7 <- rbind(robustness_long, gene_set_long)
write.csv(table_s7,
          file.path(package_tables, 'TableS7_signature_robustness.csv'),
          row.names = FALSE)

# Tables S30-S33: frozen three-cohort external audit.
score_summary <- read.csv('data/integrated_validation/cohort_score_summary.csv',
                          check.names = FALSE)
score_summary$analysis_role <- ifelse(
  grepl('primary', score_summary$score_method),
  'primary',
  'sensitivity'
)
score_summary <- score_summary[
  order(match(score_summary$cohort,
              c('GSE41664', 'GSE6710', 'GSE154200')),
        score_summary$analysis_role != 'primary'),
]
write.csv(score_summary,
          file.path(package_tables, 'TableS30_three_cohort_primary_results.csv'),
          row.names = FALSE)

paired <- read.csv('data/integrated_validation/paired_patient_scores.csv',
                   check.names = FALSE)
paired <- paired[grepl('primary', paired$score_method), , drop = FALSE]
paired <- paired[
  order(match(paired$cohort, c('GSE41664', 'GSE6710', 'GSE154200')),
        paired$pair_id),
]
write.csv(paired,
          file.path(package_tables, 'TableS31_three_cohort_patient_pairs.csv'),
          row.names = FALSE)

coverage <- read.csv('data/integrated_validation/gene_probe_coverage.csv',
                     check.names = FALSE)
write.csv(coverage,
          file.path(package_tables, 'TableS32_three_cohort_gene_coverage.csv'),
          row.names = FALSE)

leave_one_gene <- read.csv(
  'data/integrated_validation/missing_gene_sensitivity.csv',
  check.names = FALSE
)
leave_one_gene$sensitivity_type <- 'leave_one_gene'

common_genes <- read.csv(
  'data/integrated_validation/common_gene_sensitivity.csv',
  check.names = FALSE
)
common_genes$sensitivity_type <- 'all_cohort_common_genes'
common_genes$removed_gene <- NA_character_
common_genes$removed_direction <- NA_character_

all_columns <- union(names(leave_one_gene), names(common_genes))
for (column in setdiff(all_columns, names(leave_one_gene))) {
  leave_one_gene[[column]] <- NA
}
for (column in setdiff(all_columns, names(common_genes))) {
  common_genes[[column]] <- NA
}

gene_sensitivity <- rbind(
  leave_one_gene[, all_columns, drop = FALSE],
  common_genes[, all_columns, drop = FALSE]
)
gene_sensitivity <- gene_sensitivity[
  order(match(gene_sensitivity$cohort,
              c('GSE41664', 'GSE6710', 'GSE154200')),
        gene_sensitivity$sensitivity_type,
        gene_sensitivity$removed_gene,
        na.last = FALSE),
]
write.csv(gene_sensitivity,
          file.path(package_tables, 'TableS33_three_cohort_gene_sensitivity.csv'),
          row.names = FALSE)

expected <- c(
  'TableS30_three_cohort_primary_results.csv',
  'TableS31_three_cohort_patient_pairs.csv',
  'TableS32_three_cohort_gene_coverage.csv',
  'TableS33_three_cohort_gene_sensitivity.csv'
)
stopifnot(all(file.exists(file.path(package_tables, expected))))
stopifnot(nrow(paired) == 154L)
stopifnot(nrow(coverage) == 90L)
stopifnot(nrow(gene_sensitivity) == 89L)

cat('DONE 53 integrated submission tables\n')
