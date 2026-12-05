# 52_integrated_kc_patient_effect_audit.R
# Patient-level effect-size audit for the locked 30-gene KC program score (v13 exact-test revision).
# Uses only frozen paired-score outputs from the completed v4 evidence package.
# v13 change: two-sided exact Wilcoxon signed-rank tests for the four paired cohorts.

options(stringsAsFactors = FALSE)

root <- "."
out_dir <- file.path(root, "data", "integrated_validation", "step2_effect_audit_exact_v13_2026-11-30")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

inputs <- list(
  GSE14905 = file.path(root, "data", "signature", "GSE14905_holdout_paired_delta.csv"),
  additional = file.path(root, "data", "integrated_validation", "paired_patient_scores.csv"),
  GSE14905_summary = file.path(root, "data", "signature", "GSE14905_holdout_paired_test.csv"),
  additional_summary = file.path(root, "data", "integrated_validation", "cohort_score_summary.csv"),
  protocol = file.path(root, "docs", "integrated-kc-analysis-protocol-v1-2026-11-19.md")
)
stopifnot(all(vapply(inputs, file.exists, logical(1))))

bootstrap_reps <- 10000L
bootstrap_probs <- c(0.025, 0.975)

seed_by_cohort <- c(
  GSE14905 = 2026111901L,
  GSE41664 = 2026111902L,
  GSE6710 = 2026111903L,
  GSE154200 = 2026111904L
)

hl_location <- function(x) {
  x <- as.numeric(x[is.finite(x)])
  n <- length(x)
  if (n == 0L) return(NA_real_)
  walsh <- outer(x, x, "+") / 2
  median(walsh[lower.tri(walsh, diag = TRUE)])
}

rank_biserial_paired <- function(x) {
  x <- as.numeric(x[is.finite(x)])
  x <- x[x != 0]
  if (!length(x)) return(NA_real_)
  signed_ranks <- sign(x) * rank(abs(x), ties.method = "average")
  sum(signed_ranks) / sum(abs(signed_ranks))
}

cohen_dz <- function(x) {
  x <- as.numeric(x[is.finite(x)])
  if (length(x) < 2L) return(NA_real_)
  s <- sd(x)
  if (!is.finite(s) || s == 0) return(NA_real_)
  mean(x) / s
}

bootstrap_ci <- function(x, fun, reps, seed) {
  set.seed(seed)
  n <- length(x)
  values <- replicate(reps, fun(sample(x, size = n, replace = TRUE)))
  q <- quantile(values, probs = bootstrap_probs, na.rm = TRUE, type = 7)
  c(low = as.numeric(q[1]), high = as.numeric(q[2]))
}

summarise_effect <- function(cohort, analysis_role, score_method, delta, source_file) {
  delta <- as.numeric(delta)
  stopifnot(length(delta) >= 2L, all(is.finite(delta)))
  seed <- unname(seed_by_cohort[[cohort]])
  if (is.null(seed)) stop("Missing fixed bootstrap seed for ", cohort)

  median_ci <- bootstrap_ci(delta, median, bootstrap_reps, seed)
  hl_ci <- bootstrap_ci(delta, hl_location, bootstrap_reps, seed + 10L)
  rb_ci <- bootstrap_ci(delta, rank_biserial_paired, bootstrap_reps, seed + 20L)
  dz_ci <- bootstrap_ci(delta, cohen_dz, bootstrap_reps, seed + 30L)
  wilcox <- wilcox.test(delta, mu = 0, exact = TRUE, correct = TRUE)

  data.frame(
    cohort = cohort,
    analysis_role = analysis_role,
    score_method = score_method,
    source_file = source_file,
    n_pairs = length(delta),
    n_positive = sum(delta > 0),
    n_negative = sum(delta < 0),
    n_zero = sum(delta == 0),
    expected_direction_pct = 100 * mean(delta > 0),
    median_delta = median(delta),
    median_delta_iqr_low = as.numeric(quantile(delta, 0.25, names = FALSE)),
    median_delta_iqr_high = as.numeric(quantile(delta, 0.75, names = FALSE)),
    median_delta_boot_ci_low = unname(median_ci["low"]),
    median_delta_boot_ci_high = unname(median_ci["high"]),
    hodges_lehmann_shift = hl_location(delta),
    hodges_lehmann_boot_ci_low = unname(hl_ci["low"]),
    hodges_lehmann_boot_ci_high = unname(hl_ci["high"]),
    rank_biserial = rank_biserial_paired(delta),
    rank_biserial_boot_ci_low = unname(rb_ci["low"]),
    rank_biserial_boot_ci_high = unname(rb_ci["high"]),
    cohen_dz = cohen_dz(delta),
    cohen_dz_boot_ci_low = unname(dz_ci["low"]),
    cohen_dz_boot_ci_high = unname(dz_ci["high"]),
    mean_delta = mean(delta),
    sd_delta = sd(delta),
    wilcox_p = wilcox$p.value,
    bootstrap_reps = bootstrap_reps,
    bootstrap_seed = seed,
    stringsAsFactors = FALSE
  )
}

holdout_path <- inputs$GSE14905
holdout <- read.csv(holdout_path, check.names = FALSE)
required_holdout <- c("subject", "nonlesion", "lesion", "delta")
stopifnot(all(required_holdout %in% names(holdout)), nrow(holdout) == 28L)
holdout_delta_checked <- holdout$lesion - holdout$nonlesion
stopifnot(max(abs(holdout_delta_checked - holdout$delta)) < 1e-10)

additional_path <- inputs$additional
additional <- read.csv(additional_path, check.names = FALSE)
required_additional <- c("cohort", "score_method", "pair_id", "score_lesion", "score_nonlesion", "delta")
stopifnot(all(required_additional %in% names(additional)))

primary_added <- additional[
  (additional$cohort == "GSE41664" & additional$score_method == "frozen_reference_primary") |
    (additional$cohort == "GSE6710" & additional$score_method == "cohort_z_primary") |
    (additional$cohort == "GSE154200" & additional$score_method == "cohort_z_primary"),
  ,
  drop = FALSE
]
stopifnot(
  nrow(primary_added) == 154L,
  !anyDuplicated(primary_added$pair_id),
  all(abs((primary_added$score_lesion - primary_added$score_nonlesion) - primary_added$delta) < 1e-10)
)

patient_rows <- rbind(
  data.frame(
    cohort = "GSE14905",
    analysis_role = "locked_holdout",
    score_method = "GSE13355_frozen_holdout",
    patient_id = paste0("GSE14905_", holdout$subject),
    score_lesional = holdout$lesion,
    score_nonlesional = holdout$nonlesion,
    delta = holdout$delta,
    direction = ifelse(holdout$delta > 0, "positive", ifelse(holdout$delta < 0, "negative", "zero")),
    source_pair_id = as.character(holdout$subject),
    source_file = "data/signature/GSE14905_holdout_paired_delta.csv",
    stringsAsFactors = FALSE
  ),
  data.frame(
    cohort = primary_added$cohort,
    analysis_role = ifelse(primary_added$cohort == "GSE41664", "external_frozen_reference",
                    ifelse(primary_added$cohort == "GSE6710", "external_cohort_internal",
                           "external_independent_rnaseq")),
    score_method = primary_added$score_method,
    patient_id = primary_added$pair_id,
    score_lesional = primary_added$score_lesion,
    score_nonlesional = primary_added$score_nonlesion,
    delta = primary_added$delta,
    direction = ifelse(primary_added$delta > 0, "positive", ifelse(primary_added$delta < 0, "negative", "zero")),
    source_pair_id = primary_added$pair_id,
    source_file = "data/integrated_validation/paired_patient_scores.csv",
    stringsAsFactors = FALSE
  )
)
patient_rows <- patient_rows[order(match(patient_rows$cohort, c("GSE14905", "GSE41664", "GSE6710", "GSE154200")), patient_rows$patient_id), ]
rownames(patient_rows) <- NULL
stopifnot(nrow(patient_rows) == 182L, !anyDuplicated(patient_rows$patient_id))

cohort_order <- c("GSE14905", "GSE41664", "GSE6710", "GSE154200")
effect_rows <- lapply(cohort_order, function(cohort) {
  rows <- patient_rows[patient_rows$cohort == cohort, , drop = FALSE]
  summarise_effect(
    cohort = cohort,
    analysis_role = unique(rows$analysis_role)[1],
    score_method = unique(rows$score_method)[1],
    delta = rows$delta,
    source_file = unique(rows$source_file)[1]
  )
})
effect_summary <- do.call(rbind, effect_rows)

old_additional <- read.csv(inputs$additional_summary, check.names = FALSE)
old_additional <- old_additional[
  (old_additional$cohort == "GSE41664" & old_additional$score_method == "frozen_reference_primary") |
    (old_additional$cohort == "GSE6710" & old_additional$score_method == "cohort_z_primary") |
    (old_additional$cohort == "GSE154200" & old_additional$score_method == "cohort_z_primary"),
  c("cohort", "n_pairs", "median_paired_delta", "paired_dz"),
  drop = FALSE
]
old_holdout <- read.csv(inputs$GSE14905_summary, check.names = FALSE)
old_holdout <- data.frame(
  cohort = "GSE14905",
  n_pairs = old_holdout$n_pairs,
  median_paired_delta = old_holdout$median_delta,
  paired_dz = NA_real_
)
old_effects <- rbind(old_holdout, old_additional)
crosscheck <- merge(
  effect_summary[, c("cohort", "n_pairs", "median_delta", "cohen_dz")],
  old_effects,
  by = "cohort",
  suffixes = c("_step2", "_existing"),
  sort = FALSE
)
crosscheck <- crosscheck[match(cohort_order, crosscheck$cohort), ]
crosscheck$pair_count_match <- crosscheck$n_pairs_step2 == crosscheck$n_pairs_existing
crosscheck$median_abs_diff <- abs(crosscheck$median_delta - crosscheck$median_paired_delta)
crosscheck$cohen_dz_abs_diff <- abs(crosscheck$cohen_dz - crosscheck$paired_dz)
crosscheck$median_match <- crosscheck$median_abs_diff < 1e-10
crosscheck$cohen_dz_match <- is.na(crosscheck$cohen_dz_abs_diff) | crosscheck$cohen_dz_abs_diff < 1e-10
stopifnot(
  all(crosscheck$pair_count_match),
  all(crosscheck$median_match),
  all(crosscheck$cohen_dz_match)
)

direction_summary <- data.frame(
  n_cohorts = length(cohort_order),
  n_pairs = nrow(patient_rows),
  n_positive = sum(patient_rows$delta > 0),
  n_negative = sum(patient_rows$delta < 0),
  n_zero = sum(patient_rows$delta == 0),
  expected_direction_pct = 100 * mean(patient_rows$delta > 0),
  interpretation = "Direction-only summary; continuous deltas are not pooled across scoring scales.",
  stringsAsFactors = FALSE
)

write.csv(patient_rows, file.path(out_dir, "patient_level_pairs.csv"), row.names = FALSE)
write.csv(effect_summary, file.path(out_dir, "cohort_effect_summary.csv"), row.names = FALSE)
write.csv(direction_summary, file.path(out_dir, "overall_direction_summary.csv"), row.names = FALSE)
write.csv(crosscheck, file.path(out_dir, "crosscheck_existing_effects.csv"), row.names = FALSE)

hash_file <- function(path) {
  if (requireNamespace("digest", quietly = TRUE)) {
    as.character(digest::digest(file = path, algo = "sha256"))
  } else {
    unname(tools::md5sum(path))
  }
}

input_hashes <- data.frame(
  input = names(inputs),
  path = unlist(inputs, use.names = FALSE),
  hash_algorithm = if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5",
  hash = vapply(inputs, hash_file, character(1)),
  stringsAsFactors = FALSE
)
write.csv(input_hashes, file.path(out_dir, "input_hashes.csv"), row.names = FALSE)

manifest <- data.frame(
  item = c(
    "run_status", "analysis_version", "primary_endpoint", "patient_unit",
    "cohorts", "n_cohorts", "n_pairs_total", "bootstrap_reps",
    "bootstrap_type", "bootstrap_seed_policy", "continuous_delta_pooling",
    "crosscheck_existing_effects", "wilcox_method", "wilcox_zero_or_tied_abs_ranks",
    "script_path", "script_hash_algorithm", "script_hash", "R_version"
  ),
  value = c(
    "completed", "step2_v2_exact", "lesional minus nonlesional score within patient", "patient",
    paste(cohort_order, collapse = ";"), length(cohort_order), nrow(patient_rows), bootstrap_reps,
    "nonparametric percentile; resampling patients within cohort",
    "fixed cohort-specific seeds 2026111901-2026111904 plus offset for each effect size",
    "not performed because scoring scales differ across cohorts", "passed",
    "two-sided exact Wilcoxon signed-rank test", "none in any of the four primary paired cohorts",
    "analysis/52_integrated_kc_patient_effect_audit_exact_v13.R",
    if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5",
    hash_file("analysis/52_integrated_kc_patient_effect_audit_exact_v13.R"),
    R.version.string
  ),
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(out_dir, "run_manifest.csv"), row.names = FALSE)

session_lines <- capture.output({
  cat(R.version.string, "\n")
  print(sessionInfo())
})
writeLines(session_lines, file.path(out_dir, "session_info.txt"), useBytes = TRUE)

cat("Step 2 patient-level effect audit completed.\n")
cat("Patient pairs:", nrow(patient_rows), "\n")
cat("Expected-direction pairs:", sum(patient_rows$delta > 0), "/", nrow(patient_rows), "\n")
print(effect_summary[, c(
  "cohort", "n_pairs", "n_positive", "median_delta", "median_delta_boot_ci_low",
  "median_delta_boot_ci_high", "hodges_lehmann_shift", "hodges_lehmann_boot_ci_low",
  "hodges_lehmann_boot_ci_high", "rank_biserial", "cohen_dz", "wilcox_p"
)], digits = 6, row.names = FALSE)

