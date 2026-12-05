# 54_integrated_kc_patient_effect_figure.R
# Build the Step 3 main-result figure and table from the frozen 182-pair audit.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

source("analysis/00_plot_style.R")

root <- "."
input_dir <- file.path(root, "data", "integrated_validation", "step2_effect_audit_2026-11-19")
pairs_file <- file.path(input_dir, "patient_level_pairs.csv")
effects_file <- file.path(input_dir, "cohort_effect_summary.csv")
input_manifest_file <- file.path(input_dir, "run_manifest.csv")
out_dir <- file.path(
  root, "artifacts", "integrated_validation",
  "step3_patient_effect_figure_2026-11-19"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(pairs_file), file.exists(effects_file), file.exists(input_manifest_file))

pairs <- read.csv(pairs_file, check.names = FALSE)
effects <- read.csv(effects_file, check.names = FALSE)

cohort_order <- c("GSE14905", "GSE41664", "GSE6710", "GSE154200")
cohort_colors <- c(
  GSE14905 = "#4C78A8",
  GSE41664 = "#D9825B",
  GSE6710 = "#4F9D84",
  GSE154200 = "#9B6AA8"
)

stopifnot(
  nrow(pairs) == 182L,
  length(unique(pairs$patient_id)) == 182L,
  all(pairs$delta > 0),
  nrow(effects) == 4L,
  setequal(effects$cohort, cohort_order),
  all(effects$n_pairs == c(28L, 53L, 13L, 88L)[match(effects$cohort, cohort_order)])
)

pairs$cohort <- factor(pairs$cohort, levels = cohort_order)
effects$cohort <- factor(effects$cohort, levels = cohort_order)
effects <- effects[order(effects$cohort), ]

pairs$cohort_label <- factor(
  sprintf("%s\n%d patient pairs", pairs$cohort, effects$n_pairs[match(pairs$cohort, effects$cohort)]),
  levels = sprintf(
    "%s\n%d patient pairs",
    cohort_order,
    effects$n_pairs[match(cohort_order, effects$cohort)]
  )
)

effects$cohort_label <- factor(
  sprintf("%s\n%d pairs", effects$cohort, effects$n_pairs),
  levels = sprintf("%s\n%d pairs", cohort_order, effects$n_pairs)
)

pairs_long <- rbind(
  data.frame(
    cohort = pairs$cohort,
    cohort_label = pairs$cohort_label,
    patient_id = pairs$patient_id,
    condition = "Nonlesional",
    score = pairs$score_nonlesional,
    stringsAsFactors = FALSE
  ),
  data.frame(
    cohort = pairs$cohort,
    cohort_label = pairs$cohort_label,
    patient_id = pairs$patient_id,
    condition = "Lesional",
    score = pairs$score_lesional,
    stringsAsFactors = FALSE
  )
)
pairs_long$condition <- factor(pairs_long$condition, levels = c("Nonlesional", "Lesional"))

panel_a <- ggplot(
  pairs_long,
  aes(x = condition, y = score, group = patient_id)
) +
  geom_line(colour = "#8A8A8A", linewidth = 0.25, alpha = 0.34) +
  geom_point(aes(colour = condition), size = 0.78, alpha = 0.78) +
  stat_summary(
    aes(group = condition, fill = condition),
    fun = median, geom = "point", shape = 23, size = 2.2,
    stroke = 0.65, colour = "#202020", show.legend = FALSE
  ) +
  facet_wrap(~cohort_label, nrow = 1, scales = "free_y") +
  scale_colour_manual(
    values = c(Nonlesional = palette_11[["blue"]], Lesional = palette_11[["pink"]]),
    guide = "none"
  ) +
  scale_fill_manual(
    values = c(Nonlesional = palette_11[["blue"]], Lesional = palette_11[["pink"]]),
    guide = "none"
  ) +
  labs(
    x = NULL,
    y = "Locked program score (native cohort scale)",
    title = "A  Patient-level lesional versus nonlesional contrast",
    subtitle = "Each line connects the two skin samples from one patient; diamonds indicate cohort medians."
  ) +
  theme_nature(base_size = 7, legend_position = "none") +
  theme(
    axis.text.x = element_text(size = 5.8),
    panel.spacing.x = unit(2.3, "mm"),
    strip.text = element_text(size = 5.9, face = "bold", lineheight = 0.95),
    plot.subtitle = element_text(size = 5.8, colour = "#505050")
  )

panel_b <- ggplot(
  effects,
  aes(x = median_delta, y = factor(cohort, levels = rev(cohort_order)), colour = cohort)
) +
  geom_vline(xintercept = 0, linewidth = 0.35, linetype = "dashed", colour = "#7A7A7A") +
  geom_errorbar(
    aes(xmin = median_delta_boot_ci_low, xmax = median_delta_boot_ci_high),
    orientation = "y", width = 0.20, linewidth = 0.65
  ) +
  geom_point(size = 2.1) +
  facet_wrap(~cohort_label, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = cohort_colors, guide = "none") +
  labs(
    x = "Median within-patient difference (native cohort score scale)",
    y = NULL,
    title = "B  Cohort-specific effect and bootstrap uncertainty",
    subtitle = "Points are medians; horizontal lines are 95% patient-level percentile bootstrap intervals. Native scales are not pooled."
  ) +
  theme_nature(base_size = 7, legend_position = "none") +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.spacing.x = unit(2.3, "mm"),
    strip.text = element_text(size = 5.9, face = "bold", lineheight = 0.95),
    plot.subtitle = element_text(size = 5.6, colour = "#505050")
  )

figure <- panel_a / panel_b +
  plot_layout(heights = c(1.55, 0.85))

stem <- file.path(out_dir, "Figure5_patient_level_effect_v1")
save_pub(figure, stem, width = 8.2, height = 7.2, dpi = 300)

summary_table <- data.frame(
  cohort = as.character(effects$cohort),
  analysis_role = effects$analysis_role,
  score_method = effects$score_method,
  n_pairs = effects$n_pairs,
  n_samples = 2L * effects$n_pairs,
  direction_concordant = paste0(effects$n_positive, "/", effects$n_pairs),
  median_delta = effects$median_delta,
  median_delta_ci95_low = effects$median_delta_boot_ci_low,
  median_delta_ci95_high = effects$median_delta_boot_ci_high,
  hodges_lehmann = effects$hodges_lehmann_shift,
  hodges_lehmann_ci95_low = effects$hodges_lehmann_boot_ci_low,
  hodges_lehmann_ci95_high = effects$hodges_lehmann_boot_ci_high,
  rank_biserial = effects$rank_biserial,
  cohen_dz = effects$cohen_dz,
  cohen_dz_ci95_low = effects$cohen_dz_boot_ci_low,
  cohen_dz_ci95_high = effects$cohen_dz_boot_ci_high,
  wilcoxon_p = effects$wilcox_p,
  stringsAsFactors = FALSE
)

write.csv(
  summary_table,
  file.path(out_dir, "Table5_patient_effect_summary.csv"),
  row.names = FALSE
)

source_data <- merge(
  pairs[, c("cohort", "analysis_role", "score_method", "patient_id", "score_nonlesional", "score_lesional", "delta")],
  effects[, c(
    "cohort", "n_pairs", "median_delta", "median_delta_boot_ci_low",
    "median_delta_boot_ci_high", "cohen_dz", "cohen_dz_boot_ci_low",
    "cohen_dz_boot_ci_high", "wilcox_p"
  )],
  by = "cohort", all.x = TRUE, sort = FALSE
)
source_data <- source_data[order(match(source_data$cohort, cohort_order), source_data$patient_id), ]
write.csv(source_data, file.path(out_dir, "Figure5_source_data.csv"), row.names = FALSE)

md_lines <- c(
  "# Table 5. Patient-level effect-size audit of the locked KC program score",
  "",
  "Scores use each cohort's frozen analysis scale. Absolute differences are shown separately within cohort and are not pooled.",
  "",
  "| Cohort | Pairs | Samples | Direction | Median difference (95% CI) | Hodges-Lehmann (95% CI) | Rank-biserial | Cohen's dz (95% CI) | Wilcoxon P |",
  "|---|---:|---:|---:|---|---|---:|---|---:|",
  sprintf(
    "| %s | %d | %d | %s | %.3f (%.3f-%.3f) | %.3f (%.3f-%.3f) | %.3f | %.3f (%.3f-%.3f) | %.3e |",
    summary_table$cohort,
    summary_table$n_pairs,
    summary_table$n_samples,
    summary_table$direction_concordant,
    summary_table$median_delta,
    summary_table$median_delta_ci95_low,
    summary_table$median_delta_ci95_high,
    summary_table$hodges_lehmann,
    summary_table$hodges_lehmann_ci95_low,
    summary_table$hodges_lehmann_ci95_high,
    summary_table$rank_biserial,
    summary_table$cohen_dz,
    summary_table$cohen_dz_ci95_low,
    summary_table$cohen_dz_ci95_high,
    summary_table$wilcoxon_p
  ),
  "",
  "**Overall direction:** 182/182 patient pairs were direction-concordant across 364 samples.",
  "",
  "**Interpretation boundary:** The table reports paired tissue contrasts, not diagnostic accuracy in an undifferentiated clinical population. AUC is therefore reported only descriptively in the accompanying analysis."
)
writeLines(md_lines, file.path(out_dir, "Table5_patient_effect_summary.md"), useBytes = TRUE)

hash_file <- function(path) {
  if (requireNamespace("digest", quietly = TRUE)) {
    as.character(digest::digest(file = path, algo = "sha256"))
  } else {
    unname(tools::md5sum(path))
  }
}

output_paths <- c(
  png = paste0(stem, ".png"),
  pdf = paste0(stem, ".pdf"),
  table_csv = file.path(out_dir, "Table5_patient_effect_summary.csv"),
  table_markdown = file.path(out_dir, "Table5_patient_effect_summary.md"),
  figure_source_data = file.path(out_dir, "Figure5_source_data.csv")
)
output_hashes <- data.frame(
  item = names(output_paths),
  path = unname(output_paths),
  hash_algorithm = if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5",
  hash = vapply(output_paths, hash_file, character(1)),
  stringsAsFactors = FALSE
)
write.csv(
  output_hashes,
  file.path(out_dir, "output_hashes.csv"),
  row.names = FALSE
)

manifest <- data.frame(
  item = c(
    "run_status", "analysis_version", "input_patient_pairs", "input_cohort_effects",
    "n_pairs", "n_samples", "direction_concordant", "continuous_delta_pooling",
    "figure_png", "figure_pdf", "table_csv", "table_markdown", "output_hash_list", "script_path",
    "script_hash_algorithm", "script_hash", "R_version"
  ),
  value = c(
    "completed", "step3_v1", pairs_file, effects_file,
    nrow(pairs), 2L * nrow(pairs), sum(pairs$delta > 0),
    "not performed because native scoring scales differ across cohorts",
    paste0(stem, ".png"), paste0(stem, ".pdf"),
    file.path(out_dir, "Table5_patient_effect_summary.csv"),
    file.path(out_dir, "Table5_patient_effect_summary.md"),
    file.path(out_dir, "output_hashes.csv"),
    "analysis/54_integrated_kc_patient_effect_figure.R",
    if (requireNamespace("digest", quietly = TRUE)) "sha256" else "md5",
    hash_file("analysis/54_integrated_kc_patient_effect_figure.R"),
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

cat("Step 3 patient-level effect figure and table completed.\n")
cat("Patient pairs:", nrow(pairs), "Samples:", 2L * nrow(pairs), "\n")
cat("Output:", out_dir, "\n")
