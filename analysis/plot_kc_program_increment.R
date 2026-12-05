root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
out_dir <- file.path(root, "data", "integrated_validation", "increment_stage_2026-11-19")
metrics_path <- file.path(out_dir, "increment_model_metrics.csv")

suppressPackageStartupMessages(library(ggplot2))

metrics <- read.csv(metrics_path, stringsAsFactors = FALSE, check.names = FALSE)
delta <- metrics[metrics$delta_auc != "" & !is.na(metrics$delta_auc), ]
numeric_columns <- c("oof_auc", "auc_ci_low", "auc_ci_high", "delta_auc", "delta_ci_low", "delta_ci_high")
for (column in numeric_columns) delta[[column]] <- as.numeric(delta[[column]])

baselines <- metrics[metrics$model_id %in% c("baseline_core4", "baseline_go4"), c("cohort", "model_id", "oof_auc")]
names(baselines)[names(baselines) == "model_id"] <- "baseline_model_id"
names(baselines)[names(baselines) == "oof_auc"] <- "baseline_auc"
delta <- merge(delta, baselines, by = c("cohort", "baseline_model_id"), all.x = TRUE, sort = FALSE)

cohort_order <- c("GSE14905", "GSE41664", "GSE6710", "GSE154200")
family_order <- c("core4", "go4")
delta$cohort <- factor(delta$cohort, levels = cohort_order)
delta$comparison_family <- factor(delta$comparison_family, levels = family_order)
delta <- delta[order(delta$cohort, delta$comparison_family), ]

family_label <- c(core4 = "Core4", go4 = "GO4")
status_label <- c(supported = "Supported", not_supported = "Not supported", uncertain = "Uncertain")
delta$row_label <- sprintf(
  "%s | %s\nbaseline AUC %.3f",
  delta$cohort,
  family_label[delta$comparison_family],
  delta$baseline_auc
)
row_levels <- rev(delta$row_label)
delta$row_label <- factor(delta$row_label, levels = row_levels)
delta$incremental_status <- factor(delta$incremental_status, levels = names(status_label))
delta$comparison_family <- factor(delta$comparison_family, levels = family_order, labels = family_label)

delta$delta_text <- sprintf(
  "%+.3f  [%.3f, %.3f]  %s",
  delta$delta_auc,
  delta$delta_ci_low,
  delta$delta_ci_high,
  status_label[as.character(delta$incremental_status)]
)

figure_data <- delta[, c(
  "cohort", "comparison_family", "baseline_model_id", "baseline_auc", "oof_auc",
  "auc_ci_low", "auc_ci_high", "delta_auc", "delta_ci_low", "delta_ci_high",
  "min_meaningful_delta", "incremental_status", "patients", "samples"
)]
write.csv(figure_data, file.path(out_dir, "figure_kc_program_increment_data.csv"), row.names = FALSE, na = "")

text_x <- 0.60
header_y <- nrow(delta) + 0.62
plot <- ggplot(delta, aes(y = row_label, x = delta_auc, colour = comparison_family)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#777777", linewidth = 0.45) +
  geom_vline(xintercept = 0.03, linetype = "dotdash", colour = "#B2182B", linewidth = 0.55) +
  geom_errorbar(aes(xmin = delta_ci_low, xmax = delta_ci_high), orientation = "y", width = 0.13, linewidth = 0.8) +
  geom_point(aes(shape = incremental_status), size = 3.2, stroke = 0.9) +
  geom_text(
    aes(x = text_x, label = delta_text),
    hjust = 0,
    size = 3.35,
    colour = "#222222",
    family = "sans"
  ) +
  annotate(
    "text",
    x = text_x,
    y = header_y,
    label = "Delta AUC [95% CI] and decision",
    hjust = 0,
    size = 3.25,
    fontface = "bold",
    colour = "#333333"
  ) +
  annotate(
    "text",
    x = 0.03,
    y = header_y - 0.32,
    label = "0.03 threshold",
    hjust = -0.08,
    size = 3.0,
    colour = "#B2182B"
  ) +
  scale_colour_manual(values = c(Core4 = "#0B6E99", GO4 = "#D55E00")) +
  scale_shape_manual(
    values = c(supported = 16, not_supported = 1, uncertain = 17),
    labels = c(supported = "Supported", not_supported = "Not supported", uncertain = "Uncertain")
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.6, by = 0.1),
    labels = function(x) sprintf("%.1f", x),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  coord_cartesian(xlim = c(-0.03, 0.86), clip = "off") +
  labs(
    title = "Incremental value of the fixed 30-gene KC-proliferating program",
    subtitle = "Patient-level leave-one-out discrimination against two prespecified simple biological baselines",
    x = "Delta AUC (program plus baseline minus baseline)",
    y = NULL,
    colour = "Baseline",
    shape = "Decision"
  ) +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9.6, colour = "#555555", margin = margin(b = 9)),
    axis.text.y = element_text(size = 8.8, colour = "#222222"),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.major.x = element_line(colour = "#EDEDED", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8.8),
    plot.margin = margin(12, 22, 12, 12)
  ) +
  guides(
    colour = guide_legend(order = 1, override.aes = list(shape = 16, linetype = 0)),
    shape = guide_legend(order = 2)
  )

ggsave(
  filename = file.path("data", "integrated_validation", "increment_stage_2026-11-19", "figure_kc_program_increment.png"),
  plot = plot,
  width = 11,
  height = 7.4,
  dpi = 300,
  bg = "white",
  device = grDevices::png,
  type = "cairo"
)
ggsave(
  filename = file.path("data", "integrated_validation", "increment_stage_2026-11-19", "figure_kc_program_increment.pdf"),
  plot = plot,
  width = 11,
  height = 7.4,
  bg = "white",
  device = grDevices::cairo_pdf
)

cat(sprintf("Wrote %d increment rows and figure files.\n", nrow(figure_data)))
