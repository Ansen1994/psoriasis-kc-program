# 50_capture_session_info.R
# Record the exact R and package versions used for the submitted analyses.

cat(R.version.string, "\n")
pkgs <- c(
  "Seurat", "SeuratObject", "harmony", "edgeR", "limma",
  "GEOquery", "Biobase", "pROC", "GSVA", "rhdf5",
  "ggplot2", "patchwork", "data.table", "tidyr", "Matrix", "nnls"
)
for (p in pkgs) {
  cat(sprintf(
    "%-15s %s\n",
    p,
    if (requireNamespace(p, quietly = TRUE)) {
      as.character(packageVersion(p))
    } else {
      "NOT_INSTALLED"
    }
  ))
}
cat("\n--- sessionInfo ---\n")
print(sessionInfo())
