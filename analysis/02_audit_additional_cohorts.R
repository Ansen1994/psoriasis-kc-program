options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
})

root <- "."
outdir <- file.path(root, "data", "feasibility")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

for (gse in c("GSE14905", "GSE78097", "GSE228421")) {
  f <- file.path(root, "sources", "raw", gse, paste0(gse, "_series_matrix.txt.gz"))
  cat("\n============================================================\n")
  cat("DATASET:", gse, "\n")
  cat("FILE:", f, "\n")
  cat("SIZE_MB:", round(file.info(f)$size / 1024^2, 2), "\n")

  es <- getGEO(filename = f, getGPL = FALSE)
  pd <- pData(es)
  cat("DIMENSIONS:", nrow(es), "features x", ncol(es), "samples\n")
  cat("ANNOTATION:", annotation(es), "\n")
  cat("PHENOTYPE_COLUMNS:\n")
  print(colnames(pd))
  cat("SAMPLE_METADATA:\n")
  print(pd)

  keep <- intersect(c("geo_accession", "title", "source_name_ch1", "organism_ch1",
                      "characteristics_ch1", "characteristics_ch1.1",
                      "characteristics_ch1.2", "characteristics_ch1.3",
                      "description", "supplementary_file", "data_row_count"),
                    colnames(pd))
  write.csv(pd[, keep, drop = FALSE],
            file.path(outdir, paste0("sample_metadata_", gse, ".csv")),
            row.names = FALSE)

  cat("EXPRESSION_RANGE:", paste(round(range(exprs(es), na.rm = TRUE), 3), collapse = " to "), "\n")
  cat("NONFINITE:", sum(!is.finite(exprs(es))), "\n")
}
