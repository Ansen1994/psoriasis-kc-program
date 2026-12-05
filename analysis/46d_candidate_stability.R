options(stringsAsFactors = FALSE)
f <- read.csv("data/signature/signature_bootstrap_selection_frequency.csv",
              check.names = FALSE)
r <- read.csv("data/signature/F3_replacement_candidate_ranking.csv",
              check.names = FALSE)
cat("freq cols:", paste(colnames(f), collapse = ","), "\n")
cat("rank cols:", paste(colnames(r), collapse = ","), "\n")
m <- merge(r, f, by = "gene", all.x = TRUE)
m <- m[order(m[["rank"]]), ]
print(m[m[["rank"]] <= 40,
        c("rank", "gene", "median_log2FC", "logFC_GSE13355",
          "logFC_GSE30999", "n_selected", "selection_frequency", "in_final")],
      row.names = FALSE)
cat("\nCandidates rank 16-40 with frequency >= 0.8:\n")
print(m[m[["rank"]] >= 16 & m[["rank"]] <= 40 &
        !is.na(m[["selection_frequency"]]) & m[["selection_frequency"]] >= 0.8,
        c("rank", "gene", "median_log2FC", "n_selected",
          "selection_frequency", "in_final")],
      row.names = FALSE)
cat("DONE 46d\n")
