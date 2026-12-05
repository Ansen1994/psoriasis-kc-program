options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(data.table))

f <- "sources/raw/GSE173706/GSM5277170_NS-AR001.csv.gz"
d <- fread(f)
cat("GSE173706 dim:", dim(d), "\n")
cat("columns:", paste(head(colnames(d), 6), collapse = " | "), "\n")
cat("first col values:", paste(head(d[[1]], 3), collapse = " | "), "\n")
if (ncol(d) >= 2) cat("second col values:", paste(head(d[[2]], 3), collapse = " | "), "\n")
hit <- d[grepl("CHI3L2", d[[1]]) | (ncol(d) >= 2 & grepl("CHI3L2", d[[2]])), ]
cat("GSE173706 CHI3L2 rows:", nrow(hit), "\n")
if (nrow(hit)) print(hit[, 1:min(5, ncol(hit)), with = FALSE])

f2 <- "sources/raw/GSE212476/GSE212476_submission_fpkm.csv.gz"
d2 <- fread(f2)
cat("\nGSE212476 dim:", dim(d2), "\n")
cat("first col values:", paste(head(d2[[1]], 3), collapse = " | "), "\n")
hit2 <- d2[grepl("CHI3L2", d2[[1]]), ]
cat("GSE212476 CHI3L2 rows:", nrow(hit2), "\n")
if (nrow(hit2)) print(hit2[, 1:min(5, ncol(hit2)), with = FALSE])

cat("DONE 46c\n")
