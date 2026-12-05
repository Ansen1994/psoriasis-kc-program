suppressPackageStartupMessages(library(Matrix))
files <- c(
  P1_L='sources/raw/GSE228421/GSM7120449/GSM7120449_P1_V1_L.matrix.mtx.gz',
  P1_NL='sources/raw/GSE228421/GSM7120450/GSM7120450_P1_V1_NL.matrix.mtx.gz'
)
res <- list()
for (nm in names(files)) {
  cat('Reading', nm, '...\n')
  con <- gzfile(files[[nm]], 'rt')
  m <- readMM(con)
  close(con)
  m <- as(m, 'dgCMatrix')
  nFeature <- diff(m@p)
  nCount <- Matrix::colSums(m)
  pct_mt <- NA_real_
  cat(nm, 'dim=', nrow(m), 'x', ncol(m), 'nnz=', length(m@x), '\n')
  print(round(quantile(nFeature, c(0, .5, .9, .95, .99, .995, .999, 1)), 1))
  print(round(quantile(nCount, c(0, .5, .9, .95, .99, .995, .999, 1)), 1))
  cat('nFeature>=200:', sum(nFeature >= 200), '; >=500:', sum(nFeature >= 500),
      '; <=8000:', sum(nFeature <= 8000), '\n')
  res[[nm]] <- data.frame(sample=nm, barcode_index=seq_along(nFeature), nFeature=nFeature, nCount=nCount)
  rm(m); gc()
}
qc <- do.call(rbind, res)
write.csv(qc, 'data/feasibility/sc_qc_all_barcodes_P1.csv', row.names=FALSE)
cat('Saved QC.\n')
