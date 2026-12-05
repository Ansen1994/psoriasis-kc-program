files <- c(
  P1_L='sources/raw/GSE228421/GSM7120449/GSM7120449_P1_V1_L.matrix.mtx.gz',
  P1_NL='sources/raw/GSE228421/GSM7120450/GSM7120450_P1_V1_NL.matrix.mtx.gz'
)
for (nm in names(files)) {
  x <- readLines(gzfile(files[[nm]]), n = 8, warn = FALSE)
  cat('\n', nm, '\n', paste(x, collapse='\n'), '\n')
}
