for (g in c('GSE14905','GSE78097','GSE228421')) {
  f <- file.path('sources/raw', g, paste0(g, '_series_matrix.txt.gz'))
  x <- readLines(gzfile(f), warn = FALSE)
  cat('\n###', g, '\n')
  pat <- '^!Series_(title|summary|overall_design|pubmed_id|relation|platform_id|sample_id)'
  cat(paste(x[grepl(pat, x)], collapse = '\n'), '\n')
}
