options(stringsAsFactors = FALSE)
y <- read.csv('data/feasibility/sample_metadata_GSE78097.csv', check.names = FALSE)
cat('GSE78097 rows:', nrow(y), '\n')
for (cn in names(y)) {
  if (grepl('characteristics|title|source_name', cn)) {
    cat('\n--', cn, '--\n')
    print(table(y[[cn]], useNA = 'ifany'))
  }
}
cat('\nSAMPLES\n')
print(y[, c('geo_accession','title','characteristics_ch1','characteristics_ch1.1')], row.names=FALSE)

z <- read.csv('data/feasibility/sample_metadata_GSE228421.csv', check.names = FALSE)
z$patient <- sub('P([0-9]+).*', 'P\\1', z$title)
z$visit <- ifelse(grepl('V1', z$title), 'V1', ifelse(grepl('V2', z$title), 'V2', 'V3'))
z$site <- ifelse(grepl('Non Lesional', z$title), 'Nonlesion', 'Lesion')
cat('\nGSE228421 baseline patient x site\n')
print(with(subset(z, visit == 'V1'), table(patient, site)))
