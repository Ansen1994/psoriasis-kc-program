options(stringsAsFactors = FALSE)
files <- c(
  GSE14905 = "data/feasibility/sample_metadata_GSE14905.csv",
  GSE78097 = "data/feasibility/sample_metadata_GSE78097.csv",
  GSE228421 = "data/feasibility/sample_metadata_GSE228421.csv"
)

cat("### GSE14905\n")
x <- read.csv(files[["GSE14905"]], check.names = FALSE)
x$group <- ifelse(grepl("^Normal Skin", x$title), "Normal",
            ifelse(grepl("^Uninvolved Skin", x$title), "Nonlesion",
            ifelse(grepl("^Lesion Skin", x$title), "Lesion", "Other")))
print(table(x$group, useNA = "ifany"))
x$pair <- sub(".*-([0-9]+)$", "\\1", x$title)
print(x[x$group != "Normal", c("title", "geo_accession", "group", "pair")], row.names = FALSE)
cat("Paired patient IDs:", length(intersect(unique(x$pair[x$group=="Lesion"]), unique(x$pair[x$group=="Nonlesion"]))), "\n")

cat("\n### GSE78097\n")
y <- read.csv(files[["GSE78097"]], check.names = FALSE)
print(colnames(y))
for (cn in intersect(c("title", "source_name_ch1", "characteristics_ch1", "characteristics_ch1.1", "characteristics_ch1.2", "disease:ch1", "severity:ch1"), names(y))) {
  cat("--", cn, "--\n")
  print(table(y[[cn]], useNA = "ifany"))
}
print(y[, intersect(c("geo_accession", "title", "source_name_ch1", "characteristics_ch1", "characteristics_ch1.1", "characteristics_ch1.2", "disease:ch1", "severity:ch1"), names(y))], row.names = FALSE)

cat("\n### GSE228421\n")
z <- read.csv(files[["GSE228421"]], check.names = FALSE)
print(colnames(z))
for (cn in intersect(c("title", "source_name_ch1", "characteristics_ch1", "characteristics_ch1.1", "disease state:ch1", "tissue:ch1"), names(z))) {
  cat("--", cn, "--\n")
  print(table(z[[cn]], useNA = "ifany"))
}
z$patient <- sub(".*_(P[0-9]+)_.*", "\\1", z$title)
z$visit <- sub(".*_(V[0-9]+)_.*", "\\1", z$title)
z$site <- ifelse(grepl("_L$", z$title), "Lesion", ifelse(grepl("_NL$", z$title), "Nonlesion", "Other"))
cat("Patient x baseline site:\n")
print(with(subset(z, visit == "V1"), table(patient, site)))
print(z[, intersect(c("geo_accession", "title", "disease state:ch1", "tissue:ch1", "supplementary_file", "supplementary_file.1", "supplementary_file.2", "supplementary_file.3"), names(z))], row.names = FALSE)
