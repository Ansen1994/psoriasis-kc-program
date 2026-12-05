# 46e: corrected-rule bootstrap check for the F3 replacement.
# The original bootstrap allowed genes whose bulk direction was opposite to the
# single-cell direction (which is how F3 entered the panel). This check adds
# that concordance requirement and asks how often CHI3L2 is selected.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(limma)
})
set.seed(20261112)
B <- 50L

read_series <- function(accession) {
  getGEO(filename = file.path("sources", "raw", accession,
                              paste0(accession, "_series_matrix.txt.gz")),
         GSEMatrix = TRUE, getGPL = FALSE)
}
collapse_to_gene <- function(eset, probe2gene) {
  e <- exprs(eset); storage.mode(e) <- "numeric"
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  map <- probe2gene[probe2gene$probe %in% rownames(e), , drop = FALSE]
  map <- map[!is.na(map$gene) & map$gene != "", , drop = FALSE]
  probe_mean <- rowMeans(e[map$probe, , drop = FALSE], na.rm = TRUE)
  map <- map[order(probe_mean, decreasing = TRUE), , drop = FALSE]
  e <- e[map$probe, , drop = FALSE]
  keep <- !duplicated(map$gene)
  e <- e[keep, , drop = FALSE]; rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2, , drop = FALSE]
  e[is.na(e)] <- 0
  e
}
make_meta <- function(accession, p) {
  p$sample <- rownames(p)
  if (accession == "GSE13355") {
    x <- as.character(p[["characteristics_ch1"]])
    p$condition <- ifelse(grepl("uninvolved skin from cases", x, fixed = TRUE),
                          "nonlesion",
                   ifelse(grepl("involved skin from cases", x, fixed = TRUE),
                          "lesion",
                   ifelse(grepl("normal skin from controls", x, fixed = TRUE),
                          "normal", "other")))
    p$subject <- sub("^Individual_([^_]+)_.*$", "\\1",
                     as.character(p[["title"]]))
  } else if (accession == "GSE30999") {
    x <- as.character(p[["characteristics_ch1.3"]])
    p$condition <- ifelse(grepl("psoriasis lesion", x, fixed = TRUE),
                          "lesion", "nonlesion")
    p$subject <- sub("_[^_]+$", "", as.character(p[["title"]]))
  }
  p[, c("sample", "subject", "condition")]
}

gpl <- getGEO(filename = file.path("sources", "raw", "GPL570",
                                   "GPL570.annot.gz"), GSEMatrix = FALSE)
ann <- Table(gpl)
p2g <- data.frame(
  probe = as.character(ann[["ID"]]),
  gene = sub("///.*$", "", as.character(ann[["Gene symbol"]])),
  stringsAsFactors = FALSE
)
p2g$gene <- trimws(p2g$gene)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != "" &
           !grepl("^---", p2g$gene), , drop = FALSE]

E133 <- collapse_to_gene(read_series("GSE13355"), p2g)
E309 <- collapse_to_gene(read_series("GSE30999"), p2g)
meta133 <- make_meta("GSE13355", pData(read_series("GSE13355")))
meta309 <- make_meta("GSE30999", pData(read_series("GSE30999")))

paired_delta <- function(E, meta) {
  meta <- meta[match(colnames(E), meta$sample), , drop = FALSE]
  les <- meta[meta$condition == "lesion", ]
  non <- meta[meta$condition == "nonlesion", ]
  ids <- intersect(les$subject, non$subject)
  les <- les[match(ids, les$subject), ]
  non <- non[match(ids, non$subject), ]
  d <- E[, les$sample, drop = FALSE] - E[, non$sample, drop = FALSE]
  colnames(d) <- ids
  d
}
D133 <- paired_delta(E133, meta133)
D309 <- paired_delta(E309, meta309)

cand_all <- read.csv("data/singlecell/KC_DE_3of3_consistent_genes.csv",
                     check.names = FALSE)
cand <- cand_all[cand_all$analysis == "KC_proliferating", ]
cand$gene <- toupper(trimws(cand$gene))
cand$direction <- ifelse(cand$median_log2FC > 0, "up", "down")
cand <- cand[!is.na(cand$gene) & cand$gene != "" &
             abs(cand$median_log2FC) >= 0.5, ]
cand <- cand[
  !grepl("^RP[LS]", cand$gene) & !grepl("^MT-", cand$gene) &
  !grepl("TOTALSEQ", cand$gene) & !grepl("^AHH", cand$gene) &
  abs(cand$median_log2FC) <= 6, ]
common <- intersect(rownames(D133), intersect(rownames(D309), cand$gene))
cand <- cand[cand$gene %in% common, ]
D133 <- D133[common, , drop = FALSE]
D309 <- D309[common, , drop = FALSE]

test_delta <- function(D, idx) {
  x <- D[, idx, drop = FALSE]
  fit <- eBayes(lmFit(x, matrix(1, nrow = ncol(x), ncol = 1)))
  tt <- topTable(fit, coef = 1, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  tt[, c("gene", "logFC", "adj.P.Val")]
}

select_one <- function(idx133, idx309) {
  a <- test_delta(D133, idx133)
  b <- test_delta(D309, idx309)
  m <- merge(a, b, by = "gene", suffixes = c("_133", "_309"))
  m <- merge(cand[, c("gene", "direction", "median_log2FC")], m, by = "gene")
  m$same <- sign(m$logFC_133) == sign(m$logFC_309)
  m$concordant <- sign(m$median_log2FC) == sign(m$logFC_133)
  m$sig133 <- m$adj.P.Val_133 < 0.05 & abs(m$logFC_133) >= 0.5
  m$sig309 <- m$adj.P.Val_309 < 0.05 & abs(m$logFC_309) >= 0.5
  m$primary <- m$same & m$concordant & m$sig133 & m$sig309
  m$relaxed <- m$same & m$concordant & (m$sig133 | m$sig309) &
    abs(m$median_log2FC) >= 1
  choose_side <- function(dir) {
    x <- m[m$direction == dir, ]
    x <- x[order(-abs(x$median_log2FC)), ]
    a <- x[x$primary, ]
    if (nrow(a) >= 10) return(head(a, 15))
    head(x[x$relaxed, ], 15)
  }
  rbind(choose_side("up"), choose_side("down"))
}

selected <- vector("list", B)
for (b in seq_len(B)) {
  selected[[b]] <- select_one(sample(seq_len(ncol(D133)), replace = TRUE),
                              sample(seq_len(ncol(D309)), replace = TRUE))
  if (b %% 10 == 0) cat("bootstrap", b, "/", B, "\n")
}

all_selected <- unlist(lapply(selected, function(x) x$gene))
freq <- as.data.frame(table(all_selected), stringsAsFactors = FALSE)
names(freq) <- c("gene", "n_selected")
freq$selection_frequency <- freq$n_selected / B
freq <- freq[order(-freq$selection_frequency, freq$gene), ]
write.csv(freq, "data/signature/F3_replacement_corrected_bootstrap.csv",
          row.names = FALSE)

cat("\nSelected frequencies for key genes:\n")
print(freq[freq$gene %in% c("CHI3L2", "F3", "GPR143", "COLEC12",
                            "IL36G", "TGM1"), ], row.names = FALSE)
cat("\nTop 20 selected genes:\n")
print(head(freq, 20), row.names = FALSE)
cat("DONE 46e\n")
