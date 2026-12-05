# 45_f3_sensitivity.R
# Quantify the impact of the single bulk-discordant panel gene (F3).
# Primary 30-gene score vs 29-gene score excluding F3.

suppressPackageStartupMessages({
  library(GEOquery)
  library(pROC)
})

sig <- read.csv("data/signature/KC_proliferating_signature.csv",
                stringsAsFactors = FALSE)
up30 <- sig$gene[sig$direction == "up"]
down30 <- sig$gene[sig$direction == "down"]
stopifnot("F3" %in% up30)
up29 <- setdiff(up30, "F3")

# Reproduce the flagged Table S3 (bulk-direction concordance per gene).
sel_log <- read.csv("data/signature/KC_signature_selection_log.csv",
                    stringsAsFactors = FALSE)
sel_log$bulk_direction_consistent <-
  sign(sel_log$median_log2FC) == sign(sel_log$logFC_GSE13355) &
  sign(sel_log$median_log2FC) == sign(sel_log$logFC_GSE30999)
sel_log$n_bulk_sig_2cohort <-
  as.integer(sel_log$sig_GSE13355) + as.integer(sel_log$sig_GSE30999)
sel_log$note <- ifelse(
  sel_log$bulk_direction_consistent,
  "",
  "up in single-cell KC_proliferating but down in all three bulk cohorts; see Table S30"
)
table_s3 <- sel_log[, c("gene", "direction", "weight", "median_log2FC",
                        "n_bulk_sig_2cohort", "cohorts",
                        "bulk_direction_consistent", "note")]
write.csv(table_s3, "data/signature/KC_signature_tableS3_flagged.csv",
          row.names = FALSE)

read_series <- function(accession) {
  getGEO(filename = file.path("sources", "raw", accession,
                              paste0(accession, "_series_matrix.txt.gz")),
         GSEMatrix = TRUE, getGPL = FALSE)
}

collapse_to_gene <- function(eset, probe2gene) {
  e <- exprs(eset)
  storage.mode(e) <- "numeric"
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  map <- probe2gene[probe2gene$probe %in% rownames(e), , drop = FALSE]
  map <- map[!is.na(map$gene) & map$gene != "", , drop = FALSE]
  probe_mean <- rowMeans(e[map$probe, , drop = FALSE], na.rm = TRUE)
  map <- map[order(probe_mean, decreasing = TRUE), , drop = FALSE]
  e <- e[map$probe, , drop = FALSE]
  keep <- !duplicated(map$gene)
  e <- e[keep, , drop = FALSE]
  rownames(e) <- map$gene[keep]
  e <- e[rowMeans(is.na(e)) < 0.2, , drop = FALSE]
  e[is.na(e)] <- 0
  e
}

gpl <- getGEO(filename = file.path("sources", "raw", "GPL570", "GPL570.annot.gz"),
              GSEMatrix = FALSE)
ann <- Table(gpl)
p2g <- data.frame(
  probe = as.character(ann[["ID"]]),
  gene = sub("///.*$", "", as.character(ann[["Gene symbol"]])),
  stringsAsFactors = FALSE
)
p2g$gene <- trimws(p2g$gene)
p2g <- p2g[!is.na(p2g$gene) & p2g$gene != "" & !grepl("^---", p2g$gene), ,
           drop = FALSE]

E133 <- collapse_to_gene(read_series("GSE13355"), p2g)
E149 <- collapse_to_gene(read_series("GSE14905"), p2g)

score_holdout <- function(E_train, E_test, up, down) {
  up <- intersect(up, intersect(rownames(E_train), rownames(E_test)))
  down <- intersect(down, intersect(rownames(E_train), rownames(E_test)))
  genes <- unique(c(up, down))
  mu <- rowMeans(E_train[genes, , drop = FALSE], na.rm = TRUE)
  sdv <- apply(E_train[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E_test[genes, , drop = FALSE], 1, mu, "-")
  z <- sweep(z, 1, sdv, "/")
  score <- colMeans(z[up, , drop = FALSE], na.rm = TRUE) -
    colMeans(z[down, , drop = FALSE], na.rm = TRUE)
  list(score = score, up = up, down = down)
}

es149 <- read_series("GSE14905")
p149 <- pData(es149)
meta149 <- data.frame(
  sample = p149$geo_accession,
  title = p149$title,
  condition = ifelse(grepl("^Lesion Skin", p149$title), "lesion",
                     ifelse(grepl("^Uninvolved Skin", p149$title),
                            "nonlesion", "normal")),
  subject = sub(".*-([0-9]+)$", "\\1", p149$title),
  stringsAsFactors = FALSE
)

metrics_one <- function(score, label) {
  d <- meta149
  d$score <- as.numeric(score[d$sample])
  m <- d[d$condition %in% c("lesion", "nonlesion"), ]
  y <- as.integer(m$condition == "lesion")
  r <- roc(y, m$score, quiet = TRUE, direction = "<")
  ci <- as.numeric(ci.auc(r))
  paired <- merge(
    m[m$condition == "lesion", c("subject", "score")],
    m[m$condition == "nonlesion", c("subject", "score")],
    by = "subject", suffixes = c(".lesion", ".nonlesion")
  )
  paired$delta <- paired$score.lesion - paired$score.nonlesion
  wt <- wilcox.test(paired$delta, mu = 0, exact = FALSE)
  data.frame(
    score = label,
    n_lesion = sum(y == 1),
    n_nonlesion = sum(y == 0),
    n_pairs = nrow(paired),
    AUC = as.numeric(auc(r)),
    CI_low = ci[1],
    CI_high = ci[3],
    median_delta = median(paired$delta),
    wilcox_p = wt$p.value,
    n_positive_delta = sum(paired$delta > 0),
    stringsAsFactors = FALSE
  )
}

sc30 <- score_holdout(E133, E149, up30, down30)
sc29 <- score_holdout(E133, E149, up29, down30)
stopifnot(length(sc30$up) == 15, length(sc29$up) == 14,
          length(sc30$down) == 15, length(sc29$down) == 15)

m30 <- metrics_one(sc30$score, "30-gene primary")
m29 <- metrics_one(sc29$score, "29-gene excluding F3")
out <- rbind(m30, m29)
write.csv(out, "data/signature/F3_sensitivity_GSE14905.csv", row.names = FALSE)
print(out)

# GSE173706 single-cell program score, 30 vs 29 genes.
gm <- read.csv("data/validation/GSE173706_KC_gene_mean_by_sample.csv",
               stringsAsFactors = FALSE)
wide <- reshape(gm[, c("sample", "donor", "condition", "gene", "mean_expr")],
                idvar = c("sample", "donor", "condition"),
                timevar = "gene", direction = "wide")
colnames(wide) <- sub("^mean_expr\\.", "", colnames(wide))

score_sc <- function(up, down) {
  up <- intersect(up, colnames(wide))
  down <- intersect(down, colnames(wide))
  rowMeans(wide[, up, drop = FALSE], na.rm = TRUE) -
    rowMeans(wide[, down, drop = FALSE], na.rm = TRUE)
}
wide$score30 <- score_sc(up30, down30)
wide$score29 <- score_sc(up29, down30)

paired_sc <- merge(
  wide[wide$condition == "lesion", c("donor", "score30", "score29")],
  wide[wide$condition == "nonlesion", c("donor", "score30", "score29")],
  by = "donor", suffixes = c(".lesion", ".nonlesion")
)
paired_sc$delta30 <- paired_sc$score30.lesion - paired_sc$score30.nonlesion
paired_sc$delta29 <- paired_sc$score29.lesion - paired_sc$score29.nonlesion

summ <- data.frame(
  score = c("30-gene primary", "29-gene excluding F3"),
  n_pairs = nrow(paired_sc),
  median_delta = c(median(paired_sc$delta30), median(paired_sc$delta29)),
  wilcox_p = c(wilcox.test(paired_sc$delta30, mu = 0, exact = FALSE)$p.value,
               wilcox.test(paired_sc$delta29, mu = 0, exact = FALSE)$p.value),
  n_positive = c(sum(paired_sc$delta30 > 0), sum(paired_sc$delta29 > 0)),
  stringsAsFactors = FALSE
)
write.csv(summ, "data/signature/F3_sensitivity_GSE173706.csv", row.names = FALSE)
print(summ)

cat("DONE 45 F3 sensitivity\n")
