# 49_missing_gene_sensitivity.R
# Sensitivity analysis for the four signature genes absent from GSE212476 (v13 exact-test revision).
# The full 30-gene score and a 26-gene score are evaluated in GSE14905 using
# fixed GSE13355 normalization parameters. GSE14905 is not used for selection.

options(stringsAsFactors = FALSE)
out_dir <- file.path("data", "signature", "missing_gene_sensitivity_exact_v13_2026-11-30")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(pROC)
})

sig <- read.csv(
  "data/signature/KC_proliferating_signature.csv",
  stringsAsFactors = FALSE
)
missing_genes <- c("SLC28A3", "CCL27", "CRIP1", "COLEC12")
stopifnot(all(missing_genes %in% sig$gene))

up30 <- sig$gene[sig$direction == "up"]
down30 <- sig$gene[sig$direction == "down"]
up26 <- setdiff(up30, missing_genes)
down26 <- setdiff(down30, missing_genes)

read_series <- function(accession) {
  getGEO(
    filename = file.path(
      "sources", "raw", accession,
      paste0(accession, "_series_matrix.txt.gz")
    ),
    GSEMatrix = TRUE,
    getGPL = FALSE
  )
}

gpl <- getGEO(
  filename = file.path("sources", "raw", "GPL570", "GPL570.annot.gz"),
  GSEMatrix = FALSE
)
ann <- Table(gpl)
probe2gene <- data.frame(
  probe = as.character(ann[["ID"]]),
  gene = trimws(sub("///.*$", "", as.character(ann[["Gene symbol"]]))),
  stringsAsFactors = FALSE
)
probe2gene <- probe2gene[
  !is.na(probe2gene$gene) &
    probe2gene$gene != "" &
    !grepl("^---", probe2gene$gene),
  ,
  drop = FALSE
]

collapse_to_gene <- function(eset) {
  e <- exprs(eset)
  storage.mode(e) <- "numeric"
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  map <- probe2gene[probe2gene$probe %in% rownames(e), , drop = FALSE]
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

E133 <- collapse_to_gene(read_series("GSE13355"))
E149 <- collapse_to_gene(read_series("GSE14905"))
eset149 <- read_series("GSE14905")
p149 <- pData(eset149)

meta149 <- data.frame(
  sample = p149$geo_accession,
  title = p149$title,
  condition = ifelse(
    grepl("^Lesion Skin", p149$title), "lesion",
    ifelse(grepl("^Uninvolved Skin", p149$title), "nonlesion", "normal")
  ),
  subject = sub(".*-([0-9]+)$", "\\1", p149$title),
  stringsAsFactors = FALSE
)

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

metrics_one <- function(score, label, reference_score = NULL) {
  d <- meta149
  d$score <- as.numeric(score[d$sample])
  d <- d[d$condition %in% c("lesion", "nonlesion"), ]
  y <- as.integer(d$condition == "lesion")
  r <- roc(y, d$score, quiet = TRUE, direction = "<")
  ci <- as.numeric(ci.auc(r))

  paired <- merge(
    d[d$condition == "lesion", c("subject", "score")],
    d[d$condition == "nonlesion", c("subject", "score")],
    by = "subject",
    suffixes = c(".lesion", ".nonlesion")
  )
  paired$delta <- paired$score.lesion - paired$score.nonlesion
  wt <- wilcox.test(paired$delta, mu = 0, exact = TRUE, correct = TRUE)

  rho <- NA_real_
  rho_p <- NA_real_
  if (!is.null(reference_score)) {
    ct <- cor.test(
      d$score,
      as.numeric(reference_score[d$sample]),
      method = "spearman"
    )
    rho <- unname(ct$estimate)
    rho_p <- ct$p.value
  }

  list(
    roc = r,
    summary = data.frame(
      score_set = label,
      n_genes = NA_integer_,
      n_up = NA_integer_,
      n_down = NA_integer_,
      n_samples = nrow(d),
      n_lesion = sum(y == 1),
      n_nonlesion = sum(y == 0),
      n_pairs = nrow(paired),
      AUC = as.numeric(auc(r)),
      CI_low = ci[1],
      CI_high = ci[3],
      median_delta = median(paired$delta),
      wilcox_p = wt$p.value,
      n_positive_delta = sum(paired$delta > 0),
      spearman_vs_30 = rho,
      spearman_p_vs_30 = rho_p,
      stringsAsFactors = FALSE
    ),
    paired = paired
  )
}

sc30 <- score_holdout(E133, E149, up30, down30)
sc26 <- score_holdout(E133, E149, up26, down26)

m30 <- metrics_one(sc30$score, "30-gene primary")
m26 <- metrics_one(sc26$score, "26-gene GSE212476-compatible", sc30$score)
m30$summary$spearman_vs_30 <- 1
m30$summary$spearman_p_vs_30 <- 0

m30$summary$n_genes <- length(c(sc30$up, sc30$down))
m30$summary$n_up <- length(sc30$up)
m30$summary$n_down <- length(sc30$down)
m26$summary$n_genes <- length(c(sc26$up, sc26$down))
m26$summary$n_up <- length(sc26$up)
m26$summary$n_down <- length(sc26$down)

stopifnot(
  length(sc30$up) == 15,
  length(sc30$down) == 15,
  length(sc26$up) == 14,
  length(sc26$down) == 12
)

delong <- roc.test(m30$roc, m26$roc, method = "delong", paired = TRUE)
summary_tab <- rbind(m30$summary, m26$summary)
summary_tab$delong_p_30_vs_26 <- NA_real_
summary_tab$delong_note <- NA_character_
if (summary_tab$AUC[1] == 1 && summary_tab$AUC[2] == 1) {
  summary_tab$delong_note[2] <-
    "DeLong comparison not informative because both AUCs equal 1"
} else {
  summary_tab$delong_p_30_vs_26[2] <- delong$p.value
}

write.csv(
  summary_tab,
  file.path(out_dir, "GSE14905_missing_gene_sensitivity.csv"),
  row.names = FALSE
)

paired_tab <- merge(
  m30$paired[, c("subject", "score.lesion", "score.nonlesion", "delta")],
  m26$paired[, c("subject", "score.lesion", "score.nonlesion", "delta")],
  by = "subject",
  suffixes = c("_30", "_26")
)
write.csv(
  paired_tab,
  file.path(out_dir, "GSE14905_missing_gene_paired_delta.csv"),
  row.names = FALSE
)

print(summary_tab, digits = 5)
cat(sprintf(
  "Delta AUC (30 - 26) = %.6f; DeLong P = %.6g; score rho = %.6f\n",
  summary_tab$AUC[1] - summary_tab$AUC[2],
  delong$p.value,
  summary_tab$spearman_vs_30[2]
))
cat("DONE 49 missing-gene sensitivity\n")
