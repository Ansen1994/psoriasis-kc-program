# 46b: dry run for replacing F3 with CHI3L2 (rank 16 eligible up gene).
# Compares primary 30-gene, 29-gene (drop F3), and replacement 30-gene scores.

suppressPackageStartupMessages({
  library(GEOquery)
  library(pROC)
  library(data.table)
  library(org.Hs.eg.db)
})

sig <- read.csv("data/signature/KC_proliferating_signature.csv",
                stringsAsFactors = FALSE)
up_primary <- sig$gene[sig$direction == "up"]
down <- sig$gene[sig$direction == "down"]
stopifnot("F3" %in% up_primary, !"CHI3L2" %in% up_primary)
up_29 <- setdiff(up_primary, "F3")
up_repl <- c(up_29, "CHI3L2")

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
stopifnot("CHI3L2" %in% rownames(E133), "CHI3L2" %in% rownames(E149))

score_holdout <- function(E_train, E_test, up, down) {
  up <- intersect(up, intersect(rownames(E_train), rownames(E_test)))
  down <- intersect(down, intersect(rownames(E_train), rownames(E_test)))
  genes <- unique(c(up, down))
  mu <- rowMeans(E_train[genes, , drop = FALSE], na.rm = TRUE)
  sdv <- apply(E_train[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  z <- sweep(E_test[genes, , drop = FALSE], 1, mu, "-")
  z <- sweep(z, 1, sdv, "/")
  colMeans(z[up, , drop = FALSE], na.rm = TRUE) -
    colMeans(z[down, , drop = FALSE], na.rm = TRUE)
}

es149 <- read_series("GSE14905")
p149 <- pData(es149)
meta149 <- data.frame(
  sample = p149$geo_accession,
  condition = ifelse(grepl("^Lesion Skin", p149$title), "lesion",
                     ifelse(grepl("^Uninvolved Skin", p149$title),
                            "nonlesion", "normal")),
  subject = sub(".*-([0-9]+)$", "\\1", p149$title),
  stringsAsFactors = FALSE
)

metric_149 <- function(score, label) {
  d <- meta149; d$score <- as.numeric(score[d$sample])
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
  data.frame(score = label, n_pairs = nrow(paired),
             AUC = as.numeric(auc(r)), CI_low = ci[1], CI_high = ci[3],
             median_delta = median(paired$delta),
             wilcox_p = wilcox.test(paired$delta, mu = 0, exact = FALSE)$p.value,
             n_positive = sum(paired$delta > 0), stringsAsFactors = FALSE)
}

s_primary <- score_holdout(E133, E149, up_primary, down)
s_29 <- score_holdout(E133, E149, up_29, down)
s_repl <- score_holdout(E133, E149, up_repl, down)
m149 <- rbind(metric_149(s_primary, "30-gene primary (F3)"),
              metric_149(s_29, "29-gene (drop F3)"),
              metric_149(s_repl, "30-gene replacement (CHI3L2)"))
cat("\n=== GSE14905 ===\n"); print(m149)

# GSE212476 treatment score
fpkm <- fread("sources/raw/GSE212476/GSE212476_submission_fpkm.csv.gz")
m <- as.matrix(fpkm[, -1]); rownames(m) <- fpkm[[1]]
dup <- which(duplicated(colnames(m)))
if (length(dup)) m <- m[, -dup, drop = FALSE]
cn <- colnames(m)
meta <- data.frame(
  sample = cn,
  patient = sub(" .*$", "", cn),
  timepoint = factor(sub("^.* ", "", cn),
                     levels = c("baseline", "remission", "relapse")),
  stringsAsFactors = FALSE
)
lm_mat <- log2(m + 1)
z <- t(scale(t(lm_mat)))
score_z <- function(up) {
  colMeans(z[intersect(up, rownames(z)), , drop = FALSE]) -
    colMeans(z[intersect(down, rownames(z)), , drop = FALSE])
}
trt <- data.frame(
  score = c("30-gene primary (F3)", "29-gene (drop F3)",
            "30-gene replacement (CHI3L2)"),
  present = c(length(intersect(up_primary, rownames(m))),
              length(intersect(up_29, rownames(m))),
              length(intersect(up_repl, rownames(m)))),
  n_up = c(length(up_primary), length(up_29), length(up_repl)),
  stringsAsFactors = FALSE
)
trt$CHI3L2_present <- "CHI3L2" %in% rownames(m)
trt$median_baseline <- NA_real_
trt$median_remission <- NA_real_
trt$median_relapse <- NA_real_
trt$p_baseline_remission <- NA_real_
trt$p_remission_relapse <- NA_real_
for (i in seq_len(nrow(trt))) {
  up_i <- list(up_primary, up_29, up_repl)[[i]]
  sc <- score_z(up_i)
  df <- data.frame(patient = meta$patient, timepoint = meta$timepoint,
                   score = sc, stringsAsFactors = FALSE)
  b <- df[df$timepoint == "baseline", c("patient", "score")]
  r <- df[df$timepoint == "remission", c("patient", "score")]
  rl <- df[df$timepoint == "relapse", c("patient", "score")]
  br <- merge(b, r, by = "patient", suffixes = c(".b", ".r"))
  rr <- merge(r, rl, by = "patient", suffixes = c(".r", ".rl"))
  trt$median_baseline[i] <- median(b$score)
  trt$median_remission[i] <- median(r$score)
  trt$median_relapse[i] <- median(rl$score)
  trt$p_baseline_remission[i] <- wilcox.test(br$score.b, br$score.r,
                                             paired = TRUE)$p.value
  trt$p_remission_relapse[i] <- wilcox.test(rr$score.r, rr$score.rl,
                                            paired = TRUE)$p.value
}
cat("\n=== GSE212476 ===\n"); print(trt)

# GSE173706: check CHI3L2 Ensembl presence
eid <- suppressWarnings(mapIds(org.Hs.eg.db, keys = "CHI3L2",
                               keytype = "SYMBOL", column = "ENSEMBL"))
cat("\nCHI3L2 Ensembl:", paste(eid, collapse = ", "), "\n")
f <- "sources/raw/GSE173706/GSM5277170_NS-AR001.csv.gz"
ids <- fread(f, select = 1)[[1]]
cat("CHI3L2 present in GSE173706 sample NS-AR001:",
    any(eid %in% ids), "\n")

write.csv(m149, "data/signature/F3_replacement_GSE14905.csv", row.names = FALSE)
write.csv(trt, "data/signature/F3_replacement_GSE212476.csv", row.names = FALSE)
cat("DONE 46b\n")
