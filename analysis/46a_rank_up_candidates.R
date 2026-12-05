# 46a: rank eligible up-regulated candidates for the F3 replacement dry run.
options(stringsAsFactors = FALSE)

cand_all <- read.csv("data/singlecell/KC_DE_3of3_consistent_genes.csv",
                     check.names = FALSE)
cand <- cand_all[cand_all$analysis == "KC_proliferating", ]
cand$gene <- toupper(trimws(cand$gene))
cand$direction <- ifelse(cand$median_log2FC > 0, "up", "down")
cand <- cand[!is.na(cand$gene) & cand$gene != "" &
             abs(cand$median_log2FC) >= 0.5, ]

d1 <- read.csv("data/feasibility/deg_GSE13355_lesion_vs_nonlesion.csv",
               check.names = FALSE)
d2 <- read.csv("data/feasibility/deg_GSE30999_lesion_vs_nonlesion.csv",
               check.names = FALSE)
d1$gene <- toupper(trimws(d1$gene)); d2$gene <- toupper(trimws(d2$gene))
d1 <- d1[!duplicated(d1$gene), ]; d2 <- d2[!duplicated(d2$gene), ]

m <- merge(d1[, c("gene", "logFC", "adj.P.Val")],
           d2[, c("gene", "logFC", "adj.P.Val")],
           by = "gene", suffixes = c("_GSE13355", "_GSE30999"))
m$same_direction <- sign(m$logFC_GSE13355) == sign(m$logFC_GSE30999)
m$sig_GSE13355 <- m$adj.P.Val_GSE13355 < 0.05 & abs(m$logFC_GSE13355) >= 0.5
m$sig_GSE30999 <- m$adj.P.Val_GSE30999 < 0.05 & abs(m$logFC_GSE30999) >= 0.5
m$primary <- m$same_direction & m$sig_GSE13355 & m$sig_GSE30999

sel <- merge(cand[, c("gene", "direction", "median_log2FC")], m, by = "gene")
sel <- sel[!grepl("^RP[LS]", sel$gene) & !grepl("^MT-", sel$gene) &
           !grepl("TOTALSEQ", sel$gene) & !grepl("^AHH", sel$gene) &
           abs(sel$median_log2FC) <= 6, ]

up <- sel[sel$direction == "up" & sel$primary, ]
up <- up[order(-abs(up$median_log2FC)), ]
up$rank <- seq_len(nrow(up))

cat("Eligible up genes:", nrow(up), "\n")
print(up[1:25, c("rank", "gene", "median_log2FC",
                  "logFC_GSE13355", "adj.P.Val_GSE13355",
                  "logFC_GSE30999", "adj.P.Val_GSE30999")],
      row.names = FALSE)

current <- read.csv("data/signature/KC_proliferating_signature.csv",
                    stringsAsFactors = FALSE)
cat("\nCurrent up genes and their ranks:\n")
print(up[up$gene %in% current$gene[current$direction == "up"],
         c("rank", "gene", "median_log2FC")], row.names = FALSE)

cat("\nRank 16 (replacement candidate):", up$gene[16], "\n")

d149 <- read.csv("data/feasibility/deg_GSE14905_lesion_vs_nonlesion.csv",
                 check.names = FALSE)
d149$gene <- toupper(trimws(d149$gene))
d149 <- d149[!duplicated(d149$gene), ]
cand_row <- up[16, ]
c149 <- d149[d149$gene == cand_row$gene, ]
cat("GSE14905:", cand_row$gene, "logFC=", c149$logFC,
    "adj.P=", c149$adj.P.Val, "\n")
cat("GSE14905 direction matches single-cell:",
    sign(c149$logFC) == sign(cand_row$median_log2FC), "\n")

write.csv(up[, c("rank", "gene", "direction", "median_log2FC",
                 "logFC_GSE13355", "adj.P.Val_GSE13355",
                 "logFC_GSE30999", "adj.P.Val_GSE30999")],
          "data/signature/F3_replacement_candidate_ranking.csv",
          row.names = FALSE)
cat("DONE 46a\n")
