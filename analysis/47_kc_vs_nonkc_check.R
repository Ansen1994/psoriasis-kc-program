d <- read.csv("data/validation/GSE173706_signature_by_cell_class.csv",
              stringsAsFactors = FALSE)
k <- d[d$cell_class == "KC", c("sample", "signature_score")]
n <- d[d$cell_class != "KC", c("sample", "signature_score")]
m <- merge(k, n, by = "sample", suffixes = c(".kc", ".nonkc"))
print(wilcox.test(m$signature_score.kc, m$signature_score.nonkc, paired = TRUE))
cat("median KC:", median(m$signature_score.kc), "\n")
cat("median non-KC:", median(m$signature_score.nonkc), "\n")
cat("median diff:", median(m$signature_score.kc - m$signature_score.nonkc), "\n")
cat("KC > non-KC:", sum(m$signature_score.kc > m$signature_score.nonkc),
    "/", nrow(m), "\n")
