options(stringsAsFactors = FALSE)
f <- read.csv("data/signature/F3_replacement_corrected_bootstrap.csv",
              check.names = FALSE)
s <- read.csv("data/signature/KC_proliferating_signature.csv",
              check.names = FALSE)
g30 <- c(setdiff(s$gene, "F3"), "CHI3L2")
g29 <- setdiff(s$gene, "F3")
for (label in c("30-gene replacement", "29-gene drop F3")) {
  g <- if (label == "30-gene replacement") g30 else g29
  x <- f$selection_frequency[match(g, f$gene)]
  x[is.na(x)] <- 0
  cat(label, ": mean=", round(mean(x), 3), " min=", round(min(x), 3),
      " genes<0.6=", sum(x < 0.6), "\n", sep = "")
}
x <- data.frame(gene = g30,
                selection_frequency =
                  f$selection_frequency[match(g30, f$gene)])
x$selection_frequency[is.na(x$selection_frequency)] <- 0
print(x[order(x$selection_frequency), ], row.names = FALSE)
cat("DONE 46f\n")
