d <- read.csv("data/validation/GSE173706_KC_state_by_sample.csv",
              stringsAsFactors = FALSE)
tot <- aggregate(n_cells ~ sample, d, sum)
names(tot)[2] <- "total"
d <- merge(d, tot, by = "sample")
d$prop <- 100 * d$n_cells / d$total

for (st in sort(unique(d$kc_state_independent))) {
  x <- d[d$kc_state_independent == st, ]
  pairs <- merge(
    x[x$condition == "lesion", c("donor", "prop")],
    x[x$condition == "nonlesion", c("donor", "prop")],
    by = "donor", suffixes = c(".L", ".NL")
  )
  if (nrow(pairs) == 0) next
  delta <- pairs$prop.L - pairs$prop.NL
  cat(sprintf("%s: n=%d up=%d down=%d median=%.2f\n", st, nrow(pairs),
              sum(delta > 0), sum(delta < 0), median(delta)))
}

cat("\nMedian signature by state/condition:\n")
agg <- aggregate(mean_signature ~ kc_state_independent + condition, d, median)
print(agg, row.names = FALSE)
cat("DONE 48\n")
