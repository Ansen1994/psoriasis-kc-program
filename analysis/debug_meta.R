p <- read.csv('data/feasibility/sample_audit_GSE13355.csv', stringsAsFactors = FALSE)
cat('GSE13355 condition table\n')
print(table(p$condition))
cat('subject condition table dimensions\n')
tab <- table(p$subject, p$condition)
print(dim(tab)); print(colnames(tab)); print(head(tab))
keep <- rownames(tab)[tab[, 'lesion'] > 0 & tab[, 'nonlesion'] > 0]
cat('paired subjects', length(keep), '\n')
q <- p[p$subject %in% keep & p$condition %in% c('lesion','nonlesion'), ]
print(table(q$condition)); print(length(unique(q$subject)))

p <- read.csv('data/feasibility/sample_audit_GSE30999.csv', stringsAsFactors = FALSE)
cat('GSE30999 condition table\n')
print(table(p$condition))
tab <- table(p$subject, p$condition)
print(dim(tab)); print(colnames(tab)); print(head(tab))
keep <- rownames(tab)[tab[, 'lesion'] > 0 & tab[, 'nonlesion'] > 0]
cat('paired subjects', length(keep), '\n')
q <- p[p$subject %in% keep & p$condition %in% c('lesion','nonlesion'), ]
print(table(q$condition)); print(length(unique(q$subject)))
