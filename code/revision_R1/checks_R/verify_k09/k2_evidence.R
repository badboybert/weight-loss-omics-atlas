x <- read.delim("03_ledger/COHORT_TABLE_evidence_long.tsv", quote="", stringsAsFactors=FALSE, check.names=FALSE)
cat(dim(x), "\n"); print(names(x))
print(sort(table(x[[2]]), decreasing=TRUE)[1:60])
cat(length(unique(x[[1]])), "panels\n"); print(unique(x[[1]]))
