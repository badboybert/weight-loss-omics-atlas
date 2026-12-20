suppressMessages(library(data.table))
B <- "02_drafts_in/"
rd <- function(f) fread(f, sep="\t", header=TRUE, colClasses="character", quote="", encoding="UTF-8", na.strings=NULL)
o <- rd("04_analysis/verify_k16/d2_afdiff.tsv"); lg <- rd(paste0(B,"2026-12-11_C23_reader-round-3/AF_draft6_changes.tsv"))
k1 <- paste(o$panel,o$col); k2 <- paste(lg$Panel,lg$Column)
cat("in diff not log:", setdiff(k1,k2), "\nin log not diff:", setdiff(k2,k1), "\n dup log:", sum(duplicated(k2)), "\n")
ev <- rd("03_ledger/COHORT_TABLE_evidence_long.tsv")
cat("panels:\n"); print(ev[, .N, by=.(group,panel)])
cat("fields:\n"); print(sort(unique(ev$field)))
