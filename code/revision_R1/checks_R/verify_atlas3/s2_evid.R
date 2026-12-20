library(data.table)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
e <- fread(file.path(R1,"03_ledger/COHORT_TABLE_evidence_long.tsv"), sep="\t", quote="", na.strings=NULL)
cat(nrow(e), "rows\n"); print(e[, .N, by=.(group,panel)][order(panel)], nrow=200)
print(sort(unique(e$field)))
show <- function(pat, fpat=".") { x <- e[grepl(pat, panel, ignore.case=TRUE) & grepl(fpat, field)]; for (i in seq_len(nrow(x))) cat("\n[", x$panel[i], "|", x$field[i], "|", x$scope[i], "|", x$verdict[i], "]\n VALUE:", x$value_extracted[i], "\n WHERE:", substr(x$where[i],1,200), "\n QUOTE:", substr(x$evidence_quote[i],1,700), "\n CORR:", x$corrected_value[i], "\n") }
a <- commandArgs(TRUE); show(a[1], if(length(a)>1) a[2] else ".")
