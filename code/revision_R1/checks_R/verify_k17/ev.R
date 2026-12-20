rd <- function(p) read.delim(p, sep="\t", quote="", check.names=FALSE, colClasses="character", na.strings=character(0), fileEncoding="UTF-8")
e <- rd("03_ledger/COHORT_TABLE_evidence_long.tsv")
cat(nrow(e), "rows\n"); print(sort(table(e$field), decreasing=TRUE)[1:60])
x <- e[e$field %in% c("country_setting","race_ethnicity"),]
for (i in seq_len(nrow(x))) cat("\n##", x$panel[i], "|", x$field[i], "| scope:", x$scope[i], "| verdict:", x$verdict[i], "\n  VALUE:", x$value_extracted[i], "\n  CORR:", x$corrected_value[i], "\n  WHERE:", substr(x$where[i],1,200), "\n  QUOTE:", substr(x$evidence_quote[i],1,500), "\n")
