rd <- function(p) read.delim(p, sep="\t", quote="", check.names=FALSE, colClasses="character", na.strings=character(0), fileEncoding="UTF-8")
a <- rd("01_tables_out/2026-12-11_K16_reply-to-C22-C23/ADDITIONAL_FILE_all_panels_draft7.tsv")
b <- rd("02_drafts_in/2026-12-11_C24_K16-applied/ADDITIONAL_FILE_all_panels_draft8.tsv")
cat("dims", dim(a), dim(b), "\n"); cat("same colnames", identical(names(a), names(b)), "\n"); print(names(a))
stopifnot(identical(dim(a), dim(b)))
w <- which(a != b, arr.ind=TRUE)
cat("n differing cells", nrow(w), "\n")
d <- data.frame(row=w[,1], panel=a[w[,1],1], col=names(a)[w[,2]], d7=a[w], d8=b[w])
d <- d[order(d$row),]
lg <- rd("02_drafts_in/2026-12-11_C24_K16-applied/AF_draft8_changes.tsv")
cat("log rows", nrow(lg), "\n")
for (i in seq_len(nrow(d))) { m <- which(lg[[2]]==d$col[i] & lg[[3]]==d$d7[i] & lg[[4]]==d$d8[i]); cat(d$row[i], "|", d$panel[i], "|", d$col[i], "| logged:", length(m), "| logpanel:", paste(lg[[1]][m],collapse=","), "\n") }
for (i in seq_len(nrow(lg))) { m <- which(d$col==lg[[2]][i] & d$d7==lg[[3]][i] & d$d8==lg[[4]][i]); if(!length(m)) cat("LOG ROW NOT MADE:", lg[[1]][i], lg[[2]][i], "\n") }
write.table(d, "04_analysis/verify_k17/af_d7_d8_cell_diff.tsv", sep="\t", quote=FALSE, row.names=FALSE, fileEncoding="UTF-8")
# byte-level line count
cat("lines", length(readLines("01_tables_out/2026-12-11_K16_reply-to-C22-C23/ADDITIONAL_FILE_all_panels_draft7.tsv")), length(readLines("02_drafts_in/2026-12-11_C24_K16-applied/ADDITIONAL_FILE_all_panels_draft8.tsv")), "\n")
cc <- which(names(b)=="Country; race or ethnicity")
print(data.frame(panel=b[[1]], set=b[[grep("set", names(b), ignore.case=TRUE)[1]]], cre=b[[cc]]), right=FALSE)
