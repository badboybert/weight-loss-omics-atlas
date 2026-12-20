library(data.table)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
a <- fread(file.path(R1,"01_tables_out/2026-12-10_K12_reply-to-C18/ADDITIONAL_FILE_all_panels_draft2.tsv"), sep="\t", header=TRUE, colClasses="character", quote="", na.strings=NULL, encoding="UTF-8")
b <- fread(file.path(R1,"02_drafts_in/2026-12-10_C19_K12-applied/ADDITIONAL_FILE_all_panels_draft3.tsv"), sep="\t", header=TRUE, colClasses="character", quote="", na.strings=NULL, encoding="UTF-8")
cat("dims", dim(a), "|", dim(b), "\n")
cat("names identical:", identical(names(a), names(b)), "\n")
print(names(b))
n <- 0
for (j in seq_along(names(b))) for (i in seq_len(nrow(b))) if (!identical(a[[j]][i], b[[j]][i])) { n <- n+1
  cat(sprintf("\n[%d] row %d (%s | %s) col %d '%s'\n  OLD: %s\n  NEW: %s\n", n, i, b[[1]][i], b[[2]][i], j, names(b)[j], a[[j]][i], b[[j]][i])) }
cat("\nchanged cells:", n, "\n")
# raw line counts / field counts
for (f in c("01_tables_out/2026-12-10_K12_reply-to-C18/ADDITIONAL_FILE_all_panels_draft2.tsv","02_drafts_in/2026-12-10_C19_K12-applied/ADDITIONAL_FILE_all_panels_draft3.tsv")) { L <- readLines(file.path(R1,f), encoding="UTF-8"); cat(f, length(L), "lines; fields:", paste(names(table(lengths(strsplit(L,"\t",fixed=TRUE)))),collapse=","), "\n") }
