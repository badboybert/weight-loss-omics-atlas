R1 <- "<PROJECT>/signature-pivot/revision_R1"
a <- read.delim(file.path(R1,"02_drafts_in/2026-12-12_C41_D69-applied/ADDITIONAL_FILE_all_panels_draft19.tsv"), sep="\t", quote="", check.names=FALSE, stringsAsFactors=FALSE, comment.char="")
cat(dim(a), "\n"); print(names(a))
ic <- grep("dentity|ttrition|xclu|Sampling phase|n analy|N analy|Participants", names(a), value=TRUE); print(ic)
idc <- grep("dentity", names(a), value=TRUE)
for (i in seq_len(nrow(a))) { cat("##", a[i,1], "|", a[i,2], "| n:", paste(a[i, grep("^n|^N|analy", names(a))], collapse=" ; "), "\n"); for (k in idc) cat("   ", k, ":", a[i,k], "\n") }
