B <- "<PROJECT>/signature-pivot/revision_R1/02_drafts_in/2026-12-11_C23_reader-round-3/"
wc <- function(s) { s <- gsub("<sup>[^<]*</sup>", "", s); s <- gsub("\\*\\*", "", s); length(strsplit(trimws(s), "\\s+")[[1]]) }
L <- readLines(paste0(B,"FIGURE_LEGENDS_draft10.md"), encoding="UTF-8"); i <- grep("^\\*\\*Fig\\. [0-9]", L)
for (k in i) cat(substr(L[k],3,9), "title", wc(sub("^\\*\\*Fig\\. [0-9] ", "", L[k])), "body", wc(L[k+1]), "\n")
T <- readLines(paste0(B,"TABLE1_draft4.md"), encoding="UTF-8"); j <- grep("^Values are mean", T)
cat("Table1 title", wc(sub("^\\*\\*Table 1 ","",T[1])), " legend (sup letters removed)", wc(paste(T[j:length(T)], collapse=" ")), "\n")
Bk <- readLines(paste0(B,"BACKGROUND_draft4.md"), encoding="UTF-8"); Bk <- Bk[!grepl("^##", Bk) & nzchar(Bk)]
cat("Background words", wc(paste(Bk, collapse=" ")), " without bracketed citations", wc(gsub("\\[[^]]*\\]", "", paste(Bk, collapse=" "))), " paragraphs", length(Bk), "\n"); for (p in Bk) cat(wc(p), "")
A <- readLines(paste0(B,"ADDITIONAL_FILE_all_panels_legend_draft3.md"), encoding="UTF-8"); cat("\nAF legend all lines", wc(paste(A[nzchar(A)], collapse=" ")), "\n"); print(substr(A[1:3],1,120))
