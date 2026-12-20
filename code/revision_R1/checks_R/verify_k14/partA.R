d <- "02_drafts_in/"
A <- paste0(d,"2026-12-10_C19_K12-applied/"); B <- paste0(d,"2026-12-10_C20_K13-applied/")
rd <- function(f) readLines(f, encoding="UTF-8", warn=FALSE)
r10 <- rd(paste0(A,"RESULTS_sections_1_7_draft10.md")); r11 <- rd(paste0(B,"RESULTS_sections_1_7_draft11.md"))
stopifnot(length(r10)>40, length(r11)>40)
sent <- function(x){x <- x[!grepl("^#",x) & nzchar(x)]; s <- unlist(strsplit(x,"(?<=[.\\]\\)])\\s+(?=[A-Z])",perl=TRUE)); s}
s10 <- sent(r10); s11 <- sent(r11)
cat("sentences",length(s10),length(s11),"\n")
cat("only in 10:\n"); print(setdiff(s10,s11)); cat("only in 11:\n"); print(setdiff(s11,s10))
n <- function(x) gsub("Fig\\. 3[abc]","Fig. 3X",x)
cat("after masking 3a/b/c, multiset identical:", identical(sort(n(s10)),sort(n(s11))),"\n")
cat("headings diff:\n"); print(setdiff(grep("^#",r10,value=TRUE),grep("^#",r11,value=TRUE))); print(setdiff(grep("^#",r11,value=TRUE),grep("^#",r10,value=TRUE)))
L <- rd(paste0(B,"FIGURE_LEGENDS_draft7.md"))
wc <- function(x){x <- gsub("\\*\\*","",x); length(strsplit(trimws(x),"\\s+")[[1]])}
ti <- grep("^\\*\\*Fig\\. ",L)
for(i in ti) cat(substr(L[i],3,8)," title words (excl 'Fig. N'):", wc(L[i])-2, " legend words:", wc(L[i+1]), " total:", wc(L[i])+wc(L[i+1]), "\n")
