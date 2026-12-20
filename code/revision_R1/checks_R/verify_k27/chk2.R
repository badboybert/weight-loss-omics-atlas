tr <- "<PROJECT>/data/transcriptome"; raw <- file.path(tr,"raw")
rl <- function(p, n=-1) readLines(gzfile(p), n=n)
si <- read.delim(text=rl(file.path(raw,"GSE273902_Sample_Info.tsv.gz")), check.names=FALSE, row.names=1)
ct <- read.delim(text=rl(file.path(raw,"GSE273902_Counts_Table.tsv.gz")), check.names=FALSE, row.names=1)
gi <- read.delim(text=rl(file.path(raw,"GSE273902_Gene_Info.tsv.gz")), check.names=FALSE, quote="")
print(table(si$Visit)); print(table(table(si$Patient)))
tab <- read.delim(file.path(tr,"gse273902_blood_reversal_table.tsv"), check.names=FALSE)
cat("table rows", nrow(tab), "n_pairs", unique(tab$n_pairs), " |beta| quantiles", quantile(abs(tab$rev_beta), c(.5,.9,.99,1)), "\n")
ct <- ct[, rownames(si)]; lib <- colSums(ct); cpm <- sweep(ct, 2, lib, "/")*1e6
for (post in setdiff(unique(si$Visit),"V1")) {
  p1 <- si[si$Visit=="V1",]; p2 <- si[si$Visit==post,]; ids <- intersect(p1$Patient, p2$Patient)
  a <- rownames(p1)[match(ids,p1$Patient)]; b <- rownames(p2)[match(ids,p2$Patient)]
  for (tf in c("log2cpm1","log2count1","lincpm")) {
    X <- switch(tf, log2cpm1=log2(cpm+1), log2count1=log2(ct+1), lincpm=cpm)
    d <- rowMeans(X[,b,drop=FALSE]-X[,a,drop=FALSE]); names(d) <- gi$SYMBOL[match(rownames(ct), gi$GENEID)]
    k <- intersect(tab$mark_id, names(d)[!duplicated(names(d)) & !is.na(names(d))])
    dd <- d[match(k, names(d))]; tb <- tab$rev_beta[match(k, tab$mark_id)]
    cat(post, "pairs", length(ids), tf, "cor", round(cor(dd,tb),5), "max|diff|", signif(max(abs(dd-tb)),3), "median|diff|", signif(median(abs(dd-tb)),3), "\n")
  }
}
a <- rl(file.path(tr,"GSE48452_series_matrix.txt.gz")); a <- a[!startsWith(a,"!") & nzchar(a)]
m <- read.delim(text=a, check.names=FALSE, row.names=1); v <- as.matrix(m); cat("GSE48452 dim", dim(v), "range", range(v, na.rm=TRUE), "median", median(v, na.rm=TRUE), "\n")
for (f in c("GSE83352","GSE28358","GSE224310")) { p <- file.path(raw, paste0(f,"_series_matrix.txt.gz")); if (file.exists(p)) { a <- rl(p); a <- a[!startsWith(a,"!") & nzchar(a)]; v <- as.matrix(read.delim(text=a, check.names=FALSE, row.names=1)); cat(f, dim(v), "range", range(v,na.rm=TRUE), "median", median(v,na.rm=TRUE), "\n") } else cat(f,"matrix not at", p, "\n") }
