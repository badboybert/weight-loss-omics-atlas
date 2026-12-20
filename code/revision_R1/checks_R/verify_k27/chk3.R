tr <- "<PROJECT>/data/transcriptome"; raw <- file.path(tr,"raw")
rl <- function(p, n=-1) readLines(gzfile(p), n=n)
for (g in c("GSE83352","GSE273902","GSE48452","GSE28358","GSE224310")) { p <- file.path(raw, paste0(g,"_series_matrix.txt.gz")); if(!file.exists(p)) p <- file.path(tr, paste0(g,"_series_matrix.txt.gz")); a <- rl(p); h <- a[grepl("^!Sample_data_processing|^!Series_summary|^!Sample_value", a)]
  for (x in h) { f <- unique(strsplit(x, "\t")[[1]][-1]); cat(g, substr(strsplit(x,"\t")[[1]][1],1,30), ":", substr(paste(head(f,2), collapse=" | "),1,420), "\n") } }
si <- read.delim(text=rl(file.path(raw,"GSE273902_Sample_Info.tsv.gz")), check.names=FALSE, row.names=1)
ct <- read.delim(text=rl(file.path(raw,"GSE273902_Counts_Table.tsv.gz")), check.names=FALSE, row.names=1)
gi <- read.delim(text=rl(file.path(raw,"GSE273902_Gene_Info.tsv.gz")), check.names=FALSE, quote="")
tab <- read.delim(file.path(tr,"gse273902_blood_reversal_table.tsv"), check.names=FALSE)
ct <- ct[, rownames(si)]; p1 <- si[si$Visit=="V1",]; p2 <- si[si$Visit=="V4",]; ids <- intersect(p1$Patient,p2$Patient); a <- rownames(p1)[match(ids,p1$Patient)]; b <- rownames(p2)[match(ids,p2$Patient)]
sub <- ct[, c(a,b)]; lib <- colSums(sub); sym <- gi$SYMBOL[match(rownames(ct), gi$GENEID)]
for (tf in c("cpm1_paired_lib","cpm_filt","voom")) {
  cpm <- sweep(sub,2,lib,"/")*1e6
  X <- switch(tf, cpm1_paired_lib=log2(cpm+1), cpm_filt=log2(cpm+1), voom=log2(sweep(sub+0.5,2,lib+1,"/")*1e6))
  d <- rowMeans(X[,b]-X[,a]); ok <- !is.na(sym) & !duplicated(sym) & sym %in% tab$mark_id
  dd <- d[ok]; tb <- tab$rev_beta[match(sym[ok], tab$mark_id)]
  cat(tf, "n", sum(ok), "cor", round(cor(dd,tb),5), "slope", round(coef(lm(tb~dd))[2],4), "median diff", signif(median(tb-dd),3), "max|diff|", signif(max(abs(dd-tb)),3), "\n") }
