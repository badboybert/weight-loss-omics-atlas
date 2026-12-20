library(data.table); library(jsonlite)
R1 <- "<PROJECT>/signature-pivot/revision_R1"; D <- file.path(R1,"06_atlas/site/data")
reg <- fromJSON(file.path(D,"registry.json")); C <- as.data.table(reg$comparisons)
shk <- function(k) { s <- gsub("[^A-Z0-9]", "_", substr(k,1,2)); ifelse(nchar(s)<2, paste0(s,"_"), s) }
for (lay in c("metabolome","proteome")) { fs <- list.files(file.path(D,"idx",lay), full.names=TRUE); S <- lapply(fs, fromJSON, simplifyVector=FALSE); names(S) <- sub(".json","",basename(fs)); bad <- 0; tot <- 0; miss <- 0; ab <- 0
  for (i in which(C$layer==lay)) { s <- fread(text=readLines(gzfile(file.path(D,C$file[i]))), sep="\t", quote="", na.strings=""); s[, K:=toupper(feature)]
    for (j in seq_len(nrow(s))) { e <- S[[shk(s$K[j])]][[s$K[j]]]; rr <- Filter(function(z) z[[1]]==C$i[i], e); if (!length(rr)) { miss <- miss+1; next }
      w <- if ("assay_row" %in% names(s) && !is.na(s$assay_row[j])) Filter(function(z) length(z)>=11 && z[[11]]==s$assay_row[j], rr) else Filter(function(z) length(z)<11, rr)
      if (length(w)!=1) { ab <- ab+1; next }; z <- w[[1]]; tot <- tot+1; f <- function(v) if (is.null(v)) NA_real_ else as.numeric(v)
      cmp <- function(x, y, k) (is.na(x)&is.na(y)) | (!is.na(x)&!is.na(y)&abs(x-y)<=abs(y)*10^(1-k)+1e-300)
      if (!(cmp(f(z[[2]]), s$effect[j],4) && cmp(f(z[[3]]), s$se[j],4) && cmp(f(z[[7]]), s$p[j],3) && cmp(f(z[[8]]), s$q[j],3) && cmp(f(z[[9]]), s$d[j],4) && identical(as.integer(f(z[[6]])), as.integer(s$n[j])))) bad <- bad+1 } }
  cat(lay, ": table rows found in idx with matching values", tot-bad, "of", tot, "; no idx entry", miss, "; assay-row ambiguity", ab, "\n") }
