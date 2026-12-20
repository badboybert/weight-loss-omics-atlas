suppressMessages({library(data.table); library(jsonlite)})
options(width=250, warn=1)
R1 <- "<PROJECT>/signature-pivot/revision_R1"; SITE <- file.path(R1, "06_atlas/site/data")
V <- readRDS("v1.rds"); A <- V$ALL; reg <- V$reg
A[, tq := ifelse(reg$source[i+1]=="rebuilt", qt(0.975, pmax(n-1,1)), 1.96)]
A[, ci_lo := effect - tq*se]; A[, ci_hi := effect + tq*se]
A[, key := toupper(feature)]
A[, nonascii := grepl("[^\\x01-\\x7F]", feature, perl=TRUE)]
shard_of <- function(k) { s <- substr(k,1,2); s <- gsub("[^A-Z0-9]", "_", s); s <- paste0(s, strrep("_", pmax(0, 2-nchar(s)))); s }
A[, sh := shard_of(key)]
A[, rk := seq_len(.N), by=.(layer, i, key)]
sg <- function(v,k) { o <- suppressWarnings(as.numeric(sprintf(paste0("%.",k,"g"), v))); o[is.na(v)] <- NA; o }
set.seed(20261211)
for (lay in c("transcriptome","proteome","metabolome")) {
  cat("\n================ ", lay, " ================\n")
  fs <- list.files(file.path(SITE,"idx",lay), pattern="\\.json$")
  S <- rbindlist(lapply(fs, function(f) { v <- fromJSON(file.path(SITE,"idx",lay,f), simplifyVector=FALSE)
    if (!length(v)) return(NULL)
    rbindlist(lapply(seq_along(v), function(j) { rows <- v[[j]]
      m <- t(vapply(rows, function(r) { stopifnot(length(r)==10); vapply(r, function(z) if (is.null(z)) NA_real_ else as.numeric(z), 0) }, numeric(10)))
      data.table(file=sub("\\.json$","",f), kk=names(v)[j], m) })) }))
  setnames(S, c("file","key","i","effect","se","ci_lo","ci_hi","n","p","q","d","t"))
  Encoding(S$key) <- "UTF-8"
  S[, rk := seq_len(.N), by=.(i, key)]
  a <- A[layer==lay]
  cat("shard files:", length(fs), " shard rows:", nrow(S), " table rows:", nrow(a), " distinct keys shards:", uniqueN(S$key), " distinct toupper(feature):", uniqueN(a$key), " distinct features:", uniqueN(a$feature), "\n")
  cat("key in a file other than the rule's shard:", sum(S$file != shard_of(S$key)), "; keys present in >1 file:", S[, uniqueN(file), by=key][V1>1, .N], "\n")
  cnt <- merge(S[, .(shard=.N), by=i], a[, .(table=.N), by=i], by="i", all=TRUE); cat("comparisons with count mismatch:", cnt[is.na(shard)|is.na(table)|shard!=table, .N], "of", nrow(cnt), "\n")
  M <- merge(a, S, by=c("i","key","rk"), all=TRUE, suffixes=c(".e",".s"))
  cat("rows only in tables:", M[is.na(file), .N], " rows only in shards:", M[is.na(feature), .N], "\n")
  if (M[is.na(file), .N]) print(head(M[is.na(file), .(i, feature, key, nonascii)], 20))
  if (M[is.na(feature), .N]) print(head(M[is.na(feature), .(i, key, file)], 20))
  M <- M[!is.na(file) & !is.na(feature)]
  for (cn in c("effect","se","ci_lo","ci_hi","n","p","q","d","t")) { e <- M[[paste0(cn,".e")]]; s <- M[[paste0(cn,".s")]]
    ex <- if (cn=="n") e else sg(e, if (cn %in% c("p","q")) 3 else 4)
    bad <- which(xor(is.na(ex), is.na(s)) | (!is.na(ex) & !is.na(s) & abs(ex-s) > 1e-9*abs(ex)))
    rel <- suppressWarnings(max(abs(e-s)/pmax(abs(e),1e-300), na.rm=TRUE))
    cat(sprintf("  %-6s ALL %d rows: exact-rounding mismatches %d ; NA-pattern mismatches %d ; max rel diff vs unrounded %.3g\n", cn, nrow(M), length(bad), sum(xor(is.na(ex), is.na(s))), rel))
    if (length(bad)) print(head(M[bad, c("i","feature", paste0(cn,c(".e",".s"))), with=FALSE], 5)) }
  smp <- M[sample(.N, 300)]; cat("random spot-check 300 rows (seed 20261211): all 9 values within 4/3 sig digits:", all(sapply(c("effect","se","ci_lo","ci_hi","n","p","q","d","t"), function(cn) { e<-smp[[paste0(cn,".e")]]; s<-smp[[paste0(cn,".s")]]; all(is.na(e)==is.na(s)) && all(abs(e-s) <= 6e-3*abs(e), na.rm=TRUE) })), "\n")
  # collisions
  kk <- a[, .(nvar=uniqueN(feature), vars=paste(unique(feature), collapse=" | ")), by=key]
  cat("keys with >1 distinct original name (case collisions):", kk[nvar>1, .N], " involving", kk[nvar>1, sum(nvar)], "names\n"); print(head(kk[nvar>1], 40))
  dd <- a[, .N, by=.(i, key)][N>1]; cat("(comparison,key) pairs with >1 row:", nrow(dd), " (rows involved", sum(dd$N), "); of these from case collisions within a table:", a[, .(nv=uniqueN(feature)), by=.(i,key)][nv>1, .N], "\n")
  print(dd[, .(pairs=.N, rows=sum(N), maxN=max(N)), by=i][, cid := reg$cid[i+1]][])
  # features list
  F <- fromJSON(file.path(SITE,"features",paste0(lay,".json"))); Encoding(F) <- "UTF-8"
  cat("features json:", length(F), " distinct:", uniqueN(F), " all in tables:", all(F %in% a$feature), " table names NOT in list:", length(setdiff(unique(a$feature), F)), " toupper(F) covers all keys:", setequal(toupper(F), unique(S$key)), "\n")
  # awkward names
  u <- unique(a[, .(feature, key, sh, nonascii)])
  cat("awkward: slash", u[grepl("/", feature), .N], " comma", u[grepl(",", feature), .N], " lower-case letters", u[grepl("[a-z]", feature), .N], " leading digit", u[grepl("^[0-9]", feature), .N],
      " non-ASCII", u[nonascii==TRUE, .N], " leading/trailing space", u[feature != trimws(feature), .N], " inner double space", u[grepl("  ", feature), .N], " tab/newline", u[grepl("[\t\r\n]", feature), .N], " quote", u[grepl("\"", feature), .N], " length<2", u[nchar(feature)<2, .N],
      " date-like", u[grepl("^[0-9]{1,2}-(Mar|Sep|Dec|Oct|Feb|Nov|Apr|Jun)$|^(MARCH|SEPT|DEC)[0-9]+$", feature, ignore.case=TRUE), .N], " NA-like", u[feature %in% c("NA","nan","None","NULL",""), .N], "\n")
  print(u[nonascii==TRUE][1:min(.N,15)]); print(u[nchar(feature)<2]); print(u[feature %in% c("NA","nan","None","NULL","")]); print(head(u[grepl("^[0-9]{1,2}-(Mar|Sep|Dec|Oct|Feb|Nov|Apr|Jun)$", feature, ignore.case=TRUE)],10))
  aw <- rbind(u[grepl("/", feature)][sample(.N, min(.N,15))], u[grepl(",", feature)][sample(.N, min(.N,15))], u[grepl("[a-z]", feature)][sample(.N, min(.N,15))], u[grepl("^[0-9]", feature)][sample(.N, min(.N,15))], u[nonascii==TRUE], u[key %in% kk[nvar>1, key]][1:min(.N,20)])
  aw <- unique(aw); awm <- merge(aw[, .(feature)], M, by="feature")
  ok <- sapply(c("effect","se","ci_lo","ci_hi","n","p","q","d","t"), function(cn) { e<-awm[[paste0(cn,".e")]]; s<-awm[[paste0(cn,".s")]]; all(is.na(e)==is.na(s)) && all(abs(e-s) <= 6e-3*abs(e), na.rm=TRUE) })
  cat("awkward-name check:", nrow(aw), "names,", nrow(awm), "feature x comparison rows; present in shard under the rule's file:", all(awm$file == awm$sh), "; values ok:", all(ok), "\n")
  if (lay=="transcriptome") { cat("\n== Q7 SCD ==\n"); s <- S[key=="SCD"]; s[, cid := reg$cid[i+1]]; s[, aid := reg$aid[i+1]]; print(s[, .(i, cid, effect, ci_lo, ci_hi, n, p, q, d)])
    cat("SCD rows:", nrow(s), " comparisons:", uniqueN(s$i), " panels (atlas ids):", uniqueN(s$aid), " transcriptome comparisons total:", a[, uniqueN(i)], " panels total:", uniqueN(reg[layer=="transcriptome", aid]), "\n")
    print(a[feature=="SCD" | key=="SCD", .(cid, feature, effect, se, n, p, q)][grepl("diogenes|kerr", cid)], digits=10) }
}
