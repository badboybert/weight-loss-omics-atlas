# Independent verifier: shared readers. No code from build_panels.py / p12_replication.py is used.
TX  <- "<PROJECT>/data/transcriptome"
OUT <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12"
A04 <- dirname(OUT)

unq <- function(x) gsub('^"|"$', "", x)

read_sm <- function(path) {
  L <- readLines(gzfile(path), warn = FALSE)
  if (length(L) < 50) stop("series matrix nearly empty: ", path)
  hdr <- L[grepl("^!Sample_", L)]
  sp <- strsplit(hdr, "\t", fixed = TRUE)
  key <- vapply(sp, `[`, "", 1)
  vals <- lapply(sp, function(v) unq(v[-1]))
  meta <- data.frame(gsm = vals[[which(key == "!Sample_geo_accession")[1]]],
                     title = vals[[which(key == "!Sample_title")[1]]], stringsAsFactors = FALSE)
  for (i in which(key == "!Sample_characteristics_ch1")) {
    v <- vals[[i]]
    k <- unique(trimws(sub(":.*$", "", v[grepl(":", v)])))
    if (length(k) != 1) { cat("NOTE mixed characteristic keys in row", i, ":", paste(k, collapse = "|"), "\n"); k <- paste(k, collapse = "|") }
    meta[[k]] <- trimws(sub("^[^:]*:", "", v))
  }
  for (extra in c("!Sample_source_name_ch1", "!Sample_description")) {
    j <- which(key == extra)
    if (length(j)) meta[[sub("!Sample_", "", extra)]] <- vals[[j[1]]]
  }
  b <- which(L == "!series_matrix_table_begin"); e <- which(L == "!series_matrix_table_end")
  expr <- NULL
  if (length(b) && e - b > 2) {
    tab <- read.delim(text = L[(b + 1):(e - 1)], header = TRUE, check.names = FALSE, quote = "\"",
                      stringsAsFactors = FALSE, na.strings = c("", "NA", "null", "NaN"))
    expr <- as.matrix(tab[, -1]); storage.mode(expr) <- "double"
    rownames(expr) <- as.character(tab[[1]])
    stopifnot(identical(colnames(expr), meta$gsm))
  }
  list(meta = meta, expr = expr)
}

read_geo_annot <- function(path) {   # GEO .annot.gz -> data.frame(ID, symbol)
  L <- readLines(gzfile(path), warn = FALSE)
  b <- which(L == "!platform_table_begin"); e <- which(L == "!platform_table_end")
  if (!length(e)) e <- length(L) + 1
  tab <- read.delim(text = L[(b + 1):(e - 1)], header = TRUE, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
  data.frame(ID = as.character(tab$ID), symbol = tab[["Gene symbol"]], stringsAsFactors = FALSE)
}

# My collapse rule (differs from the code under test): keep probes mapped to exactly one symbol;
# per gene take the MEAN of all its probes (uses no outcome and no baseline/post distinction).
collapse_mean <- function(expr, sym) {
  ok <- !is.na(sym) & sym != "" & !grepl("///", sym, fixed = TRUE) & stats::complete.cases(expr)
  s <- rowsum(expr[ok, , drop = FALSE], sym[ok]); n <- as.vector(table(sym[ok])[rownames(s)])
  s / n
}

paired_stats <- function(D) {   # D genes x participants (post - pre)
  n <- ncol(D); m <- rowMeans(D); sd <- apply(D, 1, sd)
  d <- ifelse(sd > 0, m / sd, 0)
  p <- 2 * pt(-abs(d) * sqrt(n), n - 1)
  data.frame(gene = rownames(D), mean = m, sd = sd, d = d, p = p, q = p.adjust(p, "BH"), n = n, stringsAsFactors = FALSE)
}
