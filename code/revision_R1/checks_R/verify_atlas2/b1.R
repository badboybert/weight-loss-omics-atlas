suppressMessages({library(data.table); library(jsonlite)})
R1 <- "<PROJECT>/signature-pivot/revision_R1"
V <- file.path(R1, "04_analysis/verify_atlas2"); D <- file.path(R1, "06_atlas/site/data")
reg <- fromJSON(file.path(D, "registry.json"))$comparisons
RG <- fread(file.path(R1, "03_ledger/REGISTRY.tsv"), sep = "\t", quote = "", na.strings = NULL)
stopifnot(nrow(RG) == 49, nrow(reg) == 49, all(reg$i == 0:48))
reg$pq <- sub("\\.parquet$", ".tsv", RG$atlas_file)
me <- reg[reg$layer == "methylome", ]; cat("methylome comparisons:", nrow(me), "\n")
print(me[, c("i", "id", "source", "n", "features", "design", "pq")])
s6 <- function(x) { o <- sprintf("%.6g", x); o[is.na(x)] <- ""; o }
tinv <- function(df) { z <- 1.959964; z3 <- z^3; z5 <- z^5; z7 <- z^7; z + (z3 + z) / (4 * df) + (5 * z5 + 16 * z3 + 3 * z) / (96 * df * df) + (3 * z7 + 19 * z5 + 17 * z3 - 15 * z) / (384 * df^3) }
num <- c("effect", "se", "n", "p", "q", "d"); ALL <- list(); res <- list()
for (r in seq_len(nrow(me))) {
  P <- fread(file.path(V, "dump", me$pq[r]), sep = "\t", quote = "", na.strings = "", colClasses = list(character = "feature"), select = c("feature", num))
  Tc <- fread(file.path(V, "tab", sub("tables/", "", sub("\\.gz$", "", me$file[r]))), sep = "\t", quote = "", na.strings = NULL, colClasses = "character")
  stopifnot(nrow(P) > 1000)
  o <- list(id = me$id[r], rows_pq = nrow(P), rows_tab = nrow(Tc), reg_features = me$features[r], cols = paste(names(Tc), collapse = ","))
  o$feat_identical_order <- nrow(P) == nrow(Tc) && all(P$feature == Tc$feature)
  o$dup_feature <- sum(duplicated(P$feature)); o$dup_upper <- sum(duplicated(toupper(P$feature)))
  o$inf_pq <- sum(sapply(P[, ..num], function(x) sum(is.infinite(x)))); o$inf_tab <- sum(sapply(Tc, function(x) sum(grepl("inf|nan", x, ignore.case = TRUE) & !grepl("[a-df-hj-mo-z]{3}", x))))
  E <- copy(P); z <- !is.na(E$se) & E$se == 0; o$se0 <- sum(z); E[z, c("effect", "se", "p", "q", "d") := NA_real_]
  if (grepl("between-arm", me$design[r])) E[, d := NA_real_]
  for (k in num) { a <- s6(E[[k]]); b <- Tc[[k]]; if (k == "n") { a <- ifelse(is.na(E$n), "", sprintf("%.6g", as.numeric(E$n))) }
    bad <- a != b; nb <- sum(bad)
    if (nb) { x <- E[[k]][bad]; y <- suppressWarnings(as.numeric(b[bad])); real <- sum(is.na(x) != is.na(y) | (!is.na(x) & abs(x - y) > 6e-6 * abs(x)), na.rm = TRUE) } else real <- 0
    o[[paste0("strdiff_", k)]] <- nb; o[[paste0("real_", k)]] <- real }
  tq <- if (me$source[r] == "rebuilt") qt(0.975, pmax(E$n - 1, 1)) else 1.96
  lo <- E$effect - tq * E$se; hi <- E$effect + tq * E$se; tl <- suppressWarnings(as.numeric(Tc$ci_lo)); th <- suppressWarnings(as.numeric(Tc$ci_hi))
  tol <- pmax(abs(lo), abs(hi), abs(E$effect), na.rm = TRUE) * 6e-6 + 1e-12
  o$ci_na_mismatch <- sum(is.na(lo) != (Tc$ci_lo == "")) + sum(is.na(hi) != (Tc$ci_hi == ""))
  o$ci_bad <- sum(abs(lo - tl) > tol | abs(hi - th) > tol, na.rm = TRUE); o$ci_rows <- sum(!is.na(lo))
  o$n_missing <- sum(is.na(E$n)); o$n_min <- min(E$n, na.rm = TRUE); o$n_max <- max(E$n, na.rm = TRUE); o$n_le1 <- sum(E$n <= 1, na.rm = TRUE)
  o$nonint_n <- sum(E$n != round(E$n), na.rm = TRUE)
  o$na_effect <- sum(is.na(E$effect)); o$na_se <- sum(is.na(E$se)); o$na_p <- sum(is.na(E$p)); o$na_q <- sum(is.na(E$q)); o$na_d <- sum(is.na(E$d))
  o$meta_const <- uniqueN(Tc$atlas_id) == 1 && Tc$atlas_id[1] == me$atlas_id[r] && uniqueN(Tc$comparison) == 1 && Tc$comparison[1] == me$comparison[r]
  # what the page shows: 4-significant-digit effect/se and tinv
  e4 <- signif(E$effect, 4); s4 <- signif(E$se, 4)
  tqp <- if (me$source[r] == "rebuilt") ifelse(!is.na(E$n) & E$n > 1, tinv(E$n - 1), 1.959964) else 1.959964
  plo <- e4 - tqp * s4; phi <- e4 + tqp * s4
  o$page_ci_rows <- sum(!is.na(plo)); o$page_vs_tab_max_in_se <- max(c(abs(plo - tl) / E$se, abs(phi - th) / E$se), na.rm = TRUE)
  o$page_vs_tab_maxrel_halfwidth <- max(abs((phi - plo) - (th - tl)) / (th - tl), na.rm = TRUE)
  o$page_3sig_differs <- sum(signif(plo, 3) != signif(tl, 3) | signif(phi, 3) != signif(th, 3), na.rm = TRUE)
  o$page_ci_where_table_empty <- sum(!is.na(plo) & Tc$ci_lo == ""); o$table_ci_where_page_empty <- sum(is.na(plo) & Tc$ci_lo != "")
  res[[r]] <- as.data.table(o)
  E[, `:=`(i = me$i[r], U = toupper(feature))]; ALL[[r]] <- E
  cat("done", me$id[r], "\n")
}
res <- rbindlist(res); fwrite(res, file.path(V, "b1_tables.tsv"), sep = "\t")
options(width = 250); print(t(res))
ALL <- rbindlist(ALL); cat("\nparquet methylome rows:", nrow(ALL), " distinct CpG keys:", uniqueN(ALL$U), "\n")
saveRDS(ALL, file.path(V, "meth_expected.rds"))
# ---- shards: fast text parse (validated against jsonlite below)
fl <- list.files(file.path(D, "idx/methylome"), full.names = TRUE); cat("shard files:", length(fl), "\n")
parse1 <- function(p) { tx <- readChar(p, file.info(p)$size, useBytes = TRUE); stopifnot(substr(tx, 1, 2) == "{\"", substring(tx, nchar(tx) - 2) == "]]}")
  tx <- substr(tx, 2, nchar(tx) - 3); ch <- strsplit(tx, "]],", fixed = TRUE)[[1]]; pos <- regexpr("\":[[", ch, fixed = TRUE); stopifnot(all(pos > 0))
  key <- substr(ch, 2, pos - 1); rows <- strsplit(substring(ch, pos + 4), "],[", fixed = TRUE)
  data.table(file = basename(p), key = rep(key, lengths(rows)), row = unlist(rows)) }
S <- rbindlist(lapply(fl, parse1)); cat("shard rows:", nrow(S), "\n")
S[, c("i", "e", "se", "n", "p", "q", "d") := tstrsplit(row, ",", fixed = TRUE)]; stopifnot(!anyNA(S$d))
for (k in c("i", "e", "se", "n", "p", "q", "d")) set(S, j = k, value = suppressWarnings(as.numeric(fifelse(S[[k]] == "null", NA_character_, S[[k]]))))
S[, row := NULL]
shard <- function(k, w) { x <- gsub("[^A-Z0-9]", "_", substr(k, 1, w)); paste0(x, strrep("_", w - nchar(x))) }
cat("keys not in the file the page's rule gives:", S[paste0(shard(key, 6), ".json") != file, uniqueN(key)], "\n")
cat("keys not upper-case:", S[key != toupper(key), uniqueN(key)], " keys in >1 file:", S[, uniqueN(file), by = key][V1 > 1, .N], "\n")
cat("rows per comparison, shard vs parquet:\n"); cnt <- merge(S[, .(shard = .N), by = i], ALL[, .(parquet = .N), by = i], by = "i", all = TRUE); cnt[, id := reg$id[i + 1]]; print(cnt); cat("count mismatches:", cnt[is.na(shard) | is.na(parquet) | shard != parquet, .N], "\n")
cat("duplicate (key, comparison) in shards:", sum(duplicated(S[, .(key, i)])), " in parquet:", sum(duplicated(ALL[, .(U, i)])), "\n")
M <- merge(S, ALL, by.x = c("key", "i"), by.y = c("U", "i"), all = TRUE)
cat("shard-only rows:", M[is.na(feature), .N], " parquet-only rows:", M[is.na(file), .N], "\n")
cmp <- function(a, b, k) { x <- signif(b, k); na <- sum(is.na(a) != is.na(x)); bad <- !is.na(a) & !is.na(x) & abs(a - x) > 1e-9 * abs(x); real <- bad & abs(a - b) > (0.5001 * 10^(1 - k)) * abs(b) * 10; c(na_mismatch = na, not_equal_signif = sum(bad), beyond_rounding = sum(real)) }
print(rbind(effect = cmp(M$e, M$effect, 4), se = cmp(M$se.x, M$se.y, 4), p = cmp(M$p.x, M$p.y, 3), q = cmp(M$q.x, M$q.y, 3), d = cmp(M$d.x, M$d.y, 3), n = c(sum(is.na(M$n.x) != is.na(M$n.y)), sum(M$n.x != M$n.y, na.rm = TRUE), sum(M$n.x != M$n.y, na.rm = TRUE))))
cat("non-finite in shards:", S[, sum(!is.finite(e) & !is.na(e)) + sum(!is.finite(se) & !is.na(se))], "\n")
# ---- reachability under the page's rule
K <- unique(ALL[, .(feature, U)])
cat("\nCpG IDs (distinct as measured):", nrow(K), " prefixes:\n"); print(table(sub("^([A-Za-z]+).*", "\\1", K$feature)))
cat("IDs with lower/upper variants of one key:", K[, .N, by = U][N > 1, .N], "\n")
cat("IDs with leading/trailing space or non-ASCII:", sum(K$feature != trimws(K$feature) | grepl("[^ -~]", K$feature)), "\n")
ok <- grepl("^(CG|CH|RS)[.0-9]", K$U); cat("IDs the page would NOT treat as a CpG ID (regex ^(CG|CH|RS)[.\\d]):", sum(!ok), "\n"); print(head(K$feature[!ok], 20))
K[, sf := paste0(shard(U, 6), ".json")]; cat("IDs whose shard file does not exist:", sum(!K$sf %in% basename(fl)), " IDs absent from their shard:", nrow(K) - nrow(merge(K, unique(S[, .(key, file)]), by.x = c("U", "sf"), by.y = c("key", "file"))), "\n")
cat("shard files with a name outside [A-Z0-9_]{6}.json:", sum(!grepl("^[A-Z0-9_]{6}\\.json$", basename(fl))), " case-insensitive file-name collisions:", sum(duplicated(toupper(basename(fl)))), "\n")
cat("ch./rs probes:", K[grepl("^(ch|rs)", feature), .N], " all present in shards with all rows:", all(M[grepl("^(CH|RS)", key), !is.na(file) & !is.na(feature)]), "\n"); print(head(unique(S[grepl("^(CH|RS)", key), .(key, file)]), 6))
# ---- independent parser (jsonlite) on 40 random shard files + first/last key of each; 2000 random CpG x comparison look-ups through the page's path
set.seed(20261211); sf <- sample(fl, 40); bad <- 0; nrowj <- 0; fl_ok <- 0
for (p in sf) { J <- fromJSON(p, simplifyVector = FALSE); ks <- names(J); a <- S[file == basename(p)]
  if (!identical(sort(ks), sort(unique(a$key)))) bad <- bad + 1
  for (k in c(ks[1], ks[length(ks)], sort(ks)[1], sort(ks)[length(ks)])) { jr <- rbindlist(lapply(J[[k]], function(x) as.data.table(lapply(x, function(v) if (is.null(v)) NA_real_ else as.numeric(v))))); ar <- a[key == k, .(i, e, se, n, p, q, d)]
    nrowj <- nrowj + nrow(jr); ex <- ALL[U == k][order(i)]; jr <- jr[order(V1)]
    if (nrow(jr) != nrow(ex) || !isTRUE(all.equal(unname(as.matrix(jr)), unname(as.matrix(ar[order(i)])), tolerance = 1e-12)) || any(abs(jr$V2 - signif(ex$effect, 4)) > 1e-9 * abs(ex$effect), na.rm = TRUE)) bad <- bad + 1 else fl_ok <- fl_ok + 1 } }
cat("\njsonlite cross-check: 40 files, first/last keys checked:", fl_ok, " rows:", nrowj, " failures:", bad, "\n")
smp <- ALL[sample(.N, 2000)]; smp[, sf := paste0(shard(U, 6), ".json")]; fails <- 0
for (g in split(smp, by = "sf")) { J <- fromJSON(file.path(D, "idx/methylome", g$sf[1]), simplifyVector = FALSE)
  for (j in seq_len(nrow(g))) { rr <- Filter(function(x) x[[1]] == g$i[j], J[[g$U[j]]]); if (length(rr) != 1) { fails <- fails + 1; next }; v <- sapply(rr[[1]], function(v) if (is.null(v)) NA_real_ else as.numeric(v))
    ex <- c(g$i[j], signif(g$effect[j], 4), signif(g$se[j], 4), g$n[j], signif(g$p[j], 3), signif(g$q[j], 3), signif(g$d[j], 3))
    if (any(is.na(v) != is.na(ex)) || any(abs(v - ex) > 1e-9 * abs(ex) + 1e-300, na.rm = TRUE)) fails <- fails + 1 } }
cat("2000 random CpG x comparison look-ups (jsonlite, page path): failures", fails, " files touched", uniqueN(smp$sf), "\n")
# ---- B2 tinv
cat("\nB2: tinv approximation vs qt(0.975, df)\n"); df <- c(1, 2, 3, 5, 7, 15, 55, 95, 166); print(data.table(df, qt = qt(0.975, df), tinv = tinv(df), abs_err = tinv(df) - qt(0.975, df), rel_err = tinv(df) / qt(0.975, df) - 1), digits = 8)
cat("df (n-1) actually present in rebuilt methylome comparisons:\n"); print(ALL[i %in% me$i[me$source == "rebuilt"], .(min_n = min(n, na.rm = TRUE), max_n = max(n, na.rm = TRUE), n_na = sum(is.na(n)), rows_n_le_4 = sum(n <= 4, na.rm = TRUE)), by = i])
# ---- B3 names/methylome
nf <- list.files(file.path(D, "names/methylome"), full.names = TRUE)
NM <- rbindlist(lapply(nf, function(p) { J <- fromJSON(p, simplifyVector = FALSE); data.table(file = basename(p), term = rep(names(J), lengths(J)), cpg = unlist(J)) }))
cat("\nB3: names/methylome files", length(nf), " terms", uniqueN(NM$term), " term-CpG pairs", nrow(NM), "\n")
cat("terms not in the file the page's rule gives:", NM[paste0(shard(term, 2), ".json") != file, uniqueN(term)], " terms not upper-case:", NM[term != toupper(term), uniqueN(term)], "\n")
GM <- fread("<PROJECT>/data/methylation/cpg_gene_map.tsv", sep = "\t", quote = "", na.strings = NULL, colClasses = "character")
cat("map rows", nrow(GM), " distinct cpg", uniqueN(GM$cpg), " rows with empty genes", sum(GM$genes == ""), " genes literally NA/NAN/NULL/N/A:", sum(grepl("(^|[;,])(NA|NaN|NAN|NULL|N/A|null|nan)($|[;,])", GM$genes)), "\n")
gs <- strsplit(GM$genes, "[;,]"); G <- unique(data.table(cpg = rep(GM$cpg, lengths(gs)), gene = unlist(gs)))[gene != ""]
cat("gene tokens with spaces:", G[gene != trimws(gene), uniqueN(gene)], " distinct genes:", uniqueN(G$gene), " distinct upper-cased:", uniqueN(toupper(G$gene)), "\n")
x <- G[, .(g = uniqueN(gene), s = paste(unique(gene), collapse = " / ")), by = .(U = toupper(gene))][g > 1]; cat("gene names merged by upper-casing:", nrow(x), "\n"); print(head(x, 8))
measured <- unique(K$U); G[, meas := toupper(cpg) %in% measured]
Eg <- unique(G[meas == TRUE, .(term = toupper(gene), cpg)])
a <- fsetdiff(Eg, unique(NM[, .(term, cpg)])); b <- fsetdiff(unique(NM[, .(term, cpg)]), Eg)
cat("gene-CpG pairs expected (measured):", nrow(Eg), " missing from names:", nrow(a), " in names but not expected:", nrow(b), "\n"); print(head(a)); print(head(b))
cat("CpGs listed in names that are not measured in any comparison:", NM[!toupper(cpg) %in% measured, uniqueN(cpg)], "\n")
cat("genes in the map with zero measured CpGs:", G[, any(meas), by = .(U = toupper(gene))][V1 == FALSE, .N], " of which listed in names:", sum(G[, any(meas), by = .(U = toupper(gene))][V1 == FALSE, U] %in% NM$term), "\n")
cat("map CpGs not measured:", GM[!toupper(cpg) %in% measured, .N], " measured CpGs without a map row:", sum(!measured %in% toupper(GM$cpg)), " of", length(measured), "\n")
tm <- unique(NM$term); cl <- tm[grepl("^(CG|CH|RS)[.0-9]", tm)]; cat("gene terms the page would treat as a CpG ID and so never look up:", length(cl), "\n"); print(cl)
cat("CpG per gene: max", NM[, .N, by = term][, max(N)], " genes with >500 CpGs:", NM[, .N, by = term][N > 500, .N], "\n"); print(head(NM[, .N, by = term][order(-N)], 5))
for (g in c("SCD", "FADS5", "APOA1", "TP53", "MARCH1", "MARCHF1", "SEPT2", "SEPTIN2")) cat(g, ":", NM[term == g, .N], "CpGs in names;", Eg[term == g, .N], "expected\n")
hg <- readRDS(file.path(V, "hgnc.rds")); cat("names/methylome terms that are approved HGNC symbols (upper-case match):", sum(tm %in% toupper(hg$ap$symbol)), "of", length(tm), "; previous/alias only:", sum(!tm %in% toupper(hg$ap$symbol) & tm %in% hg$TT[kind %in% c("prev", "alias"), U]), "\n")
x <- setdiff(toupper(hg$ap$symbol), tm); y <- hg$TT[kind == "prev" & U %in% tm & !U %in% toupper(hg$ap$symbol)]; y[, cur := hg$ap[hgnc_id, symbol]]; cat("genes annotated only under a previous symbol (current approved symbol finds nothing):", y[toupper(cur) %in% x, uniqueN(cur)], "\n"); print(head(y[toupper(cur) %in% x, .(annotated_as = term, approved_now = cur)], 10))
