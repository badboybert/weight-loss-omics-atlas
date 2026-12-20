# Step-2 verifier, item 1a: is every labelled GSE141221 participant one person across visits?
# Method independent of XIST-vs-Y: AUTOSOMAL person-specific genes only. Each gene is residualised on the
# sample's expression sex and visit, so a sex difference cannot drive the score. Genes are chosen by ICC
# (between-person / total variance under the deposited labels). Score = correlation of two samples over the
# z-scored selected genes. From raw counts + series-matrix labels only.
TX  <- "<PROJECT>/data/transcriptome"
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
OUT <- file.path(A04, "verify_step2")
unq <- function(x) gsub('^"|"$', "", x)

## labels from the series matrix (title = <individual>-<visit>[b]_S<n>)
L <- readLines(gzfile(file.path(TX, "raw/GSE141221_series_matrix.txt.gz")), warn = FALSE); stopifnot(length(L) > 30)
g <- function(k) unq(strsplit(L[grepl(k, L)][1], "\t", fixed = TRUE)[[1]][-1])
m <- data.frame(gsm = g("^!Sample_geo_accession"), title = g("^!Sample_title"), stringsAsFactors = FALSE)
ch <- L[grepl("^!Sample_characteristics_ch1", L)]
for (r in ch) { v <- unq(strsplit(r, "\t", fixed = TRUE)[[1]][-1]); k <- unique(trimws(sub(":.*", "", v))); m[[paste(k, collapse = "|")]] <- trimws(sub("^[^:]*:", "", v)) }
print(names(m)); print(head(m, 3))
core <- sub("_S[0-9]+$", "", m$title); m$col <- gsub("-", "_", sub("b$", "", core))
indcol <- names(m)[sapply(m, function(x) all(grepl("^[0-9]+-[0-9]+-[0-9]$", x)))][1]; cidcol <- names(m)[sapply(m, function(x) all(grepl("CID[123]", x)))][1]
m$individual <- m[[indcol]]; m$cid <- sub(".*(CID[123]).*", "\\1", m[[cidcol]])

## counts
cf <- file.path(OUT, "counts141221.rds")
if (!file.exists(cf)) {
  C <- readLines(gzfile(file.path(TX, "raw/GSE141221_cleaned_count.csv.gz")), warn = FALSE); stopifnot(length(C) > 10000)
  cn <- unq(strsplit(C[1], ",")[[1]]); cn <- cn[cn != ""]
  sp <- strsplit(C[-1], ",", fixed = TRUE); stopifnot(all(lengths(sp) == length(cn) + 1))
  cnt <- matrix(as.numeric(unlist(lapply(sp, `[`, -1))), nrow = length(sp), byrow = TRUE, dimnames = list(unq(vapply(sp, `[`, "", 1)), cn))
  saveRDS(cnt, cf)
}
cnt <- readRDS(cf); cat("counts", dim(cnt), "\n"); stopifnot(nrow(cnt) > 10000, ncol(cnt) > 900, !anyNA(cnt))
u <- m[m$col %in% colnames(cnt) & !duplicated(m$col), ]; cat("samples with label and counts:", nrow(u), "\n")
stopifnot(!any(duplicated(paste(u$individual, u$cid))))

## chromosome per Ensembl gene from the GENCODE v25 GTF
gf <- file.path(OUT, "gtf_genes.rds")
if (!file.exists(gf)) {
  con <- gzfile(file.path(TX, "raw/gencode.v25.annotation.gtf.gz"), "r"); acc <- list()
  repeat { x <- readLines(con, n = 200000); if (!length(x)) break; x <- x[grepl("\tgene\t", x, fixed = TRUE)]
    if (length(x)) acc[[length(acc) + 1]] <- data.frame(chr = sub("\t.*", "", x), id = sub('.*gene_id "([^"]+)".*', "\\1", x), name = sub('.*gene_name "([^"]+)".*', "\\1", x), type = sub('.*gene_type "([^"]+)".*', "\\1", x), stringsAsFactors = FALSE) }
  close(con); gt <- do.call(rbind, acc); saveRDS(gt, gf)
}
gt <- readRDS(gf); cat("GTF genes:", nrow(gt), "\n"); stopifnot(nrow(gt) > 50000)
gi <- gt[match(sub("\\..*$", "", rownames(cnt)), sub("\\..*$", "", gt$id)), ]; cat("count rows matched to GTF:", sum(!is.na(gi$chr)), "/", nrow(cnt), "\n")

lib <- colSums(cnt); cpm <- t(t(cnt) / lib) * 1e6
E <- log2(cpm[, u$col] + 0.5)
auto <- !is.na(gi$chr) & gi$chr %in% paste0("chr", 1:22)
keep <- auto & rowMeans(cpm[, u$col] >= 1) >= 0.05; cat("autosomal genes with CPM>=1 in >=5% of samples:", sum(keep), "\n")
## expression sex per sample (used ONLY to residualise, never to score identity)
nm <- gi$name; xi <- which(nm == "XIST")[1]; yg <- which(nm %in% c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY") & gi$chr == "chrY")
u$xist <- E[xi, ]; u$y <- colMeans(E[yg, , drop = FALSE]); u$sexcall <- ifelse(u$xist - u$y > 0, "F", "M"); u$margin <- u$xist - u$y
A <- E[keep, ]; gname <- nm[keep]
X <- model.matrix(~ sexcall + cid, u); R <- A - t(X %*% solve(crossprod(X), t(X) %*% t(A)))
## ICC under deposited labels, participants with >=2 samples
tab <- table(u$individual); multi <- u$individual %in% names(tab)[tab >= 2]
f <- factor(u$individual[multi]); Rm <- R[, multi]; k <- nlevels(f); N <- ncol(Rm)
gm <- t(rowsum(t(Rm), f)) / rep(as.vector(table(f)), each = nrow(Rm)); n_i <- as.vector(table(f))
ssb <- rowSums(sweep((gm - rowMeans(Rm))^2, 2, n_i, `*`)); sst <- rowSums((Rm - rowMeans(Rm))^2); ssw <- sst - ssb
n0 <- (N - sum(n_i^2) / N) / (k - 1); msb <- ssb / (k - 1); msw <- ssw / (N - k); icc <- (msb - msw) / (msb + (n0 - 1) * msw)
o <- order(-icc); cat("top ICC genes:", paste(sprintf("%s(%.2f)", gname[o[1:40]], icc[o[1:40]]), collapse = " "), "\n")
for (gg in c("GSTM1", "HLA-DRB5", "HLA-DQA1", "HLA-DRB4", "ERAP2", "CHI3L2", "GSTT2", "PSPHP1", "UTS2")) if (gg %in% gname) cat(sprintf("  %s ICC %.2f rank %d\n", gg, icc[match(gg, gname)], match(match(gg, gname), o)))

score <- function(K) { S <- R[o[1:K], ]; Z <- (S - rowMeans(S)) / apply(S, 1, sd); cor(Z) }
res <- list()
for (K in c(100, 300, 1000)) {
  Cm <- score(K); dimnames(Cm) <- list(u$col, u$col); same <- outer(u$individual, u$individual, "=="); diag(same) <- NA
  w <- Cm[which(same & upper.tri(same))]; b <- Cm[which(!same & upper.tri(Cm))]
  cat(sprintf("\nK=%d genes: same-label pairs n=%d median r %.3f, 1%% %.3f, min %.3f | different-label pairs n=%d median %.3f, 99.9%% %.3f, max %.3f\n", K, length(w), median(w), quantile(w, .01), min(w), length(b), median(b), quantile(b, .999), max(b)))
  res[[as.character(K)]] <- Cm
}
Cm <- res[["300"]]; thr <- 0.5
dC <- Cm; diag(dC) <- NA
## per same-label pair
ii <- which(outer(u$individual, u$individual, "==") & upper.tri(Cm), arr.ind = TRUE)
pp <- data.frame(individual = u$individual[ii[, 1]], a = u$col[ii[, 1]], b = u$col[ii[, 2]], r300 = Cm[ii], r100 = res[["100"]][ii], r1000 = res[["1000"]][ii],
                 sex_a = u$sexcall[ii[, 1]], sex_b = u$sexcall[ii[, 2]], margin_a = round(u$margin[ii[, 1]], 2), margin_b = round(u$margin[ii[, 2]], 2), stringsAsFactors = FALSE)
pp$sex_flip <- pp$sex_a != pp$sex_b
cat("\nhistogram of same-label r (K=300):\n"); print(table(cut(pp$r300, c(-1, 0, .2, .3, .4, .5, .6, .7, .8, 1))))
cat("different-label r (K=300) >= 0.4:", sum(dC[upper.tri(dC)] >= .4 & !outer(u$individual, u$individual, "==")[upper.tri(dC)]), "\n")
low <- pp[pp$r300 < thr, ]; low <- low[order(low$individual, low$a), ]
cat("\nsame-label pairs with r300 <", thr, ":", nrow(low), " in", length(unique(low$individual)), "participants\n"); print(low, row.names = FALSE, digits = 3)
flag <- sort(unique(low$individual))
analyst <- c("2-077-1", "2-077-2", "2-085-1", "2-085-2", "5-094-1", "5-094-2", "7-078-1", "9-092-1", "9-092-2")
cat("\nflagged by autosomal identity:", flag, "\n analyst's nine:", analyst, "\n in mine not analyst:", setdiff(flag, analyst), "\n in analyst not mine:", setdiff(analyst, flag), "\n")
cat("\n7-040-1 pairs:\n"); print(pp[pp$individual == "7-040-1", ], row.names = FALSE, digits = 3)
cat("analyst's nine, all pairs:\n"); print(pp[pp$individual %in% analyst, c(1:6, 7, 8, 11)], row.names = FALSE, digits = 3)
## where do the stray samples belong? best different-label match of every sample in a flagged participant
cat("\nbest matches (K=300) for samples of flagged participants + 7-040-1:\n")
for (s in u$col[u$individual %in% union(flag, c(analyst, "7-040-1"))]) { r <- dC[s, ]; j <- order(-r)[1:2]
  cat(sprintf("  %-12s (%s, sex %s)  best: %-12s r=%.2f (%s)   second: %-12s r=%.2f\n", s, u$cid[u$col == s], u$sexcall[u$col == s], u$col[j[1]], r[j[1]], if (u$individual[j[1]] == u$individual[u$col == s]) "same label" else "OTHER label", u$col[j[2]], r[j[2]])) }
## any high cross-label match anywhere (swaps or one person under two labels)?
hi <- which(dC >= thr & !outer(u$individual, u$individual, "==") & upper.tri(dC), arr.ind = TRUE)
cat("\ncross-label pairs with r300 >=", thr, ":", nrow(hi), "\n"); if (nrow(hi)) print(data.frame(a = u$col[hi[, 1]], b = u$col[hi[, 2]], r = round(dC[hi], 3)), row.names = FALSE)
## sex-flip participants (XIST-Y) for reference only
sf <- tapply(u$sexcall, u$individual, function(x) length(unique(x)) > 1); cat("\n(reference) participants with a change of expression sex:", names(sf)[sf], "\n")
cat("samples with |XIST - Y| < 2:", sum(abs(u$margin) < 2), "; of 7-040-1:\n"); print(u[u$individual == "7-040-1", c("col", "cid", "xist", "y", "margin", "sexcall")], row.names = FALSE, digits = 3)
## pairs kept by the analyst that fail identity
u$excl_analyst <- u$individual %in% analyst
write.table(pp, file.path(OUT, "identity141221_pairs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(u = u, flag = flag, analyst = analyst, pp = pp), file.path(OUT, "identity141221.rds"))
## counts after exclusion
for (ex in list(analyst = analyst, mine = flag, union_plus_7040 = union(union(flag, analyst), "7-040-1"))) { v <- u[!u$individual %in% ex, ]; tb <- table(v$individual, v$cid)
  cat(sprintf("exclusion set (%d): baseline+end pairs %d ; three-visit participants %d\n", length(ex), sum(tb[, "CID1"] > 0 & tb[, "CID2"] > 0), sum(rowSums(tb > 0) == 3))) }
