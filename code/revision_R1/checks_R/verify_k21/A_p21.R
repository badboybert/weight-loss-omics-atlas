suppressMessages(library(data.table))
root <- "<PROJECT>/signature-pivot"
f <- file.path(root, "data/k21_series/GSE65540/GSE65540_SAT_processed_counts.txt.gz")
x <- as.data.frame(fread(text = readLines(gzfile(f)), sep = "\t", header = TRUE, check.names = FALSE))
cat("dim raw", dim(x), "\n"); print(names(x)[1:4])
x <- x[, !grepl("^V[0-9]+$|^Unnamed", names(x)) & names(x) != ""]
sym <- as.character(x[["Gene Name"]]); ens <- x[["Ensembl Gene ID"]]
M <- as.matrix(x[, !(names(x) %in% c("Gene Name", "Ensembl Gene ID"))]); storage.mode(M) <- "double"
cat("samples", ncol(M), " NA values", sum(is.na(M)), " NA symbols", sum(is.na(sym) | sym == "NA"), " dup symbols", sum(duplicated(sym)), "\n")
cat("lib sizes range", range(colSums(M)), "\n")
# series matrix
sm <- readLines(gzfile(file.path(root, "data/k21_series/GSE65540/GSE65540_series_matrix.txt.gz")))
g <- function(key, k = 1) { l <- sm[startsWith(sm, key)][k]; gsub('"', "", strsplit(l, "\t")[[1]][-1]) }
title <- g("!Sample_title"); time <- sub("time: ", "", g("!Sample_characteristics_ch1", 1)); proc <- sub(".*: ", "", g("!Sample_characteristics_ch1", 2))
stopifnot(setequal(title, colnames(M)), length(title) == 44)
part <- sub("_T[0-9]$", "", title); stopifnot(all(sub(".*_", "", title) == time))
print(table(time)); print(table(table(part)))
pt <- tapply(proc, part, function(v) { stopifnot(length(unique(v)) == 1); v[1] }); print(table(pt))
ids <- sort(unique(part)); pre <- paste0(ids, "_T0"); post <- paste0(ids, "_T3"); stopifnot(all(c(pre, post) %in% colnames(M)))

build <- function(M, sym, filter = TRUE, plus1 = TRUE, dup = "maxmean") {
  cpm <- sweep(M, 2, colSums(M), "/") * 1e6
  keep <- if (filter) rowSums(cpm >= 1) >= 0.2 * ncol(cpm) else rep(TRUE, nrow(cpm))
  if (!plus1) keep <- keep & rowSums(cpm <= 0) == 0
  e <- if (plus1) log2(cpm[keep, ] + 1) else log2(cpm[keep, ]); s <- sym[keep]
  if (dup == "maxmean") { o <- order(-rowMeans(e)); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k] }
  else if (dup == "sum") { cp <- rowsum(cpm[keep, ], s); e <- if (plus1) log2(cp + 1) else log2(cp) }
  else if (dup == "first") { k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k] }
  e
}
dfun <- function(X) rowMeans(X) / apply(X, 1, sd)
ENZ <- c("FASN", "ACACA", "ACLY", "ELOVL6"); ALL <- c(ENZ, "SCD", "LEP")
gm <- readLines(file.path(root, "revision_R1/04_analysis/gene_sets/Reactome_Pathways_2024.gmt"))
gl <- strsplit(gm, "\t"); nm <- sapply(gl, `[`, 1); stopifnot(sum(nm == "Respiratory Electron Transport") == 1)
RET <- unique(setdiff(gl[[which(nm == "Respiratory Electron Transport")]][-(1:2)], "")); cat("RET genes in set", length(RET), "\n")

readout <- function(e, sub = ids, label = "", B = 2000, seed = 4711) {
  D <- e[, paste0(sub, "_T3"), drop = FALSE] - e[, paste0(sub, "_T0"), drop = FALSE]; n <- ncol(D)
  miss <- setdiff(ALL, rownames(D)); if (length(miss)) cat("  missing:", miss, "\n")
  X <- D[intersect(ALL, rownames(D)), , drop = FALSE]; d <- dfun(X)
  set.seed(seed); bt <- t(replicate(B, { i <- sample.int(n, n, TRUE); dfun(X[, i, drop = FALSE]) }))
  en <- intersect(ENZ, rownames(X)); m4 <- mean(d[en]); b4 <- rowMeans(bt[, en, drop = FALSE])
  sdci <- m4 + c(-1, 1) * 1.96 * sd(b4); pc <- quantile(b4, c(.025, .975))
  # BCa-free alternative: mean-of-4 log2 change t interval
  m4l <- colMeans(X[en, , drop = FALSE]); tt <- t.test(m4l)
  S <- D[intersect(RET, rownames(D)), , drop = FALSE]; sc <- colMeans(S) - colMeans(D); tb <- t.test(sc)
  cat(sprintf("\n== %s  n=%d genes=%d\n", label, n, nrow(D)))
  for (gname in rownames(X)) cat(sprintf("  %-7s d=%+.4f  boot[%.3f,%.3f] sdci[%.3f,%.3f] mean_log2=%+.4f p=%.3g\n", gname, d[gname], quantile(bt[, gname], .025), quantile(bt[, gname], .975),
                                         d[gname] - 1.96 * sd(bt[, gname]), d[gname] + 1.96 * sd(bt[, gname]), mean(X[gname, ]), t.test(X[gname, ])$p.value))
  cat(sprintf("  mean d four = %+.4f  +/-1.96SD [%.4f, %.4f]  percentile [%.4f, %.4f]; mean log2 of four %+.4f (t CI %.3f, %.3f)\n", m4, sdci[1], sdci[2], pc[1], pc[2], mean(m4l), tt$conf.int[1], tt$conf.int[2]))
  cat(sprintf("  B: RET measured %d; centred mean %+.5f  t CI [%.5f, %.5f] p=%.3g; uncentred %+.5f; all-gene mean change %+.5f; sign count +%d/-%d; wilcox p=%.3g\n", nrow(S), mean(sc), tb$conf.int[1], tb$conf.int[2], tb$p.value,
              mean(colMeans(S)), mean(colMeans(D)), sum(sc > 0), sum(sc < 0), wilcox.test(sc)$p.value))
  invisible(list(D = D, sc = sc, X = X))
}
e0 <- build(M, sym); cat("genes after filter+dedup", nrow(e0), "\n")
r0 <- readout(e0, label = "PRIMARY (filter, +1, maxmean)")
for (s in c(1, 99, 2026)) { D <- r0$X; n <- ncol(D); set.seed(s); b4 <- replicate(2000, { i <- sample.int(n, n, TRUE); mean(dfun(D[ENZ, i])) }); cat("seed", s, "pct", quantile(b4, c(.025, .975)), " sdci", mean(dfun(D[ENZ, ])) + c(-1, 1) * 1.96 * sd(b4), "\n") }
print(round(r0$sc, 4)); print(round(r0$X, 3))
readout(build(M, sym, filter = FALSE), label = "no filter")
readout(build(M, sym, plus1 = FALSE), label = "filter, no +1 (zero genes dropped)")
readout(build(M, sym, filter = FALSE, plus1 = FALSE), label = "no filter, no +1")
readout(build(M, sym, dup = "sum"), label = "dup=sum")
readout(build(M, sym, dup = "first"), label = "dup=first")
readout(e0, sub = names(pt)[grepl("bypass", pt)], label = "bypass only")
readout(e0, sub = names(pt)[grepl("banding", pt)], label = "banding only")
# duplicates among genes of interest
cat("\nDuplicate rows for genes of interest / RET:\n"); print(table(sym[sym %in% c(ALL)])); dr <- table(sym[sym %in% RET]); print(dr[dr > 1])
cat("RET not in raw:", setdiff(RET, sym), "\n"); cat("RET not after filter:", setdiff(RET, rownames(e0)), "\n")
# leave-one-out for reading robustness
D <- r0$X; loo <- sapply(seq_len(ncol(D)), function(j) mean(dfun(D[ENZ, -j]))); cat("LOO mean d four range", range(loo), "\n")
loob <- sapply(seq_along(r0$sc), function(j) { t <- t.test(r0$sc[-j]); c(t$estimate, t$conf.int) }); cat("LOO B mean range", range(loob[1, ]), " max upper", max(loob[3, ]), " min lower", min(loob[2, ]), "\n")
# ---- identity screens
cat("\n== identity\n")
ych <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"); cpm <- sweep(M, 2, colSums(M), "/") * 1e6
cat("Y genes present:", intersect(ych, sym), "\n"); yy <- cpm[sym %in% ych, , drop = FALSE]; cat("max Y CPM per sample range:", range(apply(yy, 2, max)), "\n"); print(round(cpm[sym == "XIST", ], 1))
# correlation screen: residual after removing gene means per visit; does each T0 best-match own T3?
E <- e0[rowMeans(e0) > 3, ]; R0 <- E[, pre] - rowMeans(E[, pre]); R3 <- E[, post] - rowMeans(E[, post])
v <- order(-(apply(R0, 1, var) + apply(R3, 1, var)))[1:2000]; C <- cor(R0[v, ], R3[v, ], method = "spearman")
best <- ids[apply(C, 1, which.max)]; bestc <- ids[apply(C, 2, which.max)]
cat("T0 whose best T3 is NOT own:", ids[best != ids], " ; T3 whose best T0 is NOT own:", ids[bestc != ids], "\n")
own <- diag(C); other <- sapply(seq_along(ids), function(i) max(C[i, -i])); print(round(rbind(own = own, best_other = other, margin = own - other), 2))
# bimodal (person-specific, e.g. deletion/eQTL) genes: GSTM1, HLA genes, XIST etc.
for (gname in intersect(c("GSTM1", "GSTT1", "UTY", "HLA-DRB5", "HLA-DRB4", "HLA-DQA1", "ERAP2", "CHI3L2", "ZNF37BP", "PSPHP1", "GSTT2", "NBPF", "CYP4F35P", "THNSL2", "MIR4458HG", "PWP2", "UTS2"), rownames(e0))) {
  a <- e0[gname, pre]; b <- e0[gname, post]; cat(sprintf("%-10s cor(T0,T3)=%.2f max|diff|=%.2f at %s\n", gname, cor(a, b), max(abs(b - a)), ids[which.max(abs(b - a))])) }
saveRDS(list(e = e0, ids = ids, pt = pt), file.path(root, "revision_R1/04_analysis/verify_k21/gse65540_e0.rds"))
