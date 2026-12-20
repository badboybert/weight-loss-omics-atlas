# Independent R check of the three k10.interval.* rows (Revision R1). Does not use k10_rows.py / replib.py.
suppressMessages(library(data.table))
A <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
B <- 2000; set.seed(4711)
U <- fread(file.path(A, "p12_universe.txt"))$gene
cat("universe genes:", length(U), "unique:", uniqueN(U), "\n")
expr <- list()
get_expr <- function(panel) {
  if (is.null(expr[[panel]])) {
    # parquet stores genes as the pandas index ("gene"); converted without change by 00_parquet_to_tsv.py (no arrow in this R)
    t <- as.data.frame(fread(text = readLines(gzfile(file.path(A, "verify_k10_intervals", paste0(panel, ".expr.tsv.gz")))), sep = "\t", na.strings = "", colClasses = list(character = 1), check.names = FALSE))
    nonnum <- names(t)[!sapply(t, is.numeric)]
    cat(panel, ": dim", dim(t), " non-numeric cols:", paste(nonnum, collapse = ","), "\n")
    stopifnot(length(nonnum) == 1)
    g <- t[[nonnum]]; stopifnot(!anyDuplicated(g))
    m <- as.matrix(t[, setdiff(names(t), nonnum)]); rownames(m) <- g
    expr[[panel]] <<- m
  }
  expr[[panel]]
}
diffm <- function(panel, contrast) {
  e <- get_expr(panel)
  pr <- fread(file.path(A, "effects", paste0(panel, "__", contrast, ".pairs.tsv")), colClasses = "character")
  stopifnot(!anyDuplicated(pr$participant), all(pr$pre %in% colnames(e)), all(pr$post %in% colnames(e)),
            !anyDuplicated(c(pr$pre, pr$post)))
  sm <- fread(file.path(A, "panels", paste0(panel, ".samples.tsv")), colClasses = "character")
  s1 <- sm[match(pr$pre, sample)]; s2 <- sm[match(pr$post, sample)]
  cat(sprintf("%s %s: n=%d; pre visits {%s}; post visits {%s}; same participant pre/post: %s; arms {%s}\n", panel, contrast, nrow(pr),
      paste(names(table(s1$visit)), table(s1$visit), collapse = ";"), paste(names(table(s2$visit)), table(s2$visit), collapse = ";"),
      all(s1$participant == s2$participant & s1$participant == pr$participant),
      paste(names(table(s2$arm)), table(s2$arm), collapse = ";")))
  if ("time_point" %in% names(sm)) cat("   post time_point:", paste(names(table(s2$time_point)), table(s2$time_point), collapse = "; "), "\n")
  d <- e[, pr$post, drop = FALSE] - e[, pr$pre, drop = FALSE]; colnames(d) <- pr$participant; d
}
dstat <- function(M) rowMeans(M) / apply(M, 1, sd)
dfast <- function(M) { n <- ncol(M); m <- rowMeans(M); m / sqrt((rowSums(M^2) - n * m^2) / (n - 1)) }
check <- function(name, Da, Db, genes) {
  stopifnot(all(genes %in% rownames(Da)), all(genes %in% rownames(Db)))
  Da <- Da[genes, ]; Db <- Db[genes, ]
  cat("\n==", name, "==\n  NA cells:", sum(is.na(Da)), sum(is.na(Db)), "\n")
  da <- dstat(Da); db <- dstat(Db)
  cat("  zero/NA-SD genes:", sum(!is.finite(da)), sum(!is.finite(db)), "\n")
  est <- cor(da, db, method = "spearman")
  cat("  shared participant ids between groups:", length(intersect(colnames(Da), colnames(Db))), "\n")
  dr <- numeric(B); nbad <- 0
  for (i in 1:B) {
    x <- dfast(Da[, sample.int(ncol(Da), replace = TRUE)]); y <- dfast(Db[, sample.int(ncol(Db), replace = TRUE)])
    ok <- is.finite(x) & is.finite(y); nbad <- nbad + sum(!ok)
    dr[i] <- cor(x[ok], y[ok], method = "spearman")
  }
  s <- sd(dr)
  # one-group-only resampling, to show where the variance comes from
  dA <- sapply(1:300, function(i) cor(dfast(Da[, sample.int(ncol(Da), replace = TRUE)]), db, method = "spearman", use = "complete.obs"))
  dB <- sapply(1:300, function(i) cor(da, dfast(Db[, sample.int(ncol(Db), replace = TRUE)]), method = "spearman", use = "complete.obs"))
  cat(sprintf("  estimate %.4f  n %d and %d  genes %d\n", est, ncol(Da), ncol(Db), length(genes)))
  cat(sprintf("  bootstrap B=%d: SD %.4f  mean %.4f  shift %.4f (%.2f SD)  non-finite gene-draws dropped %d\n", B, s, mean(dr), mean(dr) - est, (mean(dr) - est) / s, nbad))
  cat(sprintf("  est +/- 1.96 SD: %.3f to %.3f\n", est - 1.96 * s, est + 1.96 * s))
  q <- quantile(dr, c(.025, .975)); cat(sprintf("  percentile 95%%: %.3f to %.3f ; share of draws above the estimate: %.3f ; draws above 'hi': %d\n", q[1], q[2], mean(dr > est), sum(dr > est + 1.96 * s)))
  cat(sprintf("  basic (reflected) 95%%: %.3f to %.3f\n", 2 * est - q[2], 2 * est - q[1]))
  cat(sprintf("  SD resampling first group only %.4f ; second only %.4f\n", sd(dA), sd(dB)))
  # Fisher-z scale
  z <- atanh(dr); cat(sprintf("  Fisher-z: est +/- 1.96 SD(z) back-transformed: %.3f to %.3f\n", tanh(atanh(est) - 1.96 * sd(z)), tanh(atanh(est) + 1.96 * sd(z))))
  invisible(list(est = est, sd = s))
}
L <- diffm("gse77962_adipose", "baseline_to_end_LCD"); V <- diffm("gse77962_adipose", "baseline_to_end_VLCD")
G <- diffm("gse70529_adipose", "baseline_to_end"); R2 <- diffm("gse199063_adipose", "baseline_to_end"); R5 <- diffm("gse199063_adipose", "baseline_to_year5")
cat("universe genes present: vink", sum(U %in% rownames(L)), " gse70529", sum(U %in% rownames(G)), " gse199063", sum(U %in% rownames(R2)), "\n")
cat("5y participants subset of 2y:", all(colnames(R5) %in% colnames(R2)), "\n")
U9 <- sort(intersect(U, rownames(G)))
r1 <- check("vink_lcd_vs_vlcd", L, V, U)
r2 <- check("gse70529_vs_bypass_2y", G, R2, U9)
r3 <- check("gse70529_vs_bypass_5y", G, R5, U9)
stated <- c((0.90 - 0.49) / 2 / 1.96, (0.59 - 0.35) / 2 / 1.96, (0.47 - 0.23) / 2 / 1.96)
cat("\nstated half-width/1.96:", round(stated, 4), "\nmy SD / stated:", round(c(r1$sd, r2$sd, r3$sd) / stated, 3), "\n")
