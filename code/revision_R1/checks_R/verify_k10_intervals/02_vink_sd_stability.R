# Is the Vink bootstrap SD stable across seeds? 6 seeds x 1000 draws; reports SD, skewness, and min of each run.
suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
U <- fread(file.path(A, "p12_universe.txt"))$gene
t <- as.data.frame(fread(text = readLines(gzfile(file.path(A, "verify_k10_intervals/gse77962_adipose.expr.tsv.gz"))), sep = "\t", na.strings = "", colClasses = list(character = 1), check.names = FALSE))
e <- as.matrix(t[, -1]); rownames(e) <- t[[1]]
dm <- function(ct) { pr <- fread(file.path(A, "effects", paste0("gse77962_adipose__", ct, ".pairs.tsv")), colClasses = "character"); e[U, pr$post] - e[U, pr$pre] }
L <- dm("baseline_to_end_LCD"); V <- dm("baseline_to_end_VLCD")
dfast <- function(M) { n <- ncol(M); m <- rowMeans(M); m / sqrt((rowSums(M^2) - n * m^2) / (n - 1)) }
all <- c()
for (s in 1:6) { set.seed(900 + s)
  dr <- replicate(1000, cor(dfast(L[, sample.int(24, replace = TRUE)]), dfast(V[, sample.int(24, replace = TRUE)]), method = "spearman"))
  all <- c(all, dr)
  cat(sprintf("seed %d: SD %.4f mean %.4f skew %.2f min %.3f max %.3f pct %.3f..%.3f\n", 900 + s, sd(dr), mean(dr), mean((dr - mean(dr))^3) / sd(dr)^3, min(dr), max(dr), quantile(dr, .025), quantile(dr, .975))) }
cat(sprintf("pooled 6000: SD %.4f mean %.4f pct %.3f..%.3f; MAD-based SD %.4f\n", sd(all), mean(all), quantile(all, .025), quantile(all, .975), mad(all)))
# leave-one-out influence on the point estimate
est <- cor(dfast(L), dfast(V), method = "spearman")
lo <- c(sapply(1:24, function(i) cor(dfast(L[, -i]), dfast(V), method = "spearman")), sapply(1:24, function(i) cor(dfast(L), dfast(V[, -i]), method = "spearman")))
cat(sprintf("estimate %.4f; leave-one-out range %.3f..%.3f; jackknife SE (two-sample) %.4f\n", est, min(lo), max(lo),
  sqrt(23/24 * sum((lo[1:24] - mean(lo[1:24]))^2) + 23/24 * sum((lo[25:48] - mean(lo[25:48]))^2))))
