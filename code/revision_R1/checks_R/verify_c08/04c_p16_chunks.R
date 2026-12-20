# second independent 10,000 draws; chunk-of-1,000 variability of the E/S means and of the two decision thresholds
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c08"); set.seed(777)
D <- readRDS(file.path(V, "contrasts_c08.rds"))$D$B; z <- readRDS(file.path(V, "gse70529_raw.rds")); sym <- z$sym
g70 <- unique(sym[!is.na(sym) & grepl("^[A-Z][A-Z0-9-]*$", sym)]); u <- intersect(readLines(file.path(A04, "p12_universe.txt"))[-1], g70)
st <- function(M) { n <- ncol(M); m <- rowMeans(M); v <- (rowSums(M^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); ifelse(sd > 1e-12, m / sd, 0) }
E <- D[["77962_end_all3"]][u, ]; S <- D[["77962_stable"]][u, ]; b2 <- rank(st(D[["199063_2y"]][u, ])); b5 <- rank(st(D[["199063_5y"]][u, ]))
d2 <- t(replicate(10000, { i <- sample(46, 9); e <- rank(st(E[, i])); s <- rank(st(S[, i])); c(E_2y = cor(e, b2), S_2y = cor(s, b2), E_5y = cor(e, b5), S_5y = cor(s, b5)) }))
d1 <- readRDS(file.path(V, "p16_ref10000.rds")); all <- rbind(d1, d2); pr <- read.delim(file.path(A04, "p16_reference.tsv")); ch <- rep(1:20, each = 1000)
cat("two independent 10k sets of mine: KS p E_2y", round(ks.test(d1[, 1], d2[, 1])$p.value, 3), " S_2y", round(ks.test(d1[, 2], d2[, 2])$p.value, 3), "\n")
for (c0 in colnames(all)) { cm <- tapply(all[, c0], ch, mean); cmed <- tapply(all[, c0], ch, median); ksp <- sapply(1:20, function(k) suppressWarnings(ks.test(all[ch == k, c0], all[ch != k, c0])$p.value))
  cat(sprintf("%s  20k mean %.4f median %.4f | chunk(1k) means: SD %.4f range %.3f..%.3f | chunk medians range %.3f..%.3f | file mean %.4f (z %+.1f) median %.4f | file KS vs 20k p = %.4f ; smallest chunk KS p %.3f\n", c0, mean(all[, c0]), median(all[, c0]), sd(cm), min(cm), max(cm), min(cmed), max(cmed),
              mean(pr[[c0]]), (mean(pr[[c0]]) - mean(all[, c0])) / sd(cm), median(pr[[c0]]), suppressWarnings(ks.test(pr[[c0]], all[, c0])$p.value), min(ksp))) }
e95 <- tapply(all[, "E_2y"], ch, quantile, .95); s5 <- tapply(all[, "S_2y"], ch, quantile, .05); e95b <- tapply(all[, "E_5y"], ch, quantile, .95); s5b <- tapply(all[, "S_5y"], ch, quantile, .05)
cat(sprintf("thresholds at 1,000 draws (20 chunks): 2y E95 %.3f..%.3f (20k: %.3f; file 0.316), S5 %.3f..%.3f (20k: %.3f; file 0.112) | 5y E95 %.3f..%.3f (20k %.3f; file 0.188), S5 %.3f..%.3f (20k %.3f; file -0.011)\n",
            min(e95), max(e95), quantile(all[, "E_2y"], .95), min(s5), max(s5), quantile(all[, "S_2y"], .05), min(e95b), max(e95b), quantile(all[, "E_5y"], .95), min(s5b), max(s5b), quantile(all[, "S_5y"], .05)))
