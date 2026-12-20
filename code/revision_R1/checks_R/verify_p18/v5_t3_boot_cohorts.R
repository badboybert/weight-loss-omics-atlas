# T3 participant bootstrap (1000 draws, both cohorts resampled) for the four diet cohorts and the two GSE197285 arms; fast row SD.
# Replaces the tail of v2_tests.R (stopped by hand after the GSE197285 rows because apply(sd) was too slow).
suppressMessages(library(data.table)); set.seed(811)
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
B <- readRDS(file.path(A, "verify_p18", "v1_build.rds")); G <- B$G$one_mean
dd <- function(D) { m <- rowMeans(D); s <- sqrt(rowSums((D - m)^2) / (ncol(D) - 1)); ifelse(s > 0, m / s, 0) }
rd <- function(p) { X <- fread(file.path(A, "verify_p18", "tsv", paste0(p, ".tsv")), header = TRUE); g <- X$gene; M <- as.matrix(X[, !"gene"]); rownames(M) <- g; M }
od <- function(p) { M <- rd(p); pr <- fread(file.path(A, "effects", paste0(p, "_adipose__baseline_to_end.pairs.tsv")), colClasses = "character"); D <- M[, pr$post] - M[, pr$pre]; colnames(D) <- pr$participant; D }
U12 <- fread(file.path(A, "p12_universe.txt"))$gene; BY <- od("gse199063")
t3 <- function(D, lab, nb = 1000) { U <- intersect(intersect(U12, rownames(D)), rownames(BY)); a <- D[U, ]; b <- BY[U, ]; est <- cor(dd(a), dd(b), method = "spearman")
  dr <- replicate(nb, cor(dd(a[, sample(ncol(a), ncol(a), TRUE)]), dd(b[, sample(ncol(b), ncol(b), TRUE)]), method = "spearman"))
  cat(sprintf("%-28s n %3d genes %5d rho %.4f | +/-1.96 SD %.4f to %.4f | percentile %.4f to %.4f | boot mean %.4f | P(boot<0.17) %.3f | P(boot<0.30) %.3f\n", lab, ncol(a), length(U), est, est - 1.96 * sd(dr), est + 1.96 * sd(dr), quantile(dr, .025), quantile(dr, .975), mean(dr), mean(dr < .17), mean(dr < .30))); dr }
pd <- fread(file.path(A, "effects", "gse197285_adipose__baseline_to_end.pairs.tsv")); P <- G[, pd$post] - G[, pd$pre]
new <- t3(P, "GSE197285 diet primary"); for (a in unique(pd$arm)) t3(P[, pd$arm == a], paste("GSE197285", a))
DIET <- c(gse84046 = "Van Bussel", gse141221 = "DiOGenes", gse43471 = "Campbell", gse77962 = "Vink"); R <- list()
for (p in names(DIET)) R[[p]] <- t3(od(p), paste(p, DIET[p]))
# independent bootstrap draws: difference new - Van Bussel, new - Campbell (bypass resampled separately in each, so conservative)
for (p in c("gse84046", "gse43471")) cat("difference GSE197285 -", DIET[p], ": 95% of bootstrap differences", round(quantile(new - R[[p]], c(.025, .975)), 3), "\n")
