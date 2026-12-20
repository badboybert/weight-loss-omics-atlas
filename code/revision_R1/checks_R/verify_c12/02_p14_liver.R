suppressMessages(library(matrixStats))
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c12")
ps <- function(M) { n <- ncol(M); m <- rowMeans(M); s <- rowSds(M); d <- ifelse(s > 0, m / s, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(d = d, p = p, q = p.adjust(p, "BH")) }
DB <- readRDS(file.path(A04, "verify_c10/DB_c10.rds"))
map <- c("84046_end" = "gse84046_adipose", "141221_end" = "gse141221_adipose", "43471_end" = "gse43471_adipose", "77962_end" = "gse77962_adipose", "199063_2y" = "gse199063_adipose", "83452_liver" = "gse83452_liver")
cat("== confirm reused matrices against the CURRENT pair lists and effect tables\n")
for (k in names(map)) { pr <- read.delim(file.path(A04, "effects", paste0(map[k], "__baseline_to_end.pairs.tsv")), colClasses = "character"); ef <- read.delim(file.path(A04, "effects", paste0(map[k], "__baseline_to_end.tsv")), quote = "", stringsAsFactors = FALSE)
  D <- DB[[k]]; s <- ps(D); i <- match(ef$gene, rownames(D))
  cat(sprintf("%-18s n file %d mine %d participants identical+ordered %s | genes file %d mine %d same set %s | max|mean diff| %.2e max|sd diff| %.2e | FDR<.05 file %d mine %d\n", map[k], nrow(pr), ncol(D), identical(pr$participant, colnames(D)), nrow(ef), nrow(D), setequal(ef$gene, rownames(D)),
     max(abs(ef$mean_change - rowMeans(D)[i])), max(abs(ef$sd_change - rowSds(D)[i])), sum(ef$q < 0.05), sum(s$q < 0.05))) }
L <- DB[["83452_liver"]]; pr <- read.delim(file.path(A04, "effects/gse83452_liver__baseline_to_end.pairs.tsv"), colClasses = "character"); arm <- pr$arm[match(colnames(L), pr$participant)]; print(table(arm))
N <- ncol(L); stopifnot(N == 53)
f <- read.delim(file.path(A04, "p14_liver.tsv")); cat("\nFILE p14_liver.tsv: draws", nrow(f), "\n"); print(sapply(f, function(v) round(quantile(v, c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE), 3))); cat("file draws with k=0:", sum(f$k_fdr05 == 0), " k<50:", sum(f$k_fdr05 < 50), " k>1000:", sum(f$k_fdr05 > 1000), "\n")
set.seed(1201); R <- NULL
for (s in 1:200) { pm <- sample(N); a <- pm[1:22]; b <- pm[23:53]; A <- ps(L[, a]); B <- ps(L[, b]); disc <- A$q < 0.05
  R <- rbind(R, data.frame(k = sum(disc), kref = sum(B$q < 0.05), rho = cor(A$d, B$d, method = "spearman"), same = if (any(disc)) mean((sign(A$d) == sign(B$d))[disc]) else NA, n_surg_a = sum(arm[a] == "surgery"), n_surg_b = sum(arm[b] == "surgery"))) }
cat("\nMINE (200 own draws, 22 vs 31, pooled routes)\n"); print(sapply(R, function(v) round(quantile(v, c(0, .1, .25, .5, .75, .9, 1), na.rm = TRUE), 3)))
cat("spearman(k, number of surgery pairs among the 22):", round(cor(R$k, R$n_surg_a, method = "spearman"), 3), " ; spearman(rho, n_surg_a):", round(cor(R$rho, R$n_surg_a, method = "spearman"), 3), "\n")
cat("median k by number of surgery pairs in the 22:\n"); print(round(tapply(R$k, R$n_surg_a, median))); print(table(R$n_surg_a))
write.table(R, file.path(V, "p14_liver_mine.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
## what a single-route group of 22 gives
one <- function(idx, lab, n = 22, B = 200) { r <- t(replicate(B, { a <- sample(idx, n); rest <- setdiff(idx, a); A <- ps(L[, a]); c(k = sum(A$q < .05)) })); cat(sprintf("%s: %d of %d, k median %.0f (min %.0f, max %.0f)\n", lab, n, length(idx), median(r), min(r), max(r))) }
sg <- which(arm == "surgery"); dt <- which(arm == "diet"); one(sg, "surgery only"); one(dt, "diet only")
## 22 surgery vs the 31 rest (3 surgery + 28 diet) and route-balanced
r2 <- t(replicate(200, { a <- c(sample(sg, 10), sample(dt, 12)); b <- setdiff(1:N, a); A <- ps(L[, a]); B <- ps(L[, b]); c(k = sum(A$q < .05), rho = cor(A$d, B$d, method = "spearman")) })); cat("route-stratified 22 (10 surgery + 12 diet) vs rest: k median", median(r2[, 1]), "range", range(r2[, 1]), " rho median", round(median(r2[, 2]), 3), "\n")
cat("full panel FDR<.05:", sum(ps(L)$q < .05), " surgery (25):", sum(ps(L[, sg])$q < .05), " diet (28):", sum(ps(L[, dt])$q < .05), "\n")
cat("rho of d, surgery (25) vs diet (28):", round(cor(ps(L[, sg])$d, ps(L[, dt])$d, method = "spearman"), 3), "\n")
# within-route halves: rho for comparison
h <- function(idx) median(replicate(100, { a <- sample(idx, floor(length(idx) / 2)); cor(ps(L[, a])$d, ps(L[, setdiff(idx, a)])$d, method = "spearman") }))
cat("rho between disjoint halves: surgery", round(h(sg), 3), " diet", round(h(dt), 3), "\n")
