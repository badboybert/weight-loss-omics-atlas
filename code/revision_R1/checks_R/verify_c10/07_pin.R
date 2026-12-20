# Pin two borderline comparisons with more draws: (1) p14 n = 16 (and 12) median k; (2) bootstrap SD of delta, GSE77962 vs bypass 5 y.
source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c10/00_lib.R")
DB <- readRDS(file.path(V, "DB_c10.rds")); uni <- read.delim(file.path(A04, "p12_universe.txt"), stringsAsFactors = FALSE)$gene; set.seed(910007)
D <- DB[["141221_end"]][uni, ]; N <- ncol(D); dr <- read.delim(file.path(A04, "p14_draws.tsv"))
for (n in c(16, 12)) { k <- replicate(1000, { a <- sample(N, n); sum(ps(D[, a])$q < .05) }); f <- dr$k_fdr05[dr$n == n]
  # where does the file's median of 200 sit in the distribution of medians-of-200 drawn from my 1000?
  md <- replicate(5000, median(sample(k, 200, TRUE))); cat(sprintf("n %d: my 1000 draws: median k %.1f (2.5-97.5 %% of draws %.0f-%.0f); medians of 200 draws: 2.5-97.5 %% %.0f-%.0f ; file median %.1f -> share of medians-of-200 <= file %.3f ; share of draws k=0 %.3f, k<50 %.3f (file %.3f, %.3f) ; rank-sum p mine vs file %.3f\n",
    n, median(k), quantile(k, .025), quantile(k, .975), quantile(md, .025), quantile(md, .975), median(f), mean(md <= median(f)), mean(k == 0), mean(k < 50), mean(f == 0), mean(f < 50), wilcox.test(k, f)$p.value)) }
L <- function(k) DB[[k]][uni, ]; E <- L("77962_end_all3"); S <- L("77962_stable"); Y <- L("199063_5y"); n <- ncol(E)
x <- replicate(2000, { a <- sample(n, n, TRUE); db <- dst(Y[, sample(ncol(Y), ncol(Y), TRUE)]); sp(dst(S[, a]), db) - sp(dst(E[, a]), db) })
bs <- replicate(4000, sd(sample(x, 1000, TRUE))); cat(sprintf("GSE77962 vs bypass 5 y, delta: my bootstrap SD (B = 2000) %.4f ; SD of an SD from 1000 draws (resampled) %.4f ; file 0.0578 -> z %.2f ; interval with my SD: %.3f to %.3f ; kurtosis of draws %.2f\n", sd(x), sd(bs), (0.05781 - sd(x)) / sd(bs), 0.25653 - 1.96 * sd(x), 0.25653 + 1.96 * sd(x), mean((x - mean(x))^4) / var(x)^2))
