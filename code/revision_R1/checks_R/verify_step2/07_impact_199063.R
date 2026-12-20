# impact of dropping D71 and D80 (5-year arrays are near-duplicates of each other) on the GSE199063 5-year contrasts
OUT <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_step2"
X <- readRDS(file.path(OUT, "contrasts_step2.rds")); fs <- function(M) { n <- ncol(M); m <- rowMeans(M); sd <- apply(M, 1, sd); d <- ifelse(sd > 1e-12, m / sd, 0); list(d = d, q = p.adjust(2 * pt(-abs(d) * sqrt(n), n - 1), "BH"), n = n) }
for (nm in c("199063_5y", "199063_2y_to_5y")) { D <- X$D$B[[nm]]; k <- !colnames(D) %in% c("D71", "D80"); a <- fs(D); b <- fs(D[, k])
  cat(sprintf("%s: n %d -> %d ; Spearman d %.4f ; genes BH<0.05 %d -> %d\n", nm, a$n, b$n, cor(a$d, b$d, method = "spearman"), sum(a$q < .05), sum(b$q < .05))) }
