# positive control for 01: exchange the LABELS of PWL140-A2 and PWL005-A and re-run the leave-one-array-out test (K=100)
V <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c08"
z <- readRDS(file.path(V, "gse70529_raw.rds")); X <- z$X; meta <- z$meta; chr <- z$chr
auto <- !is.na(chr) & !chr %in% c("X", "Y") & rowMeans(X) > 4; Xa <- X[auto, ]; pid <- meta$participant; vis <- meta$letter
i <- which(meta$title == "PWL140-A2"); j <- which(meta$title == "PWL005-A"); stopifnot(length(i) == 1, length(j) == 1); pid[c(i, j)] <- pid[c(j, i)]
loo <- function(x, K) { o <- setdiff(seq_len(36), x); R <- Xa
  for (v in unique(vis)) { k <- setdiff(which(vis == v), x); R[, which(vis == v)] <- Xa[, which(vis == v)] - rowMeans(Xa[, k, drop = FALSE]) }
  Ro <- R[, o]; g <- factor(pid[o]); n <- as.vector(table(g)); gm <- rowsum(t(Ro), g) / n; tot <- rowMeans(Ro); ssb <- colSums(n * (t(t(gm) - tot))^2); ssw <- rowSums(Ro^2) - colSums(n * gm^2)
  top <- order(-(ssb / (length(n) - 1)) / (ssw / (length(o) - length(n))))[seq_len(K)]; cen <- t(gm[, top]); r <- cor(R[top, x] - rowMeans(cen), cen - rowMeans(cen)); setNames(as.vector(r), colnames(cen)) }
bad <- 0
for (x in 1:36) { r <- loo(x, 100); own <- r[pid[x]]; if (which.max(r) != match(pid[x], names(r))) { bad <- bad + 1; cat(sprintf("FLAGGED %s labelled %s: r_own %.3f, best %s %.3f\n", meta$title[x], pid[x], own, names(r)[which.max(r)], max(r))) } }
cat("arrays flagged after exchanging two labels:", bad, "(expected exactly the 2 exchanged)\n")
