r <- readRDS("gse65540_e0.rds"); e <- r$e; ids <- r$ids; pre <- paste0(ids,"_T0"); post <- paste0(ids,"_T3")
E <- e[rowMeans(e) > 1.5, ]; A <- E[, pre]; B <- E[, post]; n <- length(ids)
res <- t(sapply(seq_len(n), function(i) {
  k <- setdiff(seq_len(n), i)
  cc <- sapply(seq_len(nrow(A)), function(g) suppressWarnings(cor(A[g, k], B[g, k])))
  sdv <- apply(cbind(A[, k], B[, k]), 1, sd)
  top <- order(-(cc * (sdv > 0.5)))[1:150]
  za <- (A[top, ] - rowMeans(A[top, k])) / sdv[top]; zb <- (B[top, ] - rowMeans(B[top, k])) / sdv[top]
  c1 <- cor(za[, i], zb); c2 <- cor(zb[, i], za)
  c(own = c1[i], best_other_T3 = max(c1[-i]), rank_own = rank(-c1)[i], own2 = c2[i], best_other_T0 = max(c2[-i]), rank_own2 = rank(-c2)[i])
}))
rownames(res) <- ids; print(round(res, 2))
