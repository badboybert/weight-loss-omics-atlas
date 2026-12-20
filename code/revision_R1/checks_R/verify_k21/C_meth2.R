suppressMessages(library(data.table))
root <- "<PROJECT>/signature-pivot"
con <- gzfile(file.path(root, "data/k21_series/GSE272137/GSE272137_processed_data_methylation.tsv.gz")); l <- readLines(con, n = 200001); close(con)
X <- fread(text = l, sep = "\t", header = TRUE); M <- as.matrix(X[, -1]); rm(l, X)
part <- unique(sub("_w[0-9]+$", "", colnames(M))); pre <- paste0(part, "_w0"); post <- paste0(part, "_w52")
sv <- apply(M, 1, sd); M <- M[sv > 0.08, ]; cat("CpGs with SD > 0.08:", nrow(M), "\n")
rowcor <- function(A, B) { A <- A - rowMeans(A); B <- B - rowMeans(B); rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2)) }
cc <- rowcor(t(apply(M[, pre], 1, rank)), t(apply(M[, post], 1, rank))); cat("rank-cor quantiles", round(quantile(cc, c(.5, .9, .99, 1)), 2), "\n")
# leave-one-out so a pair cannot select its own genes
r <- t(sapply(1:26, function(i) { k <- setdiff(1:26, i); c2 <- rowcor(M[, pre[k]], M[, post[k]]); top <- order(-c2)[1:300]; z <- M[top, ] - rowMeans(M[top, c(pre[k], post[k])]); c1 <- cor(z[, pre[i]], z[, post]); c3 <- cor(z[, post[i]], z[, pre]); c(own = c1[i], best_other = max(c1[-i]), rank1 = rank(-c1)[i], rank2 = rank(-c3)[i]) }))
rownames(r) <- part; print(round(r, 2))
