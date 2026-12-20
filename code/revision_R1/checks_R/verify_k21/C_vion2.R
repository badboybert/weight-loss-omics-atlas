suppressMessages(library(data.table))
root <- "<PROJECT>/signature-pivot"; raw <- file.path(root, "data/k21_series/GSE158850")
l <- readLines(gzfile(file.path(raw, "GSE158850_series_matrix.txt.gz"))); b <- which(l == "!series_matrix_table_begin"); en <- which(l == "!series_matrix_table_end")
X <- fread(text = l[(b + 1):(en - 1)], sep = "\t", header = TRUE, quote = '"'); M <- as.matrix(X[, -1])
s <- strsplit(l[startsWith(l, "!Sample_")], "\t"); k <- sapply(s, `[`, 1); ti <- gsub('"', "", s[[which(k == "!Sample_title")]][-1]); lab <- sub("_.*", "", ti); colnames(M) <- lab
part <- sub("V[0-9]$", "", lab); ids <- unique(part); pre <- paste0(ids, "V1"); post <- paste0(ids, "V2")
rowcor <- function(A, B) { A <- A - rowMeans(A); B <- B - rowMeans(B); rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2)) }
A <- M[, pre]; B <- M[, post]; cc <- rowcor(t(apply(A, 1, rank)), t(apply(B, 1, rank))); sv <- apply(M, 1, sd)
for (nt in c(100, 300, 1000)) { top <- order(-(cc * (sv > 0.4)))[1:nt]; z <- t(scale(t(M[top, ]))); C <- cor(z); diag(C) <- NA
  cat("\n== top", nt, "probes; rank-cor min", round(min(cc[top]), 2), "\n"); for (i in seq_along(ids)) { a <- pre[i]; bb <- post[i]; b1 <- names(which.max(C[a, ])); b2 <- names(which.max(C[bb, ])); if (b1 != bb | b2 != a) cat(sprintf("  %s: own %.2f ; best for V1 = %s (%.2f) ; best for V2 = %s (%.2f)\n", ids[i], C[a, bb], b1, C[a, b1], b2, C[bb, b2])) }
  o <- C; o[cbind(pre, post)] <- NA; o[cbind(post, pre)] <- NA; w <- which(o > 0.6 & upper.tri(o), arr.ind = TRUE); cat("  different-ID sample pairs with cor > 0.6:\n"); if (nrow(w)) print(data.frame(a = rownames(o)[w[, 1]], b = colnames(o)[w[, 2]], r = round(o[w], 2)), row.names = FALSE)
  cat("  own-pair cor: ", paste(ids, round(C[cbind(pre, post)], 2)), "\n") }
