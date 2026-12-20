suppressMessages(library(data.table))
root <- "<PROJECT>/signature-pivot"; raw <- file.path(root, "data/k21_series")
hg <- fread(file.path(root, "../data/annotation/hgnc_2026-12-11/hgnc_complete_set.txt"), select = c("symbol", "ensembl_gene_id"), quote = ""); h <- setNames(hg$symbol, hg$ensembl_gene_id)
f <- file.path(raw, "GSE282733/GSE282733_SAMS2_count_table.txt.gz"); l <- readLines(gzfile(f)); hd <- strsplit(l[1], "\t")[[1]]; x <- fread(text = l[-1], sep = "\t", header = FALSE)
id <- x[[1]]; M <- as.matrix(x[, -1]); colnames(M) <- hd; storage.mode(M) <- "double"; rownames(M) <- id
u <- sweep(M, 2, colSums(M), "/") * 1e6; e <- log2(u + 1)
ids <- sort(unique(as.integer(sub(".*_", "", hd)))); pre <- paste0("Pre_", ids); post <- paste0("Post_", ids); n <- length(ids)
rowcor <- function(A, B) { A <- A - rowMeans(A); B <- B - rowMeans(B); rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2)) }
E <- e[rowMeans(e) > 1.5, ]; A <- E[, pre]; B <- E[, post]
# robust gene choice: Spearman-like via ranks, so a few mismatched pairs do not drive selection
cc <- rowcor(t(apply(A, 1, rank)), t(apply(B, 1, rank))); sdv <- apply(cbind(A, B), 1, sd); top <- order(-(cc * (sdv > 0.6)))[1:100]
cat("top person-specific genes:", head(h[rownames(E)[top]], 40), "\n rank-cor range", range(cc[top]), "\n")
za <- t(scale(t(cbind(A, B)[top, ]))); C <- cor(za[, pre], za[, post]); own <- diag(C)
res <- data.frame(id = ids, own = round(own, 2), bestPost = post[apply(C, 1, which.max)], cPost = round(apply(C, 1, max), 2), bestPre = pre[apply(C, 2, which.max)], cPre = round(apply(C, 2, max), 2))
res$flag <- res$bestPost != post | res$bestPre != pre; print(res[res$flag | res$own < 0.6, ], row.names = FALSE); cat("own cor quantiles:", round(quantile(own, c(0, .05, .25, .5, 1)), 2), "\n")
Cpp <- cor(za[, pre]); diag(Cpp) <- NA; Cqq <- cor(za[, post]); diag(Cqq) <- NA; cat("max same-visit different-ID cor: pre", round(max(Cpp, na.rm = TRUE), 2), " post", round(max(Cqq, na.rm = TRUE), 2), "\n")
w <- which(Cpp > 0.6, arr.ind = TRUE); if (nrow(w)) print(unique(t(apply(cbind(pre[w[, 1]], pre[w[, 2]]), 1, sort)))); w <- which(Cqq > 0.6, arr.ind = TRUE); if (nrow(w)) print(unique(t(apply(cbind(post[w[, 1]], post[w[, 2]]), 1, sort))))
offd <- C; diag(offd) <- NA; cat("off-diagonal pre-post cor: 99.9th pct", round(quantile(offd, .999, na.rm = TRUE), 2), " max", round(max(offd, na.rm = TRUE), 2), "\n"); w <- which(offd > 0.6, arr.ind = TRUE); if (nrow(w)) print(cbind(pre[w[, 1]], post[w[, 2]], round(offd[w], 2)))
# known deletion / strong cis genes
for (g in c("GSTM1", "GSTT1", "HLA-DRB5", "HLA-DRB4", "ERAP2", "CHI3L2", "GSTT2B", "PSPHP1", "HLA-DQA1", "ZNF890P", "UTY")) { k <- names(h)[h == g]; k <- k[k %in% rownames(e)]; if (length(k)) { a <- e[k[1], pre]; b <- e[k[1], post]; cat(sprintf("%-9s cor %.2f ; pairs with |diff|>2: %s\n", g, cor(a, b), paste(ids[abs(a - b) > 2], collapse = ","))) } }
saveRDS(res, "wang_ident.rds")
# sensitivity of the effect table to dropping flagged pairs
sym <- unname(h[sub("\\..*", "", id)]); ok <- !is.na(sym); u2 <- sweep(M[ok, ], 2, colSums(M[ok, ]), "/") * 1e6; kp <- rowSums(u2 >= 1) >= 0.2 * ncol(u2); e2 <- log2(u2[kp, ] + 1)
st <- function(keep) { D <- e2[, post[keep]] - e2[, pre[keep]]; m <- rowMeans(D); s <- apply(D, 1, sd); nn <- ncol(D); list(d = m / s, p = 2 * pt(-abs(m / s) * sqrt(nn), nn - 1)) }
a <- st(rep(TRUE, n)); b <- st(!res$flag); cat("pairs kept", sum(!res$flag), "; FDR<0.05 all:", sum(p.adjust(a$p, "BH") < .05), " after dropping flagged:", sum(p.adjust(b$p, "BH") < .05), " ; Spearman of d:", cor(a$d, b$d, method = "spearman"), "\n")
