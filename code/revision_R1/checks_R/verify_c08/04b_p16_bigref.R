# P16 reference: is the analyst's E/S distribution (1,000 draws) compatible with a 10,000-draw reference of mine? (rule B, standardized change)
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c08"); set.seed(424242)
D <- readRDS(file.path(V, "contrasts_c08.rds"))$D$B; z <- readRDS(file.path(V, "gse70529_raw.rds")); sym <- z$sym
g70 <- unique(sym[!is.na(sym) & grepl("^[A-Z][A-Z0-9-]*$", sym)]); u <- intersect(readLines(file.path(A04, "p12_universe.txt"))[-1], g70); stopifnot(length(u) == 11229)
st <- function(M) { n <- ncol(M); m <- rowMeans(M); v <- (rowSums(M^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); ifelse(sd > 1e-12, m / sd, 0) }
E <- D[["77962_end_all3"]][u, ]; S <- D[["77962_stable"]][u, ]; b2 <- rank(st(D[["199063_2y"]][u, ])); b5 <- rank(st(D[["199063_5y"]][u, ]))
dr <- t(replicate(10000, { i <- sample(46, 9); e <- rank(st(E[, i])); s <- rank(st(S[, i])); c(E_2y = cor(e, b2), S_2y = cor(s, b2), E_5y = cor(e, b5), S_5y = cor(s, b5)) }))
saveRDS(dr, file.path(V, "p16_ref10000.rds")); pr <- read.delim(file.path(A04, "p16_reference.tsv")); qs <- c(.025, .05, .5, .95, .975)
for (c0 in colnames(dr)) { q <- quantile(dr[, c0], qs); f <- quantile(pr[[c0]], qs); se <- sapply(qs, function(p) sd(replicate(300, quantile(sample(dr[, c0], 1000, replace = TRUE), p))))
  cat(sprintf("%s  mine(10k): %s | file(1k): %s | (file-mine)/SE_1k: %s | KS p = %.3f | mean mine %.3f file %.3f, SD mine %.3f file %.3f\n", c0, paste(sprintf("%.3f", q), collapse = " "), paste(sprintf("%.3f", f), collapse = " "), paste(sprintf("%+.1f", (f - q) / se), collapse = " "),
              suppressWarnings(ks.test(dr[, c0], pr[[c0]])$p.value), mean(dr[, c0]), mean(pr[[c0]]), sd(dr[, c0]), sd(pr[[c0]]))) }
cat(sprintf("10k: share S>E same people 2y %.3f 5y %.3f ; S<=E95 2y %.3f ; E>=S5 2y %.3f ; E95 %.3f vs S5 %.3f (2y); E95 %.3f vs S5 %.3f (5y)\n", mean(dr[, "S_2y"] > dr[, "E_2y"]), mean(dr[, "S_5y"] > dr[, "E_5y"]), mean(dr[, "S_2y"] <= quantile(dr[, "E_2y"], .95)), mean(dr[, "E_2y"] >= quantile(dr[, "S_2y"], .05)),
            quantile(dr[, "E_2y"], .95), quantile(dr[, "S_2y"], .05), quantile(dr[, "E_5y"], .95), quantile(dr[, "S_5y"], .05)))
