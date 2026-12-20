suppressMessages(library(data.table)); A <- "04_analysis/effects/"
P <- c("gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose")
X <- lapply(P, function(p) fread(paste0(A, p, "__baseline_to_end.tsv")))
cat("genes per panel:", sapply(X, nrow), " changed by own-panel q:", sapply(X, function(x) sum(x$q < .05)), " BH(p) own:", sapply(X, function(x) sum(p.adjust(x$p, "BH") < .05)), "\n")
U4 <- Reduce(intersect, lapply(X, `[[`, "gene"))
f <- function(qfun) { S <- sapply(X, function(x) sign(x$mean_change[match(U4, x$gene)])); Q <- sapply(X, function(x) qfun(x)[match(U4, x$gene)] < .05)
  up <- rowSums(Q & S > 0) > 0; dn <- rowSums(Q & S < 0) > 0; c(any = sum(up | dn), opp = sum(up & dn)) }
cat("own-panel q (file):", f(function(x) x$q), "\n")
cat("q within U4:", f(function(x) { q <- rep(NA_real_, nrow(x)); i <- x$gene %in% U4; q[i] <- p.adjust(x$p[i], "BH"); q }), "\n")
