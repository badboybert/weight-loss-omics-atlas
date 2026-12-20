suppressMessages(library(data.table))
vd <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_k21"
an <- dirname(vd)
panels <- c("gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose", "gse199063_adipose")
genes <- lapply(panels, function(p) fread(file.path(vd, paste0(p, ".expr.tsv")), select = 1)[[1]])
uni <- sort(Reduce(intersect, genes)); cat("universe", length(uni), "\n")
e <- fread(file.path(vd, "gse141221_adipose.expr.tsv")); gn <- e[[1]]; E <- as.matrix(e[, -1]); rownames(E) <- gn; rm(e)
pr <- fread(file.path(an, "effects/gse141221_adipose__baseline_to_end.pairs.tsv"), colClasses = "character")
cat("pairs", nrow(pr), " unique participants", uniqueN(pr$participant), " 7-040-1 present:", "7-040-1" %in% pr$participant, "\n")
stopifnot(all(pr$pre %in% colnames(E)), all(pr$post %in% colnames(E)))
# are pre/post labels consistent with participant and visit code?
cat("pre label = participant + _1:", all(gsub("-", "_", pr$participant) == sub("_1$", "", pr$pre)), "; post = _2:", all(gsub("-", "_", pr$participant) == sub("_2$", "", pr$post)), "\n")
# ---- sex
Y <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "TXLNGY", "NLGN4Y"); Y <- intersect(Y, gn); cat("Y genes:", Y, "\n")
call <- function(cols) { y <- colMeans(E[Y, cols]); x <- E["XIST", cols]; list(y = y, x = x) }
a <- call(pr$pre); b <- call(pr$post)
ky <- kmeans(c(a$y, b$y), centers = range(c(a$y, b$y))); cat("Y cluster centres", ky$centers, " sizes", ky$size, "\n")
ycut <- mean(ky$centers); xr <- range(c(a$x, b$x)); xcut <- mean(xr)
maleY1 <- a$y > ycut; maleY2 <- b$y > ycut; femX1 <- a$x > xcut; femX2 <- b$x > xcut
cat("gap around Y cut: max below", max(c(a$y, b$y)[c(a$y, b$y) < ycut]), " min above", min(c(a$y, b$y)[c(a$y, b$y) > ycut]), "\n")
cat("gap around XIST cut: max below", max(c(a$x, b$x)[c(a$x, b$x) < xcut]), " min above", min(c(a$x, b$x)[c(a$x, b$x) > xcut]), "\n")
cat("Y call agrees between visits:", sum(maleY1 == maleY2), "/211; XIST call agrees between visits:", sum(femX1 == femX2), "; Y vs XIST consistent at pre:", sum(maleY1 != femX1), " at post:", sum(maleY2 != femX2), "\n")
female <- !maleY1; cat("women", sum(female), "men", sum(!female), "\n")
suf <- sub(".*-", "", pr$participant); print(table(id_suffix = suf, sex = ifelse(female, "F", "M")))
ix <- match(c("7_040_1_1", "7_040_1_2", "7_040_1_3"), colnames(E)); cat("7-040-1 samples in panel:", colnames(E)[ix[!is.na(ix)]], "\n")
for (j in ix[!is.na(ix)]) cat("  ", colnames(E)[j], "Ymean", mean(E[Y, j]), "XIST", E["XIST", j], "\n")
D <- E[uni, pr$post] - E[uni, pr$pre]; colnames(D) <- pr$participant; rm(E)
W <- D[, female]; M <- D[, !female]; nw <- ncol(W); nm <- ncol(M); n <- min(nw, nm, 105); N <- ncol(D); cat("n per group", n, "\n")
pst <- function(X) { n <- ncol(X); m <- rowMeans(X); s <- sqrt(pmax(rowSums((X - m)^2) / (n - 1), 0)); d <- ifelse(s > 0, m / s, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(d = d, p = p, q = p.adjust(p, "BH"), m = m) }
ag <- function(A, B) { a <- pst(A); b <- pst(B)
  one <- function(a, b) { k <- a$q < 0.05; if (!any(k)) return(c(NA, NA, 0)); fa <- mean(a$m[k] > 0); fb <- mean(b$m > 0); c(mean(sign(a$m[k]) == sign(b$m[k])), fa * fb + (1 - fa) * (1 - fb), sum(k)) }
  c(w2m = one(a, b), m2w = one(b, a), rho = cor(a$d, b$d, method = "spearman")) }
nmz <- c("S1_w2m", "chance_w2m", "k_w", "S1_m2w", "chance_m2w", "k_m", "S2_rho")
set.seed(31415); obs <- t(replicate(200, ag(W[, if (nw > n) sample.int(nw, n) else seq_len(nw)], M[, sample.int(nm, n)]))); colnames(obs) <- nmz
set.seed(27182); ref <- t(replicate(200, { p <- sample.int(N); ag(D[, p[1:n]], D[, p[(n + 1):(2 * n)]]) })); colnames(ref) <- nmz
cat("\nOBSERVED (200 draws): median, 2.5, 97.5\n"); print(round(t(apply(obs, 2, quantile, c(.5, .025, .975), na.rm = TRUE)), 4))
cat("REFERENCE (200 draws): median, 2.5, 97.5\n"); print(round(t(apply(ref, 2, quantile, c(.5, .025, .975), na.rm = TRUE)), 4))
cat("share of reference draws below observed median:\n"); print(sapply(nmz, function(c) mean(ref[, c] < median(obs[, c]))))
# intervals: (a) code side's construction: resample n per group with replacement
set.seed(1618); B <- 400
btA <- t(replicate(B, ag(W[, sample.int(nw, n, TRUE)], M[, sample.int(nm, n, TRUE)]))); colnames(btA) <- nmz
# (b) full bootstrap of the estimator: resample women (nw) and men (nm) with replacement, then ONE subsample draw of n from each (estimator incl. subsampling noise ~ single draw)
btB <- t(replicate(B, { w <- sample.int(nw, nw, TRUE); m <- sample.int(nm, nm, TRUE); ag(W[, if (nw > n) sample(w, n) else w], M[, sample(m, n)]) })); colnames(btB) <- nmz
cat("\nbootstrap SD (a) n-with-replacement per group; (b) full-size resample then subsample n; bootstrap shift (a)\n")
print(round(rbind(sd_a = apply(btA, 2, sd, na.rm = TRUE), sd_b = apply(btB, 2, sd, na.rm = TRUE), shift_a = colMeans(btA, na.rm = TRUE) - apply(obs, 2, median), shift_b = colMeans(btB, na.rm = TRUE) - apply(obs, 2, median), sd_ref = apply(ref, 2, sd), sd_obs_draws = apply(obs, 2, sd)), 4))
med <- apply(obs, 2, median); cat("interval (a): \n"); print(round(rbind(lo = med - 1.96 * apply(btA, 2, sd), hi = med + 1.96 * apply(btA, 2, sd)), 4))
# ---- S3
wt <- sapply(seq_len(nrow(D)), function(i) { x <- W[i, ]; y <- M[i, ]; vx <- var(x) / nw; vy <- var(y) / nm; t <- (mean(x) - mean(y)) / sqrt(vx + vy); df <- (vx + vy)^2 / (vx^2 / (nw - 1) + vy^2 / (nm - 1)); 2 * pt(-abs(t), df) })
q <- p.adjust(wt, "BH"); sig <- which(q < 0.05); mw <- rowMeans(W); mm <- rowMeans(M)
cat("\nS3: FDR<0.05:", length(sig), " genes:", uni[sig][order(wt[sig])], "\n opposite sign among them:", sum(sign(mw[sig]) != sign(mm[sig])), "\n P<0.05:", sum(wt < 0.05), " expected", 0.05 * length(uni), "; P<0.01:", sum(wt < 0.01), " exp", 0.01 * length(uni), "; P<0.001:", sum(wt < 0.001), "; min q", min(q), "\n")
cat("pi0-style: share P>0.5 =", mean(wt > 0.5), "\n")
print(data.frame(gene = uni[sig], mw = round(mw[sig], 3), mm = round(mm[sig], 3), p = signif(wt[sig], 3), q = signif(q[sig], 3))[order(wt[sig]), ])
# label-permutation null for count at P<0.05 (participants permuted; accounts for gene correlation)
set.seed(99); mt <- function(lab) { A <- D[, lab]; Bm <- D[, !lab]; na <- ncol(A); nb <- ncol(Bm); ma <- rowMeans(A); mb <- rowMeans(Bm); va <- rowSums((A - ma)^2) / (na - 1) / na; vb <- rowSums((Bm - mb)^2) / (nb - 1) / nb
  t <- (ma - mb) / sqrt(va + vb); df <- (va + vb)^2 / (va^2 / (na - 1) + vb^2 / (nb - 1)); p <- 2 * pt(-abs(t), df); c(sum(p < 0.05), sum(p.adjust(p, "BH") < 0.05)) }
cat("check mt on true labels:", mt(female), "\n")
pm <- t(replicate(500, mt(sample(female)))); cat("permutation null of count P<0.05: median", median(pm[, 1]), " 95th", quantile(pm[, 1], .95), " 97.5th", quantile(pm[, 1], .975), " share >= observed", mean(pm[, 1] >= sum(wt < 0.05)), "\n")
cat("permutation null of count FDR<0.05: share >= observed", mean(pm[, 2] >= length(sig)), " median", median(pm[, 2]), " 95th", quantile(pm[, 2], .95), "\n")
# full groups
a <- pst(W); b <- pst(M); cat("full groups: FDR<0.05 women", sum(a$q < .05), " men", sum(b$q < .05), " rho d", cor(a$d, b$d, method = "spearman"), "\n")
# power: what sex-difference in standardized change is detectable gene-wise at FDR .05 (approx Bonferroni-ish) n
sdp <- sqrt(((nw - 1) * apply(W, 1, var) + (nm - 1) * apply(M, 1, var)) / (N - 2)); se <- sqrt(1 / nw + 1 / nm)
cat("SE of difference in units of pooled SD of change:", se, " -> 80% power at alpha=0.05 for diff d =", (qnorm(.975) + qnorm(.8)) * se, "; at alpha=5e-5 (roughly what BH needs for a handful):", (qnorm(1 - 2.5e-5) + qnorm(.8)) * se, "\n")
cat("observed |diff| / pooled SD: 95th pct", quantile(abs(mw - mm) / sdp, .95), " max", max(abs(mw - mm) / sdp), "\n")
save(obs, ref, btA, btB, wt, q, uni, female, file = file.path(vd, "B_p20.RData"))
