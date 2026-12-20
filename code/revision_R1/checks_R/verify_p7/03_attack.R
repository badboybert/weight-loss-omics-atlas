V12 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12"
source(file.path(V12, "00_common.R")); P7 <- file.path(A04, "verify_p7"); set.seed(7072)
X <- readRDS(file.path(P7, "contrasts.rds")); C <- lapply(X$C, function(D) D[X$U5, ]); R141 <- X$R141[X$U5, ]; R779 <- X$R779[X$U5, ]; U5 <- X$U5
res <- readRDS(file.path(V12, "genes_all.rds"))
fs <- function(D) { n <- ncol(D); m <- rowMeans(D); v <- (rowSums(D^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); d <- ifelse(sd > 1e-12, m / sd, 0); list(m = m, d = d, p = 2 * pt(-abs(d) * sqrt(n), n - 1), n = n) }
sp <- function(x, y) cor(x, y, method = "spearman"); d <- function(D) fs(D)$d
D8 <- sapply(C, d); rownames(D8) <- U5

cat("== A. rebound (end->third) components\n")
cat("rho R141 vs R779:", sp(d(R141), d(R779)), "\n")
for (nm in names(C)) cat(sprintf("  %-13s rho with R141 %+.3f   with R779 %+.3f\n", nm, sp(D8[, nm], d(R141)), sp(D8[, nm], d(R779))))
cat(" (same-cohort entries share a sample: 141221_end/third with R141 and 77962_end/third with R779 are NOT clean)\n")

cat("\n== B. GSE77962 by arm (independent people across arms)\n")
arm <- X$arm7; L <- names(arm)[arm == "low-calorie diet"]; V <- names(arm)[arm == "very-low-calorie diet"]
A <- list(LCD_end = C[["77962_end"]][, L], LCD_third = C[["77962_third"]][, L], VLCD_end = C[["77962_end"]][, V], VLCD_third = C[["77962_third"]][, V])
cat("n LCD", length(L), " VLCD", length(V), "; FDR<.05:", paste(names(A), sapply(A, function(D) sum(p.adjust(fs(D)$p, "BH") < .05)), collapse = "  "), "\n")
cat("cross-arm: LCD_end~VLCD_end", sp(d(A$LCD_end), d(A$VLCD_end)), " LCD_end~VLCD_third", sp(d(A$LCD_end), d(A$VLCD_third)), " VLCD_end~LCD_third", sp(d(A$VLCD_end), d(A$LCD_third)), " LCD_third~VLCD_third", sp(d(A$LCD_third), d(A$VLCD_third)), "\n")
ext <- c("141221_end", "141221_third", "84046_end", "43471_end", "199063_2y", "199063_5y")
print(round(sapply(A, function(D) sapply(ext, function(e) sp(d(D), D8[, e]))), 3))
# ceiling at n=22/24 for bypass relation is not needed; reliability per arm:
relh <- function(D, S = 60) { n <- ncol(D); r <- median(replicate(S, { pm <- sample(n); sp(d(D[, pm[seq_len(n %/% 2)]]), d(D[, pm[-seq_len(n %/% 2)]])) })); 2 * r / (1 + r) }
cat("Spearman-Brown reliability:", paste(names(A), round(sapply(A, relh), 2), collapse = "  "), "\n")

cat("\n== C. selection into the three-visit subset, GSE141221 baseline->end\n")
E1 <- res$GSE141221$mean; u <- readRDS(file.path(P7, "meta141221.rds"))$u; key <- function(ids, cid) u$col[match(paste(ids, cid), paste(u$individual, u$cid))]
Dall3 <- C[["141221_end"]]; Drest <- (E1[, key(X$rest, "CID2")] - E1[, key(X$rest, "CID1")])[U5, ]; cat("n all3", ncol(Dall3), " rest", ncol(Drest), "\n")
obs <- sp(d(Dall3), d(Drest)); Dp <- cbind(Dall3, Drest); nul <- replicate(200, { pm <- sample(ncol(Dp)); sp(d(Dp[, pm[1:112]]), d(Dp[, pm[113:220]])) })
cat("rho all3 vs rest:", obs, " random 112/108 partitions median", median(nul), " 2.5-97.5%:", quantile(nul, c(.025, .975)), " share of random partitions <= observed:", mean(nul <= obs), "\n")
cat("rest_end vs: ", paste(names(C)[-(1:2)], round(sapply(names(C)[-(1:2)], function(e) sp(d(Drest), D8[, e])), 3), collapse = "  "), "\n")
cat("mean |d| all3", mean(abs(d(Dall3))), " rest", mean(abs(d(Drest))), "; centre is confounded with all3 (see 01_meta.out)\n")

cat("\n== D. sex\n")
ids <- colnames(Dall3); xb <- E1["XIST", key(ids, "CID1")]; cat("141221 all3 XIST log2CPM at baseline: quantiles", round(quantile(xb, c(0, .1, .25, .5, .75, 1)), 2), "\n")
fem <- xb > mean(range(xb)); dig <- sub(".*-", "", ids); cat("XIST-high vs ID last digit:\n"); print(table(XIST_high = fem, id_last_digit = dig))
x2 <- E1["XIST", key(ids, "CID2")]; x3 <- E1["XIST", key(ids, "CID3")]; thr <- mean(range(xb)); cat("participants whose XIST class differs across the three visits (sample-swap check):", sum((xb > thr) != (x2 > thr) | (xb > thr) != (x3 > thr)), "\n")
xr <- E1["XIST", key(X$rest, "CID1")]; xr2 <- E1["XIST", key(X$rest, "CID2")]; cat("  same check in the non-three-visit pairs (n=108):", sum((xr > thr) != (xr2 > thr)), "\n")
g7 <- readRDS(file.path(V12, "sm_GSE77962.rds")); 
sx <- X$sex7; cat("77962 sex among all3:"); print(table(sx))
S <- list("141221_end_F" = C[["141221_end"]][, fem], "141221_third_F" = C[["141221_third"]][, fem], "141221_end_M" = C[["141221_end"]][, !fem], "141221_third_M" = C[["141221_third"]][, !fem],
          "77962_end_F" = C[["77962_end"]][, sx == "female"], "77962_third_F" = C[["77962_third"]][, sx == "female"], "77962_end_M" = C[["77962_end"]][, sx == "male"], "77962_third_M" = C[["77962_third"]][, sx == "male"])
print(round(t(sapply(S, function(D) c(n = ncol(D), by2y = sp(d(D), D8[, "199063_2y"]), by5y = sp(d(D), D8[, "199063_5y"])))), 3))
cat("sex-specific cross-sex agreement: 141221 end F~M", sp(d(S[[1]]), d(S[[3]])), " third F~M", sp(d(S[[2]]), d(S[[4]])), " | 77962 end F~M", sp(d(S[[5]]), d(S[[7]])), " third F~M", sp(d(S[[6]]), d(S[[8]])), "\n")

cat("\n== E. participant bootstrap (all cohorts resampled), B=300: rho(third, bypass) - rho(end, bypass), and other key differences\n")
bt <- function(f, B = 300) { o <- f(lapply(C, function(D) seq_len(ncol(D)))); b <- replicate(B, f(lapply(C, function(D) sample(ncol(D), replace = TRUE)))); c(est = o, boot_median = median(b), lo = quantile(b, .025)[[1]], hi = quantile(b, .975)[[1]]) }
rr <- function(ix, a, b) sp(d(C[[a]][, ix[[a]]]), d(C[[b]][, ix[[b]]]))
K <- rbind(
 "141221: rho(third,2y)-rho(end,2y)" = bt(function(ix) { i <- ix; i[["141221_third"]] <- ix[["141221_end"]]; rr(i, "141221_third", "199063_2y") - rr(i, "141221_end", "199063_2y") }),
 "77962: rho(third,2y)-rho(end,2y)"  = bt(function(ix) { i <- ix; i[["77962_third"]] <- ix[["77962_end"]]; rr(i, "77962_third", "199063_2y") - rr(i, "77962_end", "199063_2y") }),
 "141221: rho(third,5y)-rho(end,5y)" = bt(function(ix) { i <- ix; i[["141221_third"]] <- ix[["141221_end"]]; rr(i, "141221_third", "199063_5y") - rr(i, "141221_end", "199063_5y") }),
 "77962: rho(third,5y)-rho(end,5y)"  = bt(function(ix) { i <- ix; i[["77962_third"]] <- ix[["77962_end"]]; rr(i, "77962_third", "199063_5y") - rr(i, "77962_end", "199063_5y") }),
 "rho(141221_third,77962_third)-rho(141221_third,2y)" = bt(function(ix) rr(ix, "141221_third", "77962_third") - rr(ix, "141221_third", "199063_2y")),
 "rho(77962_third,141221_third)-rho(77962_third,2y)" = bt(function(ix) rr(ix, "77962_third", "141221_third") - rr(ix, "77962_third", "199063_2y")),
 "rho(141221_end,77962_end)-rho(141221_third,77962_third)" = bt(function(ix) { i <- ix; i[["141221_third"]] <- ix[["141221_end"]]; i[["77962_third"]] <- ix[["77962_end"]]; rr(i, "141221_end", "77962_end") - rr(i, "141221_third", "77962_third") }),
 "rho(141221_third,77962_end)" = bt(function(ix) rr(ix, "141221_third", "77962_end")),
 "rho(141221_end,77962_third)" = bt(function(ix) rr(ix, "141221_end", "77962_third")),
 "rho(84046_end,2y)-rho(141221_end,2y)" = bt(function(ix) rr(ix, "84046_end", "199063_2y") - rr(ix, "141221_end", "199063_2y")),
 "rho(77962_third,84046_end)-rho(77962_third,141221_third)" = bt(function(ix) rr(ix, "77962_third", "84046_end") - rr(ix, "77962_third", "141221_third")))
print(round(K, 3))

cat("\n== F. gene classes: standardized change d per contrast\n")
lipo <- c("SCD", "FASN", "ELOVL6", "ACACA", "ACLY", "ME1", "DGAT2", "SREBF1", "MLXIPL", "ELOVL5", "FADS1", "FADS2", "INSIG1", "THRSP", "ACSS2", "AACS", "PNPLA3", "TKT", "G6PD", "PGD", "SLC25A1", "ELOVL3", "GPAM", "LPIN1")
DD <- cbind(D8, R141 = d(R141), R779 = d(R779)); rownames(DD) <- U5
show <- c("SCD", "FASN", "ELOVL6", "ACACA", "ACLY", "ME1", "DGAT2", "SREBF1", "MLXIPL", "LEP", "ADIPOQ", "SAA1", "CD68", "SPP1", "SFRP2", "AKR1C3", "GDF15", "PLIN1", "LPL", "CIDEA")
print(round(DD[intersect(show, U5), ], 2))
cls <- list(lipogenesis = intersect(lipo, U5), OXPHOS = grep("^(NDUF[ABCSV]|COX[4-8]|ATP5|UQCR|SDH[ABCD]$)", U5, value = TRUE), ribosomal = grep("^RP[LS][0-9]", U5, value = TRUE),
            collagen_ECM = grep("^(COL[0-9]+A[0-9]|LOX$|LOXL|SPARC$|FN1$|LUM$|DCN$)", U5, value = TRUE), macrophage_inflam = intersect(c("CD68", "SPP1", "CCL2", "CCL3", "SAA1", "SAA2", "TNF", "ADGRE1", "ITGAX", "CD163", "MSR1", "TREM2", "LIPA", "CD14", "IL1RN", "PLA2G7", "MMP9", "CCL18", "CD36"), U5))
cat("class sizes:", paste(names(cls), lengths(cls), collapse = "  "), "\n"); cat("mean d per class:\n"); print(round(t(sapply(cls, function(g) colMeans(DD[g, , drop = FALSE]))), 2))
cat("share of class genes with d<0 (lipogenesis):\n"); print(round(colMeans(DD[cls$lipogenesis, ] < 0), 2))

cat("\n== G. does a rebound gene set defined in ONE cohort carry the phase difference in the OTHER?\n")
q9 <- p.adjust(fs(R779)$p, "BH"); q1 <- p.adjust(fs(R141)$p, "BH")
f <- function(keep, a, b) sp(D8[keep, a], D8[keep, b])
cat("rebound FDR<.05 genes: 77962", sum(q9 < .05), " 141221", sum(q1 < .05), " both & same sign:", sum(q9 < .05 & q1 < .05 & sign(d(R141)) == sign(d(R779))), " both & opposite:", sum(q9 < .05 & q1 < .05 & sign(d(R141)) != sign(d(R779))), "\n")
for (pair in list(c("141221_end", "199063_2y"), c("141221_third", "199063_2y"), c("141221_end", "84046_end"), c("141221_third", "84046_end"))) cat(sprintf("%s ~ %s: all %.3f | 77962-rebound genes (n=%d) %.3f | non-rebound (q>.5, n=%d) %.3f\n", pair[1], pair[2], f(TRUE, pair[1], pair[2]), sum(q9 < .05), f(q9 < .05, pair[1], pair[2]), sum(q9 > .5), f(q9 > .5, pair[1], pair[2])))
for (pair in list(c("77962_end", "199063_2y"), c("77962_third", "199063_2y"), c("77962_end", "84046_end"), c("77962_third", "84046_end"))) cat(sprintf("%s ~ %s: all %.3f | 141221-rebound genes (n=%d) %.3f | non-rebound (q>.5, n=%d) %.3f\n", pair[1], pair[2], f(TRUE, pair[1], pair[2]), sum(q1 < .05), f(q1 < .05, pair[1], pair[2]), sum(q1 > .5), f(q1 > .5, pair[1], pair[2])))
cat("excluding lipogenesis+OXPHOS+ribosomal classes (n removed =", length(unique(unlist(cls[1:3]))), "): 141221_end~2y", f(!U5 %in% unlist(cls[1:3]), "141221_end", "199063_2y"), " 141221_third~2y", f(!U5 %in% unlist(cls[1:3]), "141221_third", "199063_2y"), "\n")
cat("bypass 2y ~ diet rebound direction: rho(199063_2y, R141)", sp(D8[, "199063_2y"], d(R141)), " rho(199063_2y, R779)", sp(D8[, "199063_2y"], d(R779)), "\n")

cat("\n== H. effect-size scale: mean |mean log2 change| and mean |d| per contrast\n")
print(round(sapply(C, function(D) { s <- fs(D); c(n = s$n, mean_abs_log2 = mean(abs(s$m)), mean_abs_d = mean(abs(s$d)), fdr05 = sum(p.adjust(s$p, "BH") < .05)) }), 3))

cat("\n== I. 77962: weight change e->s vs individual rebound score\n")
w <- readRDS(file.path(P7, "meta77962.rds"))$df; w <- w[match(colnames(R779), w$id), ]
sig <- sign(d(R141)) * (q1 < .05); sc <- colSums(R779 * sig) / sum(abs(sig)); cat("per-person rebound score (141221-defined genes) vs kg change end->stable: Spearman", sp(sc, w$regain), " vs kg lost b->e:", sp(sc, w$loss_end), " by arm mean score LCD/VLCD:", tapply(sc, w$arm, mean), "\n")
