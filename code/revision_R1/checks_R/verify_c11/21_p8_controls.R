# verify_c11 item 2b: controls / batch proxies / claimed-vs-mine split distributions (continuation of 20_p8.R after a print error)
source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c11/00_lib.R"); set.seed(1109)
x <- readRDS(file.path(A04, "verify_p12/sm_GSE199063.rds")); m0 <- x$meta
h <- read.delim(file.path(A04, "verify_p12/hta_annot_cut.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE); sp <- strsplit(h$gene_assignment, " /// ", fixed = TRUE)
first <- vapply(sp, function(z) { f <- trimws(strsplit(z[1], "//", fixed = TRUE)[[1]]); if (length(f) >= 2 && !f[2] %in% c("", "---")) f[2] else NA_character_ }, "")
rows <- grepl("^(TC|HTA)", rownames(x$expr)); e <- x$expr[rows, ]; E <- cB(e, first[match(rownames(e), h$ID)], m0$gsm[m0$time_point == "Baseline"])
uni <- read.csv(file.path(A04, "p12_universe.txt"), stringsAsFactors = FALSE)$gene; E <- E[uni, ]
m <- m0[!m0$gsm %in% c("GSM5963642", "GSM5963647"), ]; has <- function(v) m$subject_id[m$time_point == v]; ids <- sort(Reduce(intersect, list(has("Baseline"), has("2_year"), has("5_year"))))
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$subject_id, m$time_point))]; VB <- E[, g(ids, "Baseline")]; V2 <- E[, g(ids, "2_year")]; V5 <- E[, g(ids, "5_year")]; CT <- E[, m0$gsm[m0$time_point == "Control"]]; n <- 35; nc <- 28
D2 <- V2 - VB; s2 <- pst(D2); grp <- factor(m0$time_point)
welch <- function(X, Y) { nx <- ncol(X); ny <- ncol(Y); mx <- rowMeans(X); my <- rowMeans(Y); vx <- rowSums((X - mx)^2) / (nx - 1); vy <- rowSums((Y - my)^2) / (ny - 1); t <- (mx - my) / sqrt(vx / nx + vy / ny)
  df <- (vx / nx + vy / ny)^2 / ((vx / nx)^2 / (nx - 1) + (vy / ny)^2 / (ny - 1)); p <- 2 * pt(-abs(t), df); p[is.na(p)] <- 1; list(t = t, p = p, diff = mx - my) }
# claimed splits vs my splits as distributions
mine <- readRDS(file.path(V, "p8_c11_draws.rds"))$sp; csp <- read.delim(file.path(A04, "p8_splits.tsv"))
for (s in names(csp)) cat(sprintf("%-24s claimed median %.4f  mine %.4f  Wilcoxon p %.3f  KS p %.3f\n", s, median(csp[[s]], na.rm = TRUE), median(mine[, s], na.rm = TRUE), wilcox.test(csp[[s]], mine[, s])$p.value, suppressWarnings(ks.test(csp[[s]], mine[, s])$p.value)))
pc <- prcomp(t(E[, m0$gsm] - rowMeans(E[, m0$gsm])), center = FALSE); cat("PC variance share:", round((pc$sdev^2 / sum(pc$sdev^2))[1:4], 3), "\n")
for (k in 1:3) { cat("PC", k, "group means:", paste(levels(grp), round(tapply(pc$x[, k], grp, mean), 2), collapse = "  "), "  R2:", round(summary(lm(pc$x[, k] ~ grp))$r.squared, 3), "\n") }
# array-level proxies: per-array mean of background (AFFX-BkGr) and of all non-gene control rows, per-array SD of gene values
ctr <- x$expr[!rows, ]; bk <- colMeans(ctr[grepl("BkGr", rownames(ctr)), m0$gsm], na.rm = TRUE); cat("AFFX-BkGr mean by group:", paste(levels(grp), round(tapply(bk, grp, mean), 3), collapse = "  "), " ANOVA p:", anova(lm(bk ~ grp))[1, 5], "\n")
kinds <- sub("[-_].*", "", sub("^AFFX-", "AFFX", rownames(ctr))); print(head(sort(table(kinds), decreasing = TRUE), 8))
sdv <- apply(x$expr[rows, m0$gsm], 2, sd, na.rm = TRUE); cat("per-array SD of probe-set values by group:", paste(levels(grp), round(tapply(sdv, grp, mean), 4), collapse = "  "), " ANOVA p:", anova(lm(sdv ~ grp))[1, 5], "\n")
for (v in c("VB", "V2", "V5")) { w <- welch(get(v), CT); cat(v, "(35 three-visit women) vs 28 controls: FDR<0.05 genes", sum(p.adjust(w$p, "BH") < .05), " of", nrow(E), "\n") }
wb <- welch(VB, CT); w2 <- welch(V2, CT); w5 <- welch(V5, CT); selF <- p.adjust(wb$p, "BH") < .05
cat("baseline-vs-control genes (full sample, n", sum(selF), "): share whose 2y change moves toward controls:", mean(sign(s2$m[selF]) == -sign(wb$t[selF])), "\n")
sel2 <- p.adjust(w2$p, "BH") < .05; sel5 <- p.adjust(w5$p, "BH") < .05
cat("2y-vs-control genes (n", sum(sel2), "): same sign as baseline-vs-control diff:", mean(sign(w2$t[sel2]) == sign(wb$t[sel2])), " ; 5y-vs-control genes (n", sum(sel5), "): same sign as baseline diff:", mean(sign(w5$t[sel5]) == sign(wb$t[sel5])), "\n")
cat("genes differing from controls at 5y but NOT at baseline (q>0.05 at baseline):", sum(sel5 & !selF), " ; at 2y not baseline:", sum(sel2 & !selF), "\n")
cat("correlation across genes: (baseline - control) vs (2y - baseline) full sample (shares the baseline sample):", cor(wb$diff, s2$m, method = "spearman"), "\n")
# gap by split, separating genes with small vs large surgery response in half A; and the gap over ALL genes signed by A-vs-controls (no FDR selection)
gx <- t(replicate(200, { p <- sample(n); a <- p[1:17]; b <- p[18:35]; cp <- sample(nc); ca <- cp[1:14]; cb <- cp[15:28]; w <- welch(VB[, a], CT[, ca]); sel <- p.adjust(w$p, "BH") < .05; s <- sign(w$t)
  cm <- rowMeans(CT[, cb]); f <- function(M, k) sum((s * (rowMeans(M[, b]) - cm))[k]); mv <- abs(pst(D2[, a])$d); md <- median(mv[sel]); lo <- sel & mv < md; hi <- sel & mv >= md
  c(k = sum(sel), gap2_sel = f(V2, sel) / f(VB, sel), gap5_sel = f(V5, sel) / f(VB, sel), gap2_lowresp = f(V2, lo) / f(VB, lo), gap2_highresp = f(V2, hi) / f(VB, hi), gap5_lowresp = f(V5, lo) / f(VB, lo), gap5_highresp = f(V5, hi) / f(VB, hi),
    base_gap_per_gene = f(VB, sel) / sum(sel), share_overshoot2 = mean((s * (rowMeans(V2[, b]) - cm))[sel] < 0), share_overshoot5 = mean((s * (rowMeans(V5[, b]) - cm))[sel] < 0)) }))
cat("gap by split (median over 200; 2.5-97.5 %):\n"); print(round(t(apply(gx, 2, quantile, c(.5, .025, .975), na.rm = TRUE)), 3))
