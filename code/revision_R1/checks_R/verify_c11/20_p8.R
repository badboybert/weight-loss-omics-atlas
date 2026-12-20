# verify_c11 item 2: GSE199063 durability + controls. Gene matrix rebuilt from the series-matrix cache (verify_p12/sm_GSE199063.rds, R-made).
source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c11/00_lib.R"); set.seed(1108)
x <- readRDS(file.path(A04, "verify_p12/sm_GSE199063.rds")); m0 <- x$meta; stopifnot(nrow(x$expr) > 60000)
h <- read.delim(file.path(A04, "verify_p12/hta_annot_cut.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
sp <- strsplit(h$gene_assignment, " /// ", fixed = TRUE)
first <- vapply(sp, function(z) { f <- trimws(strsplit(z[1], "//", fixed = TRUE)[[1]]); if (length(f) >= 2 && !f[2] %in% c("", "---")) f[2] else NA_character_ }, "")
rows <- grepl("^(TC|HTA)", rownames(x$expr)); e <- x$expr[rows, ]; E <- cB(e, first[match(rownames(e), h$ID)], m0$gsm[m0$time_point == "Baseline"]); cat("genes rule B:", nrow(E), "\n")
uni <- read.csv(file.path(A04, "p12_universe.txt"), stringsAsFactors = FALSE)$gene; cat("universe:", length(uni), " all in E:", all(uni %in% rownames(E)), "\n"); E <- E[uni, ]
print(table(m0$time_point)); ctl <- m0[m0$time_point == "Control", ]; cat("control subject ids:", head(ctl$subject_id, 30), "\n control ids also among patients:", sum(ctl$subject_id %in% m0$subject_id[m0$time_point != "Control"]), " duplicated control ids:", sum(duplicated(ctl$subject_id)), "\n")
p2 <- rp("gse199063_adipose__baseline_to_end"); p5 <- rp("gse199063_adipose__baseline_to_year5"); pL <- rp("gse199063_adipose__year2_to_year5")
# my own three-visit set after dropping the two 5-year arrays
m <- m0[!m0$gsm %in% c("GSM5963642", "GSM5963647"), ]; has <- function(v) m$subject_id[m$time_point == v]; i3 <- sort(Reduce(intersect, list(has("Baseline"), has("2_year"), has("5_year"))))
ids <- p5$participant[p5$participant %in% intersect(p2$participant, pL$participant)]; cat("three-visit women: mine", length(i3), " code's", length(ids), " same set:", setequal(i3, ids), " ; before the identity drop:", length(Reduce(intersect, list(m0$subject_id[m0$time_point == "Baseline"], m0$subject_id[m0$time_point == "2_year"], m0$subject_id[m0$time_point == "5_year"]))), "\n")
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$subject_id, m$time_point))]
stopifnot(identical(g(ids, "Baseline"), p5$pre[match(ids, p5$participant)]), identical(g(ids, "5_year"), p5$post[match(ids, p5$participant)]), identical(g(ids, "2_year"), p2$post[match(ids, p2$participant)]), identical(g(ids, "2_year"), pL$pre[match(ids, pL$participant)]))
VB <- E[, g(ids, "Baseline")]; V2 <- E[, g(ids, "2_year")]; V5 <- E[, g(ids, "5_year")]; CT <- E[, ctl$gsm]; n <- length(ids); nc <- ncol(CT)
D2 <- V2 - VB; D5 <- V5 - VB; DL <- V5 - V2; s2 <- pst(D2); s5 <- pst(D5); sL <- pst(DL)
late <- sL$q < .05; cat("FULL SAMPLE FDR<0.05: 2y", sum(s2$q < .05), " 5y", sum(s5$q < .05), " late", sum(late), " ; late genes opposing their 2y sign:", mean(sign(sL$d[late]) != sign(s2$d[late])), "\n")
cl <- jsonlite::fromJSON(file.path(A04, "p8.meta.json")); cat("claimed:", unlist(cl$full_sample_fdr05), "\n")
cat("full-sample (shared samples, for reference only) rho d2~d5", cor(s2$d, s5$d, method = "spearman"), " rho d2~dL", cor(s2$d, sL$d, method = "spearman"), "\n")
welch <- function(X, Y) { nx <- ncol(X); ny <- ncol(Y); mx <- rowMeans(X); my <- rowMeans(Y); vx <- rowSums((X - mx)^2) / (nx - 1); vy <- rowSums((Y - my)^2) / (ny - 1); se <- sqrt(vx / nx + vy / ny); t <- (mx - my) / se
  df <- (vx / nx + vy / ny)^2 / ((vx / nx)^2 / (nx - 1) + (vy / ny)^2 / (ny - 1)); p <- 2 * pt(-abs(t), df); p[is.na(p)] <- 1; list(t = t, p = p) }
one <- function(a, b, ca, cb) { ee <- agree(D2[, a], D2[, b]); e5 <- agree(D2[, a], D5[, b]); sa <- pst(D2[, a]); disc <- sa$q < .05; sg <- sign(sa$d[disc])
  ret <- sum(sg * rowMeans(D5[, b])[disc]) / sum(sg * rowMeans(D2[, b])[disc]); w <- welch(VB[, a], CT[, ca]); sel <- p.adjust(w$p, "BH") < .05; s <- sign(w$t[sel]); cm <- rowMeans(CT[, cb])[sel]
  gp <- sapply(list(VB, V2, V5), function(M) sum(s * (rowMeans(M[, b])[sel] - cm)))
  # extra (mine): late-change genes selected in A (FDR), share opposing the 2y sign in B; retained with baseline-free denominator pieces
  la <- pst(DL[, a]); ld <- la$q < .05; opp <- if (sum(ld) >= 5) mean(sign(la$d[ld]) != sign(rowMeans(D2[, b])[ld])) else NA
  c(rho_2y_2y = ee[["rho"]], rho_2y_5y = e5[["rho"]], same_sign_2y_2y = ee[["same_sign"]], same_sign_2y_5y = e5[["same_sign"]], retained_5y = ret, rho_2y_late = cor(rank(sa$d), rank(pst(DL[, b])$d)), k_disc = sum(disc),
    k_differ_from_controls = sum(sel), gap_remaining_year2 = gp[2] / gp[1], gap_remaining_year5 = gp[3] / gp[1], x_late_k_A = sum(ld), x_late_opp_in_B = opp, x_rho_late_late = cor(rank(la$d), rank(pst(DL[, b])$d))) }
S <- 400; sp_ <- t(replicate(S, { p <- sample(n); cp <- sample(nc); one(p[1:(n %/% 2)], p[(n %/% 2 + 1):n], cp[1:(nc %/% 2)], cp[(nc %/% 2 + 1):nc]) }))
B <- 200; bt <- t(replicate(B, { dr <- sample(n, replace = TRUE); u <- sample(unique(dr)); hf <- u[1:(length(u) %/% 2)]; cd <- sample(nc, replace = TRUE); cu <- sample(unique(cd)); ch <- cu[1:(length(cu) %/% 2)]
  one(dr[dr %in% hf], dr[!dr %in% hf], cd[cd %in% ch], cd[!cd %in% ch]) }))
cs <- read.delim(file.path(A04, "p8_summary.tsv"), stringsAsFactors = FALSE); csp <- read.delim(file.path(A04, "p8_splits.tsv"))
R <- data.frame(statistic = colnames(sp_), mine_median = apply(sp_, 2, median, na.rm = TRUE), mine_mcse = 1.2533 * apply(sp_, 2, sd, na.rm = TRUE) / sqrt(S), mine_boot_sd = apply(bt, 2, sd, na.rm = TRUE), split_lo = apply(sp_, 2, quantile, .025, na.rm = TRUE), split_hi = apply(sp_, 2, quantile, .975, na.rm = TRUE))
R$claimed <- cs$estimate[match(R$statistic, cs$statistic)]; R$claimed_boot_sd <- cs$boot_sd[match(R$statistic, cs$statistic)]
R$claimed_mcse <- sapply(R$statistic, function(s) if (s %in% names(csp)) 1.2533 * sd(csp[[s]], na.rm = TRUE) / sqrt(nrow(csp)) else NA)
R$z <- (R$claimed - R$mine_median) / sqrt(R$mine_mcse^2 + R$claimed_mcse^2); R$sd_ratio <- R$claimed_boot_sd / R$mine_boot_sd
saveRDS(list(sp = sp_, bt = bt), file.path(V, "p8_c11_draws.rds")); options(width = 250); print(format(R, digits = 4), row.names = FALSE); write.table(R, file.path(V, "cmp_p8.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("summary 'estimate' equals median of the claimed splits file:", all(abs(cs$estimate - sapply(cs$statistic, function(s) median(csp[[s]], na.rm = TRUE))) < 1e-9), " ; splits rows", nrow(csp), "\n")
cat("claimed-interval vs split range: ", paste(cs$statistic, sprintf("[%.2f, %.2f]", cs$lo, cs$hi), collapse = " | "), "\n")
## three-way split check of retained_5y: select in A, numerator B's 0->5y, denominator C's 0->2y (no shared sample between numerator and denominator)
tw <- t(replicate(300, { p <- sample(n); a <- p[1:11]; b <- p[12:23]; cc <- p[24:35]; sa <- pst(D2[, a]); disc <- sa$q < .05; sg <- sign(sa$d[disc])
  c(k = sum(disc), three_way = sum(sg * rowMeans(D5[, b])[disc]) / sum(sg * rowMeans(D2[, cc])[disc]), same_half = sum(sg * rowMeans(D5[, b])[disc]) / sum(sg * rowMeans(D2[, b])[disc]), ceiling_2y_2y = sum(sg * rowMeans(D2[, b])[disc]) / sum(sg * rowMeans(D2[, cc])[disc])) }))
cat("retained_5y, thirds: "); print(round(apply(tw, 2, median, na.rm = TRUE), 4)); cat(" 2.5-97.5 % three_way:", round(quantile(tw[, "three_way"], c(.025, .975), na.rm = TRUE), 3), "\n")
## whole-universe retained (no selection): slope of B's 5y mean change on A's 2y mean change vs B's 2y on A's 2y
sl <- t(replicate(200, { p <- sample(n); a <- p[1:17]; b <- p[18:35]; xa <- rowMeans(D2[, a]); c(b5 = coef(lm(rowMeans(D5[, b]) ~ xa))[2], b2 = coef(lm(rowMeans(D2[, b]) ~ xa))[2]) })); cat("slope on A's 2y mean change: B 5y", median(sl[, 1]), " B 2y", median(sl[, 2]), " ratio", median(sl[, 1] / sl[, 2]), "\n")
## controls: what the deposit offers, and batch proxies
cat("\ncontrol columns in deposit:", paste(colnames(m0), collapse = ", "), "\n")
ctr <- x$expr[!rows, ]; cat("non-TC/HTA rows:", nrow(ctr), " examples:", head(rownames(ctr), 8), "\n"); grp <- factor(m0$time_point)
r2 <- apply(ctr[stats::complete.cases(ctr), ], 1, function(v) summary(lm(v ~ grp))$r.squared); cat("control/non-gene probes: median R2 of group (4 levels):", median(r2), " ; share with ANOVA R2 > 0.2:", mean(r2 > .2), " n =", length(r2), "\n")
r2g <- apply(E[sample(nrow(E), 2000), m0$gsm], 1, function(v) summary(lm(v ~ grp))$r.squared); cat("gene rows (2000 random): median R2", median(r2g), " share > 0.2:", mean(r2g > .2), "\n")
gn <- as.integer(sub("GSM", "", m0$gsm)); print(aggregate(gn, list(m0$time_point), range))
# (PCA by group: see 21_p8_controls.R)
## controls vs each visit, full sample (all 35 + all baseline etc): number of genes differing (Welch FDR), and sign relation to the 2y change
for (v in c("VB", "V2", "V5")) { w <- welch(get(v), CT); cat(v, "vs controls: FDR<0.05 genes", sum(p.adjust(w$p, "BH") < .05), "\n") }
wb <- welch(VB, CT); selF <- p.adjust(wb$p, "BH") < .05; cat("baseline-vs-control genes (full, n", sum(selF), "): share whose 2y change (full) moves toward controls:", mean(sign(s2$m[selF]) == -sign(wb$t[selF])), "\n")
## gap restricted to genes NOT changed by surgery (FDR>0.5 for 2y in half A): if the gap closes there too, visit/batch offsets are implied
gx <- t(replicate(200, { p <- sample(n); a <- p[1:17]; b <- p[18:35]; cp <- sample(nc); ca <- cp[1:14]; cb <- cp[15:28]; w <- welch(VB[, a], CT[, ca]); sel <- p.adjust(w$p, "BH") < .05; s <- sign(w$t)
  cm <- rowMeans(CT[, cb]); f <- function(M, k) sum((s * (rowMeans(M[, b]) - cm))[k]); mv <- abs(pst(D2[, a])$d) ; lo <- sel & mv < median(mv); hi <- sel & mv >= median(mv)
  c(k = sum(sel), gap2_lowresp = f(V2, lo) / f(VB, lo), gap2_highresp = f(V2, hi) / f(VB, hi), gap_unsel_all2 = f(V2, rep(TRUE, length(s))) / f(VB, rep(TRUE, length(s)))) }))
cat("gap_remaining_year2 by A-half response size among selected genes (median over 200 splits):\n"); print(round(apply(gx, 2, median, na.rm = TRUE), 3))
saveRDS(list(sp = sp_, bt = bt), file.path(V, "p8_c11_draws.rds"))
