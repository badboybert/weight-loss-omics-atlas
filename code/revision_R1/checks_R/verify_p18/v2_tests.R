# Independent recomputation of P18 T1-T4 from v1_build.rds (rebuilt from the series matrix)
suppressMessages(library(data.table)); set.seed(4718)
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
B <- readRDS(file.path(A, "verify_p18", "v1_build.rds")); G <- B$G; sm <- B$sm
core <- fread(file.path(A, "p13_core_genes.tsv")); stopifnot(nrow(core) == 584, !anyDuplicated(core$gene))
cat("core direction:"); print(table(core$direction)); cat("core n_panels_sig_same_sign:"); print(table(core$n_panels_sig_same_sign))
pairs <- function(name) fread(file.path(A, "effects", paste0("gse197285_adipose__", name, ".pairs.tsv")))
chk <- function(pr) { m <- merge(pr, sm[, .(pre = sample, p1 = participant, v1 = visit, s1 = state, a1 = arm)], by = "pre")
  m <- merge(m, sm[, .(post = sample, p2 = participant, v2 = visit, s2 = state)], by = "post")
  stopifnot(nrow(m) == nrow(pr), m$p1 == m$participant, m$p2 == m$participant, m$v1 == "baseline", m$v2 == "end", m$s1 == "fasted", m$s2 == "fasted", m$a1 == m$arm, !anyDuplicated(pr$participant)) }
st <- function(D) { n <- ncol(D); m <- rowMeans(D); s <- apply(D, 1, sd); d <- ifelse(s > 0, m / s, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(d = d, p = p, q = p.adjust(p, "BH"), m = m) }
diffm <- function(Gm, pr) { D <- Gm[, pr$post] - Gm[, pr$pre]; colnames(D) <- pr$participant; D }
share <- function(M, s) mean(sign(rowMeans(M)) == s)
wsh <- function(Am, Bm, s) mean(sign(rowMeans(Am) - rowMeans(Bm)) == s)   # sign of Welch t = sign of mean difference
ci <- function(est, dr) c(est = est, norm_lo = est - 1.96 * sd(dr), norm_hi = est + 1.96 * sd(dr), pct_lo = unname(quantile(dr, .025)), pct_hi = unname(quantile(dr, .975)),
                         basic_lo = 2 * est - unname(quantile(dr, .975)), boot_mean = mean(dr), frac_le_0.5 = mean(dr <= 0.5))
res <- list()
run <- function(suf, rule = "one_mean", nb = 2000, verbose = TRUE) {
  Gm <- G[[rule]]; pd <- pairs(paste0("baseline_to_end", suf)); pc <- pairs(paste0("baseline_to_end_control", suf)); chk(pd); chk(pc)
  stopifnot(all(pd$arm != "control"), all(pc$arm == "control"))
  D <- diffm(Gm, pd); C <- diffm(Gm, pc); cg <- core$gene[core$gene %in% rownames(D)]; s <- ifelse(core$direction[match(cg, core$gene)] == "up", 1, -1)
  Dc <- D[cg, ]; Cc <- C[cg, ]; nd <- ncol(Dc); nc <- ncol(Cc)
  b <- t(replicate(nb, { i <- sample(nd, nd, TRUE); j <- sample(nc, nc, TRUE); c(share(Dc[, i], s), share(Cc[, j], s), wsh(Dc[, i], Cc[, j], s), share(Dc[, i], s) - share(Cc[, j], s)) }))
  sd_ <- st(D); sc_ <- st(C)
  o <- list(suf = suf, rule = rule, n_diet = nd, n_control = nc, arms = table(pd$arm), core_measured = length(cg),
            T1 = ci(share(Dc, s), b[, 1]), T2c = ci(share(Cc, s), b[, 2]), T2x = ci(wsh(Dc, Cc, s), b[, 3]), diff_share = ci(share(Dc, s) - share(Cc, s), b[, 4]),
            same_fdr = sum(sign(sd_$d[cg]) == s & sd_$q[cg] < .05), opp_fdr = sum(sign(sd_$d[cg]) != s & sd_$q[cg] < .05),
            genes_fdr_diet = sum(sd_$q < .05), genes_fdr_control = sum(sc_$q < .05), genes = nrow(D),
            arm_share = sapply(split(seq_len(nd), pd$arm), function(ix) share(Dc[, ix], s)))
  if (verbose) { cat("\n=====", if (suf == "") "primary" else suf, "| probe rule", rule, "\n"); cat("n diet", nd, "control", nc, "| arms", paste(names(o$arms), o$arms), "| core measured", length(cg), "| genes", nrow(D), "\n")
    for (k in c("T1", "T2c", "T2x", "diff_share")) cat(sprintf("%-10s", k), paste(names(o[[k]]), round(o[[k]], 4), collapse = "  "), "\n")
    cat("core FDR<0.05 same", o$same_fdr, "opposite", o$opp_fdr, "| genes FDR<0.05 diet", o$genes_fdr_diet, "control", o$genes_fdr_control, "\n"); cat("per-arm share:", paste(names(o$arm_share), round(o$arm_share, 4)), "\n") }
  invisible(list(o = o, D = D, C = C, cg = cg, s = s, sd_ = sd_, sc_ = sc_, pd = pd)) }
P <- run(""); Pall <- run("_all"); Pstr <- run("_strict")
excl <- setdiff(pairs("baseline_to_end_all")$participant, P$pd$participant); cat("\nexcluded from primary:", excl, "| arms:", sm[participant %in% excl & visit == "baseline" & state == "fasted", arm], "\n")

cat("\n===== why are core genes missing (primary rule)\n")
miss <- setdiff(core$gene, P$cg); allsym <- unique(unlist(B$symlist)); multi <- unique(unlist(B$symlist[lengths(B$symlist) > 1]))
cat("missing", length(miss), "| named only by multi-symbol probes:", sum(miss %in% multi), "| not named by any probe on GPL17692:", sum(!miss %in% allsym), "\n")
cat("missing direction:"); print(table(core$direction[core$gene %in% miss])); cat("not on platform:", head(miss[!miss %in% allsym], 60), "\n")
for (r in c("first_mean", "any_mean", "one_sd", "one_avg")) run("", r, nb = 500)
# the genes gained under any_mean
Q <- run("", "any_mean", nb = 200, verbose = FALSE); gained <- setdiff(Q$cg, P$cg); sg <- Q$s[match(gained, Q$cg)]
cat("\ngenes gained under any_mean:", length(gained), "| share with core sign among them:", round(share(Q$D[gained, ], sg), 4), "\n")

cat("\n===== fairness (primary set)\n")
Dc <- P$D[P$cg, ]; Cc <- P$C[P$cg, ]; s <- P$s
sc_d <- colMeans(Dc * s); sc_c <- colMeans(Cc * s)      # per-participant core score: mean signed change
cat("participant core score (mean of sign x log2 change over core genes)\n")
cat(" diet: mean", round(mean(sc_d), 4), "sd", round(sd(sc_d), 4), "t-test p", signif(t.test(sc_d)$p.value, 3), "| share of participants > 0:", round(mean(sc_d > 0), 3), "\n")
cat(" control: mean", round(mean(sc_c), 4), "sd", round(sd(sc_c), 4), "t-test p", signif(t.test(sc_c)$p.value, 3), "| share of participants > 0:", round(mean(sc_c > 0), 3), "\n")
cat(" Welch diet vs control p", signif(t.test(sc_d, sc_c)$p.value, 3), "| ratio control/diet mean", round(mean(sc_c) / mean(sc_d), 3), "\n")
for (a in unique(P$pd$arm)) cat(" arm", a, "mean score", round(mean(sc_d[P$pd$arm == a]), 4), "\n")
ds <- replicate(2000, share(Dc[, sample(ncol(Dc), 18)], s)); cat("diet share when 18 diet participants are drawn (no replacement, 2000x): median", round(median(ds), 4), "2.5-97.5%", round(quantile(ds, c(.025, .975)), 4), "| P(<= control share", round(share(Cc, s), 4), ") =", mean(ds <= share(Cc, s)), "\n")
ALL <- cbind(Dc, Cc); lab <- c(rep(1, ncol(Dc)), rep(0, ncol(Cc))); obs <- wsh(Dc, Cc, s)
pm <- replicate(5000, { l <- sample(lab); wsh(ALL[, l == 1], ALL[, l == 0], s) }); cat("permutation of arm labels (5000): contrast share observed", round(obs, 4), "| null 2.5-97.5%", round(quantile(pm, c(.025, .975)), 4), "| one-sided p", (1 + sum(pm >= obs)) / 5001, "\n")
# control share under random sign-flip of participants (is 0.617 distinguishable from no shift?)
fl <- replicate(5000, share(sweep(Cc, 2, sample(c(-1, 1), ncol(Cc), TRUE), `*`), s)); cat("control share under random participant sign flips: null 2.5-97.5%", round(quantile(fl, c(.025, .975)), 4), "| two-sided p for 0.617:", mean(abs(fl - .5) >= abs(share(Cc, s) - .5)), "\n")
fd <- replicate(5000, share(sweep(Dc, 2, sample(c(-1, 1), ncol(Dc), TRUE), `*`), s)); cat("diet share under random participant sign flips: null 2.5-97.5%", round(quantile(fd, c(.025, .975)), 4), "| max", round(max(fd), 4), "\n")
# does a shared (control) drift explain the diet share? subtract control mean change from diet
cat("diet share after subtracting control mean change gene by gene (= contrast share):", round(obs, 4), "\n")
cat("genome-wide: Spearman of d diet vs d control over all genes:", round(cor(P$sd_$d, P$sc_$d, method = "spearman"), 4), "\n")

cat("\n===== enzymes (primary; q = BH over all", nrow(P$D), "genes)\n")
enz <- c("ACLY", "ACACA", "FASN", "ELOVL6", "SCD", "LEP")
print(data.table(gene = enz, in_core = enz %in% core$gene, core_dir = core$direction[match(enz, core$gene)], mean_log2 = round(P$sd_$m[enz], 4), d = round(P$sd_$d[enz], 4), p = signif(P$sd_$p[enz], 3), q = signif(P$sd_$q[enz], 3),
                 d_control = round(P$sc_$d[enz], 3), p_control = signif(P$sc_$p[enz], 3)))

cat("\n===== T3\n")
rd <- function(p) { X <- fread(file.path(A, "verify_p18", "tsv", paste0(p, ".tsv")), header = TRUE); g <- X$gene; M <- as.matrix(X[, !"gene"]); rownames(M) <- g; M }
od <- function(p, contrast = "baseline_to_end") { M <- rd(p); pr <- fread(file.path(A, "effects", paste0(p, "_adipose__", contrast, ".pairs.tsv")), colClasses = "character"); stopifnot(!anyDuplicated(pr$participant), pr$pre %in% colnames(M), pr$post %in% colnames(M)); D <- M[, pr$post] - M[, pr$pre]; colnames(D) <- pr$participant; D }
U12 <- fread(file.path(A, "p12_universe.txt"))$gene; BY <- od("gse199063"); cat("bypass pairs", ncol(BY), "NA", sum(is.na(BY)), "| P12 universe", length(U12), "in bypass", sum(U12 %in% rownames(BY)), "\n")
t3 <- function(D, nb = 1000, lab = "") { U <- sort(intersect(intersect(U12, rownames(D)), rownames(BY))); a <- D[U, ]; bb <- BY[U, ]; sp <- function(x, y) cor(st(x)$d, st(y)$d, method = "spearman")
  est <- sp(a, bb); dr <- replicate(nb, sp(a[, sample(ncol(a), ncol(a), TRUE)], bb[, sample(ncol(bb), ncol(bb), TRUE)]))
  cat(sprintf("%-34s", lab), "n", ncol(a), "genes", length(U), "|", paste(names(ci(est, dr)), round(ci(est, dr), 4), collapse = "  "), "| P(boot < 0.17) =", mean(dr < .17), "\n"); invisible(est) }
t3(P$D, lab = "GSE197285 diet (primary)"); t3(Pall$D, 300, "GSE197285 diet (_all)"); t3(Pstr$D, 300, "GSE197285 diet (_strict)"); t3(P$C, 300, "GSE197285 control")
for (a in unique(P$pd$arm)) t3(P$D[, P$pd$arm == a], 300, paste("GSE197285", a))
for (r in c("first_mean", "any_mean")) t3(diffm(G[[r]], P$pd), 200, paste("GSE197285 diet, rule", r))
DIET <- c(gse84046 = "Van Bussel", gse141221 = "DiOGenes", gse43471 = "Campbell", gse77962 = "Vink"); X <- lapply(names(DIET), od); names(X) <- names(DIET)
for (p in names(DIET)) { cat("NA in", p, sum(is.na(X[[p]])), "\n"); t3(X[[p]], 300, paste(p, DIET[p])) }

cat("\n===== T4\n")
core_rule <- function(XL, kmin) { U <- Reduce(intersect, lapply(XL, rownames)); d <- sapply(XL, function(x) st(x[U, ])$d); q <- sapply(XL, function(x) st(x[U, ])$q); sg <- q < .05
  up <- rowSums(sg & d > 0); dn <- rowSums(sg & d < 0); list(U = U, up = U[up >= kmin & dn == 0], down = U[dn >= kmin & up == 0]) }
for (k in 3:4) { c4 <- core_rule(X, k); cat("four-cohort rule >=", k, "of 4, none opposite: U4", length(c4$U), "core", length(c4$up) + length(c4$down), "| overlap with 584:", sum(c(c4$up, c4$down) %in% core$gene),
  "| direction agrees:", sum(core$direction[match(c4$up, core$gene)] == "up", na.rm = TRUE) + sum(core$direction[match(c4$down, core$gene)] == "down", na.rm = TRUE), "\n") }
for (nm in c("primary", "_all", "_strict")) { DD <- switch(nm, primary = P$D, `_all` = Pall$D, `_strict` = Pstr$D); X5 <- c(X, list(gse197285 = DD))
  for (k in 4:3) { c5 <- core_rule(X5, k); g5 <- c(c5$up, c5$down); cat(nm, ": five-cohort rule >=", k, "of 5, none opposite: U5", length(c5$U), "core", length(g5), "| overlap with 584:", sum(g5 %in% core$gene), "| 584 in U5:", sum(core$gene %in% c5$U), "\n") } }
X5 <- c(X, list(gse197285 = diffm(G$any_mean, P$pd))); c5 <- core_rule(X5, 4); g5 <- c(c5$up, c5$down); cat("probe rule any_mean: U5", length(c5$U), "core 4of5", length(g5), "overlap", sum(g5 %in% core$gene), "| 584 in U5:", sum(core$gene %in% c5$U), "\n")
# how many of the 584 are FDR<0.05 same sign in GSE197285 when BH is done inside U5 (as T4 does)
c5 <- core_rule(c(X, list(gse197285 = P$D)), 4); q5 <- st(P$D[c5$U, ])$q; names(q5) <- c5$U; cat("core genes with FDR<0.05 in GSE197285 when BH is inside U5:", sum(q5[P$cg] < .05), "\n")

cat("\n===== compare with the project's p18_genes.tsv and parquet panel (read only)\n")
pg <- fread(file.path(A, "p18_genes.tsv")); m <- match(pg$gene, P$cg); cat("genes in p18_genes.tsv", nrow(pg), "| all in mine:", !anyNA(m), "| max |d diff|", signif(max(abs(pg$d_diet - P$sd_$d[pg$gene])), 3), "| max |q diff|", signif(max(abs(pg$q_diet - P$sd_$q[pg$gene])), 3), "| max |d_control diff|", signif(max(abs(pg$d_control - P$sc_$d[pg$gene])), 3), "\n")
