suppressMessages(library(data.table)); options(width = 200, digits = 5)
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
V <- file.path(A, "verify_p19"); set.seed(4711)
gset <- function(f, name) { for (ln in readLines(file.path(A, "gene_sets", f), encoding = "UTF-8")) { p <- strsplit(ln, "\t", fixed = TRUE)[[1]]; if (p[1] == name) return(unique(p[-(1:2)][p[-(1:2)] != ""])) }; stop(name) }
SETS <- list(reactome_ret = gset("Reactome_Pathways_2024.gmt", "Respiratory Electron Transport"), go_oxphos = gset("GO_Biological_Process_2025.gmt", "Oxidative Phosphorylation (GO:0006119)"))
cat("set sizes", sapply(SETS, length), " MT- in sets", sapply(SETS, function(g) sum(grepl("^MT-", g))), "\n")
EX <- list()
expr <- function(panel) { if (is.null(EX[[panel]])) { d <- fread(file = file.path(V, paste0(panel, ".expr.tsv")), header = TRUE, check.names = FALSE); m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; stopifnot(nrow(m) > 10000, !anyNA(m)); EX[[panel]] <<- m }; EX[[panel]] }
pairs <- function(panel, con) { p <- fread(file = file.path(A, "effects", paste0(panel, "__", con, ".pairs.tsv")), colClasses = "character"); stopifnot(nrow(p) > 0, !anyDuplicated(p$participant)); p }
diffm <- function(panel, con) { e <- expr(panel); p <- pairs(panel, con); stopifnot(all(p$pre %in% colnames(e)), all(p$post %in% colnames(e))); D <- e[, p$post, drop = FALSE] - e[, p$pre, drop = FALSE]; colnames(D) <- p$participant; D }
score <- function(D, genes, centred = TRUE) { s <- colMeans(D[rownames(D) %in% genes, , drop = FALSE]); if (centred) s - colMeans(D) else s }
summ <- function(sc) { n <- length(sc); m <- mean(sc); s <- sd(sc); h <- qt(.975, n - 1) * s / sqrt(n); c(n = n, mean = m, lo = m - h, hi = m + h, standardized = m / s, p = t.test(sc)$p.value) }

## ---- A1 recompute
T0 <- fread(file = file.path(A, "p19_oxphos.tsv")); T0[, centred := as.logical(centred)]
maxd <- 0; bad <- 0
for (i in seq_len(nrow(T0))) { r <- T0[i]; D <- diffm(r$panel, r$contrast); g <- SETS[[r$gene_set]]; sc <- score(D, g, r$centred); S <- D[rownames(D) %in% g, , drop = FALSE]
  gm <- rowMeans(S) - if (r$centred) mean(D) else 0
  mine <- c(summ(sc), genes_in_set = length(g), genes_measured = nrow(S), share_genes_up = mean(gm > 0)); theirs <- unlist(r[, names(mine), with = FALSE])
  d <- max(abs(mine - theirs)); rel <- abs(mine["p"] - theirs["p"]) / theirs["p"]; maxd <- max(maxd, d, rel); if (d > 1e-9 || rel > 1e-8) { bad <- bad + 1; cat("MISMATCH row", i, "\n"); print(rbind(mine, theirs)) } }
cat("A1: rows", nrow(T0), "max abs diff (and rel diff on p)", maxd, "rows not reproduced", bad, "\n")

CMP <- unique(T0[, .(cohort, comparison, panel, contrast)])
cat("\n## A3a gene / participant dominance (primary set, centred)\n")
for (i in seq_len(nrow(CMP))) { r <- CMP[i]; D <- diffm(r$panel, r$contrast); g <- SETS$reactome_ret; S <- D[rownames(D) %in% g, , drop = FALSE]; all <- colMeans(D)
  sc <- colMeans(S) - all; gm <- rowMeans(S) - mean(D)
  loo <- (sum(gm) - gm) / (length(gm) - 1); o <- order(abs(gm), decreasing = TRUE); top5 <- sum(gm[o[1:5]]) / sum(gm)
  med <- apply(S, 2, median) - apply(D, 2, median)   # median over genes per participant
  drop10 <- mean(gm[-o[1:ceiling(.1 * length(gm))]])
  tr <- mean(sc, trim = .1); w <- wilcox.test(sc)$p.value; lop <- range(sapply(seq_along(sc), function(j) mean(sc[-j])))
  op <- order(abs(sc), decreasing = TRUE); k <- max(1, ceiling(.05 * length(sc))); sc2 <- sc[-op[1:k]]
  cat(sprintf("%-10s %-30s mean %+.4f | LOO-gene [%+.4f,%+.4f] top5share %.2f drop-top10%%genes %+.4f | median-score mean %+.4f p %.3g | trim10 %+.4f wilcox p %.3g share ppl<0 %.2f LOO-ppl [%+.4f,%+.4f] drop-top5%%ppl %+.4f p %.3g\n",
              r$cohort, r$comparison, mean(sc), min(loo), max(loo), top5, drop10, mean(med), t.test(med)$p.value, tr, w, mean(sc < 0), lop[1], lop[2], mean(sc2), t.test(sc2)$p.value)) }

cat("\n## A3b matched-expression random sets (1000 draws; each set gene replaced by a gene among the 200 nearest in mean baseline expression, non-set)\n")
for (sn in names(SETS)) for (i in seq_len(nrow(CMP))) { r <- CMP[i]; e <- expr(r$panel); p <- pairs(r$panel, r$contrast); D <- diffm(r$panel, r$contrast); g <- SETS[[sn]]
  base <- rowMeans(e[, p$pre, drop = FALSE]); rk <- rank(base, ties.method = "first"); inset <- rownames(D) %in% g; idx <- which(inset); ord <- order(rk); pos <- match(idx, ord)
  pool <- lapply(pos, function(q) { c <- ord[max(1, q - 400):min(length(ord), q + 400)]; c <- c[!inset[c]]; c[order(abs(match(c, ord) - q))][1:200]; stopifnot(!anyNA(c)); c })
  gmean <- rowMeans(D); sdp <- NULL
  # per-participant-based statistics for each random set: mean and standardized
  rs <- t(replicate(1000, { pick <- unique(sapply(pool, function(c) c[sample.int(200, 1)])); sc <- colMeans(D[pick, , drop = FALSE]); c(mean(sc), mean(sc) / sd(sc)) }))
  real <- colMeans(D[idx, , drop = FALSE]); rm <- mean(real)
  cat(sprintf("%-12s %-10s %-30s set pctile of baseline expr %.2f | uncentred %+.4f allgene %+.4f | random mean %+.4f sd %.4f [2.5%% %+.4f, 97.5%% %+.4f] | real-minus-matched %+.4f  z %.2f  emp frac random<=real %.3f\n",
              sn, r$cohort, r$comparison, median(rk[idx]) / length(rk), rm, mean(gmean), mean(rs[, 1]), sd(rs[, 1]), quantile(rs[, 1], .025), quantile(rs[, 1], .975), rm - mean(rs[, 1]), (rm - mean(rs[, 1])) / sd(rs[, 1]), mean(rs[, 1] <= rm))) }

cat("\n## A3c Kerr: women with all three visits\n")
k2 <- pairs("gse199063_adipose", "baseline_to_end"); k5 <- pairs("gse199063_adipose", "baseline_to_year5"); k25 <- pairs("gse199063_adipose", "year2_to_year5")
all3 <- Reduce(intersect, list(k2$participant, k5$participant, k25$participant)); cat("n 2y", nrow(k2), "5y", nrow(k5), "2to5", nrow(k25), "all three", length(all3), " arms:", paste(unique(c(k2$arm, k5$arm)), collapse = ","), "\n")
m2 <- merge(k2, k5, by = "participant"); cat("same baseline sample in both pair files:", all(m2$pre.x == m2$pre.y), "\n")
for (sn in names(SETS)) for (cen in c(TRUE, FALSE)) for (con in c("baseline_to_end", "baseline_to_year5", "year2_to_year5")) { D <- diffm("gse199063_adipose", con); x <- summ(score(D[, all3], SETS[[sn]], cen)); f <- summ(score(D, SETS[[sn]], cen))
  cat(sprintf("%-12s centred=%-5s %-18s all3 n=%d mean %+.4f [%+.4f,%+.4f] p %.3g   | full n=%d mean %+.4f p %.3g\n", sn, cen, con, x["n"], x["mean"], x["lo"], x["hi"], x["p"], f["n"], f["mean"], f["p"])) }

cat("\n## A3d mitochondrially-encoded genes (Reactome set)\n")
mt <- grep("^MT-", SETS$reactome_ret, value = TRUE); nomt <- setdiff(SETS$reactome_ret, mt)
for (i in seq_len(nrow(CMP))) { r <- CMP[i]; D <- diffm(r$panel, r$contrast); f <- summ(score(D, SETS$reactome_ret)); x <- summ(score(D, nomt)); nm <- sum(rownames(D) %in% mt)
  mtx <- if (nm > 0) summ(score(D, mt)) else c(mean = NA, p = NA)
  cat(sprintf("%-10s %-30s MT measured %d/%d | full %+.4f p %.3g | without MT %+.4f [%+.4f,%+.4f] p %.3g | MT-only %+.4f p %.3g\n", r$cohort, r$comparison, nm, length(mt), f["mean"], f["p"], x["mean"], x["lo"], x["hi"], x["p"], mtx["mean"], mtx["p"])) }

cat("\n## A3e later-visit score vs end-of-diet score, same participants (paired)\n")
for (pn in c("gse141221_adipose", "gse77962_adipose")) for (sn in names(SETS)) for (cen in c(TRUE, FALSE)) { De <- diffm(pn, "baseline_to_end"); Ds <- diffm(pn, "baseline_to_stable"); both <- intersect(colnames(De), colnames(Ds))
  pe <- pairs(pn, "baseline_to_end"); ps <- pairs(pn, "baseline_to_stable"); mm <- merge(pe, ps, by = "participant")
  a <- score(De[, both], SETS[[sn]], cen); b <- score(Ds[, both], SETS[[sn]], cen); tt <- t.test(b, a, paired = TRUE); ta <- t.test(abs(b), abs(a), paired = TRUE)
  cat(sprintf("%-18s %-12s centred=%-5s n both %d (same baseline sample: %s) end %+.4f later %+.4f | later-end %+.4f [%+.4f,%+.4f] p %.3g wilcox %.3g | |later|-|end| %+.4f p %.3g | later still <0: p %.3g\n", pn, sn, cen, length(both), all(mm$pre.x == mm$pre.y),
              mean(a), mean(b), tt$estimate, tt$conf.int[1], tt$conf.int[2], tt$p.value, wilcox.test(b, a, paired = TRUE)$p.value, ta$estimate, ta$p.value, t.test(b)$p.value)) }

cat("\n## A4 Schutte diet arms vs controls (Welch)\n")
Dd <- diffm("gse197285_adipose", "baseline_to_end"); Dc <- diffm("gse197285_adipose", "baseline_to_end_control"); pd <- pairs("gse197285_adipose", "baseline_to_end"); print(table(pd$arm)); print(table(pairs("gse197285_adipose", "baseline_to_end_control")$arm))
cat("participant overlap diet/control:", length(intersect(colnames(Dd), colnames(Dc))), "\n")
for (sn in names(SETS)) for (cen in c(TRUE, FALSE)) { a <- score(Dd, SETS[[sn]], cen); b <- score(Dc, SETS[[sn]], cen); w <- t.test(a, b); cat(sprintf("%-12s centred=%-5s diet %+.4f (n %d) control %+.4f (n %d) diff %+.4f [%+.4f,%+.4f] Welch p %.3g  MWU p %.3g\n", sn, cen, mean(a), length(a), mean(b), length(b), mean(a) - mean(b), w$conf.int[1], w$conf.int[2], w$p.value, wilcox.test(a, b)$p.value)) }

cat("\n## B p18 arms\n")
core <- fread(file = file.path(A, "p13_core_genes.tsv")); stopifnot(!anyDuplicated(core$gene)); cg <- core[gene %in% rownames(Dd)]; s <- ifelse(cg$direction == "up", 1, -1); M0 <- Dd[cg$gene, ]; arm <- pd$arm[match(colnames(Dd), pd$participant)]
cat("core genes", nrow(core), "measured", nrow(cg), "directions", paste(names(table(core$direction)), table(core$direction)), "\n")
J <- readLines(file.path(A, "p18_arms.json")); cat(J, sep = "\n"); share <- function(M) mean(sign(rowMeans(M)) == s)
for (a in sort(unique(arm))) { M <- M0[, arm == a, drop = FALSE]; n <- ncol(M); e <- share(M); dr <- replicate(2000, share(M[, sample.int(n, n, TRUE), drop = FALSE])); sdv <- sd(dr)
  cat(sprintf("%-16s n %d estimate %.16f lo %.4f hi %.4f (boot sd %.4f, boot mean %.4f) pct [%.4f, %.4f]\n", a, n, e, e - 1.96 * sdv, e + 1.96 * sdv, sdv, mean(dr), quantile(dr, .025), quantile(dr, .975))) }
