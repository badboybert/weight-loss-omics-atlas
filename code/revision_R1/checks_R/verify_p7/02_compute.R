# Independent verifier P7. Own numbers only; no Python outputs are read here.
V12 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12"
source(file.path(V12, "00_common.R")); P7 <- file.path(A04, "verify_p7"); set.seed(7071)
res <- readRDS(file.path(V12, "genes_all.rds"))   # built by 03_build.R (R, raw deposits; mean of single-symbol probes; 141221 log2(CPM+0.5), mean count>=10)
rd <- function(g) read.delim(file.path(V12, paste0("meta_", g, ".tsv")), stringsAsFactors = FALSE, check.names = FALSE, quote = "", colClasses = "character")
fs <- function(D) { n <- ncol(D); m <- rowMeans(D); v <- (rowSums(D^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); d <- ifelse(sd > 1e-12, m / sd, 0)
  list(m = m, d = d, p = 2 * pt(-abs(d) * sqrt(n), n - 1), n = n) }
sp <- function(x, y) cor(x, y, method = "spearman")
E <- lapply(res[c("GSE84046", "GSE141221", "GSE43471", "GSE77962", "GSE199063")], `[[`, "mean")
U5 <- Reduce(intersect, lapply(E, rownames)); cat("five-cohort universe (mine):", length(U5), "\n")

# ---- contrasts: genes x participants matrices of change
m1 <- readRDS(file.path(P7, "meta141221.rds")); u <- m1$u; key <- function(ids, cid) u$col[match(paste(ids, cid), paste(u$individual, u$cid))]
a3 <- sort(m1$all3); rest <- sort(setdiff(m1$p12, m1$all3))
m7 <- readRDS(file.path(P7, "meta77962.rds")); mm <- m7$m; g7 <- function(ids, tp) mm$gsm[match(paste(ids, tp), paste(mm$subject_id, mm[["time point"]]))]
b3 <- m7$all3; TP <- c(b = "at study start", e = "after weight loss period", s = "after weight stable period")
arm7 <- setNames(m7$df$arm, m7$df$id)[b3]; sex7 <- setNames(m7$df$sex, m7$df$id)[b3]
dm <- function(g, pre, post, ids) { D <- E[[g]][, post] - E[[g]][, pre]; colnames(D) <- ids; D }
C <- list(
  "141221_end"  = dm("GSE141221", key(a3, "CID1"), key(a3, "CID2"), a3),
  "141221_third"= dm("GSE141221", key(a3, "CID1"), key(a3, "CID3"), a3),
  "77962_end"   = dm("GSE77962", g7(b3, TP["b"]), g7(b3, TP["e"]), b3),
  "77962_third" = dm("GSE77962", g7(b3, TP["b"]), g7(b3, TP["s"]), b3))
for (g in c("GSE84046", "GSE43471")) { pr <- readRDS(file.path(V12, paste0("pairs_", g, ".rds"))); C[[paste0(sub("GSE", "", g), "_end")]] <- dm(g, pr$pre, pr$post, pr$participant) }
m9 <- rd("GSE199063"); g9 <- function(ids, tp) m9$gsm[match(paste(ids, tp), paste(m9$subject_id, m9$time_point))]
for (tp in c("2_year", "5_year")) { ids <- sort(intersect(m9$subject_id[m9$time_point == "Baseline"], m9$subject_id[m9$time_point == tp])); C[[paste0("199063_", sub("_year", "y", tp))]] <- dm("GSE199063", g9(ids, "Baseline"), g9(ids, tp), ids) }
R141 <- dm("GSE141221", key(a3, "CID2"), key(a3, "CID3"), a3); R779 <- dm("GSE77962", g7(b3, TP["e"]), g7(b3, TP["s"]), b3)
coh <- sub("_.*", "", names(C)); cat("contrast n:", paste(names(C), vapply(C, ncol, 1L), collapse = "  "), "\n")
stopifnot(!anyNA(unlist(lapply(C, colnames))), all(vapply(C, function(x) !any(duplicated(colnames(x))), TRUE)))

# ---- item 2: within-cohort split halves
within <- function(Eb, St, Rb, genes, S = 200, label) {
  Eb <- Eb[genes, ]; St <- St[genes, ]; Rb <- Rb[genes, ]; n <- ncol(Eb); out <- matrix(NA, S, 12)
  colnames(out) <- c("rho_end_end", "rho_end_third", "rho_end_rebound", "rho_third_third", "k_disc", "ss_end", "ss_third", "retained", "chance_third", "share_up_disc", "rho_third_end", "retained_median")
  for (i in seq_len(S)) { pm <- sample(n); a <- pm[seq_len(n %/% 2)]; b <- pm[-seq_len(n %/% 2)]; stopifnot(!length(intersect(a, b)))
    ea <- fs(Eb[, a]); eb <- fs(Eb[, b]); sb <- fs(St[, b]); rb <- fs(Rb[, b]); sa <- fs(St[, a])
    dsc <- p.adjust(ea$p, "BH") < 0.05; sg <- sign(ea$d[dsc]); fa <- mean(ea$d[dsc] > 0); fb <- mean(sb$d > 0)
    out[i, ] <- c(sp(ea$d, eb$d), sp(ea$d, sb$d), sp(ea$d, rb$d), sp(sa$d, sb$d), sum(dsc), mean(sg == sign(eb$d[dsc])), mean(sg == sign(sb$d[dsc])),
                  sum(sg * sb$m[dsc]) / sum(sg * eb$m[dsc]), fa * fb + (1 - fa) * (1 - fb), fa, sp(sa$d, eb$d), median((sg * sb$m[dsc]) / (sg * eb$m[dsc]))) }
  q <- t(apply(out, 2, quantile, c(.5, .025, .975), na.rm = TRUE)); data.frame(set = label, n = n, genes = length(genes), statistic = rownames(q), median = q[, 1], lo = q[, 2], hi = q[, 3], row.names = NULL) }
W <- rbind(within(C[["141221_end"]], C[["141221_third"]], R141, U5, 200, "GSE141221 U5"),
           within(C[["77962_end"]], C[["77962_third"]], R779, U5, 200, "GSE77962 U5"),
           within(C[["141221_end"]], C[["141221_third"]], R141, rownames(E$GSE141221), 100, "GSE141221 own genes"),
           within(C[["77962_end"]], C[["77962_third"]], R779, rownames(E$GSE77962), 100, "GSE77962 own genes"))
cen <- function(D, genes = U5) { D <- D[genes, ]; sweep(D, 2, apply(D, 2, median)) }
W <- rbind(W, within(cen(C[["141221_end"]]), cen(C[["141221_third"]]), cen(R141), U5, 200, "GSE141221 U5 median-centred"),
              within(cen(C[["77962_end"]]), cen(C[["77962_third"]]), cen(R779), U5, 200, "GSE77962 U5 median-centred"))
W[, 5:7] <- round(W[, 5:7], 4); write.table(W, file.path(P7, "mine_within.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(W, row.names = FALSE)
cat("\nfull-sample FDR<0.05 counts in U5 (end / third / end->third): 141221", sapply(list(C[["141221_end"]], C[["141221_third"]], R141), function(D) sum(p.adjust(fs(D[U5, ])$p, "BH") < .05)),
    " 77962", sapply(list(C[["77962_end"]], C[["77962_third"]], R779), function(D) sum(p.adjust(fs(D[U5, ])$p, "BH") < .05)), "\n")
cat("share of genes with d>0 (U5): ", paste(names(C), sprintf("%.2f", vapply(C, function(D) mean(fs(D[U5, ])$d > 0), 1)), collapse = "  "), "\n")

# ---- item 3: between cohorts
between <- function(CC, genes = NULL, tag) { nm <- names(CC); out <- NULL
  for (i in seq_along(nm)) for (j in seq_along(nm)) if (i < j && sub("_.*", "", nm[i]) != sub("_.*", "", nm[j])) {
    k <- if (is.null(genes)) intersect(rownames(CC[[i]]), rownames(CC[[j]])) else genes
    out <- rbind(out, data.frame(a = nm[i], b = nm[j], n_genes = length(k), rho = sp(fs(CC[[i]][k, ])$d, fs(CC[[j]][k, ])$d))) }
  names(out)[3:4] <- paste0(c("genes_", "rho_"), tag); out }
B5 <- between(C, U5, "u5"); Bp <- between(C, NULL, "pw"); Bc <- between(lapply(C, cen), U5, "u5cen")
BT <- cbind(B5, Bp[, 3:4], rho_u5cen = Bc$rho_u5cen); BT[, c(4, 6, 7)] <- round(BT[, c(4, 6, 7)], 3)
write.table(BT, file.path(P7, "mine_between.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(BT, row.names = FALSE)
M <- matrix(NA, 8, 8, dimnames = list(names(C), names(C))); for (r in seq_len(nrow(BT))) M[BT$a[r], BT$b[r]] <- M[BT$b[r], BT$a[r]] <- BT$rho_u5[r]
cat("\nrho matrix (U5):\n"); print(round(M, 2))

# ---- attenuation: split-half reliability of each contrast's d (Spearman-Brown), disattenuated between-cohort rho
rel <- sapply(names(C), function(nm) { D <- C[[nm]][U5, ]; n <- ncol(D); r <- replicate(60, { pm <- sample(n); sp(fs(D[, pm[seq_len(n %/% 2)]])$d, fs(D[, pm[-seq_len(n %/% 2)]])$d) }); r <- median(r); c(half = r, full = 2 * r / (1 + r)) })
cat("\nsplit-half rho and Spearman-Brown reliability of d:\n"); print(round(rel, 3))
DA <- M / sqrt(outer(rel["full", ], rel["full", ])); cat("\ndisattenuated rho (U5):\n"); print(round(DA, 2))
saveRDS(list(C = C, R141 = R141, R779 = R779, U5 = U5, M = M, rel = rel, DA = DA, arm7 = arm7, sex7 = sex7, a3 = a3, rest = rest), file.path(P7, "contrasts.rds"))
