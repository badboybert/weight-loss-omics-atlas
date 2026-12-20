# Point estimates for T3 (all cohorts, probe rules) and T4, with a fast row SD (v2_tests.R does the same with bootstrap, slowly)
suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
B <- readRDS(file.path(A, "verify_p18", "v1_build.rds")); G <- B$G; core <- fread(file.path(A, "p13_core_genes.tsv"))
st <- function(D) { n <- ncol(D); m <- rowMeans(D); s <- sqrt(rowSums((D - m)^2) / (n - 1)); d <- ifelse(s > 0, m / s, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(d = d, p = p, q = p.adjust(p, "BH")) }
pairs <- function(name) fread(file.path(A, "effects", paste0("gse197285_adipose__", name, ".pairs.tsv")))
diffm <- function(Gm, pr) { D <- Gm[, pr$post] - Gm[, pr$pre]; colnames(D) <- pr$participant; D }
rd <- function(p) { X <- fread(file.path(A, "verify_p18", "tsv", paste0(p, ".tsv")), header = TRUE); g <- X$gene; M <- as.matrix(X[, !"gene"]); rownames(M) <- g; M }
od <- function(p, contrast = "baseline_to_end") { M <- rd(p); pr <- fread(file.path(A, "effects", paste0(p, "_adipose__", contrast, ".pairs.tsv")), colClasses = "character"); D <- M[, pr$post] - M[, pr$pre]; colnames(D) <- pr$participant; D }
U12 <- fread(file.path(A, "p12_universe.txt"))$gene; BY <- od("gse199063")
t3 <- function(D, lab) { U <- intersect(intersect(U12, rownames(D)), rownames(BY)); r <- cor(st(D[U, ])$d, st(BY[U, ])$d, method = "spearman"); cat(sprintf("%-40s n %3d genes %5d rho %.4f\n", lab, ncol(D), length(U), r)); r }
pd <- pairs("baseline_to_end"); P <- diffm(G$one_mean, pd)
t3(P, "GSE197285 diet primary"); t3(diffm(G$one_mean, pairs("baseline_to_end_all")), "GSE197285 diet _all"); t3(diffm(G$one_mean, pairs("baseline_to_end_strict")), "GSE197285 diet _strict")
t3(diffm(G$one_mean, pairs("baseline_to_end_control")), "GSE197285 control")
for (a in unique(pd$arm)) t3(P[, pd$arm == a], paste("GSE197285", a))
for (r in names(G)[-1]) t3(diffm(G[[r]], pd), paste("GSE197285 diet, probe rule", r))
DIET <- c(gse84046 = "Van Bussel", gse141221 = "DiOGenes", gse43471 = "Campbell", gse77962 = "Vink"); X <- lapply(names(DIET), od); names(X) <- names(DIET)
for (p in names(DIET)) t3(X[[p]], paste(p, DIET[p]))
# same universe for all five (the 10,580 genes measured in GSE197285)
U <- intersect(U12, rownames(P)); cat("restricted to the", length(U), "genes measured in GSE197285:\n"); for (p in names(DIET)) t3(X[[p]][rownames(X[[p]]) %in% U, ], paste(p, DIET[p]))
# T3 at matched n: Van Bussel n=22, Campbell n=25 vs GSE197285 n=50 -> subsample GSE197285 to 22
set.seed(5); Ub <- intersect(U, rownames(BY)); db <- st(BY[Ub, ])$d; ss <- replicate(300, cor(st(P[Ub, sample(50, 22)])$d, db, method = "spearman")); cat("GSE197285 diet subsampled to n = 22 (300x): median rho", round(median(ss), 4), "2.5-97.5%", round(quantile(ss, c(.025, .975)), 4), "\n")

cat("\n== T4\n")
core_rule <- function(XL, kmin) { U <- Reduce(intersect, lapply(XL, rownames)); d <- sapply(XL, function(x) st(x[U, ])$d); q <- sapply(XL, function(x) st(x[U, ])$q); sg <- q < .05
  up <- rowSums(sg & d > 0); dn <- rowSums(sg & d < 0); list(U = U, up = U[up >= kmin & dn == 0], down = U[dn >= kmin & up == 0]) }
for (k in 3:4) { c4 <- core_rule(X, k); cat("four cohorts, >=", k, "of 4, none opposite: U4", length(c4$U), "core", length(c4$up) + length(c4$down), "| in the 584:", sum(c(c4$up, c4$down) %in% core$gene),
  "| direction agrees:", sum(core$direction[match(c4$up, core$gene)] == "up", na.rm = TRUE) + sum(core$direction[match(c4$down, core$gene)] == "down", na.rm = TRUE), "\n") }
for (nm in c("", "_all", "_strict")) { X5 <- c(X, list(gse197285 = diffm(G$one_mean, pairs(paste0("baseline_to_end", nm)))))
  for (k in 4:3) { c5 <- core_rule(X5, k); g5 <- c(c5$up, c5$down); cat(if (nm == "") "primary" else nm, ": >=", k, "of 5, none opposite: U5", length(c5$U), "core", length(g5), "| in the 584:", sum(g5 %in% core$gene), "| 584 in U5:", sum(core$gene %in% c5$U), "\n") } }
c5 <- core_rule(c(X, list(gse197285 = diffm(G$any_mean, pd))), 4); g5 <- c(c5$up, c5$down); cat("probe rule any_mean: U5", length(c5$U), "core 4 of 5", length(g5), "in the 584", sum(g5 %in% core$gene), "| 584 in U5:", sum(core$gene %in% c5$U), "\n")
X5 <- c(X, list(gse197285 = P)); c5 <- core_rule(X5, 4); g5 <- c(c5$up, c5$down); U5 <- c5$U
d5 <- sapply(X5, function(x) st(x[U5, ])$d); q5 <- sapply(X5, function(x) st(x[U5, ])$q); rownames(d5) <- rownames(q5) <- U5
k584 <- intersect(core$gene, U5); s <- ifelse(core$direction[match(k584, core$gene)] == "up", 1, -1)
nsig4 <- rowSums(q5[k584, 1:4] < .05 & sign(d5[k584, 1:4]) == s); new_sig <- q5[k584, 5] < .05 & sign(d5[k584, 5]) == s; new_opp <- q5[k584, 5] < .05 & sign(d5[k584, 5]) != s
cat("of", length(k584), "core genes in U5: significant same sign in 4 of 4 old cohorts:", sum(nsig4 == 4), "| in 3 of 4:", sum(nsig4 == 3), "| FDR<0.05 same sign in GSE197285 (BH inside U5):", sum(new_sig), "| opposite:", sum(new_opp), "\n")
cat("survive 4-of-5: from 4-of-4 genes", sum(nsig4 == 4 & k584 %in% g5), "| from 3-of-4 genes", sum(nsig4 == 3 & k584 %in% g5), "| 5-of-5:", sum(nsig4 == 4 & new_sig), "\n")
cat("FDR<0.05 counts per cohort inside U5:", paste(colnames(q5), colSums(q5 < .05)), "\n")
