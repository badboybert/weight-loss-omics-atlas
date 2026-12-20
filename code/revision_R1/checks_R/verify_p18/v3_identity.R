# The screen "as for the other panels" (fasted arrays, visit-centred, top-2000-variance genes, partner must rank first),
# recomputed here; then T1/T2 under that rule (the rule the pre-specification named before the addendum changed it).
suppressMessages(library(data.table)); set.seed(99)
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
B <- readRDS(file.path(A, "verify_p18", "v1_build.rds")); G <- B$G$one_mean; fa <- B$fa
core <- fread(file.path(A, "p13_core_genes.tsv"))
X <- G; for (v in c("baseline", "end")) { c_ <- fa[visit == v, sample]; X[, c_] <- X[, c_] - rowMeans(X[, c_]) }
X <- X[!rownames(X) %in% c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "XIST", "TSIX"), ]
top <- names(sort(apply(X, 1, var), decreasing = TRUE))[1:2000]; R <- cor(X[top, ])
pre <- fa[visit == "baseline"][order(participant)]; post <- fa[visit == "end"][order(participant)]; stopifnot(pre$participant == post$participant)
rk <- sapply(seq_len(nrow(pre)), function(i) sum(R[pre$sample[i], post$sample] > R[pre$sample[i], post$sample[i]]) + 1)
id <- data.table(participant = pre$participant, arm = pre$arm, r = diag(R[pre$sample, post$sample]), rank = rk)
cat("median partner r", round(median(id$r), 3), "| partner ranked first:", sum(id$rank == 1), "of", nrow(id), "\n"); print(table(id$arm, first = id$rank == 1))
mine <- fread(file.path(A, "p18_identity.tsv")); m <- merge(id, mine, by = "participant"); cat("agrees with p18_identity.tsv rank:", all(m$rank == m$partner_rank), "\n")
ok <- id[rank == 1, participant]
D <- G[, post$sample] - G[, pre$sample]; colnames(D) <- pre$participant
cg <- core$gene[core$gene %in% rownames(D)]; s <- ifelse(core$direction[match(cg, core$gene)] == "up", 1, -1)
Dc <- D[cg, pre$participant %in% ok & pre$arm != "control"]; Cc <- D[cg, pre$participant %in% ok & pre$arm == "control"]
share <- function(M) mean(sign(rowMeans(M)) == s); wsh <- function(a, b) mean(sign(rowMeans(a) - rowMeans(b)) == s)
b <- t(replicate(2000, { i <- sample(ncol(Dc), ncol(Dc), TRUE); j <- sample(ncol(Cc), ncol(Cc), TRUE); c(share(Dc[, i]), share(Cc[, j]), wsh(Dc[, i], Cc[, j])) }))
est <- c(T1 = share(Dc), T2_control = share(Cc), T2_contrast = wsh(Dc, Cc))
cat("rule 'partner first on fasted arrays' (as other panels): n diet", ncol(Dc), "control", ncol(Cc), "\n")
for (k in 1:3) cat(names(est)[k], "est", round(est[k], 4), "| est +/- 1.96 SD", round(est[k] - 1.96 * sd(b[, k]), 4), round(est[k] + 1.96 * sd(b[, k]), 4), "| percentile", round(quantile(b[, k], c(.025, .975)), 4), "\n")
