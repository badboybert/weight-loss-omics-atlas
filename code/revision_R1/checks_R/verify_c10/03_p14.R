source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c10/00_lib.R")
DB <- readRDS(file.path(V, "DB_c10.rds")); uni <- read.delim(file.path(A04, "p12_universe.txt"), stringsAsFactors = FALSE)$gene
D <- DB[["141221_end"]][uni, ]; N <- ncol(D); stopifnot(N == 211); set.seed(910001)
dr <- read.delim(file.path(A04, "p14_draws.tsv"), stringsAsFactors = FALSE); sm <- read.delim(file.path(A04, "p14_summary.tsv"), stringsAsFactors = FALSE)
STAT <- c("k_fdr05", "rho", "rho_magnitude", "same_direction", "recovered_sig", "recovered_dir")
cat("draws file: rows per n:"); print(table(dr$n)); cat(" n + n_reference == 211 for all rows:", all(dr$n + dr$n_reference == 211), " dup (n,draw):", sum(duplicated(dr[, c("n", "draw")])), "\n")
# (1) summary re-derived from the draws file (numpy nanpercentile = type 7)
mxd <- 0; for (i in seq_len(nrow(sm))) { x <- dr[[sm$statistic[i]]][dr$n == sm$n[i]]; qq <- quantile(x, c(.5, .025, .975), na.rm = TRUE, type = 7); mxd <- max(mxd, abs(qq - unlist(sm[i, c("median", "lo", "hi")]))); stopifnot(sum(!is.na(x)) == sm$draws_defined[i]) }
cat("p14_summary vs p14_draws: max |diff| over median/lo/hi:", mxd, "\n")
# internal consistency of the file's draws: k_reference plausible, recovered_sig <= k_fdr05 / k_reference
cat("file: rows with recovered_sig > k_fdr05/k_reference + 1e-12:", sum(dr$recovered_sig > dr$k_fdr05 / dr$k_reference + 1e-12), " ; same_direction NA iff k==0:", all(is.na(dr$same_direction) == (dr$k_fdr05 == 0)), "\n")
one <- function(n) { perm <- sample(N); a <- perm[1:n]; b <- perm[-(1:n)]; A <- ps(D[, a]); B <- ps(D[, b]); disc <- A$q < .05; ref <- B$q < .05; same <- sign(A$d) == sign(B$d)
  c(k_fdr05 = sum(disc), k_reference = sum(ref), rho = sp(A$d, B$d), rho_magnitude = sp(abs(A$d), abs(B$d)), same_direction = if (any(disc)) mean(same[disc]) else NA, recovered_sig = mean((same & disc)[ref]), recovered_dir = mean(same[ref])) }
S <- 200; out <- NULL; ck <- file.path(V, "p14_mine_draws.tsv"); done <- if (file.exists(ck)) unique(read.delim(ck)$n) else integer(0)
for (n in c(9, 12, 16, 18, 20, 22, 25, 48, 49)) { if (n %in% done) next; r <- t(replicate(S, one(n))); r <- data.frame(n = n, r); write.table(r, ck, sep = "\t", quote = FALSE, row.names = FALSE, append = file.exists(ck), col.names = !file.exists(ck)); cat("size", n, "done\n") }
my <- read.delim(ck); stopifnot(all(table(my$n) == S)); res <- NULL
for (n in sort(unique(my$n))) for (s in STAT) { x <- my[[s]][my$n == n]; f <- dr[[s]][dr$n == n]; q <- quantile(x, c(.5, .025, .975), na.rm = TRUE)
  # Monte Carlo SE of a median of 200 draws, by bootstrap over my draws; file's median has the same SE -> SE of the difference = sqrt(2) * se
  se <- sd(replicate(2000, median(sample(x, replace = TRUE), na.rm = TRUE))); fm <- if (length(f)) median(f, na.rm = TRUE) else NA
  res <- rbind(res, data.frame(n = n, statistic = s, mine_median = q[1], mine_lo = q[2], mine_hi = q[3], file_median = fm, file_lo = if (length(f)) quantile(f, .025, na.rm = TRUE) else NA, file_hi = if (length(f)) quantile(f, .975, na.rm = TRUE) else NA,
     z_median = (q[1] - fm) / (sqrt(2) * se), ks_p = if (length(f)) suppressWarnings(ks.test(x, f)$p.value) else NA, defined_mine = sum(!is.na(x)), defined_file = sum(!is.na(f)), row.names = NULL)) }
write.table(res, file.path(V, "cmp_p14.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); options(width = 250); print(format(res, digits = 4), row.names = FALSE)
cat("largest |z| of median difference (sizes in the file):", max(abs(res$z_median[is.finite(res$z_median)]), na.rm = TRUE), " ; smallest KS p:", min(res$ks_p, na.rm = TRUE), " over", sum(!is.na(res$ks_p)), "tests\n")
cat("\nshare of draws with k = 0 / k < 10 / k < 50 / k < 100, mine | file\n")
for (n in sort(unique(my$n))) { x <- my$k_fdr05[my$n == n]; f <- dr$k_fdr05[dr$n == n]; cat(sprintf("  n %2d  mine %.2f %.2f %.2f %.2f | file %s\n", n, mean(x == 0), mean(x < 10), mean(x < 50), mean(x < 100), if (length(f)) sprintf("%.2f %.2f %.2f %.2f", mean(f == 0), mean(f < 10), mean(f < 50), mean(f < 100)) else "-")) }
cat("\nreference k (genes FDR<.05 in the remainder), median by n (mine):\n"); print(round(tapply(my$k_reference, my$n, median)))
full <- ps(D); cat("full panel n 211: k", sum(full$q < .05), "\n")
