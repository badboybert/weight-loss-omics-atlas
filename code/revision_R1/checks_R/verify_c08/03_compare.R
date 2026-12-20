# verify_c08 task 2, part 2: recompute p12_v2.tsv, p7_between.tsv, p7_within.tsv, p7_extra_*.tsv from my own
# change matrices (02_build.R). The analyst's files are read only for the comparison.
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c08"); set.seed(80808); options(width = 260)
D <- readRDS(file.path(V, "contrasts_c08.rds"))$D
fs <- function(M) { n <- ncol(M); m <- rowMeans(M); v <- (rowSums(M^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); d <- ifelse(sd > 1e-12, m / sd, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(m = m, d = d, p = p, q = p.adjust(p, "BH"), n = n) }
ag <- function(a, b) { disc <- a$q < .05; k <- sum(disc); same <- sign(a$d[disc]) == sign(b$d[disc]); fa <- mean(a$d[disc] > 0); fb <- mean(b$d > 0)
  c(rho = cor(a$d, b$d, method = "spearman"), k = k, same_sign = if (k) mean(same) else NA, same_sig = if (k) mean(same & b$p[disc] < .05) else NA, chance = if (k) fa * fb + (1 - fa) * (1 - fb) else NA) }
file_uni <- readLines(file.path(A04, "p12_universe.txt"))[-1]
five <- c(gse84046_adipose = "84046_end", gse141221_adipose = "141221_end", gse43471_adipose = "43471_end", gse77962_adipose = "77962_end", gse199063_adipose = "199063_2y")
U <- lapply(c(A = "A", B = "B", C = "C"), function(r) sort(Reduce(intersect, lapply(D[[r]][five], rownames))))
cat("universe: file", length(file_uni), " rule B mine", length(U$B), " identical set:", setequal(U$B, file_uni), " | rule A", length(U$A), " rule C", length(U$C), " | A in file", sum(U$A %in% file_uni), "\n")
mx <- function(x) max(abs(x), na.rm = TRUE)
rep_diff <- function(tag, mine, file, tol = 0.005) { d <- mine - file; cat(sprintf("  %-22s max |diff| %.6f   rows > %.3f: %d\n", tag, mx(d), tol, sum(abs(d) > tol, na.rm = TRUE))); invisible(d) }

## =============== P12
p12 <- read.delim(file.path(A04, "p12_v2.tsv"), stringsAsFactors = FALSE); stopifnot(nrow(p12) == 20)
run12 <- function(r) { S <- lapply(five, function(k) fs(D[[r]][[k]][U[[r]], ])); t(sapply(seq_len(20), function(i) ag(S[[p12$discovery[i]]], S[[p12$replication[i]]]))) }
m12 <- lapply(c(A = "A", B = "B", C = "C"), run12)
cat("\n== p12_v2.tsv, rule B (analyst's rule, my code) vs file\n"); b <- m12$B
cat("  n_disc / n_rep in file equal my n:", all(p12$n_disc == sapply(p12$discovery, function(a) ncol(D$B[[five[a]]]))), all(p12$n_rep == sapply(p12$replication, function(a) ncol(D$B[[five[a]]]))), "\n")
rep_diff("rho", b[, "rho"], p12$rho); rep_diff("same_sign", b[, "same_sign"], p12$same_sign); rep_diff("same_sig", b[, "same_sig"], p12$same_sig); rep_diff("chance", b[, "chance"], p12$chance); rep_diff("k_disc_fdr05", b[, "k"], p12$k_disc_fdr05, 0.5)
# pairwise universe and centred sensitivity
pwc <- t(sapply(seq_len(20), function(i) { a <- five[p12$discovery[i]]; bb <- five[p12$replication[i]]; pw <- intersect(rownames(D$B[[a]]), rownames(D$B[[bb]])); o <- ag(fs(D$B[[a]][pw, ]), fs(D$B[[bb]][pw, ]))
  cen <- function(k) { M <- D$B[[k]][U$B, ]; if (k == "141221_end") M <- sweep(M, 2, apply(M, 2, median)); M }
  oc <- if ("141221_end" %in% c(a, bb)) ag(fs(cen(a)), fs(cen(bb))) else rep(NA, 5)
  c(npw = length(pw), rho_pw = o[["rho"]], ss_pw = o[["same_sign"]], rho_c = oc[[1]], k_c = oc[[2]], ss_c = oc[[3]], ch_c = oc[[5]]) }))
rep_diff("n_genes_pairwise", pwc[, "npw"], p12$n_genes_pairwise, 0.5); rep_diff("rho_pairwise", pwc[, "rho_pw"], p12$rho_pairwise); rep_diff("same_sign_pairwise", pwc[, "ss_pw"], p12$same_sign_pairwise)
rep_diff("rho_centred", pwc[, "rho_c"], p12$rho_centred); rep_diff("k_centred", pwc[, "k_c"], p12$k_centred, 0.5); rep_diff("same_sign_centred", pwc[, "ss_c"], p12$same_sign_centred); rep_diff("chance_centred", pwc[, "ch_c"], p12$chance_centred)
cmp <- data.frame(p12[, c("discovery", "replication", "k_disc_fdr05", "rho", "same_sign", "chance")], k_B = b[, "k"], rho_B = b[, "rho"], ss_B = b[, "same_sign"], ch_B = b[, "chance"],
                  k_A = m12$A[, "k"], rho_A = m12$A[, "rho"], ss_A = m12$A[, "same_sign"], k_C = m12$C[, "k"], rho_C = m12$C[, "rho"], ss_C = m12$C[, "same_sign"])
cat("== p12: other gene rules. A = mean of all single-symbol probes (universe", length(U$A), "); C = most variable probe (universe", length(U$C), ")\n")
cat(sprintf("  rule A - file: max |d rho| %.3f, max |d same_sign| %.3f, median |d rho| %.3f ; rule C - file: max |d rho| %.3f, max |d same_sign| %.3f, median |d rho| %.3f\n", mx(cmp$rho_A - cmp$rho), mx(cmp$ss_A - cmp$same_sign), median(abs(cmp$rho_A - cmp$rho)),
            mx(cmp$rho_C - cmp$rho), mx(cmp$ss_C - cmp$same_sign), median(abs(cmp$rho_C - cmp$rho))))
num <- sapply(cmp, is.numeric); cmp[num] <- round(cmp[num], 3); print(cmp, row.names = FALSE); write.table(cmp, file.path(V, "cmp_p12.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

boot <- function(a, b, Bn) { dr <- replicate(Bn, ag(fs(a[, sample(ncol(a), replace = TRUE)]), fs(b[, sample(ncol(b), replace = TRUE)]))[c("rho", "same_sign", "same_sig")]); c(sd = apply(dr, 1, sd, na.rm = TRUE), mean = rowMeans(dr, na.rm = TRUE)) }
MB <- lapply(five, function(k) D$B[[k]][U$B, ]); bo <- NULL
for (i in 1:20) { z <- boot(MB[[p12$discovery[i]]], MB[[p12$replication[i]]], 300)
  bo <- rbind(bo, data.frame(discovery = p12$discovery[i], replication = p12$replication[i], sd_rho_file = (p12$rho_hi[i] - p12$rho_lo[i]) / 3.92, sd_rho_mine = z[["sd.rho"]], shift_rho_file = p12$rho_boot_shift[i], shift_rho_mine = z[["mean.rho"]] - p12$rho[i],
                             clipped = p12$same_sign_hi[i] >= 1 | p12$same_sign_lo[i] <= 0, sd_ss_file = (p12$same_sign_hi[i] - p12$same_sign_lo[i]) / 3.92, sd_ss_mine = z[["sd.same_sign"]], shift_ss_file = p12$same_sign_boot_shift[i], shift_ss_mine = z[["mean.same_sign"]] - p12$same_sign[i])) }
bo$ratio_rho <- bo$sd_rho_mine / bo$sd_rho_file; bo$ratio_ss <- ifelse(bo$clipped, NA, bo$sd_ss_mine / bo$sd_ss_file); num <- sapply(bo, is.numeric); bo[num] <- round(bo[num], 3)
cat("\n== p12 bootstrap (both cohorts resampled; mine B = 300, file B = 2000): SD implied by the file interval vs mine\n"); print(bo, row.names = FALSE)
cat("  ratio mine/file SD rho: range", range(bo$ratio_rho), "median", median(bo$ratio_rho), "; same-sign (unclipped,", sum(!bo$clipped), "rows): range", range(bo$ratio_ss, na.rm = TRUE), "; max |shift diff| rho", mx(bo$shift_rho_mine - bo$shift_rho_file), " same-sign", mx(bo$shift_ss_mine - bo$shift_ss_file), "\n")
write.table(bo, file.path(V, "cmp_p12_boot.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ceiling: disjoint GSE141221 subsets, 100 draws of mine vs 200 of the file
G <- MB$gse141221_adipose; N <- ncol(G); nn <- sapply(five, function(k) ncol(D$B[[k]])); sz <- function(p) if (p == "gse141221_adipose") 110 else nn[[p]]
keys <- unique(data.frame(na = sapply(p12$discovery, sz), nb = sapply(p12$replication, sz))); ce <- array(NA, c(100, nrow(keys), 3))
for (s in 1:100) { pm <- sample(N); for (j in seq_len(nrow(keys))) ce[s, j, ] <- ag(fs(G[, pm[seq_len(keys$na[j])]]), fs(G[, pm[(N - keys$nb[j] + 1):N]]))[c("rho", "same_sign", "k")] }
md <- apply(ce, c(2, 3), median, na.rm = TRUE); jj <- match(paste(sapply(p12$discovery, sz), sapply(p12$replication, sz)), paste(keys$na, keys$nb))
cat("\n== p12 ceiling medians (mine 100 draws vs file 200 draws): max |diff| rho", round(mx(md[jj, 1] - p12$rho_ceiling), 3), " same_sign", round(mx(md[jj, 2] - p12$same_sign_ceiling), 3), " ; k relative max", round(mx(md[jj, 3] / p12$k_ceiling - 1), 3), "\n")
cat("   split-to-split SD of ceiling rho (per size key): range", round(range(apply(ce[, , 1], 2, sd)), 3), "\n")

## =============== P7 between
pb <- read.delim(file.path(A04, "p7_between.tsv"), stringsAsFactors = FALSE)
key <- c("gse141221_adipose|baseline_to_end_all3" = "141221_end_all3", "gse141221_adipose|baseline_to_stable" = "141221_stable", "gse77962_adipose|baseline_to_end_all3" = "77962_end_all3", "gse77962_adipose|baseline_to_stable" = "77962_stable",
         "gse84046_adipose|baseline_to_end" = "84046_end", "gse43471_adipose|baseline_to_end" = "43471_end", "gse199063_adipose|baseline_to_end" = "199063_2y", "gse199063_adipose|baseline_to_year5" = "199063_5y")
ka <- key[paste(pb$discovery, pb$disc_contrast, sep = "|")]; kb <- key[paste(pb$replication, pb$rep_contrast, sep = "|")]; stopifnot(!anyNA(ka), !anyNA(kb))
btw <- function(r) { S <- lapply(key, function(x) fs(D[[r]][[x]][U[[r]], ])); t(sapply(seq_len(nrow(pb)), function(i) ag(S[[names(key)[match(ka[i], key)]]], S[[names(key)[match(kb[i], key)]]]))) }
b7 <- lapply(c(A = "A", B = "B", C = "C"), btw)
cat("\n== p7_between.tsv (", nrow(pb), "rows), rule B vs file\n"); cat("  n_disc/n_rep equal:", all(pb$n_disc == sapply(ka, function(k) ncol(D$B[[k]]))), all(pb$n_rep == sapply(kb, function(k) ncol(D$B[[k]]))), "\n")
rep_diff("rho", b7$B[, "rho"], pb$rho); rep_diff("same_sign", b7$B[, "same_sign"], pb$same_sign); rep_diff("same_sig", b7$B[, "same_sig"], pb$same_sig); rep_diff("chance", b7$B[, "chance"], pb$chance); rep_diff("k_disc_fdr05", b7$B[, "k"], pb$k_disc_fdr05, 0.5)
cat(sprintf("  rule A - file: max |d rho| %.3f, max |d same_sign| %.3f, median |d rho| %.3f ; rule C - file: max |d rho| %.3f, max |d same_sign| %.3f, median |d rho| %.3f\n", mx(b7$A[, "rho"] - pb$rho), mx(b7$A[, "same_sign"] - pb$same_sign), median(abs(b7$A[, "rho"] - pb$rho)),
            mx(b7$C[, "rho"] - pb$rho), mx(b7$C[, "same_sign"] - pb$same_sign), median(abs(b7$C[, "rho"] - pb$rho))))
cb <- data.frame(pb[, c("discovery", "disc_contrast", "replication", "rep_contrast", "k_disc_fdr05", "rho", "same_sign")], k_B = b7$B[, "k"], rho_B = b7$B[, "rho"], ss_B = b7$B[, "same_sign"], rho_A = b7$A[, "rho"], ss_A = b7$A[, "same_sign"], rho_C = b7$C[, "rho"], ss_C = b7$C[, "same_sign"])
num <- sapply(cb, is.numeric); cb[num] <- round(cb[num], 3); write.table(cb, file.path(V, "cmp_p7_between.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("  rows where rule A or C moves rho or same_sign by > 0.05:\n"); print(cb[abs(cb$rho_A - cb$rho) > .05 | abs(cb$ss_A - cb$same_sign) > .05 | abs(cb$rho_C - cb$rho) > .05 | abs(cb$ss_C - cb$same_sign) > .05, ], row.names = FALSE)
for (i in c(1, 2, 7, 13, 20, 31, 44, 50)) { z <- boot(D$B[[ka[i]]][U$B, ], D$B[[kb[i]]][U$B, ], 200)
  cat(sprintf("  boot row %2d %s -> %s: SD rho file %.3f mine %.3f | SD same-sign file %.3f mine %.3f%s\n", i, ka[i], kb[i], (pb$rho_hi[i] - pb$rho_lo[i]) / 3.92, z[["sd.rho"]], (pb$same_sign_hi[i] - pb$same_sign_lo[i]) / 3.92, z[["sd.same_sign"]], if (pb$same_sign_hi[i] >= 1) " (file interval clipped at 1)" else "")) }

## =============== P7 within
pw <- read.delim(file.path(A04, "p7_within.tsv"), stringsAsFactors = FALSE)
within <- function(r, E, St, R) { E <- D[[r]][[E]][U[[r]], ]; St <- D[[r]][[St]][U[[r]], ]; R <- D[[r]][[R]][U[[r]], ]; stopifnot(identical(colnames(E), colnames(St)), identical(colnames(E), colnames(R))); n <- ncol(E)
  z <- replicate(200, { pm <- sample(n); a <- pm[seq_len(n %/% 2)]; b <- pm[-seq_len(n %/% 2)]; sa <- fs(E[, a]); ee <- ag(sa, fs(E[, b])); es <- ag(sa, fs(St[, b])); disc <- sa$q < .05; sg <- sign(sa$d[disc])
    c(rho_end_end = ee[["rho"]], rho_end_stable = es[["rho"]], rho_end_rebound = cor(sa$d, fs(R[, b])$d, method = "spearman"), k_disc = ee[["k"]], same_sign_end_end = ee[["same_sign"]], same_sign_end_stable = es[["same_sign"]],
      same_sig_end_end = ee[["same_sig"]], same_sig_end_stable = es[["same_sig"]], chance_end_stable = es[["chance"]], retained = sum(sg * rowMeans(St[, b])[disc]) / sum(sg * rowMeans(E[, b])[disc])) })
  list(med = c(apply(z, 1, median, na.rm = TRUE), full_sample_fdr05_end = sum(fs(E)$q < .05), full_sample_fdr05_stable = sum(fs(St)$q < .05), full_sample_fdr05_rebound = sum(fs(R)$q < .05)), sd = apply(z, 1, sd, na.rm = TRUE), n = n) }
cat("\n== p7_within.tsv: file median (200 splits) vs my median (200 own splits); MC SE of a median ~ 1.25 * split SD / sqrt(200)\n")
for (p in c("gse141221_adipose", "gse77962_adipose")) { tg <- sub("gse", "", sub("_adipose", "", p)); f <- pw[pw$panel == p, ]
  W <- lapply(c(B = "B", A = "A"), function(r) within(r, paste0(tg, "_end_all3"), paste0(tg, "_stable"), paste0(tg, "_rebound")))
  t <- data.frame(statistic = f$statistic, file = f$median, mine_B = W$B$med[f$statistic], diff = W$B$med[f$statistic] - f$median, mc_se = 1.25 * W$B$sd[f$statistic] / sqrt(200) * sqrt(2), mine_A = W$A$med[f$statistic])
  t$z <- t$diff / t$mc_se; num <- sapply(t, is.numeric); t[num] <- round(t[num], 4); cat(p, " n file", f$n[1], " mine", W$B$n, "\n"); print(t, row.names = FALSE) }

## =============== p7_extra_rebound
pr <- read.delim(file.path(A04, "p7_extra_rebound.tsv"), stringsAsFactors = FALSE)
R1 <- D$B[["141221_rebound"]][U$B, ]; R2 <- D$B[["77962_rebound"]][U$B, ]; o <- rbind(ag(fs(R1), fs(R2)), ag(fs(R2), fs(R1)))
cat("\n== p7_extra_rebound.tsv, rule B vs file\n"); for (c0 in c("rho", "same_sign", "same_sig", "chance")) rep_diff(c0, o[, c0], pr[[c0]]); rep_diff("k_disc_fdr05", o[, "k"], pr$k_disc_fdr05, 0.5)
z1 <- boot(R1, R2, 300); z2 <- boot(R2, R1, 300)
cat(sprintf("  boot SD rho: file %.3f / %.3f, mine %.3f / %.3f ; same-sign: file %.3f / %.3f (row 2 clipped at 1), mine %.3f / %.3f ; shift rho file %.3f mine %.3f\n", (pr$rho_hi[1] - pr$rho_lo[1]) / 3.92, (pr$rho_hi[2] - pr$rho_lo[2]) / 3.92, z1[["sd.rho"]], z2[["sd.rho"]],
            (pr$same_sign_hi[1] - pr$same_sign_lo[1]) / 3.92, (pr$same_sign_hi[2] - pr$same_sign_lo[2]) / 3.92, z1[["sd.same_sign"]], z2[["sd.same_sign"]], pr$rho_boot_shift[1], z1[["mean.rho"]] - o[1, "rho"]))
oA <- ag(fs(D$A[["141221_rebound"]][U$A, ]), fs(D$A[["77962_rebound"]][U$A, ])); cat(sprintf("  rule A: rho %.3f same_sign %.3f k %d (file %.3f, %.3f, %d)\n", oA[["rho"]], oA[["same_sign"]], as.integer(oA[["k"]]), pr$rho[1], pr$same_sign[1], pr$k_disc_fdr05[1]))

## =============== p7_extra_lipogenesis
pl <- read.delim(file.path(A04, "p7_extra_lipogenesis.tsv"), stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
lk <- c("gse141221:baseline_to_end_all3" = "141221_end_all3", "gse141221:baseline_to_stable" = "141221_stable", "gse77962_:baseline_to_end_all3" = "77962_end_all3", "gse77962_:baseline_to_stable" = "77962_stable",
        "gse84046_:baseline_to_end" = "84046_end", "gse43471_:baseline_to_end" = "43471_end", "gse199063:baseline_to_end" = "199063_2y", "gse199063:baseline_to_year5" = "199063_5y"); stopifnot(setequal(rownames(pl), names(lk)))
lip <- NULL
for (rn in rownames(pl)) { s <- fs(D$B[[lk[rn]]][U$B, ]); sA <- fs(D$A[[lk[rn]]][U$A, ]); for (g in colnames(pl)) { cell <- pl[rn, g]; df <- as.numeric(sub(" .*", "", cell)); qf <- as.numeric(sub(".*q=([^)]+)\\).*", "\\1", cell)); i <- match(g, U$B); iA <- match(g, U$A)
  lip <- rbind(lip, data.frame(row = rn, gene = g, d_file = df, d_mine = s$d[i], q_file = qf, q_mine = s$q[i], d_ruleA = if (is.na(iA)) NA else sA$d[iA], q_ruleA = if (is.na(iA)) NA else sA$q[iA])) } }
lip$d_match_2dp <- sprintf("%+.2f", lip$d_mine) == sprintf("%+.2f", lip$d_file); lip$q_rel <- abs(lip$q_mine / lip$q_file - 1); lip$q_match_2sf <- as.numeric(sprintf("%.2g", lip$q_mine)) == lip$q_file
cat("\n== p7_extra_lipogenesis.tsv (64 cells; the file prints d to 2 decimals and q to 2 significant figures)\n")
cat("  max |d_mine - d_file|", round(mx(lip$d_mine - lip$d_file), 4), " cells with |diff| > 0.005:", sum(abs(lip$d_mine - lip$d_file) > 0.005 + 1e-9), " cells where d rounds differently:", sum(!lip$d_match_2dp), "; q: max relative diff", signif(mx(lip$q_rel), 3), " cells where q at 2 s.f. differs:", sum(!lip$q_match_2sf),
    " cells where q<0.05 status differs:", sum((lip$q_mine < .05) != (lip$q_file < .05)), "\n")
print(lip[!lip$d_match_2dp | !lip$q_match_2sf, ], row.names = FALSE)
cat("  rule A: max |d_A - d_file|", round(mx(lip$d_ruleA - lip$d_file), 3), " sign changes:", sum(sign(lip$d_ruleA) != sign(lip$d_file), na.rm = TRUE), " q<0.05 status changes:", sum((lip$q_ruleA < .05) != (lip$q_file < .05), na.rm = TRUE), "\n")
print(lip[which(abs(lip$d_ruleA - lip$d_file) > 0.15 | (lip$q_ruleA < .05) != (lip$q_file < .05)), c("row", "gene", "d_file", "q_file", "d_ruleA", "q_ruleA")], row.names = FALSE)
write.table(lip, file.path(V, "cmp_lipogenesis.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## =============== p7_extra_within_ci (boot SD only; B = 200 of mine vs 500)
ci <- read.delim(file.path(A04, "p7_extra_within_ci.tsv"), stringsAsFactors = FALSE)
cat("\n== p7_extra_within_ci.tsv: estimate column equals p7_within median:", all(abs(ci$estimate - pw$median[match(paste(ci$panel, ci$statistic), paste(pw$panel, pw$statistic))]) < 1e-12), "; lo/hi = estimate -/+ 1.96 boot_sd:", all(abs(ci$lo - (ci$estimate - 1.96 * ci$boot_sd)) < 1e-9 & abs(ci$hi - (ci$estimate + 1.96 * ci$boot_sd)) < 1e-9), "\n")
for (p in c("gse141221_adipose", "gse77962_adipose")) { tg <- sub("gse", "", sub("_adipose", "", p)); E <- D$B[[paste0(tg, "_end_all3")]][U$B, ]; St <- D$B[[paste0(tg, "_stable")]][U$B, ]; n <- ncol(E)
  z <- replicate(200, { dr <- sample(n, replace = TRUE); uq <- sample(unique(dr)); half <- uq[seq_len(length(uq) %/% 2)]; a <- dr[dr %in% half]; b <- dr[!dr %in% half]; sa <- fs(E[, a]); ee <- ag(sa, fs(E[, b])); es <- ag(sa, fs(St[, b])); disc <- sa$q < .05; sg <- sign(sa$d[disc])
    c(rho_end_end = ee[["rho"]], rho_end_stable = es[["rho"]], same_sign_end_end = ee[["same_sign"]], same_sign_end_stable = es[["same_sign"]], retained = if (any(disc)) sum(sg * rowMeans(St[, b])[disc]) / sum(sg * rowMeans(E[, b])[disc]) else NA) })
  f <- ci[ci$panel == p, ]; print(data.frame(panel = p, statistic = f$statistic, boot_sd_file = round(f$boot_sd, 3), boot_sd_mine = round(apply(z, 1, sd, na.rm = TRUE)[f$statistic], 3), boot_mean_file = round(f$boot_mean, 3), boot_mean_mine = round(rowMeans(z, na.rm = TRUE)[f$statistic], 3)), row.names = FALSE) }
cat("  intervals in the file that leave the possible range (same_sign hi > 1):", sum(grepl("same_sign", ci$statistic) & ci$hi > 1), "of", sum(grepl("same_sign", ci$statistic)), "\n")
