source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c10/00_lib.R")
DB <- readRDS(file.path(V, "DB_c10.rds")); uni <- read.delim(file.path(A04, "p12_universe.txt"), stringsAsFactors = FALSE)$gene; L <- function(k) DB[[k]][uni, ]
set.seed(910002); B <- 600; f7 <- read.delim(file.path(A04, "p7_diff.tsv")); byp <- list("2y" = L("199063_2y"), "5y" = L("199063_5y")); res <- NULL
for (p in c("141221", "77962")) { E <- L(paste0(p, "_end_all3")); S <- L(paste0(p, "_stable")); stopifnot(identical(colnames(E), colnames(S))); n <- ncol(E)
  for (h in names(byp)) { Y <- byp[[h]]; dy <- dst(Y); est <- sp(dst(S), dy) - sp(dst(E), dy)
    dr <- t(replicate(B, { a <- sample(n, n, TRUE); b <- sample(ncol(Y), ncol(Y), TRUE); db <- dst(Y[, b]); a2 <- sample(n, n, TRUE)
       re <- sp(dst(E[, a]), db); rs <- sp(dst(S[, a]), db)
       c(paired = rs - re, unpaired = sp(dst(S[, a2]), db) - re, diet_only = sp(dst(S[, a]), dy) - sp(dst(E[, a]), dy), re = re, rs = rs) }))
    fr <- f7[f7$cohort == paste0("gse", p, "_adipose") & f7$bypass == h, ]; sdm <- sd(dr[, "paired"]); se_sd <- sdm / sqrt(2 * (B - 1)); se_f <- fr$boot_sd / sqrt(2 * 999)
    res <- rbind(res, data.frame(cohort = p, bypass = h, est = est, sd_file = fr$boot_sd, sd_mine = sdm, ratio = sdm / fr$boot_sd, z_sd = (sdm - fr$boot_sd) / sqrt(se_sd^2 + se_f^2), boot_shift = mean(dr[, "paired"]) - est,
      pct_lo = quantile(dr[, "paired"], .025), pct_hi = quantile(dr[, "paired"], .975), share_above0 = mean(dr[, "paired"] > 0), file_share_above0 = fr$share_draws_delta_above_0,
      sd_unpaired = sd(dr[, "unpaired"]), sd_diet_only = sd(dr[, "diet_only"]), cor_re_rs = cor(dr[, "re"], dr[, "rs"]), row.names = NULL)); cat(p, h, "done\n") } }
options(width = 250); print(format(res, digits = 4), row.names = FALSE); write.table(res, file.path(V, "cmp_p7_diff_boot.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
## p12b
A1 <- L("77962_end_LCD"); A2 <- L("77962_end_VLCD"); Y <- byp[["2y"]]; stopifnot(length(intersect(colnames(A1), colnames(A2))) == 0); fb <- read.delim(file.path(A04, "p12b_arms_vs_bypass.tsv"))
dr <- t(replicate(B, { db <- dst(Y[, sample(ncol(Y), ncol(Y), TRUE)]); x1 <- sp(dst(A1[, sample(24, 24, TRUE)]), db); x2 <- sp(dst(A2[, sample(24, 24, TRUE)]), db); c(x1, x2, x1 - x2) }))
sdm <- apply(dr, 2, sd); sdf <- (fb$hi[1:3] - fb$lo[1:3]) / (2 * 1.96); est <- fb$rho_with_bypass_2y[1:3]
print(data.frame(row = fb$arm[1:3], est = est, sd_file = sdf, sd_mine = sdm, ratio = sdm / sdf, z_sd = (sdm - sdf) / sqrt(sdm^2 / (2 * (B - 1)) + sdf^2 / (2 * 999)), boot_shift = colMeans(dr) - est, pct_lo = apply(dr, 2, quantile, .025), pct_hi = apply(dr, 2, quantile, .975), share_above0 = colMeans(dr > 0)), digits = 4)
# permutation test of the arm difference (arm labels shuffled among the 48 participants; bypass fixed): is 0.156 unusual?
AA <- cbind(A1, A2); dy <- dst(Y); obs <- sp(dst(A1), dy) - sp(dst(A2), dy); pm <- replicate(1000, { i <- sample(48); sp(dst(AA[, i[1:24]]), dy) - sp(dst(AA[, i[25:48]]), dy) })
cat(sprintf("p12b permutation (1000 label shuffles, bypass fixed): observed %.3f ; permutation SD %.3f ; two-sided p %.3f\n", obs, sd(pm), mean(abs(pm) >= abs(obs))))
# arm composition among all-three people and the number of genes each arm detects
for (k in c("77962_end_LCD", "77962_end_VLCD")) { s <- ps(L(k)); cat(k, "n", s$n, " genes FDR<.05 in P12 universe:", sum(s$q < .05), " median |d|", round(median(abs(s$d)), 3), "\n") }
