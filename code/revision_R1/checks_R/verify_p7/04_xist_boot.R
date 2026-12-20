V12 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12"
source(file.path(V12, "00_common.R")); P7 <- file.path(A04, "verify_p7"); set.seed(7073)
res <- readRDS(file.path(V12, "genes_all.rds")); X <- readRDS(file.path(P7, "contrasts.rds")); U5 <- X$U5
fs <- function(D) { n <- ncol(D); m <- rowMeans(D); v <- (rowSums(D^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); d <- ifelse(sd > 1e-12, m / sd, 0); list(m = m, d = d, p = 2 * pt(-abs(d) * sqrt(n), n - 1), n = n) }
sp <- function(x, y) cor(x, y, method = "spearman")
E1 <- res$GSE141221$loose; u <- readRDS(file.path(P7, "meta141221.rds"))$u
yg <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"), rownames(E1)); cat("Y genes available:", yg, "\n")
u$xist <- E1["XIST", u$col]; u$y <- colMeans(E1[yg, u$col, drop = FALSE]); u$sexcall <- ifelse(u$xist - u$y > 0, "F", "M"); u$dig <- sub(".*-", "", u$individual)
cat("all 997 samples: expression sex call vs ID last digit\n"); print(table(call = u$sexcall, id_digit = u$dig))
bad <- tapply(u$sexcall, u$individual, function(x) length(unique(x)) > 1); bad <- names(bad)[bad]
cat("participants whose samples disagree in expression sex:", length(bad), "\n"); z <- u[u$individual %in% bad, c("individual", "cid", "col", "xist", "y", "sexcall")]; z <- z[order(z$individual, z$cid), ]; z$xist <- round(z$xist, 2); z$y <- round(z$y, 2); print(z, row.names = FALSE)
cat("of these, in the three-visit set:", sum(bad %in% X$a3), " in the other baseline+end pairs:", sum(bad %in% X$rest), "\n")
amb <- u[abs(u$xist - u$y) < 2, ]; cat("samples with ambiguous call (|XIST - Y| < 2 log2):", nrow(amb), "\n")
# effect of removing them on the headline numbers
key <- function(ids, cid) u$col[match(paste(ids, cid), paste(u$individual, u$cid))]; Em <- res$GSE141221$mean; ok <- setdiff(X$a3, bad)
De <- (Em[, key(ok, "CID2")] - Em[, key(ok, "CID1")])[U5, ]; Dt <- (Em[, key(ok, "CID3")] - Em[, key(ok, "CID1")])[U5, ]
d2 <- fs(X$C[["199063_2y"]][U5, ])$d; cat("after dropping them (n =", length(ok), "): rho(end,2y)", sp(fs(De)$d, d2), " rho(third,2y)", sp(fs(Dt)$d, d2), "\n")

cat("\n== item 5: bootstrap SD with replication-only resampling vs both cohorts resampled (five primary baseline->end contrasts, my U5, B=200)\n")
pr1 <- readRDS(file.path(V12, "pairs_GSE141221.rds")); pr7 <- readRDS(file.path(V12, "pairs_GSE77962.rds"))
P <- list("84046" = X$C[["84046_end"]][U5, ], "141221" = (Em[, pr1$post] - Em[, pr1$pre])[U5, ], "43471" = X$C[["43471_end"]][U5, ], "77962" = (res$GSE77962$mean[, pr7$post] - res$GSE77962$mean[, pr7$pre])[U5, ], "199063" = X$C[["199063_2y"]][U5, ])
cat("n:", sapply(P, ncol), "\n")
st <- function(a, b) { dsc <- p.adjust(a$p, "BH") < .05; c(rho = sp(a$d, b$d), ss = if (any(dsc)) mean(sign(a$d[dsc]) == sign(b$d[dsc])) else NA, k = sum(dsc)) }
out <- NULL; B <- 200
for (a in names(P)) { sa <- fs(P[[a]]); for (b in names(P)) if (a != b) { est <- st(sa, fs(P[[b]]))
  r1 <- replicate(B, st(sa, fs(P[[b]][, sample(ncol(P[[b]]), replace = TRUE)])))
  r2 <- replicate(B, st(fs(P[[a]][, sample(ncol(P[[a]]), replace = TRUE)]), fs(P[[b]][, sample(ncol(P[[b]]), replace = TRUE)])))
  out <- rbind(out, data.frame(disc = a, rep = b, k = est[["k"]], rho = est[["rho"]], sd_rho_rep = sd(r1["rho", ]), sd_rho_both = sd(r2["rho", ]), shift_rho_rep = mean(r1["rho", ]) - est[["rho"]],
        ss = est[["ss"]], sd_ss_rep = sd(r1["ss", ], na.rm = TRUE), sd_ss_both = sd(r2["ss", ], na.rm = TRUE), ss_hi_rep = est[["ss"]] + 1.96 * sd(r1["ss", ], na.rm = TRUE), k_both_lo = quantile(r2["k", ], .025)[[1]], k_both_hi = quantile(r2["k", ], .975)[[1]])) } }
out[, -(1:3)] <- round(out[, -(1:3)], 3); print(out, row.names = FALSE); write.table(out, file.path(P7, "mine_item5_boot.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("median ratio sd_both/sd_rep: rho", median(out$sd_rho_both / out$sd_rho_rep), " same-sign", median(out$sd_ss_both / out$sd_ss_rep, na.rm = TRUE), "\n")
