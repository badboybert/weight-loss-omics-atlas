# Step-2 verifier, items 1b and 1c: recompute P12 / P7 numbers from my own change matrices and compare with
# p12_v2.tsv, p7_within.tsv, p7_between.tsv. The analyst's files are read ONLY for the comparison columns.
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; OUT <- file.path(A04, "verify_step2"); set.seed(90210)
X <- readRDS(file.path(OUT, "contrasts_step2.rds")); D <- X$D
fs <- function(M) { n <- ncol(M); m <- rowMeans(M); v <- (rowSums(M^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); d <- ifelse(sd > 1e-12, m / sd, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(m = m, d = d, p = p, q = p.adjust(p, "BH"), n = n) }
ag <- function(a, b) { disc <- a$q < .05; k <- sum(disc); c(rho = cor(a$d, b$d, method = "spearman"), k = k, same_sign = if (k) mean(sign(a$d[disc]) == sign(b$d[disc])) else NA, same_sig = if (k) mean(sign(a$d[disc]) == sign(b$d[disc]) & b$p[disc] < .05) else NA) }
uniA <- function(nms) Reduce(intersect, lapply(D$A[nms], rownames))
file_uni <- readLines(file.path(A04, "p12_universe.txt"))[-1]; cat("analyst universe file genes:", length(file_uni), "\n")
five <- function(tag) c(gse84046_adipose = "84046_end", gse141221_adipose = paste0("141221_end_", tag), gse43471_adipose = "43471_end", gse77962_adipose = "77962_end", gse199063_adipose = "199063_2y")

## ---------- P12
p12 <- read.delim(file.path(A04, "p12_v2.tsv"), stringsAsFactors = FALSE); stopifnot(nrow(p12) == 20)
run12 <- function(rule, tag) { nm <- five(tag); U <- Reduce(intersect, lapply(D[[rule]][nm], rownames)); if (rule == "B") { cat("rule B 5-way universe:", length(U), " in analyst file:", sum(U %in% file_uni), " analyst-only:", sum(!file_uni %in% U), "\n"); U <- intersect(U, file_uni) }
  S <- lapply(nm, function(k) fs(D[[rule]][[k]][U, ])); names(S) <- names(nm); o <- NULL
  for (a in names(nm)) for (b in names(nm)) if (a != b) o <- rbind(o, data.frame(discovery = a, replication = b, t(ag(S[[a]], S[[b]])), n_genes = length(U)))
  o }
r <- list(B9 = run12("B", "nine"), A9 = run12("A", "nine"), B11 = run12("B", "eleven"))
names(r$B9)[names(r$B9) == "k"] <- "k_B9"
cmp <- merge(p12[, c("discovery", "replication", "n_disc", "n_rep", "k_disc_fdr05", "rho", "same_sign", "same_sig")], r$B9, by = c("discovery", "replication"), suffixes = c("_file", "_B9"))
cmp <- merge(cmp, setNames(r$A9[, 1:5], c("discovery", "replication", "rho_A9", "k_A9", "same_sign_A9")), by = c("discovery", "replication"))
cmp <- merge(cmp, setNames(r$B11[, 1:5], c("discovery", "replication", "rho_B11", "k_B11", "same_sign_B11")), by = c("discovery", "replication"))
cmp$d_rho_B9 <- cmp$rho_B9 - cmp$rho_file; cmp$d_ss_B9 <- cmp$same_sign_B9 - cmp$same_sign_file; cmp$d_rho_A9 <- cmp$rho_A9 - cmp$rho_file; cmp$d_ss_A9 <- cmp$same_sign_A9 - cmp$same_sign_file
cmp$d_rho_11 <- cmp$rho_B11 - cmp$rho_B9; cmp$d_ss_11 <- cmp$same_sign_B11 - cmp$same_sign_B9
num <- sapply(cmp, is.numeric); cmp[num] <- round(cmp[num], 3)
cat("\n== P12: file vs mine. B9 = analyst's rule re-implemented, nine excluded; A9 = my gene rule; B11 = eleven excluded\n")
print(cmp[, c("discovery", "replication", "k_disc_fdr05", "k_B9", "k_A9", "rho_file", "rho_B9", "rho_A9", "same_sign_file", "same_sign_B9", "same_sign_A9", "same_sig_file", "same_sig_B9")], row.names = FALSE)
cat("max |diff| vs file  rule B: rho", max(abs(cmp$d_rho_B9)), " same-sign", max(abs(cmp$d_ss_B9)), " same-sig", max(abs(cmp$same_sig_B9 - cmp$same_sig_file)), " k", max(abs(cmp$k_B9 - cmp$k_disc_fdr05)), "\n")
cat("max |diff| vs file  rule A: rho", max(abs(cmp$d_rho_A9)), " same-sign", max(abs(cmp$d_ss_A9)), "\n"); cat("rule-A differences > 0.03:\n"); print(cmp[abs(cmp$d_rho_A9) > .03 | abs(cmp$d_ss_A9) > .03, c("discovery", "replication", "rho_file", "rho_A9", "same_sign_file", "same_sign_A9", "k_disc_fdr05", "k_A9")], row.names = FALSE)
cat("effect of dropping 4-066-1 and 6-099-2 as well (B11 - B9): max |d rho|", max(abs(cmp$d_rho_11)), " max |d same-sign|", max(abs(cmp$d_ss_11)), "\n")
write.table(cmp, file.path(OUT, "cmp_p12.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- 1c: bootstrap SD, participants of BOTH cohorts resampled, B = 300, all 20 pairs (rule B, nine)
nm <- five("nine"); U <- intersect(Reduce(intersect, lapply(D$B[nm], rownames)), file_uni); MB <- lapply(nm, function(k) D$B[[k]][U, ]); names(MB) <- names(nm); Bn <- 300; bo <- NULL
for (i in seq_len(nrow(p12))) { a <- p12$discovery[i]; b <- p12$replication[i]
  dr <- replicate(Bn, { sa <- fs(MB[[a]][, sample(ncol(MB[[a]]), replace = TRUE)]); sb <- fs(MB[[b]][, sample(ncol(MB[[b]]), replace = TRUE)]); ag(sa, sb)[c("rho", "same_sign")] })
  bo <- rbind(bo, data.frame(discovery = a, replication = b, sd_rho_file = (p12$rho_hi[i] - p12$rho_lo[i]) / 3.92, sd_rho_mine = sd(dr["rho", ]), shift_rho_file = p12$rho_boot_shift[i], shift_rho_mine = mean(dr["rho", ]) - p12$rho[i],
        ss_clipped = p12$same_sign_hi[i] >= 1 | p12$same_sign_lo[i] <= 0, sd_ss_file = (p12$same_sign_hi[i] - p12$same_sign_lo[i]) / 3.92, sd_ss_mine = sd(dr["same_sign", ], na.rm = TRUE))); cat("boot", i, "\n") }
bo$ratio_rho <- bo$sd_rho_mine / bo$sd_rho_file; bo$ratio_ss <- ifelse(bo$ss_clipped, NA, bo$sd_ss_mine / bo$sd_ss_file); num <- sapply(bo, is.numeric); bo[num] <- round(bo[num], 3)
cat("\n== 1c: bootstrap SD (both cohorts resampled, B=300) vs half-width/1.96 implied by p12_v2.tsv\n"); print(bo, row.names = FALSE)
cat("ratio mine/file rho: range", range(bo$ratio_rho), " median", median(bo$ratio_rho), "; same-sign (unclipped only, n=", sum(!bo$ss_clipped), "): range", range(bo$ratio_ss, na.rm = TRUE), "\n")
write.table(bo, file.path(OUT, "cmp_boot.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- P7 within (S = 200 random disjoint halves)
pw <- read.delim(file.path(A04, "p7_within.tsv"), stringsAsFactors = FALSE)
within <- function(rule, E, St, R, U) { E <- D[[rule]][[E]][U, ]; St <- D[[rule]][[St]][U, ]; R <- D[[rule]][[R]][U, ]; stopifnot(identical(colnames(E), colnames(St)), identical(colnames(E), colnames(R))); n <- ncol(E)
  z <- replicate(200, { pm <- sample(n); a <- pm[seq_len(n %/% 2)]; b <- pm[-seq_len(n %/% 2)]; sa <- fs(E[, a]); ee <- ag(sa, fs(E[, b])); es <- ag(sa, fs(St[, b])); disc <- sa$q < .05; sg <- sign(sa$d[disc])
    c(rho_end_end = ee[["rho"]], rho_end_stable = es[["rho"]], rho_end_rebound = cor(sa$d, fs(R[, b])$d, method = "spearman"), k_disc = ee[["k"]], same_sign_end_end = ee[["same_sign"]], same_sign_end_stable = es[["same_sign"]],
      same_sig_end_end = ee[["same_sig"]], same_sig_end_stable = es[["same_sig"]], retained = sum(sg * rowMeans(St[, b])[disc]) / sum(sg * rowMeans(E[, b])[disc])) })
  c(apply(z, 1, median, na.rm = TRUE), full_sample_fdr05_end = sum(fs(E)$q < .05), full_sample_fdr05_stable = sum(fs(St)$q < .05), full_sample_fdr05_rebound = sum(fs(R)$q < .05), n = n) }
UB <- function(tag) intersect(Reduce(intersect, lapply(D$B[five(tag)], rownames)), file_uni); UA <- function(tag) uniA(five(tag))
W <- list("gse141221_adipose|B9" = within("B", "141221_end_all3_nine", "141221_stable_nine", "141221_rebound_nine", UB("nine")), "gse141221_adipose|A9" = within("A", "141221_end_all3_nine", "141221_stable_nine", "141221_rebound_nine", UA("nine")),
          "gse141221_adipose|B11" = within("B", "141221_end_all3_eleven", "141221_stable_eleven", "141221_rebound_eleven", UB("eleven")),
          "gse77962_adipose|B9" = within("B", "77962_end_all3", "77962_stable", "77962_rebound", UB("nine")), "gse77962_adipose|A9" = within("A", "77962_end_all3", "77962_stable", "77962_rebound", UA("nine")))
cat("\n== P7 within: file median vs my median over 200 splits\n")
for (p in c("gse141221_adipose", "gse77962_adipose")) { f <- pw[pw$panel == p, ]; t <- data.frame(statistic = f$statistic, file = f$median, file_lo = f$lo, file_hi = f$hi); for (k in grep(p, names(W), value = TRUE)) t[[sub(".*\\|", "", k)]] <- W[[k]][t$statistic]
  t$diff_B9 <- t$B9 - t$file; num <- sapply(t, is.numeric); t[num] <- round(t[num], 3); cat(p, " n file:", f$n[1], " n mine:", W[[paste0(p, "|B9")]][["n"]], "\n"); print(t, row.names = FALSE) }
saveRDS(W, file.path(OUT, "p7_within_mine.rds"))

## ---------- P7 between
pb <- read.delim(file.path(A04, "p7_between.tsv"), stringsAsFactors = FALSE)
key <- function(tag) c("gse141221_adipose|baseline_to_end_all3" = paste0("141221_end_all3_", tag), "gse141221_adipose|baseline_to_stable" = paste0("141221_stable_", tag), "gse77962_adipose|baseline_to_end_all3" = "77962_end_all3", "gse77962_adipose|baseline_to_stable" = "77962_stable",
         "gse84046_adipose|baseline_to_end" = "84046_end", "gse43471_adipose|baseline_to_end" = "43471_end", "gse199063_adipose|baseline_to_end" = "199063_2y", "gse199063_adipose|baseline_to_year5" = "199063_5y")
btw <- function(rule, tag, U) { k <- key(tag); S <- lapply(k, function(x) fs(D[[rule]][[x]][U, ])); t(sapply(seq_len(nrow(pb)), function(i) ag(S[[paste(pb$discovery[i], pb$disc_contrast[i], sep = "|")]], S[[paste(pb$replication[i], pb$rep_contrast[i], sep = "|")]]))) }
b9 <- btw("B", "nine", UB("nine")); a9 <- btw("A", "nine", UA("nine")); b11 <- btw("B", "eleven", UB("eleven"))
cb <- data.frame(pb[, c("discovery", "disc_contrast", "replication", "rep_contrast", "k_disc_fdr05", "rho", "same_sign")], k_B9 = b9[, "k"], rho_B9 = b9[, "rho"], ss_B9 = b9[, "same_sign"], rho_A9 = a9[, "rho"], ss_A9 = a9[, "same_sign"], rho_B11 = b11[, "rho"], ss_B11 = b11[, "same_sign"])
num <- sapply(cb, is.numeric); cb[num] <- round(cb[num], 3); write.table(cb, file.path(OUT, "cmp_p7_between.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n== P7 between (", nrow(cb), "ordered pairs): max |diff| vs file  rule B: rho", max(abs(cb$rho_B9 - cb$rho)), " same-sign", max(abs(cb$ss_B9 - cb$same_sign), na.rm = TRUE), " k", max(abs(cb$k_B9 - cb$k_disc_fdr05)),
    " | rule A: rho", max(abs(cb$rho_A9 - cb$rho)), " same-sign", max(abs(cb$ss_A9 - cb$same_sign), na.rm = TRUE), " | eleven vs nine: rho", max(abs(cb$rho_B11 - cb$rho_B9)), " same-sign", max(abs(cb$ss_B11 - cb$ss_B9), na.rm = TRUE), "\n")
cat("rows with rule-A difference > 0.03:", sum(abs(cb$rho_A9 - cb$rho) > .03 | abs(cb$ss_A9 - cb$same_sign) > .03), "of", nrow(cb), "\n"); print(cb[abs(cb$rho_A9 - cb$rho) > .03 | abs(cb$ss_A9 - cb$same_sign) > .03, ], row.names = FALSE)
cat("\nsample rows:\n"); print(cb[c(1, 2, 6, 7, 12, 20, 30, 45, 52), ], row.names = FALSE)
## bootstrap check on 4 p7_between rows as well (B=200)
for (i in c(1, 2, 6, 7)) { a <- D$B[[key("nine")[paste(pb$discovery[i], pb$disc_contrast[i], sep = "|")]]][UB("nine"), ]; b <- D$B[[key("nine")[paste(pb$replication[i], pb$rep_contrast[i], sep = "|")]]][UB("nine"), ]
  dr <- replicate(200, ag(fs(a[, sample(ncol(a), replace = TRUE)]), fs(b[, sample(ncol(b), replace = TRUE)]))[c("rho", "same_sign")])
  cat(sprintf("p7_between row %d (%s %s -> %s %s): SD rho file %.3f mine %.3f ; SD same-sign file %.3f mine %.3f\n", i, pb$discovery[i], pb$disc_contrast[i], pb$replication[i], pb$rep_contrast[i], (pb$rho_hi[i] - pb$rho_lo[i]) / 3.92, sd(dr["rho", ]), (pb$same_sign_hi[i] - pb$same_sign_lo[i]) / 3.92, sd(dr["same_sign", ]))) }
