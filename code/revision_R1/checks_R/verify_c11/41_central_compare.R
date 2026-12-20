# verify_c11 item 4b: compare my streamed CENTRAL stats (all 866,091 rows) with effects_meth/central_rule_f.tsv and central_rule_f.json
suppressMessages(library(data.table)); A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c11")
z <- readRDS(file.path(V, "central_c11.rds")); S <- as.data.table(z$S); cat("rows streamed:", nrow(S), "\n")
S[, ok96 := n96 >= 0.9 * 96]; S[, ok120 := n120 >= 0.9 * 120]; cat("pass filter at 96:", sum(S$ok96), " at 120:", sum(S$ok120), " pass 96 but not 120:", sum(S$ok96 & !S$ok120), "\n")
f <- function(mu, sd, n) { t <- ifelse(sd > 0, mu / (sd / sqrt(n)), 0); 2 * pt(-abs(t), n - 1) }
A <- S[ok96 == TRUE]; A[, p := f(mu96, sd96, n96)]; A[, q := p.adjust(p, "BH")]; cat("MINE rule f: n = 96, CpGs", nrow(A), " FDR<0.05:", sum(A$q < .05), "\n")
B <- S[ok120 == TRUE]; B[, p := f(mu120, sd120, n120)]; B[, q := p.adjust(p, "BH")]; cat("MINE all 120: CpGs", nrow(B), " FDR<0.05:", sum(B$q < .05), "\n")
d96 <- A$mu96 / A$sd96; d120 <- A$mu120 / A$sd120; ok <- is.finite(d96) & is.finite(d120); cat("MINE Spearman d(120) vs d(96):", cor(d120[ok], d96[ok], method = "spearman"), " Pearson:", cor(d120[ok], d96[ok]), " n", sum(ok), "\n")
cl <- fread(file.path(A04, "effects_meth/central_rule_f.tsv")); cat("claimed file rows:", nrow(cl), " same CpG set:", setequal(cl$cpg, A$cpg), "\n"); mm <- match(cl$cpg, A$cpg)
cat("max |diff| mean_change:", max(abs(cl$mean_change - A$mu96[mm])), " sd_change:", max(abs(cl$sd_change - A$sd96[mm])), " n:", max(abs(cl$n - A$n96[mm])), " p (abs):", max(abs(cl$p - A$p[mm])), " q:", max(abs(cl$q - A$q[mm])), " ; rows with FDR call differing:", sum((cl$q < .05) != (A$q[mm] < .05)), "\n")
print(jsonlite::fromJSON(file.path(A04, "central_rule_f.json")))
old <- fread(file.path(A04, "effects_meth/central.tsv"), select = c("cpg", "mean_change", "sd_change", "n", "q")); mo <- match(old$cpg, B$cpg); cat("central.tsv rows:", nrow(old), " FDR<0.05:", sum(old$q < .05), " max |diff| mean vs mine:", max(abs(old$mean_change - B$mu120[mo])), " n:", max(abs(old$n - B$n120[mo])), "\n")
# sign agreement and what the removed 24 look like on their own
sig120 <- B$q < .05; a2 <- A[match(B$cpg[sig120], cpg)]; cat("of the", sum(sig120), "CpGs FDR<0.05 at 120: same sign at 96:", mean(sign(a2$mu96) == sign(B$mu120[sig120]), na.rm = TRUE), " still FDR<0.05 at 96:", mean(a2$q < .05, na.rm = TRUE), "\n")
cat("expected count loss from n alone: median |t| ratio sqrt(96/120) =", sqrt(96 / 120), " ; observed median |t96|/|t120| among the 120-FDR set:", median(abs(a2$mu96 / a2$sd96 * sqrt(a2$n96)) / abs(B$mu120[sig120] / B$sd120[sig120] * sqrt(B$n120[sig120])), na.rm = TRUE), "\n")
# removed-24 mean change, derived: mu24 = (n120*mu120 - n96*mu96)/(n120-n96) for complete rows
C <- S[n120 == 120 & n96 == 96]; mu24 <- (120 * C$mu120 - 96 * C$mu96) / 24; cat("complete rows:", nrow(C), " Spearman mean change removed-24 vs kept-96:", cor(mu24, C$mu96, method = "spearman"), "\n")
cat("note: the 0.946 correlation is between overlapping samples (96 of the 120 are common): expected high by construction. Random removal of 24 gives about sqrt(96/120) =", sqrt(.8), "under pure noise.\n")
set.seed(4); i <- sample(nrow(A), 1e5); cat("random 100,000 subset Spearman:", cor(d120[i], d96[i], method = "spearman", use = "complete"), "\n")
