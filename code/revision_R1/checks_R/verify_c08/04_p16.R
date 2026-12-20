# verify_c08 task 3 (P16). (a) universe U and reference distributions E and S, own draws; comparison with
# p16_step1.json. (b) rho_obs under each reading -> written ONLY to p16_rho_obs_SEALED.tsv. This script prints
# NOTHING that depends on the GSE70529 response (no rho_obs, no percentile, no category).
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c08"); set.seed(161616); options(width = 220)
D <- readRDS(file.path(V, "contrasts_c08.rds"))$D; z <- readRDS(file.path(V, "gse70529_raw.rds")); X <- z$X; meta <- z$meta; sym <- z$sym
canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s); single <- function(s) !is.na(s) & s != "" & !grepl("///", s, fixed = TRUE)
base <- meta$gsm[meta$letter == "A"]; stopifnot(length(base) == 9)
okB <- canon(sym) & single(sym); eB <- X[okB, ]; sB <- sym[okB]; o <- order(-rowMeans(eB[, base])); eB <- eB[o, ]; sB <- sB[o]; k <- !duplicated(sB); GB <- eB[k, ]; rownames(GB) <- sB[k]
okA <- single(sym); GA <- rowsum(X[okA, ], sym[okA]); GA <- GA / as.vector(table(sym[okA])[rownames(GA)])
cat("GSE70529 genes: rule B", nrow(GB), "(builder log: 18630)  rule A", nrow(GA), "\n")
P <- sort(unique(meta$participant)); pre <- meta$gsm[match(paste(P, "A"), paste(meta$participant, meta$letter))]; post <- meta$gsm[match(paste(P, "D"), paste(meta$participant, meta$letter))]; stopifnot(!anyNA(c(pre, post)))
cl <- read.delim(file.path(A04, "effects", "gse70529_adipose__baseline_to_end.pairs.tsv"), colClasses = "character")
cat("GSE70529 pair list (A -> D) identical to effects file:", identical(paste(P, pre, post), paste(cl$participant, cl$pre, cl$post)), " n", nrow(cl), "\n")
file_uni <- readLines(file.path(A04, "p12_universe.txt"))[-1]
five <- c("84046_end", "141221_end", "43471_end", "77962_end", "199063_2y")
U12 <- list(B = sort(Reduce(intersect, lapply(D$B[five], rownames))), A = sort(Reduce(intersect, lapply(D$A[five], rownames))))
stopifnot(setequal(U12$B, file_uni))
U <- list(B = intersect(U12$B, rownames(GB)), A = intersect(U12$A, rownames(GA)))
js <- jsonlite::fromJSON(file.path(A04, "p16_step1.json"))
cat("U: rule B", length(U$B), " (json universe_U", js$universe_U, "; P12 universe", length(U12$B), "; not measured in GSE70529", length(U12$B) - length(U$B), ")   rule A", length(U$A), "of", length(U12$A), "\n")
cat("bypass n: 2y", ncol(D$B[["199063_2y"]]), " 5y", ncol(D$B[["199063_5y"]]), " | GSE77962 all-three n", ncol(D$B[["77962_end_all3"]]), " same people E and S:", identical(colnames(D$B[["77962_end_all3"]]), colnames(D$B[["77962_stable"]])), "\n")

st <- function(M) { n <- ncol(M); m <- rowMeans(M); v <- (rowSums(M^2) - n * m^2) / (n - 1); sd <- sqrt(pmax(v, 0)); list(d = ifelse(sd > 1e-12, m / sd, 0), m = m) }
# readings: <statistic of the diet side>_<statistic of the bypass side>, d = standardized change (mean/SD), m = mean log2 change
READ <- list(c("B", "d", "d"), c("B", "m", "m"), c("B", "m", "d"), c("A", "d", "d"), c("A", "m", "m")); rname <- function(r) sprintf("rule%s: diet %s vs bypass %s", r[1], c(d = "standardized change", m = "mean change")[r[2]], c(d = "standardized change", m = "mean change")[r[3]])
ref <- list(); sealed <- NULL
for (r in READ) { g <- r[1]; u <- U[[g]]
  E <- D[[g]][["77962_end_all3"]][u, ]; S <- D[[g]][["77962_stable"]][u, ]; byp <- list("2y" = rank(st(D[[g]][["199063_2y"]][u, ])[[r[3]]]), "5y" = rank(st(D[[g]][["199063_5y"]][u, ])[[r[3]]]))
  G <- if (g == "B") GB else GA; obsM <- G[u, post] - G[u, pre]; colnames(obsM) <- P
  for (K in c(9, 8)) { set.seed(161616 + K)   # same people across readings at a given K
    dr <- t(replicate(1000, { idx <- sample(46, K); e <- rank(st(E[, idx])[[r[2]]]); s <- rank(st(S[, idx])[[r[2]]]); c(E_2y = cor(e, byp[["2y"]]), S_2y = cor(s, byp[["2y"]]), E_5y = cor(e, byp[["5y"]]), S_5y = cor(s, byp[["5y"]])) }))
    ref[[paste(rname(r), K)]] <- dr
    sets <- if (K == 9) list("all 9" = P) else list("8 pairs, minus PWL140 (code-side flag only; NOT failed in my task 1)" = setdiff(P, "PWL140"))
    for (sn in names(sets)) for (h in c("2y", "5y")) { ro <- cor(rank(st(obsM[, sets[[sn]]])[[r[2]]]), byp[[h]])
      sealed <- rbind(sealed, data.frame(reading = rname(r), set = sn, horizon = h, rho_obs = ro, percentile_in_E = 100 * mean(dr[, paste0("E_", h)] <= ro), percentile_in_S = 100 * mean(dr[, paste0("S_", h)] <= ro),
                                         E_p95 = quantile(dr[, paste0("E_", h)], .95), S_p5 = quantile(dr[, paste0("S_", h)], .05), reference_k = K, U_genes = length(u), stringsAsFactors = FALSE)) } } }
write.table(sealed, file.path(V, "p16_rho_obs_SEALED.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("SEALED file written:", nrow(sealed), "rows (content not printed)\n")

## ---- reference: comparison with p16_step1.json and across readings (does not involve GSE70529 responses)
qs <- c(2.5, 5, 50, 95, 97.5); tab <- NULL
for (nm in names(ref)) for (h in c("2y", "5y")) { dr <- ref[[nm]]; e <- dr[, paste0("E_", h)]; s <- dr[, paste0("S_", h)]
  tab <- rbind(tab, data.frame(reading_k = nm, horizon = h, t(setNames(quantile(e, qs / 100), paste0("E_p", qs))), t(setNames(quantile(s, qs / 100), paste0("S_p", qs))), E95_above_S5 = quantile(e, .95) > quantile(s, .05),
                               share_S_above_E = mean(s > e), share_S_le_E95 = mean(s <= quantile(e, .95)), share_E_ge_S5 = mean(e >= quantile(s, .05)), check.names = FALSE)) }
num <- sapply(tab, is.numeric); tabr <- tab; tabr[num] <- round(tab[num], 3); rownames(tabr) <- NULL; print(tabr); write.table(tabr, file.path(V, "p16_reference_mine.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n== json (analyst) vs mine, reading 'ruleB: standardized vs standardized', k = 9\n")
for (h in c("2y", "5y")) { mine <- tab[tab$reading_k == paste(rname(READ[[1]]), 9) & tab$horizon == h, ]
  for (c0 in c("E", "S")) { f <- unlist(js$reference[[h]][[c0]])[c("2.5", "5", "50", "95", "97.5")]; m <- unlist(mine[paste0(c0, "_p", qs)]); cat(sprintf("  %s %s  file: %s | mine: %s | max |diff| %.3f\n", h, c0, paste(sprintf("%.3f", f), collapse = " "), paste(sprintf("%.3f", m), collapse = " "), max(abs(f - m)))) }
  cat(sprintf("  %s shares file/mine: S>E same people %.3f/%.3f ; S<=E95 %.3f/%.3f ; E>=S5 %.3f/%.3f\n", h, js$reference[[h]]$share_of_draws_with_S_above_E_same_people, mine$share_S_above_E, js$reference[[h]]$share_of_S_draws_at_or_below_E95, mine$share_S_le_E95, js$reference[[h]]$share_of_E_draws_at_or_above_S5, mine$share_E_ge_S5)) }
# analyst's own 1,000 draws: do the json percentiles follow from p16_reference.tsv, and what is the Monte Carlo error of a percentile?
pr <- read.delim(file.path(A04, "p16_reference.tsv")); cat("\np16_reference.tsv rows", nrow(pr), "; json percentiles reproduce from it (type 7):", all(abs(quantile(pr$E_2y, qs / 100) - unlist(js$reference[["2y"]]$E)[c("2.5", "5", "50", "95", "97.5")]) < 1e-9), all(abs(quantile(pr$S_5y, qs / 100) - unlist(js$reference[["5y"]]$S)[c("2.5", "5", "50", "95", "97.5")]) < 1e-9), "\n")
bse <- function(x, p) sd(replicate(500, quantile(sample(x, replace = TRUE), p))); dr <- ref[[paste(rname(READ[[1]]), 9)]]
cat(sprintf("Monte Carlo SE (resampling my 1,000 draws): E_2y p95 %.3f, S_2y p5 %.3f, medians %.3f / %.3f\n", bse(dr[, "E_2y"], .95), bse(dr[, "S_2y"], .05), bse(dr[, "E_2y"], .5), bse(dr[, "S_2y"], .5)))
cat(sprintf("full-size context (rule B, standardized): E all 46 vs bypass 2y rho %.3f ; S all 46 rho %.3f ; 5y: %.3f / %.3f\n", cor(st(D$B[["77962_end_all3"]][U$B, ])$d, st(D$B[["199063_2y"]][U$B, ])$d, method = "spearman"), cor(st(D$B[["77962_stable"]][U$B, ])$d, st(D$B[["199063_2y"]][U$B, ])$d, method = "spearman"),
            cor(st(D$B[["77962_end_all3"]][U$B, ])$d, st(D$B[["199063_5y"]][U$B, ])$d, method = "spearman"), cor(st(D$B[["77962_stable"]][U$B, ])$d, st(D$B[["199063_5y"]][U$B, ])$d, method = "spearman")))
# distinct subsets: 1,000 draws of 9 from 46 overlap heavily in people -> draws are not independent, fine for a reference, but note the number of distinct 9-sets
cat("mean pairwise overlap of two 9-of-46 draws (expected 81/46):", round(81 / 46, 2), "people\n")
