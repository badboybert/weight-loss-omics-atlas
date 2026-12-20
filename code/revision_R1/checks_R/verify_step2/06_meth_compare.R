# Step-2 verifier, item 3: compare my methylation pair lists / per-CpG mean change with panels_meth/*.pairs.tsv and
# effects_meth/*.tsv; identity of pairs from genotype-like probes; DRIFT2 replicates; CENTRAL x DIRECT-PLUS overlap.
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; OUT <- file.path(A04, "verify_step2")
idcor <- function(G) { G <- G[stats::complete.cases(G) & apply(G, 1, sd) > 0, , drop = FALSE]; cor(G - rowMeans(G)) }
R <- list()
for (panel in c("directplus", "central", "leipzig", "drift2")) {
  cat("\n################", panel, "\n"); x <- readRDS(file.path(OUT, paste0("meth_", panel, ".rds"))); R[[panel]] <- x; S <- x$S; P <- x$pairs
  cl <- read.delim(file.path(A04, "panels_meth", paste0(panel, ".pairs.tsv")), colClasses = "character", stringsAsFactors = FALSE); stopifnot(nrow(cl) > 0)
  a <- paste(P$participant, P$pre, P$post, P$arm); b <- paste(cl$participant, cl$pre, cl$post, cl$arm)
  cat(sprintf("pairs: mine %d [%s] | analyst %d [%s] | identical (participant, pre, post, arm): %s\n", nrow(P), paste(names(table(P$arm)), table(P$arm), collapse = ", "), nrow(cl), paste(names(table(cl$arm)), table(cl$arm), collapse = ", "), setequal(a, b)))
  if (!setequal(a, b)) { cat(" only mine:", head(setdiff(a, b), 6), "\n only analyst:", head(setdiff(b, a), 6), "\n") }
  eff <- read.delim(file.path(A04, "effects_meth", paste0(panel, ".tsv")), stringsAsFactors = FALSE); stopifnot(nrow(eff) > 100000)
  keep <- S$n >= 0.9 * nrow(P); cat("CpGs: rows in matrix", nrow(S), " | mine with n >= 90% of pairs", sum(keep), " | analyst table", nrow(eff), " | same CpG set:", setequal(S$cpg[keep], eff$cpg), "\n")
  i <- match(eff$cpg, S$cpg); stopifnot(!anyNA(i))
  cat(sprintf("mean change (post - pre): Pearson r %.8f | Spearman %.8f | largest |difference| %.3g | sign agreement %.6f | n per CpG identical: %s (max |n diff| %d) | sd: largest |difference| %.3g\n",
              cor(S$mean[i], eff$mean_change), cor(S$mean[i], eff$mean_change, method = "spearman"), max(abs(S$mean[i] - eff$mean_change)), mean(sign(S$mean[i]) == sign(eff$mean_change)), all(S$n[i] == eff$n), max(abs(S$n[i] - eff$n)), max(abs(S$sd[i] - eff$sd_change), na.rm = TRUE)))
  cat("n per CpG (analyst table):"); print(table(eff$n)[order(-as.integer(names(table(eff$n))))][1:min(6, length(table(eff$n)))])
  cat(sprintf("scale: mean |mean change| %.5f ; share of CpGs with mean change > 0: %.3f ; base beta range %.3f..%.3f\n", mean(abs(S$mean[i])), mean(S$mean[i] > 0), min(S$base_mean[i], na.rm = TRUE), max(S$base_mean[i], na.rm = TRUE)))
  ## identity
  C <- idcor(x$G); pa <- x$pairs_all; pre1 <- sub(";.*", "", pa$pre); post1 <- sub(";.*", "", pa$post); r <- C[cbind(pre1, post1)]; names(r) <- pa$participant
  dC <- C; diag(dC) <- NA
  cat(sprintf("identity (%d genotype-like probes): pre-post r over ALL %d labelled pairs: median %.3f, min %.3f ; pairs with r < 0.8: %s\n", nrow(x$G), nrow(pa), median(r), min(r), paste(sprintf("%s(%.2f)", names(r)[r < .8], r[r < .8]), collapse = " ")))
  owner <- setNames(rep(pa$participant, 2), c(pre1, post1)); arr <- colnames(C)[colnames(C) %in% names(owner)]; oth <- sapply(arr, function(s) { z <- dC[s, arr]; z[owner[arr] == owner[s]] <- NA; max(z, na.rm = TRUE) })
  cat(sprintf("  highest r of any array with an array of ANOTHER labelled person: %.3f ; arrays with such r > 0.8: %s\n", max(oth), paste(sprintf("%s[%s]~%s", names(oth)[oth > .8], owner[names(oth)[oth > .8]], sapply(names(oth)[oth > .8], function(s) { z <- dC[s, arr]; z[owner[arr] == owner[s]] <- NA; names(which.max(z)) })), collapse = " ")))
  R[[panel]]$C <- C; R[[panel]]$r <- r
}

cat("\n################ DIRECT-PLUS details\n"); x <- R$directplus; pa <- x$pairs_all; C <- x$C
cat("individual 282: pre", pa$pre[pa$participant == "282"], "post", pa$post[pa$participant == "282"], "arm", pa$arm[pa$participant == "282"], " r pre-post", round(x$r["282"], 3), "\n"); z <- C[pa$pre[pa$participant == "282"], ]; z <- sort(z, decreasing = TRUE)[2:4]; cat("  its baseline array best matches:", paste(names(z), round(z, 3)), " -> owners:", paste(sapply(names(z), function(s) pa$participant[pa$pre == s | pa$post == s]), collapse = ","), " arms:", paste(sapply(names(z), function(s) pa$arm[pa$pre == s | pa$post == s]), collapse = ","), "\n")
cat("arms of all 256 pairs:"); print(table(pa$arm)); cat("used: 81 MED + 87 greenMED - individual 282 (greenMED) = ", sum(pa$use), "\n")

cat("\n################ LEIPZIG details\n"); x <- R$leipzig; pa <- x$pairs_all; print(data.frame(pa[, c("participant", "pre", "post", "age_gap", "bmi_pre", "bmi_post", "use")], r_pre_post = round(x$r[pa$participant], 3)), row.names = FALSE)
cl <- read.delim(file.path(A04, "panels_meth/leipzig.pairs.tsv"), colClasses = "character"); cat("individual 8 in the analyst's list: pre", cl$pre[cl$participant == "8"], "post", cl$post[cl$participant == "8"], " ; by SDRF age: pre S_19 (49.0 y, 160 kg) post S_22 (55.5 y, 123 kg)\n")
S <- x$S; cat("raw array quality, individuals 2 and 11: share of probes NA and mean beta per array\n"); G <- x$G; for (s in c("S_1", "S_4", "S_31", "S_34", "S_19", "S_22", "S_37", "S_40")) cat(sprintf("  %s: genotype-like probes in the middle band 0.3-0.7: %.2f ; in the gaps (0.2-0.3, 0.7-0.8): %.3f\n", s, mean(G[, s] > .3 & G[, s] < .7), mean((G[, s] > .2 & G[, s] < .3) | (G[, s] > .7 & G[, s] < .8))))

cat("\n################ DRIFT2 details\n"); x <- R$drift2; C <- x$C; pa <- x$pairs_all; S <- x$S
for (cn in grep("#", colnames(C), value = TRUE)) { tw <- sub("#.*", "", cn); z <- C[cn, ]; z[c(cn, tw)] <- NA; zt <- C[tw, ]; zt[c(cn, tw)] <- NA; sid <- sub("(BL|T3M).*", "", tw); mate <- setdiff(grep(paste0("^", sid, "(BL|T3M)$"), colnames(C), value = TRUE), tw)
  cat(sprintf("repeated name %s: r(copy 1, copy 2) %.3f ; copy 1 vs the person's other visit (%s) %.3f ; copy 2 vs other visit %.3f ; best other array for copy 2: %s %.3f\n", tw, C[cn, tw], mate, C[tw, mate], C[cn, mate], names(which.max(z)), max(z, na.rm = TRUE))) }
r <- x$r; cat("pre-post r, 62 pairs: median", round(median(r), 3), " min", round(min(r), 3), " ; n < 0.8:", sum(r < .8), "\n")
G <- x$G[grepl("^rs", rownames(x$G)), ]; call <- ifelse(G < .2, 0, ifelse(G > .8, 2, ifelse(G > .3 & G < .7, 1, NA))); dis <- function(a, b) { ok <- !is.na(call[, a]) & !is.na(call[, b]); c(sum(call[ok, a] != call[ok, b]), sum(ok)) }
cat("rs-probe genotype calls (59 probes), discordant / compared:\n"); for (cn in grep("#", colnames(G), value = TRUE)) { tw <- sub("#.*", "", cn); d <- dis(cn, tw); cat(sprintf("  %s copy1 vs copy2: %d/%d\n", tw, d[1], d[2])) }
dd <- t(sapply(seq_len(nrow(pa)), function(k) dis(sub(";.*", "", pa$pre[k]), sub(";.*", "", pa$post[k])))); cat("  pre vs post over 62 pairs: max discordant", max(dd[, 1]), " ; pairs with >2 discordant:", paste(pa$participant[dd[, 1] > 2], collapse = ","), "\n")
set.seed(1); k <- sample(ncol(G), 400, replace = TRUE); k2 <- sample(ncol(G), 400, replace = TRUE); od <- sapply(seq_along(k), function(j) if (sub("(BL|T3M).*", "", colnames(G)[k[j]]) != sub("(BL|T3M).*", "", colnames(G)[k2[j]])) dis(colnames(G)[k[j]], colnames(G)[k2[j]])[1] else NA); cat("  random different-person array pairs: discordant median", median(od, na.rm = TRUE), " min", min(od, na.rm = TRUE), "\n")
eff <- read.delim(file.path(A04, "effects_meth/drift2.tsv"), stringsAsFactors = FALSE); i <- match(eff$cpg, S$cpg)
cat(sprintf("averaging the repeated arrays vs using the first copy only: Pearson r of per-CpG mean change %.6f ; largest |difference| %.4f (expected: 4 of 124 arrays change)\n", cor(S$mean[i], S$mean_first[i]), max(abs(S$mean[i] - S$mean_first[i]))))
cat("CpGs dropped by the 90% rule:", nrow(S) - nrow(eff), " ; n distribution in analyst table:"); print(table(eff$n))

cat("\n################ CENTRAL x DIRECT-PLUS\n")
js <- paste(readLines(file.path(dirname(A04), "03_ledger/cohort_table_work/pass4_T2_matches.json"), warn = FALSE), collapse = "\n")
fld <- function(k, num = FALSE) { m <- regmatches(js, gregexpr(paste0('"', k, '": *("[^"]*"|[-0-9.]+)'), js))[[1]]; v <- gsub('^"|"$', "", sub(paste0('"', k, '": *'), "", m)); if (num) as.numeric(v) else v }
J <- data.frame(dp = fld("directplus_individual"), dp_arm = fld("directplus_arm"), ce = fld("central_individual"), sex_dp = fld("sex_dp"), sex_ce = fld("sex_ce"), sid_dp = fld("sex_idat_dp"), sid_ce = fld("sex_idat_ce"), age_dp = fld("age_dp_T0", TRUE), age_ce = fld("age_ce_T0", TRUE), gap = fld("age_gap", TRUE), stringsAsFactors = FALSE)
cat("analyst list rows:", nrow(J), " ; duplicated DIRECT-PLUS ids:", sum(duplicated(J$dp)), " ; duplicated CENTRAL ids:", sum(duplicated(J$ce)), "\n")
cat("sex_dp != sex_ce:", sum(J$sex_dp != J$sex_ce), " ; IDAT sex dp != ce:", sum(J$sid_dp != J$sid_ce), " ; label sex != IDAT sex:", sum(substr(toupper(J$sex_dp), 1, 1) != J$sid_dp), "\n")
cat("age gap (DIRECT-PLUS T0 minus CENTRAL T0): recomputed equals stated:", all(abs((J$age_dp - J$age_ce) - J$gap) < 0.02), " ; range", range(J$gap), " ; table of rounded gaps:"); print(table(round(J$gap, 1)))
cat("DIRECT-PLUS arm of the 40:"); print(table(J$dp_arm))
# SDRF cross-check of the JSON's DIRECT-PLUS fields
s <- read.delim("<PROJECT>/data/methylation/directplus_e12527/E-MTAB-12527.sdrf.txt", check.names = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = "character"); s <- s[grepl("_Grn$", s[["Assay Name"]]) & s[["Factor Value[time]"]] == "0", ]
k <- match(J$dp, s[["Characteristics[individual]"]]); cat("JSON vs SDRF for DIRECT-PLUS individuals: arm equal", sum(J$dp_arm == s[["Factor Value[diet]"]][k]), "/40 ; sex equal", sum(J$sex_dp == s[["Characteristics[sex]"]][k]), "/40 ; age equal", sum(abs(J$age_dp - as.numeric(s[["Characteristics[age]"]][k])) < 0.02), "/40\n")
# my own genetic matching
Gd <- R$directplus$G; Gc <- R$central$G; cm <- intersect(rownames(Gd), rownames(Gc)); cat("genotype-like probes shared by the two files:", length(cm), "\n")
Z <- cbind(Gd[cm, ], Gc[cm, ]); Cx <- cor(Z - rowMeans(Z))[colnames(Gd), colnames(Gc)]
pd <- R$directplus$pairs_all; pc <- R$central$pairs_all; dp_owner <- setNames(rep(pd$participant, 2), c(pd$pre, pd$post))
best <- apply(Cx, 2, max); bestdp <- rownames(Cx)[apply(Cx, 2, which.max)]; cat("cross-file r, each CENTRAL array vs its best DIRECT-PLUS array: quantiles"); print(round(quantile(best, c(0, .25, .5, .6, .65, .7, .75, .9, 1)), 3)); cat("values between 0.5 and 0.85 (ambiguous zone):", sum(best > .5 & best < .85), "\n")
mt <- data.frame(ce_array = colnames(Cx), ce = sub("_CENTRAL.*", "", colnames(Cx)), r = best, dp = dp_owner[bestdp], stringsAsFactors = FALSE); mt <- mt[mt$r > 0.85, ]
mm <- unique(mt[, c("ce", "dp")]); cat("CENTRAL individuals with a genetic match in DIRECT-PLUS (r > 0.85):", length(unique(mm$ce)), " ; CENTRAL individuals matched by only one of their two arrays:", sum(table(mt$ce) == 1), " ; matched to >1 DIRECT-PLUS person:", sum(duplicated(mm$ce)), "\n")
mine <- paste(mm$ce, mm$dp); theirs <- paste(J$ce, J$dp); cat("my (CENTRAL, DIRECT-PLUS) pairs identical to the analyst's 40:", setequal(mine, theirs), " ; only mine:", setdiff(mine, theirs), " ; only analyst:", setdiff(theirs, mine), "\n")
cl <- read.delim(file.path(A04, "panels_meth/central.pairs.tsv"), colClasses = "character"); fl <- cl$participant[cl$in_directplus == "True"]; cat("flagged in central.pairs.tsv:", length(fl), " ; equal to my matched CENTRAL set:", setequal(fl, unique(mm$ce)), "\n")
cat("of the 40 shared people, in the analysed DIRECT-PLUS panel (MED/greenMED, not 282):", sum(mm$dp %in% R$directplus$pairs$participant), " ; in the HDG arm:", sum(pd$arm[match(mm$dp, pd$participant)] == "HDG"), "\n")
cat("is DIRECT-PLUS individual 282 or 152 among the shared:", any(mm$dp %in% c("282", "152")), "\n")
write.table(mm, file.path(OUT, "central_directplus_matches_mine.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
