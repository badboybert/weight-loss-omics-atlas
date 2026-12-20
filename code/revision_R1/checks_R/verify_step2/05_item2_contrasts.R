# Step-2 verifier, item 2: expression contrasts not checked before.
#  (a) liver GSE83452 all / diet / surgery  (b) GSE199063 baseline->5y, 2y->5y  (c) GSE77962 LCD, VLCD  (d) GSE43471 exercise only
# For each: my pair list vs the analyst's pairs file; identity of the two visits (sex genes + person-specific genes);
# my standardized change d vs the analyst's effect table. Effect/pairs files are read ONLY to compare.
TX  <- "<PROJECT>/data/transcriptome"
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V12 <- file.path(A04, "verify_p12")
source(file.path(V12, "00_common.R")); OUT <- file.path(A04, "verify_step2")
fs <- function(M) { n <- ncol(M); m <- rowMeans(M); sd <- apply(M, 1, sd); list(m = m, sd = sd, d = ifelse(sd > 1e-12, m / sd, 0), n = n) }
canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s)
collapse_base <- function(expr, sym, base) { ok <- canon(sym) & stats::complete.cases(expr); e <- expr[ok, , drop = FALSE]; s <- sym[ok]; o <- order(-rowMeans(e[, base, drop = FALSE])); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; e[order(rownames(e)), ] }
claimed_pairs <- function(p, c) read.delim(file.path(A04, "effects", paste0(p, "__", c, ".pairs.tsv")), stringsAsFactors = FALSE, colClasses = "character")
claimed_eff <- function(p, c) { x <- read.delim(file.path(A04, "effects", paste0(p, "__", c, ".tsv")), stringsAsFactors = FALSE); stopifnot(nrow(x) > 5000); x }
cmp_pairs <- function(mine, cl) { a <- paste(mine$participant, mine$pre, mine$post, mine$arm); b <- paste(cl$participant, cl$pre, cl$post, cl$arm)
  cat(sprintf("   pairs: mine %d [%s] | analyst %d [%s] | identical (participant, pre, post, arm): %s | dup samples in analyst list: %d\n", nrow(mine), paste(names(table(mine$arm)), table(mine$arm), collapse = ", "), nrow(cl), paste(names(table(cl$arm)), table(cl$arm), collapse = ", "), setequal(a, b), sum(duplicated(c(cl$pre, cl$post)))))
  if (!setequal(a, b)) { cat("   only mine:", head(setdiff(a, b), 5), "\n   only analyst:", head(setdiff(b, a), 5), "\n") } }
cmp_eff <- function(D, eff, label) { s <- fs(D); g <- intersect(rownames(D), eff$gene); i <- match(g, rownames(D)); j <- match(g, eff$gene); da <- ifelse(eff$sd_change[j] > 1e-12, eff$mean_change[j] / eff$sd_change[j], 0)
  cat(sprintf("   %-8s shared genes %d of %d (analyst) | n analyst %d mine %d | Spearman d %.4f | sign agreement %.4f | max |mean diff| %.2e | cor(mean) %.5f\n", label, length(g), nrow(eff), eff$n[1], s$n, cor(s$d[i], da, method = "spearman"), mean(sign(s$m[i]) == sign(eff$mean_change[j])), max(abs(s$m[i] - eff$mean_change[j])), cor(s$m[i], eff$mean_change[j]))) }
# identity: genes residualised on expression sex + visit; top-K ICC genes; r between samples
identity <- function(E, subj, visit, sexcall, K = 100, label = "", batch = NULL) {
  E <- E[stats::complete.cases(E) & apply(E, 1, sd) > 0, ]; df <- data.frame(visit = visit, sexcall = sexcall); fm <- "~ visit"; if (length(unique(sexcall)) > 1) fm <- paste(fm, "+ sexcall"); if (!is.null(batch)) { df$batch <- factor(batch); fm <- paste(fm, "+ batch") }
  X <- model.matrix(as.formula(fm), df); R <- E - t(X %*% MASS::ginv(crossprod(X)) %*% t(X) %*% t(E))
  f <- factor(subj); k <- nlevels(f); N <- ncol(R); ni <- as.vector(table(f)); gm <- t(rowsum(t(R), f)) / rep(ni, each = nrow(R))
  ssb <- rowSums(sweep((gm - rowMeans(R))^2, 2, ni, `*`)); ssw <- rowSums((R - rowMeans(R))^2) - ssb; n0 <- (N - sum(ni^2) / N) / (k - 1); msb <- ssb / (k - 1); msw <- ssw / (N - k); icc <- (msb - msw) / (msb + (n0 - 1) * msw)
  o <- order(-icc)[1:K]; S <- R[o, ]; C <- cor((S - rowMeans(S)) / apply(S, 1, sd)); same <- outer(subj, subj, "=="); ut <- upper.tri(C)
  w <- C[same & ut]; b <- C[!same & ut]; dC <- C; diag(dC) <- NA; best <- apply(dC, 1, which.max); bestsame <- subj[best] == subj
  cat(sprintf("   identity %s (top %d ICC features%s): same-label r median %.2f, 5%% %.2f, min %.2f | different-label median %.2f, 99.9%% %.2f, max %.2f | samples whose best match is a same-label sample: %d of %d
", label, K, if (is.null(batch)) "" else ", batch removed", median(w), quantile(w, .05), min(w), median(b), quantile(b, .999), max(b), sum(bestsame), length(subj)))
  ii <- which(same & ut, arr.ind = TRUE); bad <- ii[!(bestsame[ii[, 1]] & bestsame[ii[, 2]]) | C[ii] < 0.4, , drop = FALSE]
  if (nrow(bad)) { cat("   same-label pairs with r < 0.4 or where a sample's best match is another label:
"); print(data.frame(subject = subj[bad[, 1]], a = colnames(E)[bad[, 1]], b = colnames(E)[bad[, 2]], r = round(C[bad], 2), best_a = colnames(E)[best[bad[, 1]]], r_best_a = round(dC[cbind(bad[, 1], best[bad[, 1]])], 2), best_b = colnames(E)[best[bad[, 2]]], r_best_b = round(dC[cbind(bad[, 2], best[bad[, 2]])], 2)), row.names = FALSE) }
  hi <- which(!same & ut & C > max(0.6, quantile(b, .9995)), arr.ind = TRUE); if (nrow(hi)) { cat("   different-label pairs with unusually high r (", nrow(hi), "; first 15):
"); hi <- hi[order(-C[hi]), , drop = FALSE]; print(head(data.frame(a = colnames(E)[hi[, 1]], sa = subj[hi[, 1]], b = colnames(E)[hi[, 2]], sb = subj[hi[, 2]], r = round(C[hi], 2)), 15), row.names = FALSE) }
  invisible(C) }
sexcall <- function(E, xist = "XIST", y = c("RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "UTY", "USP9Y")) { y <- intersect(y, rownames(E)); stopifnot(length(y) >= 1); hasx <- xist %in% rownames(E)
  z <- (if (hasx) E[xist, ] else 0) - colMeans(E[y, , drop = FALSE]); cat("   sex genes used:", if (hasx) "XIST minus" else "(no XIST on platform annotation) minus", paste(y, collapse = ","), "
")
  s <- sort(z); gp <- which.max(diff(s)); thr <- mean(s[gp + 0:1]); if (max(diff(s)) < 1.5) { cat("   no bimodal sex signal (largest gap", round(max(diff(s)), 2), "log2): all samples one sex
"); return(list(z = z, call = rep("one", length(z)), thr = NA, gap = NA)) }
  list(z = z, call = ifelse(z > thr, "F", "M"), thr = thr, gap = max(diff(s))) }
X <- readRDS(file.path(OUT, "contrasts_step2.rds")); D <- X$D; PAIRS <- X$PAIRS

## =============== (a) liver GSE83452
cat("\n######## (a) GSE83452 liver\n")
lf <- file.path(OUT, "sm_GSE83452.rds"); if (!file.exists(lf)) saveRDS(read_sm(file.path(TX, "GSE83452_series_matrix.txt.gz")), lf)
x <- readRDS(lf); m <- x$meta; cat("arrays:", nrow(m), " probes:", nrow(x$expr), " value range:", range(x$expr, na.rm = TRUE), "\n"); stopifnot(nrow(m) > 50, nrow(x$expr) > 10000)
print(table(time = m$time, intervention = m[["type of intervention"]], useNA = "ifany"))
m$num <- as.integer(sub("^patient\\s+([0-9]+).*", "\\1", m[["sample name"]])); m$ref <- suppressWarnings(as.integer(ifelse(grepl("\\(", m[["sample name"]]), sub(".*\\(([0-9]+)\\).*", "\\1", m[["sample name"]]), NA)))
cat("sample-name forms not 'patient N' or 'patient N (M)':", sum(!grepl("^patient\\s+[0-9]+(\\s*\\([0-9]+\\))?$", m[["sample name"]])), " ; duplicated patient numbers:", sum(duplicated(m$num)), " ; title number == sample-name number:", all(as.integer(sub("^liver biopsy\\s+([0-9]+).*", "\\1", m$title)) == m$num), "\n")
r <- m[!is.na(m$ref), ]; cat("samples carrying a reference '(M)':", nrow(r), " by time:"); print(table(r$time))
r$other_time <- m$time[match(r$ref, m$num)]; r$other_ref <- m$ref[match(r$ref, m$num)]
cat("reference points to: "); print(table(self = r$time, other = r$other_time, useNA = "ifany")); cat("referenced sample itself carries a back-reference:", sum(!is.na(r$other_ref)), " of which mutual:", sum(r$other_ref == r$num, na.rm = TRUE), "\n")
cat("numbers referenced more than once:", sum(duplicated(r$ref)), "\n")
ok <- r[!is.na(r$other_time) & ((r$time == "follow-up" & r$other_time == "baseline") | (r$time == "baseline" & r$other_time == "follow-up")), ]
pr <- unique(data.frame(b = ifelse(ok$time == "baseline", ok$num, ok$ref), f = ifelse(ok$time == "baseline", ok$ref, ok$num))); stopifnot(!any(duplicated(pr$b)), !any(duplicated(pr$f)))
g <- function(n, col) m[[col]][match(n, m$num)]
P <- data.frame(participant = paste0("L", pmin(pr$b, pr$f), "_", pmax(pr$b, pr$f)), pre = g(pr$b, "gsm"), post = g(pr$f, "gsm"), arm_pre = g(pr$b, "type of intervention"), arm_post = g(pr$f, "type of intervention"), sex_pre = g(pr$b, "gender"), sex_post = g(pr$f, "gender"),
                age_pre = as.numeric(g(pr$b, "age")), age_post = as.numeric(g(pr$f, "age")), st_pre = g(pr$b, "liver status"), st_post = g(pr$f, "liver status"), stringsAsFactors = FALSE)
cat("pairs:", nrow(P), " intervention label differs between visits:", sum(P$arm_pre != P$arm_post), " labelled sex differs:", sum(P$sex_pre != P$sex_post), "\n age follow-up minus baseline:"); print(table(P$age_post - P$age_pre))
if (any(P$arm_pre != P$arm_post)) print(P[P$arm_pre != P$arm_post, ])
P$arm <- c(Diet = "diet", BS = "surgery")[P$arm_post]; print(table(arm_from_followup = P$arm, arm_from_baseline = P$arm_pre))
cat("baseline samples not in any pair:", sum(m$time == "baseline" & !m$gsm %in% P$pre), " follow-up not in any pair:", sum(m$time == "follow-up" & !m$gsm %in% P$post), "\n"); print(table(unpaired_time = m$time[!m$gsm %in% c(P$pre, P$post)], m[["type of intervention"]][!m$gsm %in% c(P$pre, P$post)]))
js <- paste(readLines(file.path(TX, "raw/gpl16686_probe2sym_reporter.json"), warn = FALSE), collapse = ""); kv <- regmatches(js, gregexpr('"[^"]+": *"[^"]*"', js))[[1]]; p2s <- setNames(sub('.*: *"([^"]*)"$', "\\1", kv), sub('^"([^"]+)".*', "\\1", kv)); cat("probe->symbol entries (analyst-prepared JSON; the GEO platform table has no symbols):", length(p2s), "\n")
sym <- p2s[rownames(x$expr)]; cat("probes with symbol:", sum(!is.na(sym)), "\n")
use <- c(P$pre, P$post); EA <- collapse_mean(x$expr[, use], sym); EB <- collapse_base(x$expr[, use], sym, P$pre)
sc <- sexcall(EA); lab <- c(female = "F", male = "M")[m$gender[match(use, m$gsm)]]; cat("expression sex vs labelled gender (120 paired arrays):\n"); print(table(expr = sc$call, label = lab)); cat("  width of the gap between the two sex clusters (log2):", round(sc$gap, 2), "\n")
cat("pairs whose two arrays differ in expression sex:", sum(sc$call[P$pre] != sc$call[P$post]), "\n"); if (any(sc$call[P$pre] != sc$call[P$post])) print(P[sc$call[P$pre] != sc$call[P$post], ])
if (any(sc$call != lab)) { cat("samples where expression sex != label:\n"); print(data.frame(gsm = use, call = sc$call, label = lab, z = round(sc$z, 2))[sc$call != lab, ]) }
subj <- rep(P$participant, 2); bt <- m[["scan date"]][match(use, m$gsm)]; cat("scan dates among paired arrays:", length(unique(bt)), " ; pairs with both arrays on one scan date:", sum(bt[seq_len(nrow(P))] == bt[nrow(P) + seq_len(nrow(P))]), "
")
identity(x$expr[, use], subj, rep(c("pre", "post"), each = nrow(P)), sc$call, K = 100, label = "probe level")
Cl <- identity(x$expr[, use], subj, rep(c("pre", "post"), each = nrow(P)), sc$call, K = 100, label = "probe level", batch = bt)
identity(x$expr[, use], subj, rep(c("pre", "post"), each = nrow(P)), sc$call, K = 300, label = "probe level", batch = bt)
P$r_identity <- round(Cl[cbind(seq_len(nrow(P)), nrow(P) + seq_len(nrow(P)))], 2); P$sexflip <- sc$call[P$pre] != sc$call[P$post]
susp <- P$participant[P$sexflip | P$r_identity < 0.4]; cat("suspect liver pairs (sex flip or identity r < 0.4):", susp, "
"); print(P[P$participant %in% susp, c("participant", "pre", "post", "arm", "sex_pre", "r_identity", "sexflip")], row.names = FALSE)
gg <- intersect(c("GSTM1", "GSTT1", "UGT2B17", "CYP3A5", "HLA-DRB4", "HLA-DRB5", "HLA-DQA1", "ERAP2", "GSTT2", "CYP2D6", "XIST", "RPS4Y1"), rownames(EA)); dg <- abs(EA[gg, P$post] - EA[gg, P$pre]); colnames(dg) <- P$participant
cat("known deletion / strong-eQTL genes, |post - pre| log2: median over the non-suspect pairs, then each suspect pair
"); print(round(cbind(median_ok = apply(dg[, !P$participant %in% susp], 1, median), q95_ok = apply(dg[, !P$participant %in% susp], 1, quantile, .95), dg[, susp]), 1))
cat("number of these autosomal genes with |post - pre| above the 95th centile of non-suspect pairs: suspect pairs", paste(susp, colSums(dg[setdiff(gg, c("XIST", "RPS4Y1")), susp] > apply(dg[setdiff(gg, c("XIST", "RPS4Y1")), !P$participant %in% susp], 1, quantile, .95)), collapse = "; "), "
")
cat("same-label identity r (K=100, batch removed), all 60 pairs sorted:
"); print(sort(P$r_identity))
for (cn in c("all", "diet", "surgery")) { sel <- if (cn == "all") rep(TRUE, nrow(P)) else P$arm == cn; s0 <- fs(EB[, P$post[sel]] - EB[, P$pre[sel]]); s1 <- fs(EB[, P$post[sel & !P$participant %in% susp]] - EB[, P$pre[sel & !P$participant %in% susp]])
  q <- function(s) sum(p.adjust(2 * pt(-abs(s$d) * sqrt(s$n), s$n - 1), "BH") < .05); cat(sprintf("   effect of dropping suspect pairs, %s: n %d -> %d ; Spearman d %.3f ; genes BH<0.05 %d -> %d
", cn, s0$n, s1$n, cor(s0$d, s1$d, method = "spearman"), q(s0), q(s1))) }
for (cn in c("baseline_to_end", "baseline_to_end_diet", "baseline_to_end_surgery")) { cat(" --", cn, "\n"); sel <- if (cn == "baseline_to_end") rep(TRUE, nrow(P)) else P$arm == sub(".*_", "", cn)
  cmp_pairs(P[sel, ], claimed_pairs("gse83452_liver", cn)); eff <- claimed_eff("gse83452_liver", cn)
  cmp_eff(EA[, P$post[sel]] - EA[, P$pre[sel]], eff, "rule A"); cmp_eff(EB[, P$post[sel]] - EB[, P$pre[sel]], eff, "rule B") }
dl <- fs(EA[, P$post] - EA[, P$pre]); cat("log2 scale check: matrix median", median(x$expr, na.rm = TRUE), "; mean |mean change|", mean(abs(dl$m)), "\n")
dd <- fs(EA[, P$post[P$arm == "diet"]] - EA[, P$pre[P$arm == "diet"]]); ds <- fs(EA[, P$post[P$arm == "surgery"]] - EA[, P$pre[P$arm == "surgery"]]); cat("diet vs surgery d: Spearman", cor(dd$d, ds$d, method = "spearman"), "\n")
saveRDS(P, file.path(OUT, "pairs_GSE83452.rds"))

## =============== adipose helper
adip <- function(gse, panel, items, K = 100) { x <- readRDS(file.path(V12, paste0("sm_", gse, ".rds"))); list(x = x) }

## =============== (b) GSE199063
cat("\n######## (b) GSE199063 baseline->5y and 2y->5y\n")
x <- readRDS(file.path(V12, "sm_GSE199063.rds")); m <- X$meta199063; print(table(m$time_point)); cat("title == subject_time:", all(m$title == paste0(m$subject_id, "_", m$time_point)), " ; control ids overlapping RYGB ids:", length(intersect(m$subject_id[m$time_point == "Control"], m$subject_id[m$time_point != "Control"])), "\n")
EAfull <- NULL
for (it in list(c("199063_5y", "baseline_to_year5"), c("199063_2y_to_5y", "year2_to_year5"))) { cat(" --", it[2], "\n"); p <- PAIRS[[it[1]]]; p$arm <- "RYGB"; cl <- claimed_pairs("gse199063_adipose", it[2]); cmp_pairs(p, cl)
  cat("   control GSMs in analyst pairs:", sum(c(cl$pre, cl$post) %in% m$gsm[m$time_point == "Control"]), " ; visit labels of analyst pre:", paste(unique(m$time_point[match(cl$pre, m$gsm)]), collapse = ","), " post:", paste(unique(m$time_point[match(cl$post, m$gsm)]), collapse = ","), "\n")
  eff <- claimed_eff("gse199063_adipose", it[2]); cmp_eff(D$A[[it[1]]], eff, "rule A"); cmp_eff(D$B[[it[1]]], eff, "rule B") }
h <- read.delim(file.path(V12, "hta_annot_cut.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
first <- vapply(strsplit(h$gene_assignment, " /// ", fixed = TRUE), function(z) { f <- trimws(strsplit(z[1], "//", fixed = TRUE)[[1]]); if (length(f) >= 2 && !f[2] %in% c("", "---")) f[2] else NA_character_ }, "")
ry <- m[m$time_point != "Control", ]; e <- x$expr[grepl("^TC", rownames(x$expr)), ry$gsm]; EG <- collapse_mean(e, first[match(rownames(e), h$ID)])
sc <- sexcall(EG); lab <- substr(toupper(ry$gender), 1, 1); cat("expression sex vs label (RYGB arrays):\n"); print(table(expr = sc$call, label = lab)); cat("  gap between sex clusters:", round(sc$gap, 2), "\n")
ch <- tapply(sc$call, ry$subject_id, function(z) length(unique(z))); cat("RYGB participants whose visits differ in expression sex:", sum(ch > 1), names(ch)[ch > 1], "\n")
multi <- ry$subject_id %in% names(table(ry$subject_id))[table(ry$subject_id) >= 2]; identity(e[, multi], ry$subject_id[multi], ry$time_point[multi], sc$call[multi], K = 100, label = "TC probesets")
CC <- identity(e[, multi], ry$subject_id[multi], ry$time_point[multi], sc$call[multi], K = 300, label = "TC probesets"); z <- ry[multi, ]; i <- z$subject_id %in% c("D71", "D80"); cat("   D71 / D80 arrays:
"); print(z[i, c("gsm", "subject_id", "time_point")], row.names = FALSE); print(round(CC[i, i], 2))
raw <- cor(e[, z$gsm[i]]); cat("   raw array-array Pearson r over all TC probesets:
"); print(round(raw, 4)); cat("   for scale: median raw r of same-label pairs", round(median(cor(e[, multi])[outer(z$subject_id, z$subject_id, "==") & upper.tri(diag(sum(multi)))]), 4), " max raw r of different-label pairs", round(max(cor(e[, multi])[!outer(z$subject_id, z$subject_id, "==")]), 4), "
")
cat("   LEP d: 5y", round(fs(D$A[["199063_5y"]]["LEP", , drop = FALSE])$d, 2), " 2y", round(fs(D$A[["199063_2y"]]["LEP", , drop = FALSE])$d, 2), " 2y->5y", round(fs(D$A[["199063_2y_to_5y"]]["LEP", , drop = FALSE])$d, 2), "\n")

## =============== (c) GSE77962 arms
cat("\n######## (c) GSE77962 LCD and VLCD\n")
x <- readRDS(file.path(V12, "sm_GSE77962.rds")); m <- X$meta77962; w <- setNames(as.numeric(m[["weight (kg)"]]), m$gsm)
cel <- do.call(rbind, strsplit(sub("\\.CEL$", "", m$description), "_")); cat("CEL-name arm vs treatment label:\n"); print(table(cel[, 3], m$treatment)); cat("duplicated CEL names:", sum(duplicated(m$description)), "\n")
for (it in list(c("77962_end_LCD", "baseline_to_end_LCD", "LCD"), c("77962_end_VLCD", "baseline_to_end_VLCD", "VLCD"))) { cat(" --", it[2], "\n"); p <- PAIRS[[it[1]]]; p$arm <- it[3]; cl <- claimed_pairs("gse77962_adipose", it[2]); cmp_pairs(p, cl)
  cat("   weight change post - pre (kg): mean", round(mean(w[p$post] - w[p$pre]), 2), " n with gain:", sum(w[p$post] - w[p$pre] > 0), " ; visits of analyst pre:", unique(m[["time point"]][match(cl$pre, m$gsm)]), "| post:", unique(m[["time point"]][match(cl$post, m$gsm)]), "\n")
  eff <- claimed_eff("gse77962_adipose", it[2]); cmp_eff(D$A[[it[1]]], eff, "rule A"); cmp_eff(D$B[[it[1]]], eff, "rule B") }
a1 <- read_geo_annot(file.path(TX, "raw/GPL11532.annot.gz")); EG <- collapse_mean(x$expr, a1$symbol[match(rownames(x$expr), a1$ID)])
sc <- sexcall(EG); lab <- substr(toupper(m$Sex), 1, 1); cat("expression sex vs label (all 152 arrays):\n"); print(table(expr = sc$call, label = lab)); cat("  gap between sex clusters:", round(sc$gap, 2), "\n")
ch <- tapply(sc$call, m$subject_id, function(z) length(unique(z))); cat("participants whose visits differ in expression sex:", sum(ch > 1), "\n")
identity(x$expr, m$subject_id, m[["time point"]], sc$call, K = 100, label = "probe level"); identity(x$expr, m$subject_id, m[["time point"]], sc$call, K = 300, label = "probe level")

z <- m[m$subject_id %in% c("25", "26", "5"), c("gsm", "subject_id", "time point", "treatment", "Sex", "weight (kg)", "description")]; cat("   subjects 25, 26 (and 5):
"); print(z, row.names = FALSE)
C3 <- identity(x$expr, m$subject_id, m[["time point"]], sc$call, K = 200, label = "probe level"); i <- m$subject_id %in% c("25", "26"); cat("   identity r among the six arrays of subjects 25 and 26 (K=200):
"); print(round(C3[i, i], 2))
# effect of swapping the two end-of-diet arrays back
EBf <- collapse_base(x$expr, a1$symbol[match(rownames(x$expr), a1$ID)], m$gsm[m[["time point"]] == "at study start"])
for (nm in c("77962_end", "77962_end_LCD", "77962_end_VLCD", "77962_rebound")) { p <- PAIRS[[nm]]; if (!all(c("25", "26") %in% p$participant)) { cat("   ", nm, ": subjects 25/26 present:", sum(c("25", "26") %in% p$participant), "
"); if (!any(c("25", "26") %in% p$participant)) next }
  q <- p; sw <- c(GSM2062528 = "GSM2062531", GSM2062531 = "GSM2062528"); q$pre <- ifelse(q$pre %in% names(sw), sw[q$pre], q$pre); q$post <- ifelse(q$post %in% names(sw), sw[q$post], q$post)
  s0 <- fs(EBf[, p$post] - EBf[, p$pre]); s1 <- fs(EBf[, q$post] - EBf[, q$pre]); qq <- function(s) sum(p.adjust(2 * pt(-abs(s$d) * sqrt(s$n), s$n - 1), "BH") < .05)
  cat(sprintf("   %s: as deposited vs end-of-diet arrays of 25 and 26 exchanged: Spearman d %.4f ; max |mean diff| %.3f ; genes BH<0.05 %d -> %d
", nm, cor(s0$d, s1$d, method = "spearman"), max(abs(s0$m - s1$m)), qq(s0), qq(s1))) }

## =============== (d) GSE43471 exercise only
cat("\n######## (d) GSE43471 exercise-only arm\n")
x <- readRDS(file.path(V12, "sm_GSE43471.rds")); m <- X$meta43471; p <- PAIRS[["43471_exercise"]]; p$arm <- "exercise"; cl <- claimed_pairs("gse43471_adipose", "baseline_to_end_exercise_only")
p2 <- p; p2$post <- sub("_6 month$", "_end_wl", p2$post); cmp_pairs(p2, cl)
key <- paste0("P", m$participant_id, "_", m[["time point"]]); cat("   arrays behind the 28 keys:", sum(key %in% c(p$pre, p$post)), " ; groups of those arrays:", paste(unique(m[["sample group"]][key %in% c(p$pre, p$post)]), collapse = ","), " ; technical replicates among them:", sum(duplicated(key[key %in% c(p$pre, p$post)])), "\n")
eff <- claimed_eff("gse43471_adipose", "baseline_to_end_exercise_only"); cmp_eff(D$A[["43471_exercise"]], eff, "rule A"); cmp_eff(D$B[["43471_exercise"]], eff, "rule B")
a2 <- read_geo_annot(file.path(TX, "raw/GPL6947.annot.gz")); el <- log2(pmax(x$expr, 1)); EG <- collapse_mean(el, a2$symbol[match(rownames(el), a2$ID)])
sc <- sexcall(EG); lab <- substr(toupper(m$gender), 1, 1); cat("expression sex vs label (all 96 arrays):\n"); print(table(expr = sc$call, label = lab)); cat("  gap between sex clusters:", round(sc$gap, 2), "\n")
ch <- tapply(sc$call, m$participant_id, function(z) length(unique(z))); cat("participants whose arrays differ in expression sex:", sum(ch > 1), names(ch)[ch > 1], "\n")
ex <- m[["sample group"]] == "exercise"; cat("exercise arm: participants", length(unique(m$participant_id[ex])), " arrays", sum(ex), "\n")
el2 <- el[rowMeans(x$expr > 50) > .5, ]; identity(el2, m$participant_id, m[["time point"]], sc$call, K = 100, label = "probe level, all arms"); identity(el2, m$participant_id, m[["time point"]], sc$call, K = 300, label = "probe level, all arms")
de <- fs(D$A[["43471_exercise"]]); dd <- fs(D$A[["43471_end"]][rownames(D$A[["43471_exercise"]]), ]); cat("   exercise-only vs diet arms d: Spearman", round(cor(de$d, dd$d, method = "spearman"), 3), " ; exercise genes at BH<0.05:", sum(p.adjust(2 * pt(-abs(de$d) * sqrt(de$n), de$n - 1), "BH") < .05), "\n")
