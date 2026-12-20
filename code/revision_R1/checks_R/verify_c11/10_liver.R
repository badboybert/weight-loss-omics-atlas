# verify_c11 item 1: liver GSE83452, diet vs surgery. Gene matrix rebuilt from the series matrix cache (R-made, verify_step2/sm_GSE83452.rds).
source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c11/00_lib.R"); set.seed(1101)
x <- readRDS(file.path(A04, "verify_step2/sm_GSE83452.rds")); m <- x$meta; stopifnot(nrow(x$expr) > 50000, ncol(x$expr) == 231)
p2s <- unlist(jsonlite::fromJSON(file.path(TX, "raw/gpl16686_probe2sym_reporter.json"))); cat("probe2sym entries:", length(p2s), "\n")
# my own pairing from 'sample name' (as verify_step2 05): reuse its 60-pair list, apply IDENTITY, compare with the current files
pl <- readRDS(file.path(A04, "verify_step2/pairs_GSE83452.rds")); dpp <- c("L39_53", "L59_89", "L64_117", "L40_57", "L58_113", "L165_213", "L46_60")
pe <- pl[!pl$participant %in% dpp, ]; ex <- c("GSM2203306", "GSM2203314"); w <- match(ex, pe$post); stopifnot(!anyNA(w)); pe$post[w] <- rev(ex)
for (s in c("diet", "surgery")) { f <- rp(paste0("gse83452_liver__baseline_to_end_", s)); mm <- pe[pe$arm == s, ]
  cat(s, "file n", nrow(f), " mine", nrow(mm), " identical (participant,pre,post):", setequal(paste(f$participant, f$pre, f$post), paste(mm$participant, mm$pre, mm$post)), "\n") }
# gene rule: paired samples before IDENTITY (60 pairs = 120 arrays), baseline = their baseline arrays
sam <- c(pl$pre, pl$post); stopifnot(!any(duplicated(sam))); E <- cB(x$expr[, sam], unname(p2s[rownames(x$expr)]), pl$pre); cat("genes:", nrow(E), "\n")
pd <- rp("gse83452_liver__baseline_to_end_diet"); ps <- rp("gse83452_liver__baseline_to_end_surgery")
Dd <- E[, pd$post] - E[, pd$pre]; colnames(Dd) <- pd$participant; Ds <- E[, ps$post] - E[, ps$pre]; colnames(Ds) <- ps$participant
sd_ <- pst(Dd); ss_ <- pst(Ds)
cat("FDR<0.05 full: diet", sum(sd_$q < .05), " surgery", sum(ss_$q < .05), "\n")
cat("median |d|: diet", median(abs(sd_$d)), " surgery", median(abs(ss_$d)), " ; median |mean log2|: diet", median(abs(sd_$m)), " surgery", median(abs(ss_$m)), "\n")
cat("null expectation of median |d| (t/sqrt n): n=28", qt(.75, 27) / sqrt(28), " n=25", qt(.75, 24) / sqrt(25), "\n")
cat("min q diet:", min(sd_$q), " genes p<0.05 diet", sum(sd_$p < .05), "(expected by chance", round(.05 * nrow(E)), ") surgery", sum(ss_$p < .05), "\n")
cat("SD of mean log2 change across genes: diet", sd(sd_$m), " surgery", sd(ss_$m), " ; median SD of change (per-gene noise): diet", median(sd_$m / sd_$d, na.rm = TRUE), "\n")
cat("median per-gene SD of change: diet", median(apply(Dd, 1, sd)), " surgery", median(apply(Ds, 1, sd)), "\n")
FL <- c("L62_116", "L230_244"); res <- NULL
for (lab in c("all pairs", "without flagged")) { a <- if (lab == "all pairs") Dd else Dd[, !colnames(Dd) %in% FL]; b <- if (lab == "all pairs") Ds else Ds[, !colnames(Ds) %in% FL]
  res <- rbind(res, data.frame(set = lab, comparison = "diet -> surgery", n_disc = ncol(a), n_rep = ncol(b), t(agree(a, b))), data.frame(set = lab, comparison = "surgery -> diet", n_disc = ncol(b), n_rep = ncol(a), t(agree(b, a)))) }
print(res, digits = 6)
cl <- read.delim(file.path(A04, "p2_liver.tsv"), stringsAsFactors = FALSE); c4 <- cl[cl$comparison %in% c("diet -> surgery", "surgery -> diet"), ]
cmp <- data.frame(set = c4$set, comparison = c4$comparison, d_n = c4$n_disc - res$n_disc, d_k = c4$k_disc_fdr05 - res$k, d_rho = c4$rho - res$rho, d_same_sign = c4$same_sign - res$same_sign, d_same_sig = c4$same_sig - res$same_sig, d_chance = c4$chance - res$chance)
print(cmp, digits = 3)
# split halves, my draws (S = 400), plus half-diet vs half-surgery (like-for-like size with the ceilings)
S <- 400; hh <- function(X) { p <- sample(ncol(X)); h <- ncol(X) %/% 2; list(X[, p[1:h], drop = FALSE], X[, p[(h + 1):ncol(X)], drop = FALSE]) }
sp <- t(replicate(S, { a <- hh(Dd); b <- hh(Ds); c(dd = agree(a[[1]], a[[2]])[c("k", "rho", "same_sign")], ss = agree(b[[1]], b[[2]])[c("k", "rho", "same_sign")], ds = agree(a[[1]], b[[1]])[c("rho")], sd_ = agree(b[[2]], a[[2]])[c("k", "same_sign")]) }))
q <- function(v) c(median = median(v, na.rm = TRUE), lo = unname(quantile(v, .025, na.rm = TRUE)), hi = unname(quantile(v, .975, na.rm = TRUE)), mcse = 1.2533 * sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))), n = sum(!is.na(v)))
ST <- t(apply(sp, 2, q)); print(round(ST, 4))
cat("claimed: diet halves rho", cl$rho[3], " k", cl$k_disc_fdr05[3], " same", cl$same_sign[3], " splits with genes", cl$splits_with_discovery_genes[3], "/200 ; surgery halves rho", cl$rho[4], " k", cl$k_disc_fdr05[4], " same", cl$same_sign[4], "\n")
cat("z (claimed - mine)/sqrt(2)*MCSE(200 vs 400 approx): diet rho", (cl$rho[3] - ST["dd.rho", "median"]) / (ST["dd.rho", "mcse"] * sqrt(3)), " surgery rho", (cl$rho[4] - ST["ss.rho", "median"]) / (ST["ss.rho", "mcse"] * sqrt(3)), " surgery same", (cl$same_sign[4] - ST["ss.same_sign", "median"]) / (ST["ss.same_sign", "mcse"] * sqrt(3)), "\n")
cat("half-size between-route rho (14 diet vs 12 surgery): median", ST["ds.rho", "median"], " ; disattenuated by the two half-half ceilings:", ST["ds.rho", "median"] / sqrt(ST["dd.rho", "median"] * ST["ss.rho", "median"]), "\n")
# bootstrap SD, my draws (B = 300), both routes resampled
B <- 300; bt <- t(replicate(B, { a <- Dd[, sample(ncol(Dd), replace = TRUE)]; b <- Ds[, sample(ncol(Ds), replace = TRUE)]; c(ds = agree(a, b)[c("rho", "same_sign", "same_sig")], sd = agree(b, a)[c("same_sign", "same_sig")]) }))
bsd <- apply(bt, 2, sd, na.rm = TRUE); cls <- c((cl$rho_hi[1] - cl$rho_lo[1]) / 3.92, NA, (cl$same_sig_hi[1] - cl$same_sig_lo[1]) / 3.92, (cl$same_sign_hi[2] - cl$same_sign_lo[2]) / 3.92, (cl$same_sig_hi[2] - cl$same_sig_lo[2]) / 3.92)
print(rbind(mine_sd = bsd, claimed_sd = cls, ratio = cls / bsd, n_valid = colSums(!is.na(bt)), boot_shift = colMeans(bt, na.rm = TRUE) - c(res$rho[1], res$same_sign[1], res$same_sig[1], res$same_sign[2], res$same_sig[2])), digits = 3)
cat("diet->surgery same_sign claimed interval:", cl$same_sign_lo[1], cl$same_sign_hi[1], " (truncated at 1; unclipped SD", (1 - cl$same_sign_lo[1]) / 1.96, ")\n")
## ---- interpretation attacks
mm <- function(g) m[match(g, m$gsm), ]; info <- function(P, lab) { b <- mm(P$pre); f <- mm(P$post)
  data.frame(route = lab, participant = P$participant, sex = b$gender, age_pre = as.numeric(b$age), age_gap = as.numeric(f$age) - as.numeric(b$age), st_pre = b[["liver status"]], st_post = f[["liver status"]], scan_pre = b[["scan date"]], scan_post = f[["scan date"]], ti_pre = b[["type of intervention"]], ti_post = f[["type of intervention"]], stringsAsFactors = FALSE) }
I <- rbind(info(pd, "diet"), info(ps, "surgery")); write.table(I, file.path(V, "liver_pairs_info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n-- baseline characteristics by route\n"); print(table(I$route, I$sex)); cat("Fisher sex p:", fisher.test(table(I$route, I$sex))$p.value, "\n")
print(aggregate(cbind(age_pre, age_gap) ~ route, I, function(v) c(mean = mean(v), sd = sd(v), min = min(v), max = max(v)))); cat("age t-test p:", t.test(age_pre ~ route, I)$p.value, " age-gap (years between biopsies, integer ages) wilcox p:", wilcox.test(age_gap ~ route, I)$p.value, "\n"); print(table(I$route, I$age_gap))
cat("liver status pre:\n"); print(table(I$route, I$st_pre)); cat("Fisher p:", fisher.test(table(I$route, I$st_pre))$p.value, "\n"); cat("status pre -> post:\n"); print(table(I$route, paste(I$st_pre, "->", I$st_post)))
cat("type of intervention consistent pre/post:", all(I$ti_pre == I$ti_post), "\n")
cat("\n-- scan date\n"); I$same_scan <- I$scan_pre == I$scan_post; print(table(route = I$route, pre_post_same_scan_date = I$same_scan))
print(table(scan_pre = I$scan_pre, route = I$route)); print(table(scan_post = I$scan_post, route = I$route))
yr <- function(s) sub(".*/", "", s); cat("scan year pre x post by route:\n"); print(table(I$route, paste(yr(I$scan_pre), "->", yr(I$scan_post))))
# is the surgery response carried by pairs whose two arrays were scanned on different dates?
for (r in c("diet", "surgery")) { D <- if (r == "diet") Dd else Ds; ii <- I[I$route == r, ]; a <- ii$participant[ii$same_scan]; b <- ii$participant[!ii$same_scan]
  cat(r, ": same-scan-date pairs", length(a), " different", length(b), "\n")
  if (length(a) >= 5) { s1 <- pst(D[, a, drop = FALSE]); cat("   same-date subset: FDR<0.05", sum(s1$q < .05), " median|d|", median(abs(s1$d)), " null", qt(.75, length(a) - 1) / sqrt(length(a)), "\n") }
  if (length(b) >= 5) { s2 <- pst(D[, b, drop = FALSE]); cat("   different-date subset: FDR<0.05", sum(s2$q < .05), " median|d|", median(abs(s2$d)), " null", qt(.75, length(b) - 1) / sqrt(length(b)), "\n") }
  if (length(a) >= 5 && length(b) >= 5) cat("   rho(d same-date, d different-date):", cor(s1$d, s2$d, method = "spearman"), "\n") }
# surgery downsampled to 25 of 28 is moot; diet at n=25: FDR count
k25 <- replicate(100, sum(pst(Dd[, sample(28, 25)])$q < .05)); cat("diet at n = 25 (100 draws): median FDR<0.05 genes", median(k25), " range", range(k25), "\n")
# sex-restricted (women only) and NASH-at-baseline-restricted comparison
for (flt in c("female", "NASH")) { sel <- if (flt == "female") I$sex == "female" else I$st_pre == "NASH"; a <- Dd[, I$participant[sel & I$route == "diet"], drop = FALSE]; b <- Ds[, I$participant[sel & I$route == "surgery"], drop = FALSE]
  cat("restricted to", flt, ": diet n", ncol(a), " surgery n", ncol(b), " FDR diet", sum(pst(a)$q < .05), " FDR surgery", sum(pst(b)$q < .05), " rho", agree(a, b)["rho"], "\n") }
saveRDS(list(Dd = Dd, Ds = Ds, I = I), file.path(V, "liver_c11.rds"))
