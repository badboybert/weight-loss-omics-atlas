suppressMessages(library(matrixStats))
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; V <- file.path(A04, "verify_c12"); TX <- "<PROJECT>/data/transcriptome"
FE <- "<PROJECT>/signature-pivot/data/features"
ps <- function(M) { n <- ncol(M); m <- rowMeans(M); s <- rowSds(M); d <- ifelse(s > 0, m / s, 0); p <- 2 * pt(-abs(d) * sqrt(n), n - 1); list(d = d, p = p, q = p.adjust(p, "BH")) }
dst <- function(M) { m <- rowMeans(M); s <- rowSds(M); ifelse(s > 0, m / s, 0) }
rint <- function(v) qnorm((rank(v) - 0.5) / length(v))
# NOTE: exact match() only; data.frame row-name indexing partial-matches (my first run was wrong for that reason)
rdf <- function(f) { t <- read.delim(file.path(FE, f), quote = "", stringsAsFactors = FALSE); t <- t[!duplicated(t$gene), ]; rownames(t) <- t$gene; t }
lo <- rdf("loeuf.tsv"); tau <- rdf("tissue_tau.tsv"); dis <- rdf("disease_assoc.tsv"); dr <- rdf("druggability.tsv"); fc <- rdf("functional_class.tsv"); loc <- rdf("transcriptome_local.tsv")
cat("transcriptome_local.tsv: genes", nrow(loc), " has_eqtl=1:", sum(loc$has_eqtl == 1), " causal_any=1:", sum(loc$causal_any == 1), " -> genes:", paste(loc$gene[loc$causal_any == 1], collapse = ","), "\n")
core <- read.delim(file.path(A04, "p13_core_genes.tsv"), quote = "")$gene
DB <- readRDS(file.path(A04, "verify_c10/DB_c10.rds"))
key <- c(gse84046_adipose = "84046_end", gse141221_adipose = "141221_end", gse43471_adipose = "43471_end", gse77962_adipose = "77962_end", gse199063_adipose = "199063_2y", gse83452_liver = "83452_liver"); DIET <- names(key)[1:4]
SIG <- lapply(DIET, function(p) { s <- ps(DB[[key[p]]]); setNames(ifelse(s$q < 0.05, sign(s$d), 0), rownames(DB[[key[p]]])) }); names(SIG) <- DIET
## ---- baseline expression, rebuilt from raw parses (rule B of verify_c08)
canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s)
cB <- function(expr, sym, base) { ok <- canon(sym) & stats::complete.cases(expr); e <- expr[ok, , drop = FALSE]; s <- sym[ok]; o <- order(-rowMeans(e[, base, drop = FALSE])); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; e[order(rownames(e)), ] }
unq <- function(x) gsub('^"|"$', "", x)
BASE <- list()
# GSE141221
sm <- read.delim(file.path(A04, "panels/gse141221_adipose.samples.tsv"), colClasses = "character")
cnt <- readRDS(file.path(A04, "verify_step2/counts141221.rds")); stopifnot(all(sm$sample %in% colnames(cnt))); cat("141221 samples.tsv:", nrow(sm), " baseline:", sum(sm$visit == "baseline"), "\n")
L <- readLines(gzfile(file.path(TX, "raw/GSE141221_series_matrix.txt.gz")), warn = FALSE); gv <- function(k) unq(strsplit(L[grepl(k, L)][1], "\t", fixed = TRUE)[[1]][-1]); u <- data.frame(title = gv("^!Sample_title"), stringsAsFactors = FALSE)
cr <- sub("_S[0-9]+$", "", u$title); u$col <- gsub("-", "_", sub("b$", "", cr)); u$individual <- sub("-[0-9]b?$", "", cr); u$cid <- paste0("CID", sub("b$", "", sub(".*-", "", cr))); u <- u[u$col %in% colnames(cnt) & !duplicated(u$col), ]
nine <- c("2-077-1", "2-077-2", "2-085-1", "2-085-2", "5-094-1", "5-094-2", "7-078-1", "9-092-1", "9-092-2"); v9 <- u[!u$individual %in% nine, ]
cat("samples.tsv set == my 'nine removed' set:", setequal(v9$col, sm$sample), " (samples.tsv minus mine:", length(setdiff(sm$sample, v9$col)), ", mine minus samples.tsv:", length(setdiff(v9$col, sm$sample)), ")\n")
lib <- colSums(cnt); cpm <- t(t(cnt[, v9$col]) / lib[v9$col]) * 1e6; kp <- rowSums(cpm >= 1) >= 0.2 * ncol(cpm)
e2s <- unlist(jsonlite::fromJSON(file.path(TX, "raw/gencode_v25_ens2sym.json"))); symB <- unname(e2s[sub("\\..*$", "", rownames(cnt))])
EB <- cB(log2(cpm[kp, ] + 1), symB[kp], v9$col[v9$cid == "CID1"]); g <- rownames(DB[["141221_end"]]); stopifnot(setequal(rownames(EB), g))
bs <- intersect(sm$sample[sm$visit == "baseline"], colnames(EB)); cat("141221 baseline samples used:", length(bs), "of", sum(sm$visit == "baseline"), "\n"); BASE$gse141221_adipose <- rowMeans(EB[g, bs]); rm(cnt, cpm, EB); invisible(gc())
# liver
sm <- read.delim(file.path(A04, "panels/gse83452_liver.samples.tsv"), colClasses = "character"); x <- readRDS(file.path(A04, "verify_step2/sm_GSE83452.rds")); pl <- readRDS(file.path(A04, "verify_step2/pairs_GSE83452.rds"))
p2s <- unlist(jsonlite::fromJSON(file.path(TX, "raw/gpl16686_probe2sym_reporter.json"))); sym <- unname(p2s[rownames(x$expr)]); use <- c(pl$pre, pl$post)
ok <- canon(sym) & stats::complete.cases(x$expr[, use]); e <- x$expr[ok, ]; s <- sym[ok]; o <- order(-rowMeans(e[, pl$pre])); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]
g <- rownames(DB[["83452_liver"]]); stopifnot(setequal(rownames(e), g)); bs <- sm$sample[sm$visit == "baseline"]; cat("liver samples.tsv:", nrow(sm), " baseline:", length(bs), " in raw parse:", sum(bs %in% colnames(e)), " | paired baseline arrays (53):", 53, "\n")
BASE$gse83452_liver <- rowMeans(e[g, intersect(bs, colnames(e))], na.rm = TRUE); BASE$gse83452_liver_pairedonly <- rowMeans(e[g, read.delim(file.path(A04, "effects/gse83452_liver__baseline_to_end.pairs.tsv"), colClasses = "character")$pre])
# GSE84046
sm <- read.delim(file.path(A04, "panels/gse84046_adipose.samples.tsv"), colClasses = "character"); x <- readRDS(file.path(A04, "verify_p12/sm_GSE84046.rds")); m <- x$meta
Ln <- readLines(gzfile(file.path(TX, "raw/GPL11532.annot.gz")), warn = FALSE); b <- which(Ln == "!platform_table_begin"); en <- which(Ln == "!platform_table_end"); tab <- read.delim(text = Ln[(b + 1):(en - 1)], quote = "", stringsAsFactors = FALSE, check.names = FALSE)
sym <- tab[["Gene symbol"]][match(rownames(x$expr), as.character(tab$ID))]; tv <- m[["time of sampling (before/after)"]]; E <- cB(x$expr, sym, m$gsm[tv == "before"]); g <- rownames(DB[["84046_end"]]); stopifnot(setequal(rownames(E), g))
bs <- sm$sample[sm$visit == "baseline"]; cat("84046 baseline samples:", length(bs), " in parse:", sum(bs %in% colnames(E)), "\n"); BASE$gse84046_adipose <- rowMeans(E[g, bs])

design <- function(p, base = BASE[[p]]) { g <- rownames(DB[[key[p]]]); X <- data.frame(intercept = rep(1, length(g)), row.names = g); X$baseline_expression <- rint(base[g])
  for (z in list(list("LOEUF", lo, "loeuf", identity), list("tissue_specificity_tau", tau, "tau", identity), list("log_gwas_associations", dis, "n_gwas_assoc", log1p))) { v <- z[[4]](as.numeric(z[[2]][[z[[3]]]][match(g, z[[2]]$gene)])); X[[paste0(z[[1]], "_missing")]] <- as.numeric(is.na(v)); v[is.na(v)] <- mean(v, na.rm = TRUE); X[[z[[1]]]] <- (v - mean(v)) / sd(v) }
  f0 <- function(v) { v <- as.numeric(v); v[is.na(v)] <- 0; v }
  X$druggable <- f0(dr$druggable[match(g, dr$gene)]); for (c in c("is_secreted", "is_membrane", "is_enzyme", "is_tf", "is_kinase")) X[[c]] <- f0(fc[[c]][match(g, fc$gene)]); X$has_cis_eqtl <- f0(loc$has_eqtl[match(g, loc$gene)]); X$genetic_support_cardiometabolic <- f0(loc$causal_any[match(g, loc$gene)])
  if (p %in% DIET) { o <- sapply(setdiff(DIET, p), function(q) { v <- SIG[[q]][g]; v[is.na(v)] <- 0; v }); X$changed_in_other_cohorts <- as.numeric(rowSums(o == 1) >= 2 | rowSums(o == -1) >= 2) } else X$changed_in_other_cohorts <- as.numeric(g %in% core)
  X[, c(TRUE, sapply(X[-1], sd) > 0)] }
fit <- function(Xm, D) { y <- rint(abs(dst(D))); drop(solve(crossprod(Xm), crossprod(Xm, y))) }
pp <- read.delim(file.path(A04, "p6_per_panel.tsv"), quote = "", stringsAsFactors = FALSE)
RES <- list()
for (p in c("gse141221_adipose", "gse83452_liver", "gse84046_adipose")) { X <- design(p); Xm <- as.matrix(X); D <- DB[[key[p]]]; est <- fit(Xm, D); f <- pp[pp$panel == p, ]; j <- match(f$annotation, names(est))
  cnt <- sapply(f$annotation, function(a) if (all(X[[a]] %in% c(0, 1))) sum(X[[a]] != 0) else if (paste0(a, "_missing") %in% names(X)) sum(X[[paste0(a, "_missing")]] == 0) else nrow(X))
  cat(sprintf("\n%s: genes %d, design columns %d; max |coef mine - file| = %.2e ; genes_with_annotation identical: %s\n", p, nrow(X), ncol(X), max(abs(est[j] - f$coef)), all(cnt == f$genes_with_annotation)))
  print(data.frame(annotation = f$annotation, n_genes = cnt, coef_file = round(f$coef, 4), coef_mine = round(est[j], 4), lo = round(f$lo, 3), hi = round(f$hi, 3)), row.names = FALSE)
  cat("  missing-indicator coefficients (not reported in the table):", paste(names(est)[grepl("_missing", names(est))], round(est[grepl("_missing", names(est))], 3), collapse = "; "), "\n")
  y <- rint(abs(dst(D))); cat(sprintf("  R2 full %.4f ; R2 baseline only %.4f ; R2 baseline+changed_in_other %.4f ; raw Spearman(|d|, tau) %.3f\n", summary(lm(y ~ Xm[, -1]))$r.squared, cor(y, X$baseline_expression)^2, summary(lm(y ~ X$baseline_expression + X$changed_in_other_cohorts))$r.squared, cor(y, X$tissue_specificity_tau, method = "spearman")))
  if (p == "gse83452_liver") { X2 <- design(p, BASE$gse83452_liver_pairedonly); cat("  liver, baseline from the 53 paired arrays only: max |coef diff vs file|", max(abs(fit(as.matrix(X2), D)[j] - f$coef)), "\n") }
  RES[[p]] <- list(X = Xm, est = est, j = j, f = f) }
## leak check: changed_in_other for a diet panel uses only the other cohorts' matrices (by construction above); participants shared between cohorts?
ids <- lapply(key[DIET], function(k) colnames(DB[[k]])); cat("\nparticipant-ID overlaps between diet cohorts (IDs are cohort-local; GSE84046 and GSE77962 are different studies):", sapply(combn(4, 2, simplify = FALSE), function(z) length(intersect(ids[[z[1]]], ids[[z[2]]]))), "\n")
## bootstrap SD, own draws
set.seed(612)
for (p in c("gse83452_liver", "gse141221_adipose")) { r <- RES[[p]]; D <- DB[[key[p]]]; n <- ncol(D); bt <- t(replicate(200, fit(r$X, D[, sample(n, n, replace = TRUE)]))); sdm <- colSds(bt)[r$j]; sdf <- (r$f$hi - r$f$lo) / (2 * 1.96)
  cat(sprintf("\n%s bootstrap SD (200 own draws) vs file-implied SD: ratio mine/file range %.2f-%.2f\n", p, min(sdm / sdf), max(sdm / sdf))); print(data.frame(annotation = r$f$annotation, sd_file = round(sdf, 4), sd_mine = round(sdm, 4), boot_mean_minus_est = round(colMeans(bt)[r$j] - r$est[r$j], 4)), row.names = FALSE) }
## summary arithmetic from the per-panel file
sm <- read.delim(file.path(A04, "p6_summary.tsv"), quote = "", stringsAsFactors = FALSE); mx <- 0
for (a in sm$annotation) { g <- pp$coef[pp$annotation == a]; k <- length(g); m <- mean(g); s <- sd(g); tq <- qt(.975, k - 1); w <- sm[sm$annotation == a, ]
  mx <- max(mx, abs(c(m - w$mean_coef, m - tq * s / sqrt(k) - w$ci_lo, m + tq * s / sqrt(k) - w$ci_hi, m - tq * s * sqrt(1 + 1 / k) - w$pred_lo, m + tq * s * sqrt(1 + 1 / k) - w$pred_hi))) }
cat("\np6_summary arithmetic (mean, t CI, prediction interval) max abs diff:", mx, "\n")
w <- reshape(pp[, c("panel", "annotation", "coef")], idvar = "annotation", timevar = "panel", direction = "wide"); names(w) <- sub("coef.gse", "", names(w)); print(cbind(w[1], round(w[-1], 3)), row.names = FALSE)
cat("genes carrying each 0/1 annotation per panel:\n"); w2 <- reshape(pp[, c("panel", "annotation", "genes_with_annotation")], idvar = "annotation", timevar = "panel", direction = "wide"); names(w2) <- sub("genes_with_annotation.gse", "", names(w2)); print(w2, row.names = FALSE)
