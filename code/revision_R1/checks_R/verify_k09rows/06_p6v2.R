suppressMessages(library(data.table)); options(width = 250)
F <- "../../data/features"; rd <- function(f) { t <- fread(file.path(F, f), sep = "\t", quote = ""); t[!duplicated(gene)] }
lo <- rd("loeuf.tsv"); tau <- rd("tissue_tau.tsv"); dis <- rd("disease_assoc.tsv"); dr <- rd("druggability.tsv"); fc <- rd("functional_class.tsv"); loc <- rd("transcriptome_local.tsv")
core <- fread("p13_core_genes.tsv")$gene
PAN <- c("gse84046_adipose", "gse141221_adipose", "gse43471_adipose", "gse77962_adipose", "gse199063_adipose", "gse83452_liver"); DIET <- PAN[1:4]
rint <- function(v) qnorm((rank(v) - 0.5) / length(v))
dstat <- function(D) { m <- rowMeans(D); s <- sqrt(rowSums((D - m)^2) / (ncol(D) - 1)); list(d = ifelse(s > 0, m / s, 0), m = m, s = s) }
EX <- list(); DIFF <- list(); SM <- list(); SIG <- list()
for (p in PAN) { e <- fread(sprintf("verify_k09rows/pq/%s.expr.tsv", p)); M <- as.matrix(e[, -1]); rownames(M) <- e$gene; stopifnot(!anyNA(M), !anyDuplicated(e$gene))
  sm <- fread(sprintf("panels/%s.samples.tsv", p), colClasses = "character"); pr <- fread(sprintf("effects/%s__baseline_to_end.pairs.tsv", p), colClasses = "character")
  # check pairs against the samples table
  vpre <- sm$visit[match(pr$pre, sm$sample)]; vpost <- sm$visit[match(pr$post, sm$sample)]; same <- sm$participant[match(pr$pre, sm$sample)] == sm$participant[match(pr$post, sm$sample)]
  cat(sprintf("%s: genes %d samples %d | pairs %d, pre visits {%s}, post visits {%s}, same participant %s, unique participants %s | baseline samples in table %d (of which in pairs %d)\n", p, nrow(M), ncol(M), nrow(pr),
      paste(unique(vpre), collapse = ","), paste(unique(vpost), collapse = ","), all(same), !anyDuplicated(pr$participant), sum(sm$visit == "baseline"), sum(sm$sample[sm$visit == "baseline"] %in% pr$pre)))
  EX[[p]] <- M; SM[[p]] <- sm; DIFF[[p]] <- M[, pr$post] - M[, pr$pre] }
for (p in DIET) { s <- dstat(DIFF[[p]]); n <- ncol(DIFF[[p]]); pv <- 2 * pt(abs(s$d) * sqrt(n), n - 1, lower.tail = FALSE); SIG[[p]] <- setNames(ifelse(p.adjust(pv, "BH") < 0.05, sign(s$d), 0), rownames(DIFF[[p]])) }
design <- function(p, with_sd = TRUE, bl_cols = NULL) { g <- rownames(DIFF[[p]]); sm <- SM[[p]]; if (is.null(bl_cols)) bl_cols <- sm$sample[sm$visit == "baseline"]; bl <- EX[[p]][, bl_cols]
  X <- data.table(baseline_expression = rint(rowMeans(bl))); if (with_sd) X[, baseline_between_person_sd := rint(apply(bl, 1, sd))]
  for (a in list(list("LOEUF", lo$loeuf[match(g, lo$gene)]), list("tissue_specificity_tau", tau$tau[match(g, tau$gene)]), list("log_gwas_associations", log1p(dis$n_gwas_assoc[match(g, dis$gene)])))) {
    v <- as.numeric(a[[2]]); X[, (paste0(a[[1]], "_missing")) := as.numeric(is.na(v))]; v[is.na(v)] <- mean(v, na.rm = TRUE); X[, (a[[1]]) := (v - mean(v)) / sd(v)] }
  z0 <- function(v) { v <- as.numeric(v); v[is.na(v)] <- 0; v }
  X[, druggable := z0(dr$druggable[match(g, dr$gene)])]
  for (c in c("is_secreted", "is_membrane", "is_enzyme", "is_tf", "is_kinase")) X[, (c) := z0(fc[[c]][match(g, fc$gene)])]
  X[, in_cis_eqtl_gene_list := z0(loc$has_eqtl[match(g, loc$gene)])]
  if (p %in% DIET) { o <- sapply(setdiff(DIET, p), function(q) { v <- SIG[[q]][g]; v[is.na(v)] <- 0; v }); X[, changed_in_other_cohorts := as.numeric(rowSums(o == 1) >= 2 | rowSums(o == -1) >= 2)] } else X[, changed_in_other_cohorts := as.numeric(g %in% core)]
  X <- X[, which(sapply(X, sd) > 0), with = FALSE]; cbind(intercept = 1, as.matrix(X)) }
proj <- fread("p6v2_per_panel.tsv"); proj1 <- fread("p6_per_panel.tsv"); out <- list(); extra <- list()
for (p in PAN) { X <- design(p); D <- DIFF[[p]]; s <- dstat(D); y <- rint(abs(s$d)); Q <- qr(X); stopifnot(Q$rank == ncol(X)); est <- qr.coef(Q, y)
  X1 <- design(p, FALSE); est1 <- qr.coef(qr(X1), y)
  keep <- !colnames(X) %in% "intercept" & !grepl("_missing$", colnames(X))
  nann <- sapply(colnames(X)[keep], function(nm) if (all(X[, nm] %in% c(0, 1))) sum(X[, nm] != 0) else if (paste0(nm, "_missing") %in% colnames(X)) sum(X[, paste0(nm, "_missing")] == 0) else nrow(X))
  t <- data.table(panel = p, annotation = colnames(X)[keep], my_coef = est[keep], my_n_annot = nann); t <- merge(t, proj[panel == p, .(annotation, coef, lo, hi, genes, n, genes_with_annotation)], by = "annotation", sort = FALSE)
  t[, my_coef_expr_only := est1[annotation]]; t <- merge(t, proj1[panel == p, .(annotation, coef1 = coef, lo1 = lo, hi1 = hi)], by = "annotation", all.x = TRUE, sort = FALSE)
  t[, my_genes := nrow(X)]; t[, my_n := ncol(D)]; out[[p]] <- t
  # (a) correlation of the two baseline covariates; (b) coupling
  bx <- X[, "baseline_expression"]; bs <- X[, "baseline_between_person_sd"]; sm <- SM[[p]]; bl <- EX[[p]][, sm$sample[sm$visit == "baseline"]]
  rsdc <- rint(s$s); rabsm <- rint(abs(s$m))
  e_m <- qr.coef(Q, rabsm)["baseline_between_person_sd"]; e_s <- qr.coef(Q, rsdc)["baseline_between_person_sd"]
  # baseline SD computed only from participants NOT in the change analysis, where there are any
  pr <- fread(sprintf("effects/%s__baseline_to_end.pairs.tsv", p), colClasses = "character"); other <- setdiff(sm$sample[sm$visit == "baseline"], pr$pre)
  e_other <- NA; r_other <- NA; if (length(other) >= 10) { Xo <- X; Xo[, "baseline_between_person_sd"] <- rint(apply(EX[[p]][, other], 1, sd)); e_other <- qr.coef(qr(Xo), y)["baseline_between_person_sd"]; r_other <- cor(Xo[, "baseline_between_person_sd"], bs) }
  extra[[p]] <- data.table(panel = p, n_baseline_samples = ncol(bl), n_pairs = ncol(D), cor_rint_mean_sd = cor(bx, bs), spearman_mean_sd = cor(rowMeans(bl), apply(bl, 1, sd), method = "spearman"),
    cor_bsd_sdchange = cor(bs, rsdc), cor_bsd_absmean = cor(bs, rabsm), cor_bsd_outcome = cor(bs, y), coef_bsd_outcome = est["baseline_between_person_sd"], coef_bsd_on_absmeanchange = e_m, coef_bsd_on_sdchange = e_s,
    n_baseline_not_in_pairs = length(other), coef_bsd_from_unpaired_baselines = e_other, cor_with_all_baseline_sd = r_other, R2 = 1 - sum(qr.resid(Q, y)^2) / sum((y - mean(y))^2)) }
O <- rbindlist(out); O[, dcoef := my_coef - coef]; cat("\nmax |my coef - project coef| (v2):", max(abs(O$dcoef)), "; genes equal:", all(O$my_genes == O$genes), "; n equal:", all(O$my_n == O$n), "; genes_with_annotation equal:", all(O$my_n_annot == O$genes_with_annotation), "\n")
cat("max |my expression-only coef - p6_per_panel coef|:", max(abs(O$my_coef_expr_only - O$coef1), na.rm = TRUE), "\n")
fwrite(O, "verify_k09rows/out_p6v2_refit.tsv", sep = "\t"); E <- rbindlist(extra); fwrite(E, "verify_k09rows/out_p6v2_coupling.tsv", sep = "\t"); print(E[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
# summary arithmetic on the project's per-panel table
S <- proj[, { k <- .N; m <- mean(coef); s <- sd(coef); tq <- qt(0.975, k - 1); .(panels = k, mean_coef = m, ci_lo = m - tq * s / sqrt(k), ci_hi = m + tq * s / sqrt(k), pred_lo = m - tq * s * sqrt(1 + 1 / k), pred_hi = m + tq * s * sqrt(1 + 1 / k), min = min(coef), max = max(coef), excl0 = sum(lo > 0 | hi < 0), pos = sum(coef > 0)) }, by = annotation]
ps <- fread("p6v2_summary.tsv"); x <- merge(S, ps, by = "annotation", suffixes = c("", ".p"))
cat("\nsummary arithmetic vs p6v2_summary.tsv: max abs diff over mean/ci/pred/min/max:", max(abs(as.matrix(x[, .(mean_coef - mean_coef.p, ci_lo - ci_lo.p, ci_hi - ci_hi.p, pred_lo - pred_lo.p, pred_hi - pred_hi.p, min - min.p, max - max.p)]))), "; counts equal:", all(x$excl0 == x$panels_with_ci_excluding_0 & x$pos == x$panels_positive), "\n")
print(S[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
# (c) v2 vs expression-only (project files)
cmp <- merge(proj[, .(panel, annotation, coef, lo, hi)], proj1[, .(panel, annotation, coef1 = coef, lo1 = lo, hi1 = hi)], by = c("panel", "annotation")); cmp[, `:=`(ex = lo > 0 | hi < 0, ex1 = lo1 > 0 | hi1 < 0, d = coef - coef1)]
cat("\nper-panel changes v2 vs expression-only (sign flip, exclusion flip, or |diff| > 0.02):\n"); print(cmp[sign(coef) != sign(coef1) | ex != ex1 | abs(d) > 0.02][, .(panel, annotation, expr_only = round(coef1, 3), ci1 = sprintf("%+.3f,%+.3f", lo1, hi1), v2 = round(coef, 3), ci2 = sprintf("%+.3f,%+.3f", lo, hi), diff = round(d, 3), signflip = sign(coef) != sign(coef1), exclflip = ex != ex1)])
ps1 <- fread("p6_summary.tsv"); sc <- merge(ps, ps1, by = "annotation", suffixes = c("", ".1")); sc[, `:=`(d = mean_coef - mean_coef.1, ex = ci_lo > 0 | ci_hi < 0, ex1 = ci_lo.1 > 0 | ci_hi.1 < 0)]
cat("\nsummary v2 vs expression-only:\n"); print(sc[, .(annotation, mean1 = round(mean_coef.1, 3), ci1 = sprintf("%+.3f,%+.3f", ci_lo.1, ci_hi.1), mean2 = round(mean_coef, 3), ci2 = sprintf("%+.3f,%+.3f", ci_lo, ci_hi), diff = round(d, 3), signflip = sign(mean_coef) != sign(mean_coef.1), ci_excl_flip = ex != ex1, n_excl1 = panels_with_ci_excluding_0.1, n_excl2 = panels_with_ci_excluding_0, pos1 = panels_positive.1, pos2 = panels_positive)])
# bootstrap plausibility: 50 participant-bootstrap refits for two panels
for (p in c("gse84046_adipose", "gse77962_adipose")) { X <- design(p); Q <- qr(X); D <- DIFF[[p]]; n <- ncol(D); set.seed(11)
  bt <- t(replicate(50, qr.coef(Q, rint(abs(dstat(D[, sample.int(n, n, TRUE)])$d))))); sdv <- apply(bt, 2, sd); est <- qr.coef(Q, rint(abs(dstat(D)$d)))
  t <- proj[panel == p]; t[, `:=`(proj_sd = (hi - lo) / 3.92, my_sd50 = sdv[annotation], boot_mean_shift = colMeans(bt)[annotation] - est[annotation])]; t[, ratio := my_sd50 / proj_sd]
  cat("\nbootstrap (50 refits) for", p, "\n"); print(t[, .(annotation, coef = round(coef, 3), proj_sd = round(proj_sd, 4), my_sd50 = round(my_sd50, 4), ratio = round(ratio, 2), boot_mean_shift = round(boot_mean_shift, 3))]) }
