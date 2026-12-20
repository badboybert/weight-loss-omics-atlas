suppressMessages(library(data.table))
root <- "<PROJECT>/signature-pivot"; raw <- file.path(root, "data/k21_series"); inc <- file.path(root, "revision_R1/06_atlas/incoming")
vd <- file.path(root, "revision_R1/04_analysis/verify_k21")
smx <- function(gse) { l <- readLines(gzfile(file.path(raw, gse, paste0(gse, "_series_matrix.txt.gz")))); l <- l[startsWith(l, "!Sample_")]; s <- strsplit(l, "\t"); k <- sapply(s, `[`, 1); v <- lapply(s, function(x) gsub('"', "", x[-1])); names(v) <- make.unique(k); v }
rd <- function(f, ...) fread(text = readLines(gzfile(f)), ...)
hg <- fread(file.path(root, "../data/annotation/hgnc_2026-12-11/hgnc_complete_set.txt"), select = c("symbol", "ensembl_gene_id", "status"), quote = "")
hg <- hg[status == "Approved" & !is.na(ensembl_gene_id) & ensembl_gene_id != ""]; h <- setNames(hg$symbol, hg$ensembl_gene_id); cat("hgnc ens->symbol", length(h), " dup ens", sum(duplicated(hg$ensembl_gene_id)), "\n")
tolog <- function(M, sym) { ok <- !is.na(sym); M <- M[ok, ]; sym <- sym[ok]; u <- sweep(M, 2, colSums(M), "/") * 1e6; keep <- rowSums(u >= 1) >= 0.2 * ncol(u); e <- log2(u[keep, ] + 1); s <- sym[keep]
  o <- order(-rowMeans(e)); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; list(e = e, cpm = u, sym = sym) }
eff <- function(e, pre, post) { D <- e[, post] - e[, pre]; n <- ncol(D); m <- rowMeans(D); s <- apply(D, 1, sd); ok <- s > 0; data.table(feature = rownames(e)[ok], effect = m[ok], se = s[ok] / sqrt(n), n = n, p = 2 * pt(-abs(m[ok] / s[ok]) * sqrt(n), n - 1), d = m[ok] / s[ok]) }
cmp <- function(t, aid) { c0 <- fread(file.path(inc, aid, "cohort_table.tsv")); cat(sprintf("[%s] mine %d features, theirs %d, common %d, only mine %d, only theirs %d\n", aid, nrow(t), nrow(c0), length(intersect(t$feature, c0$feature)), length(setdiff(t$feature, c0$feature)), length(setdiff(c0$feature, t$feature))))
  m <- merge(t, c0, by = "feature", suffixes = c("", ".c")); for (k in c("effect", "se", "d")) cat(sprintf("   max abs diff %s: %.3g", k, max(abs(m[[k]] - m[[paste0(k, ".c")]]))), "\n"); cat(sprintf("   max abs diff log10 p: %.3g ; n theirs %s\n", max(abs(log10(m$p) - log10(m$p.c))), paste(unique(c0$n), collapse = ",")))
  cat(sprintf("   BH FDR<0.05: mine %d ; theirs (BH on their p) %d ; P<0.05 mine %d\n", sum(p.adjust(t$p, "BH") < 0.05), sum(p.adjust(c0$p, "BH") < 0.05), sum(t$p < 0.05))) }
rowcor <- function(A, B) { A <- A - rowMeans(A); B <- B - rowMeans(B); rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2)) }
ident <- function(e, pre, post, ids, ntop = 150) { E <- e[rowMeans(e) > 1.5, ]; A <- E[, pre]; B <- E[, post]; n <- length(ids)
  r <- t(sapply(seq_len(n), function(i) { k <- setdiff(seq_len(n), i); cc <- rowcor(A[, k], B[, k]); sdv <- apply(cbind(A[, k], B[, k]), 1, sd); top <- order(-(cc * (sdv > 0.5)))[1:ntop]
    za <- (A[top, ] - rowMeans(A[top, k])) / sdv[top]; zb <- (B[top, ] - rowMeans(B[top, k])) / sdv[top]; c1 <- cor(za[, i], zb); c2 <- cor(zb[, i], za); c(c1[i], max(c1[-i]), rank(-c1)[i], rank(-c2)[i]) }))
  cat(sprintf("   identity (leave-one-out, %d genes): own-pair cor min %.2f median %.2f ; best other max %.2f ; pairs whose own partner is NOT the best match: %s\n", ntop, min(r[, 1]), median(r[, 1]), max(r[, 2]), paste(ids[r[, 3] > 1 | r[, 4] > 1], collapse = ",")))
  # cross-pair leak: any T0 sample highly matching another person's samples (shared participants / duplicates)
  invisible(r) }
sexrep <- function(u, sym, cols) { y <- colSums(u[sym %in% c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"), cols, drop = FALSE]); x <- u[which(sym == "XIST")[1], cols]; data.frame(s = cols, Y = round(y, 1), XIST = round(x, 1)) }

cat("\n######## GSE65540\n"); r <- readRDS(file.path(vd, "gse65540_e0.rds")); t1 <- eff(r$e, paste0(r$ids, "_T0"), paste0(r$ids, "_T3")); cmp(t1, "poitou_adipose_rna")

cat("\n######## GSE272133\n"); x <- rd(file.path(raw, "GSE272133/GSE272133_processed_data_RNASeq.tsv.gz"), sep = "\t", header = TRUE); id <- x[[1]]; M <- as.matrix(x[, -1]); storage.mode(M) <- "double"
s <- smx("GSE272133"); ti <- s[["!Sample_title"]]; ch <- s[grepl("characteristics", names(s))]; sex <- sub(".*: ", "", ch[[which(sapply(ch, function(v) grepl("^Sex", v[1])))]]); tp <- sub(".*: ", "", ch[[which(sapply(ch, function(v) grepl("^timepoint", v[1])))]]); grp <- sub(".*: ", "", ch[[which(sapply(ch, function(v) grepl("^group", v[1])))]])
cat("cols==titles set:", setequal(colnames(M), ti), " n", length(ti), "\n"); print(table(tp, suffix = sub(".*_", "", ti))); part <- sub("_w[0-9]+$", "", ti); print(table(table(part)))
cat("sex constant within participant:", all(tapply(sex, part, function(v) length(unique(v)) == 1)), " group constant:", all(tapply(grp, part, function(v) length(unique(v)) == 1)), " group matches title prefix:", all((sub("_.*", "", ti) == "OB") == grepl("non diabetic", grp)), "\n")
p1 <- !duplicated(part); print(table(sex = sex[p1], group = grp[p1])); cat("women % =", 100 * mean(tolower(sex[p1]) == "female"), "\n")
sym <- ifelse(grepl("|", id, fixed = TRUE), sub("^[^|]*\\|", "", id), NA); sym[!is.na(sym) & (startsWith(sym, "ENSG") | sym == "")] <- NA; cat("rows", length(id), " with symbol", sum(!is.na(sym)), "\n")
L <- tolog(M, sym); ids <- unique(part); pre <- paste0(ids, "_w0"); post <- paste0(ids, "_w52"); t2 <- eff(L$e, pre, post); cmp(t2, "kovac_muscle_rna"); ident(L$e, pre, post, ids)
sx <- sexrep(L$cpm, L$sym, colnames(M)); sx$label <- sex[match(sx$s, ti)]; cat("   expression sex vs label: Y CPM by label\n"); print(tapply(sx$Y, sx$label, range)); print(tapply(sx$XIST, sx$label, range))
E272133 <- L$e

cat("\n######## GSE341455\n"); x <- rd(file.path(raw, "GSE341455/GSE341455_RNA_rawTPMs.csv.gz"), header = TRUE); id <- x[[1]]; M <- as.matrix(x[, -1]); storage.mode(M) <- "double"; colnames(M) <- sub("_R_quant$", "", colnames(M))
s <- smx("GSE341455"); ti <- s[["!Sample_title"]]; lib <- sub("Library name: ", "", s[["!Sample_description"]]); ch <- s[grepl("characteristics", names(s))]; tp <- sub(".*: ", "", ch[[which(sapply(ch, function(v) grepl("^time point", v[1])))]]); sex <- sub(".*: ", "", ch[[which(sapply(ch, function(v) grepl("^Sex", v[1])))]])
cat("TPM col sums range", range(colSums(M)), "; libs==cols:", setequal(lib, colnames(M)), " unique libs", uniqueN(lib), "\n"); part <- sub("^Muscle_(Patient[0-9]+)_.*", "\\1", ti); print(table(tp, title = sub(".*_", "", ti))); print(table(table(part))); print(table(sex))
d <- data.frame(part, tp, lib, num = as.integer(sub("_L001", "", lib))); cat("library number parity vs time point:\n"); print(table(odd = d$num %% 2, d$tp)); cat("pre lib +1 == post lib for all patients:", all(sapply(split(d, d$part), function(q) q$num[q$tp != "Pre-RYGB"] - q$num[q$tp == "Pre-RYGB"] == 1)), "; patient numbers", paste(range(as.integer(sub("Patient", "", d$part))), collapse = "-"), " lib numbers", paste(range(d$num), collapse = "-"), "\n")
sym <- unname(h[sub("\\..*", "", id)]); cat("rows", length(id), " mapped", sum(!is.na(sym)), "\n"); L <- tolog(M, sym); ids <- unique(part); pre <- sapply(ids, function(p) d$lib[d$part == p & d$tp == "Pre-RYGB"]); post <- sapply(ids, function(p) d$lib[d$part == p & d$tp != "Pre-RYGB"])
t3 <- eff(L$e, pre, post); cmp(t3, "pileggi_muscle_rna"); ident(L$e, pre, post, ids); sx <- sexrep(L$cpm, L$sym, colnames(M)); cat("   Y CPM range", range(sx$Y), " XIST range", range(sx$XIST), "\n")
E341455 <- L$e; xs <- sx$XIST; names(xs) <- sx$s; cat("   XIST per pair (pre,post) sorted by pre, lowest 6:\n"); o <- order(xs[pre])[1:6]; print(rbind(pre = xs[pre][o], post = xs[post][o]))

cat("\n######## cross-series: GSE341455 vs GSE272133 shared participants?\n")
g <- intersect(rownames(E341455), rownames(E272133)); A <- E341455[g, ]; B <- E272133[g, ]; A <- A - rowMeans(A); B <- B - rowMeans(B)
# use genes that are strongly person-specific in BOTH series (bimodal genetics), judged within series
pa <- rowcor(E341455[g, pre], E341455[g, post]); ids2 <- unique(sub("_w[0-9]+$", "", colnames(E272133))); pb <- rowcor(E272133[g, paste0(ids2, "_w0")], E272133[g, paste0(ids2, "_w52")])
top <- which(pa > 0.8 & pb > 0.8); cat("genes person-specific in both (r>0.8):", length(top), "\n")
za <- t(scale(t(E341455[g[top], ]))); zb <- t(scale(t(E272133[g[top], ]))); CC <- cor(za, zb); cat("max cross-series sample correlation:", max(CC), " (within-series own-pair for comparison: 341455 median", median(diag(cor(za[, pre], za[, post]))), ", 272133 median", median(diag(cor(zb[, paste0(ids2, "_w0")], zb[, paste0(ids2, "_w52")]))), ")\n")
W1 <- cor(za); diag(W1) <- NA; own <- cbind(match(pre, colnames(za)), match(post, colnames(za))); W1o <- W1; W1o[own] <- NA; W1o[own[, 2:1]] <- NA; cat("GSE341455 max correlation between samples of DIFFERENT patients:", max(W1o, na.rm = TRUE), "\n")
W2 <- cor(zb); diag(W2) <- NA; o2 <- cbind(match(paste0(ids2, "_w0"), colnames(zb)), match(paste0(ids2, "_w52"), colnames(zb))); W2[o2] <- NA; W2[o2[, 2:1]] <- NA; cat("GSE272133 max correlation between samples of DIFFERENT participants:", max(W2, na.rm = TRUE), "\n")

cat("\n######## GSE282733\n"); f <- file.path(raw, "GSE282733/GSE282733_SAMS2_count_table.txt.gz"); l <- readLines(gzfile(f)); hd <- strsplit(l[1], "\t")[[1]]; x <- fread(text = l[-1], sep = "\t", header = FALSE); cat("header fields", length(hd), " data fields", ncol(x), "\n")
id <- x[[1]]; M <- as.matrix(x[, -1]); storage.mode(M) <- "double"; colnames(M) <- hd[(length(hd) - ncol(M) + 1):length(hd)]
s <- smx("GSE282733"); src <- s[["!Sample_source_name_ch1"]]; num <- as.integer(sub("_.*", "", src)); vis <- sub(".*_", "", src); col <- paste0(vis, "_", num)
cat("labels unique:", uniqueN(src) == length(src), "; mapped cols == table cols:", setequal(col, colnames(M)), "; visits:", paste(names(table(vis)), table(vis)), "; participants with both:", sum(table(num) == 2), "; any column number with leading zero or ambiguity:", any(grepl("_0", colnames(M))), "\n")
sym <- unname(h[sub("\\..*", "", id)]); cat("rows", length(id), " mapped", sum(!is.na(sym)), "\n"); L <- tolog(M, sym); ids <- sort(unique(num)); pre <- paste0("Pre_", ids); post <- paste0("Post_", ids)
t4 <- eff(L$e, pre, post); cmp(t4, "wang_muscle_rna"); ident(L$e, pre, post, paste0("P", ids)); sx <- sexrep(L$cpm, L$sym, colnames(M)); cat("   Y CPM range", range(sx$Y), " XIST CPM range", range(sx$XIST), " ; samples with Y CPM > 20:", sum(sx$Y > 20), "\n")
ys <- sx$Y; names(ys) <- sx$s; cat("   Y-call (CPM>20) pre vs post agree:", sum((ys[pre] > 20) == (ys[post] > 20)), "of", length(ids), "; men (pre):", sum(ys[pre] > 20), "\n")
