# verify_c08 task 2, part 1: within-person change matrices from the raw deposits, with the IDENTITY corrections
# applied by my own code, and a check of every current pair list (effects/*.pairs.tsv) against what
# IDENTITY + the builder's rules imply.
# Raw parses reused (R-made caches of the raw deposits, checked here for size): verify_p12/sm_GSE*.rds,
# verify_step2/counts141221.rds, gtf_genes.rds, verify_p12/hta_annot_cut.tsv. No pair list and no gene matrix of an
# earlier check is reused.
# Gene rules:  B = the analyst's rule re-implemented from its description (one probe / Ensembl ID per canonical
#                  symbol by highest mean in BASELINE samples; RNA-seq log2(CPM+1), CPM >= 1 in >= 20 % of samples)
#              A = mine: mean of all probes that map to exactly one symbol; RNA-seq counts summed per symbol,
#                  log2(CPM+0.5), mean count >= 10 in the paired samples
#              C = mine, second: probe with the highest VARIANCE across all samples (arrays only; RNA-seq as A)
TX  <- "<PROJECT>/data/transcriptome"
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
V <- file.path(A04, "verify_c08"); V12 <- file.path(A04, "verify_p12"); VS2 <- file.path(A04, "verify_step2")
unq <- function(x) gsub('^"|"$', "", x)
read_geo_annot <- function(path) { L <- readLines(gzfile(path), warn = FALSE); b <- which(L == "!platform_table_begin"); e <- which(L == "!platform_table_end")
  tab <- read.delim(text = L[(b + 1):(e - 1)], header = TRUE, quote = "", stringsAsFactors = FALSE, check.names = FALSE); stopifnot(nrow(tab) > 5000)
  data.frame(ID = as.character(tab$ID), symbol = tab[["Gene symbol"]], stringsAsFactors = FALSE) }
canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s)
single <- function(s) !is.na(s) & s != "" & !grepl("///", s, fixed = TRUE)
cB <- function(expr, sym, base) { ok <- canon(sym) & stats::complete.cases(expr); e <- expr[ok, , drop = FALSE]; s <- sym[ok]
  o <- order(-rowMeans(e[, base, drop = FALSE])); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; e[order(rownames(e)), ] }
cA <- function(expr, sym) { ok <- single(sym) & stats::complete.cases(expr); s <- rowsum(expr[ok, , drop = FALSE], sym[ok]); s / as.vector(table(sym[ok])[rownames(s)]) }
cC <- function(expr, sym) { ok <- single(sym) & stats::complete.cases(expr); e <- expr[ok, , drop = FALSE]; s <- sym[ok]; v <- apply(e, 1, var)
  o <- order(-v); e <- e[o, ]; s <- s[o]; k <- !duplicated(s); e <- e[k, ]; rownames(e) <- s[k]; e[order(rownames(e)), ] }
D <- list(A = list(), B = list(), C = list()); PAIRS <- list(); log_pairs <- NULL
add <- function(name, E, pre, post, ids, file) { stopifnot(length(pre) == length(post), length(pre) > 0, !any(duplicated(c(pre, post))), !anyNA(c(pre, post)), !any(duplicated(ids)))
  for (r in names(E)) { d <- E[[r]][, post, drop = FALSE] - E[[r]][, pre, drop = FALSE]; colnames(d) <- ids; D[[r]][[name]] <<- d }
  mine <- data.frame(participant = ids, pre = pre, post = post, stringsAsFactors = FALSE); PAIRS[[name]] <<- mine
  cl <- read.delim(file.path(A04, "effects", paste0(file, ".pairs.tsv")), colClasses = "character", stringsAsFactors = FALSE)
  a <- paste(mine$participant, mine$pre, mine$post); b <- paste(cl$participant, cl$pre, cl$post)
  log_pairs <<- rbind(log_pairs, data.frame(contrast = file, n_mine = nrow(mine), n_file = nrow(cl), identical_set = setequal(a, b), same_order = identical(a, b), only_mine = length(setdiff(a, b)), only_file = length(setdiff(b, a)),
                                            genes_B = nrow(E$B), stringsAsFactors = FALSE))
  if (!setequal(a, b)) { cat("PAIR LIST DIFFERS", file, "\n only mine:", head(setdiff(a, b), 6), "\n only file:", head(setdiff(b, a), 6), "\n") }
  # order my matrices like the file (bootstrap-irrelevant, but keeps columns comparable)
}

## ---- GSE84046 (no IDENTITY entry)
a1 <- read_geo_annot(file.path(TX, "raw/GPL11532.annot.gz"))
x <- readRDS(file.path(V12, "sm_GSE84046.rds")); m <- x$meta; stopifnot(nrow(x$expr) > 30000); sym <- a1$symbol[match(rownames(x$expr), a1$ID)]
tv <- m[["time of sampling (before/after)"]]; stopifnot(!any(duplicated(paste(m$subjectid, tv)))); ids <- sort(intersect(m$subjectid[tv == "before"], m$subjectid[tv == "after"]))
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$subjectid, tv))]
add("84046_end", list(A = cA(x$expr, sym), B = cB(x$expr, sym, m$gsm[tv == "before"]), C = cC(x$expr, sym)), g(ids, "before"), g(ids, "after"), ids, "gse84046_adipose__baseline_to_end")

## ---- GSE77962: IDENTITY exchange of GSM2062528 and GSM2062531 (end-of-diet arrays of subjects 25 and 26)
x <- readRDS(file.path(V12, "sm_GSE77962.rds")); m <- x$meta; stopifnot(nrow(x$expr) > 30000); sym <- a1$symbol[match(rownames(x$expr), a1$ID)]; tp <- m[["time point"]]
i <- match("GSM2062528", m$gsm); j <- match("GSM2062531", m$gsm); stopifnot(tp[i] == tp[j], tp[i] == "after weight loss period"); cat("77962 exchange:", m$subject_id[i], "<->", m$subject_id[j], " arms", m$treatment[i], "/", m$treatment[j], " sex", m$Sex[i], "/", m$Sex[j], "\n")
m$pid <- m$subject_id; m$pid[c(i, j)] <- m$subject_id[c(j, i)]; stopifnot(!any(duplicated(paste(m$pid, tp))))
E <- list(A = cA(x$expr, sym), B = cB(x$expr, sym, m$gsm[tp == "at study start"]), C = cC(x$expr, sym))
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$pid, tp))]; b <- "at study start"; e <- "after weight loss period"; s <- "after weight stable period"
has <- function(v) m$pid[tp == v]; i2 <- sort(intersect(has(b), has(e))); i3 <- sort(intersect(i2, has(s)))
arm <- tapply(m$treatment, m$pid, function(z) { stopifnot(length(unique(z)) == 1); z[1] })
cat("77962: participants", length(unique(m$pid)), " with b+e", length(i2), " all three", length(i3), " arms all3:"); print(table(arm[i3]))
add("77962_end", E, g(i2, b), g(i2, e), i2, "gse77962_adipose__baseline_to_end")
add("77962_end_all3", E, g(i3, b), g(i3, e), i3, "gse77962_adipose__baseline_to_end_all3"); add("77962_stable", E, g(i3, b), g(i3, s), i3, "gse77962_adipose__baseline_to_stable"); add("77962_rebound", E, g(i3, e), g(i3, s), i3, "gse77962_adipose__end_to_stable")
Lc <- i2[arm[i2] == "low-calorie diet"]; Vc <- i2[arm[i2] == "very-low-calorie diet"]
add("77962_end_LCD", E, g(Lc, b), g(Lc, e), Lc, "gse77962_adipose__baseline_to_end_LCD"); add("77962_end_VLCD", E, g(Vc, b), g(Vc, e), Vc, "gse77962_adipose__baseline_to_end_VLCD")

## ---- GSE43471 (no IDENTITY entry): unlogged; log2(max(x,1)); replicate arrays averaged per participant x visit
x <- readRDS(file.path(V12, "sm_GSE43471.rds")); m <- x$meta; a2 <- read_geo_annot(file.path(TX, "raw/GPL6947.annot.gz"))
el <- log2(pmax(x$expr, 1)); vv <- c(baseline = "baseline", "6 month" = "end_wl")[m[["time point"]]]; stopifnot(!anyNA(vv)); key <- paste0("P", m$participant_id, "_", vv)
ea <- sapply(unique(key), function(k) rowMeans(el[, key == k, drop = FALSE])); sym <- a2$symbol[match(rownames(ea), a2$ID)]
mk <- m[!duplicated(key), ]; mk$key <- unique(key); mk$v <- vv[!duplicated(key)]
grp <- tapply(m[["sample group"]], m$participant_id, function(z) { stopifnot(length(unique(z)) == 1); z[1] })
E <- list(A = cA(ea, sym), B = cB(ea, sym, mk$key[mk$v == "baseline"]), C = cC(ea, sym))
ids <- sort(intersect(mk$participant_id[mk$v == "baseline"], mk$participant_id[mk$v == "end_wl"])); dd <- ids[grp[ids] %in% c("diet", "diet+exercise")]
cat("43471: arrays", ncol(el), " participant x visit", ncol(ea), " diet arms pairs", length(dd), "\n")
add("43471_end", E, paste0("P", dd, "_baseline"), paste0("P", dd, "_end_wl"), dd, "gse43471_adipose__baseline_to_end")

## ---- GSE199063: IDENTITY drop_samples GSM5963642, GSM5963647 (5-year arrays of D71, D80)
x <- readRDS(file.path(V12, "sm_GSE199063.rds")); m0 <- x$meta; stopifnot(nrow(x$expr) > 60000)
h <- read.delim(file.path(V12, "hta_annot_cut.tsv"), quote = "", stringsAsFactors = FALSE, check.names = FALSE)
sp <- strsplit(h$gene_assignment, " /// ", fixed = TRUE)
first <- vapply(sp, function(z) { f <- trimws(strsplit(z[1], "//", fixed = TRUE)[[1]]); if (length(f) >= 2 && !f[2] %in% c("", "---")) f[2] else NA_character_ }, "")
nsym <- vapply(sp, function(z) length(unique(na.omit(vapply(strsplit(z, "//", fixed = TRUE), function(f) if (length(f) >= 2) trimws(f[2]) else NA_character_, "")))), 1L)
rows <- grepl("^(TC|HTA)", rownames(x$expr)); e <- x$expr[rows, ]; hh <- match(rownames(e), h$ID)
drop <- c("GSM5963642", "GSM5963647"); stopifnot(all(drop %in% m0$gsm)); print(m0[m0$gsm %in% drop, c("gsm", "title")])
m <- m0[!m0$gsm %in% drop, ]; stopifnot(!any(duplicated(paste(m$subject_id, m$time_point)[m$time_point != "Control"])))
uq <- ifelse(nsym[hh] == 1, first[hh], NA)
E <- list(A = cA(e, uq), B = cB(e, first[hh], m0$gsm[m0$time_point == "Baseline"]), C = cC(e, uq))
g <- function(id, v) m$gsm[match(paste(id, v), paste(m$subject_id, m$time_point))]; has <- function(v) m$subject_id[m$time_point == v]
i2 <- sort(intersect(has("Baseline"), has("2_year"))); i5 <- sort(intersect(has("Baseline"), has("5_year"))); i25 <- sort(intersect(has("2_year"), has("5_year")))
add("199063_2y", E, g(i2, "Baseline"), g(i2, "2_year"), i2, "gse199063_adipose__baseline_to_end"); add("199063_5y", E, g(i5, "Baseline"), g(i5, "5_year"), i5, "gse199063_adipose__baseline_to_year5")
add("199063_2y_to_5y", E, g(i25, "2_year"), g(i25, "5_year"), i25, "gse199063_adipose__year2_to_year5")

## ---- GSE141221: nine sex-change participants removed in the builder; IDENTITY drops 4-066-1 and 6-099-2 AFTERWARDS
## (so the analyst's CPM filter and baseline-mean choice still see those two; reproduced here for rule B)
cnt <- readRDS(file.path(VS2, "counts141221.rds")); gt <- readRDS(file.path(VS2, "gtf_genes.rds")); stopifnot(nrow(cnt) > 30000, ncol(cnt) == 997)
L <- readLines(gzfile(file.path(TX, "raw/GSE141221_series_matrix.txt.gz")), warn = FALSE)
gv <- function(k) unq(strsplit(L[grepl(k, L)][1], "\t", fixed = TRUE)[[1]][-1]); u <- data.frame(gsm = gv("^!Sample_geo_accession"), title = gv("^!Sample_title"), stringsAsFactors = FALSE)
core <- sub("_S[0-9]+$", "", u$title); u$col <- gsub("-", "_", sub("b$", "", core)); u$individual <- sub("-[0-9]b?$", "", core); u$cid <- paste0("CID", sub("b$", "", sub(".*-", "", core)))
u <- u[u$col %in% colnames(cnt) & !duplicated(u$col), ]; cat("141221 samples with counts:", nrow(u), "\n"); stopifnot(!any(duplicated(paste(u$individual, u$cid))))
nine <- c("2-077-1", "2-077-2", "2-085-1", "2-085-2", "5-094-1", "5-094-2", "7-078-1", "9-092-1", "9-092-2"); two <- c("4-066-1", "6-099-2"); stopifnot(all(c(nine, two) %in% u$individual))
js <- jsonlite::fromJSON(file.path(TX, "raw/gencode_v25_ens2sym.json")); e2s <- unlist(js); symB <- unname(e2s[sub("\\..*$", "", rownames(cnt))])
symA <- gt$name[match(sub("\\..*$", "", rownames(cnt)), sub("\\..*$", "", gt$id))]; cat("symbols json:", sum(!is.na(symB)), " gtf:", sum(!is.na(symA)), " disagree:", sum(symA != symB, na.rm = TRUE), "\n")
v9 <- u[!u$individual %in% nine, ]; v <- u[!u$individual %in% c(nine, two), ]
lib <- colSums(cnt); cpm <- t(t(cnt[, v9$col]) / lib[v9$col]) * 1e6; kp <- rowSums(cpm >= 1) >= 0.2 * ncol(cpm)
EB <- cB(log2(cpm[kp, ] + 1), symB[kp], v9$col[v9$cid == "CID1"])
k <- function(id, c) v$col[match(paste(id, c), paste(v$individual, v$cid))]; has <- function(c) v$individual[v$cid == c]
i2 <- sort(intersect(has("CID1"), has("CID2"))); i3 <- sort(intersect(i2, has("CID3")))
gc <- rowsum(cnt[!is.na(symA), ], symA[!is.na(symA)]); cpmA <- t(t(gc) / lib) * 1e6; EA <- log2(cpmA[rowMeans(gc[, c(k(i2, "CID1"), k(i2, "CID2"))]) >= 10, ] + 0.5)
E <- list(A = EA, B = EB, C = EA); cat("141221: participants after eleven removed with CID1+CID2:", length(i2), " all three:", length(i3), "\n")
add("141221_end", E, k(i2, "CID1"), k(i2, "CID2"), i2, "gse141221_adipose__baseline_to_end"); add("141221_end_all3", E, k(i3, "CID1"), k(i3, "CID2"), i3, "gse141221_adipose__baseline_to_end_all3")
add("141221_stable", E, k(i3, "CID1"), k(i3, "CID3"), i3, "gse141221_adipose__baseline_to_stable"); add("141221_rebound", E, k(i3, "CID2"), k(i3, "CID3"), i3, "gse141221_adipose__end_to_stable")

## ---- liver pair lists only (no result file in this task uses them): earlier R pair list (pre-IDENTITY, 60 pairs) + IDENTITY
pl <- readRDS(file.path(VS2, "pairs_GSE83452.rds")); dp <- c("L39_53", "L59_89", "L64_117", "L40_57", "L58_113", "L165_213", "L46_60")
cl <- read.delim(file.path(A04, "effects", "gse83452_liver__baseline_to_end.pairs.tsv"), colClasses = "character")
cat("liver: earlier R pairs", nrow(pl), " IDENTITY drops present in it:", sum(dp %in% pl$participant), " -> expected", nrow(pl) - sum(dp %in% pl$participant), " file:", nrow(cl), "\n")
ex <- c("GSM2203306", "GSM2203314"); pe <- pl[!pl$participant %in% dp, c("participant", "pre", "post", "arm")]; w <- match(ex, pe$post); cat("liver exchange arrays are 'post' of:", pe$participant[w], " arms:", pe$arm[w], "\n")
if (!anyNA(w)) pe$post[w] <- rev(ex)
a <- paste(pe$participant, pe$pre, pe$post, pe$arm); b <- paste(cl$participant, cl$pre, cl$post, cl$arm); cat("liver pair list identical to file (participant, pre, post, arm):", setequal(a, b), " only mine:", setdiff(a, b), " only file:", setdiff(b, a), "\n")
for (s in c("diet", "surgery")) { c2 <- read.delim(file.path(A04, "effects", paste0("gse83452_liver__baseline_to_end_", s, ".pairs.tsv")), colClasses = "character"); cat(" liver", s, "file n", nrow(c2), " mine", sum(pe$arm == s), " same set:", setequal(c2$participant, pe$participant[pe$arm == s]), "\n") }

print(log_pairs, row.names = FALSE)
write.table(log_pairs, file.path(V, "pairs_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# files whose pair list I did not rebuild
allf <- sub("\\.pairs\\.tsv$", "", list.files(file.path(A04, "effects"), pattern = "pairs.tsv$")); cat("pair files not rebuilt here:", setdiff(allf, c(log_pairs$contrast, "gse83452_liver__baseline_to_end", "gse83452_liver__baseline_to_end_diet", "gse83452_liver__baseline_to_end_surgery")), "\n")
saveRDS(list(D = D, PAIRS = PAIRS), file.path(V, "contrasts_c08.rds"), compress = FALSE)
for (r in names(D)) cat(r, ":", paste(names(D[[r]]), vapply(D[[r]], nrow, 1L), collapse = " | "), "\n")
