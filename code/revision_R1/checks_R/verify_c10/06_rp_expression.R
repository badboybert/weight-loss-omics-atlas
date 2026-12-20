# Is the rise of ribosomal-protein genes a property of highly expressed genes in general (normalisation / saturation /
# composition), or specific to RP genes? Baseline expression level per gene from the raw deposits (rule B matrices rebuilt).
source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c10/00_lib.R")
TX <- "<PROJECT>/data/transcriptome"; V12 <- file.path(A04, "verify_p12"); VS2 <- file.path(A04, "verify_step2")
DB <- readRDS(file.path(V, "DB_c10.rds")); O <- readRDS(file.path(V, "det_objects.rds")); U4 <- O$U4
unq <- function(x) gsub('^"|"$', "", x); canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s)
read_geo_annot <- function(path) { L <- readLines(gzfile(path), warn = FALSE); b <- which(L == "!platform_table_begin"); e <- which(L == "!platform_table_end"); tab <- read.delim(text = L[(b + 1):(e - 1)], header = TRUE, quote = "", stringsAsFactors = FALSE, check.names = FALSE); data.frame(ID = as.character(tab$ID), symbol = tab[["Gene symbol"]], stringsAsFactors = FALSE) }
basemean <- function(expr, sym, base) { ok <- canon(sym) & stats::complete.cases(expr); e <- expr[ok, , drop = FALSE]; s <- sym[ok]; bm <- rowMeans(e[, base, drop = FALSE]); o <- order(-bm); k <- !duplicated(s[o]); setNames(bm[o][k], s[o][k]) }
BM <- list()
a1 <- read_geo_annot(file.path(TX, "raw/GPL11532.annot.gz"))
x <- readRDS(file.path(V12, "sm_GSE84046.rds")); m <- x$meta; BM[["84046_end"]] <- basemean(x$expr, a1$symbol[match(rownames(x$expr), a1$ID)], m$gsm[m[["time of sampling (before/after)"]] == "before"])
x <- readRDS(file.path(V12, "sm_GSE77962.rds")); m <- x$meta; BM[["77962_end"]] <- basemean(x$expr, a1$symbol[match(rownames(x$expr), a1$ID)], m$gsm[m[["time point"]] == "at study start"])
x <- readRDS(file.path(V12, "sm_GSE43471.rds")); m <- x$meta; a2 <- read_geo_annot(file.path(TX, "raw/GPL6947.annot.gz")); el <- log2(pmax(x$expr, 1)); BM[["43471_end"]] <- basemean(el, a2$symbol[match(rownames(el), a2$ID)], m$gsm[m[["time point"]] == "baseline"])
cnt <- readRDS(file.path(VS2, "counts141221.rds")); L <- readLines(gzfile(file.path(TX, "raw/GSE141221_series_matrix.txt.gz")), warn = FALSE); gv <- function(k) unq(strsplit(L[grepl(k, L)][1], "\t", fixed = TRUE)[[1]][-1])
u <- data.frame(title = gv("^!Sample_title"), stringsAsFactors = FALSE); core <- sub("_S[0-9]+$", "", u$title); u$col <- gsub("-", "_", sub("b$", "", core)); u$cid <- paste0("CID", sub("b$", "", sub(".*-", "", core))); u <- u[u$col %in% colnames(cnt) & !duplicated(u$col), ]
e2s <- unlist(jsonlite::fromJSON(file.path(TX, "raw/gencode_v25_ens2sym.json"))); symB <- unname(e2s[sub("[.].*$", "", rownames(cnt))]); lib <- colSums(cnt); cpm <- t(t(cnt[, u$col]) / lib[u$col]) * 1e6; kp <- rowSums(cpm >= 1) >= 0.2 * ncol(cpm)
BM[["141221_end"]] <- basemean(log2(cpm[kp, ] + 1), symB[kp], u$col[u$cid == "CID1"])
# share of the library taken by mitochondrial-encoded and the 20 most abundant genes, baseline vs end of diet (composition)
mt <- grepl("^MT-", symB); cat("GSE141221 share of counts in MT- genes: baseline median", round(median(colSums(cnt[mt, u$col[u$cid == "CID1"]]) / lib[u$col[u$cid == "CID1"]]), 4), " end of diet", round(median(colSums(cnt[mt, u$col[u$cid == "CID2"]]) / lib[u$col[u$cid == "CID2"]]), 4), " later", round(median(colSums(cnt[mt, u$col[u$cid == "CID3"]]) / lib[u$col[u$cid == "CID3"]]), 4), "\n")
isrp <- function(g) grepl("^RP[LS][0-9]+[A-Z]?[0-9]*$", g) | g %in% c("RPLP0", "RPLP1", "RPLP2", "RPSA", "FAU", "UBA52"); rp <- U4[isrp(U4)]
for (k in names(BM)) { U4k <- U4[U4 %in% names(BM[[k]])]; cat(k, "U4 genes with a baseline level:", length(U4k), "of", length(U4), "; MT- symbols present:", sum(grepl("^MT-", names(BM[[k]]))), "
"); rp <- intersect(rp, U4k); M <- DB[[k]][U4k, ]; s <- ps(M); bm <- BM[[k]][U4k]; names(s$d) <- names(s$m) <- U4k; U4 <- U4k
  thr <- min(bm[rp]); hi <- setdiff(U4[bm >= quantile(bm[rp], .1)], rp); dec <- cut(rank(bm) / length(bm), seq(0, 1, .1), labels = FALSE)
  # expression-matched controls: for each RP gene the 5 non-RP genes nearest in baseline mean
  nr <- setdiff(U4, rp); o <- nr[order(bm[nr])]; ctl <- unique(unlist(lapply(rp, function(g) { i <- findInterval(bm[g], bm[o]); o[max(1, i - 2):min(length(o), i + 2)] })))
  cat(sprintf("%s: Spearman(baseline level, d) all genes %.3f | share up by expression decile (low->high): %s\n   RP (%d): share up %.3f median log2 %.3f median d %.3f | expression-matched non-RP controls (%d): share up %.3f median log2 %.3f median d %.3f | non-RP genes at or above the RP 10th centile of expression (%d): share up %.3f median d %.3f | rank-sum RP vs matched p %.1e\n",
     k, sp(bm, s$d), paste(sprintf("%.2f", tapply(s$d > 0, dec, mean)), collapse = " "), length(rp), mean(s$d[rp] > 0), median(s$m[rp]), median(s$d[rp]), length(ctl), mean(s$d[ctl] > 0), median(s$m[ctl]), median(s$d[ctl]), length(hi), mean(s$d[hi] > 0), median(s$d[hi]), wilcox.test(s$d[rp], s$d[ctl])$p.value)) }
