# verify_c08 task 1: GSE70529 sample identity from the raw series matrix (probe level; no Python code used).
# (a) sex from Y-linked probes (and any XIST-like female-specific probe found empirically) at every visit
# (b) person-specific autosomal probes chosen LEAVE-ONE-ARRAY-OUT: for the tested array x, probes are ranked by
#     the between-person F statistic computed on the other 35 arrays (visit means removed, also without x);
#     x is then correlated, over the top K probes, with each participant's centroid of the other arrays.
# (c) a second, differently built check: leave-one-PARTICIPANT-out is impossible for person-specific genes of that
#     person, so instead "generic" genotype-dependent probes: chosen on the 8 other participants only (F among
#     them), then x's arrays are compared pairwise with every array (nearest-neighbour participant).
V   <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_c08"
RAW <- "<PROJECT>/data/transcriptome/raw"
unq <- function(x) gsub('^"|"$', "", x)
L <- readLines(gzfile(file.path(RAW, "GSE70529_series_matrix.txt.gz")), warn = FALSE)
gv <- function(k, i = 1) unq(strsplit(L[grep(paste0("^", k, "\t"), L)[i]], "\t", fixed = TRUE)[[1]][-1])
meta <- data.frame(gsm = gv("!Sample_geo_accession"), title = gv("!Sample_title"), stringsAsFactors = FALSE)
ch <- grep("^!Sample_characteristics_ch1\t", L)
for (i in seq_along(ch)) { v <- gv("!Sample_characteristics_ch1", i); meta[[trimws(sub(":.*", "", v[1]))]] <- trimws(sub("^[^:]*:", "", v)) }
meta$participant <- sub("-.*$", "", meta$title); meta$letter <- substr(sub("^[^-]*-", "", meta$title), 1, 1)
stopifnot(nrow(meta) == 36, length(unique(meta$participant)) == 9, all(table(meta$participant) == 4), all(table(meta$participant, meta$letter) == 1))
cmap <- c(A = "Before", B = "5% weight loss", C = "10% weight loss", D = "15% weight loss")
cat("title letter agrees with 'condition' for", sum(cmap[meta$letter] == meta$condition), "of 36 arrays\n")
b <- which(L == "!series_matrix_table_begin"); e <- which(L == "!series_matrix_table_end")
tab <- read.delim(text = L[(b + 1):(e - 1)], header = TRUE, check.names = FALSE, quote = "\"", stringsAsFactors = FALSE)
X <- as.matrix(tab[, -1]); storage.mode(X) <- "double"; rownames(X) <- as.character(tab[[1]]); stopifnot(identical(colnames(X), meta$gsm))
cat("probes", nrow(X), " NA rows", sum(!complete.cases(X)), " range", range(X, na.rm = TRUE), "\n")
A <- readLines(gzfile(file.path(RAW, "GPL6244.annot.gz")), warn = FALSE); ab <- which(A == "!platform_table_begin"); ae <- which(A == "!platform_table_end")
an <- read.delim(text = A[(ab + 1):(ae - 1)], header = TRUE, quote = "", stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
an <- an[match(rownames(X), an$ID), ]; chr <- sub("^Chromosome ([0-9XY]+).*$", "\\1", an[["Chromosome annotation"]]); chr[!grepl("^Chromosome", an[["Chromosome annotation"]])] <- NA
sym <- an[["Gene symbol"]]; cat("probes with chromosome:", sum(!is.na(chr)), " Y:", sum(chr %in% "Y"), " XIST rows in annot:", sum(grepl("(^|/)XIST(/|$)", sym)), "\n")
saveRDS(list(X = X, meta = meta, sym = sym, chr = chr), file.path(V, "gse70529_raw.rds"))

## ---- (a) sex
yg <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "TXLNGY", "NLGN4Y")
yi <- which(sym %in% yg); cat("Y probes used:", paste(sym[yi], rownames(X)[yi], collapse = ", "), "\n")
meta$y_mean <- colMeans(X[yi, , drop = FALSE])
# a female-specific probe without annotation: the probe most NEGATIVELY correlated with y_mean (XIST candidate)
cy <- cor(t(X[complete.cases(X), ]), meta$y_mean); o <- order(cy)[1:3]
cat("most anti-correlated probes with Y mean (XIST candidates):\n"); print(data.frame(probe = rownames(cy)[o], r = round(cy[o], 3), sym = sym[match(rownames(cy)[o], rownames(X))], chr = chr[match(rownames(cy)[o], rownames(X))]))
xi <- rownames(cy)[o[1]]; meta$xist_like <- X[xi, ]
s <- sort(meta$y_mean); gap <- which.max(diff(s)); cut <- mean(s[gap + 0:1]); cat("Y mean: largest gap", round(max(diff(s)), 2), "between", round(s[gap], 2), "and", round(s[gap + 1], 2), "\n")
meta$expr_sex <- ifelse(meta$y_mean > cut, "M", "F")
print(table(meta$participant, meta$expr_sex)); cat("xist-like probe by expr_sex: F range", round(range(meta$xist_like[meta$expr_sex == "F"]), 2), " M range", round(range(meta$xist_like[meta$expr_sex == "M"]), 2), "\n")

## ---- (b) leave-one-array-out person-specific autosomal probes
auto <- !is.na(chr) & !chr %in% c("X", "Y") & complete.cases(X) & rowMeans(X) > 4   # expressed autosomal probes
Xa <- X[auto, ]; cat("autosomal expressed probes:", nrow(Xa), "\n")
pid <- meta$participant; vis <- meta$letter; P <- sort(unique(pid))
loo <- function(x, K) {
  o <- setdiff(seq_len(36), x); R <- Xa
  for (v in unique(vis)) { j <- setdiff(which(vis == v), x); mu <- rowMeans(Xa[, j, drop = FALSE]); R[, which(vis == v)] <- Xa[, which(vis == v)] - mu }   # visit mean without x
  Ro <- R[, o]; g <- factor(pid[o]); n <- as.vector(table(g)); gm <- rowsum(t(Ro), g) / n   # persons x probes
  tot <- rowMeans(Ro); ssb <- colSums(n * (t(t(gm) - tot))^2); ssw <- rowSums(Ro^2) - colSums(n * gm^2)
  Fv <- (ssb / (length(n) - 1)) / (ssw / (length(o) - length(n)))
  top <- order(-Fv)[seq_len(K)]; cen <- t(gm[, top]); cen0 <- cen - rowMeans(cen); prof <- R[top, x] - rowMeans(cen)
  r <- cor(prof, cen0); setNames(as.vector(r), colnames(cen0))
}
res <- NULL
for (K in c(100, 300, 1000)) for (x in 1:36) { r <- loo(x, K); own <- r[pid[x]]; oth <- r[names(r) != pid[x]]
  res <- rbind(res, data.frame(K = K, gsm = meta$gsm[x], title = meta$title[x], participant = pid[x], r_own = own, best_other = names(oth)[which.max(oth)], r_best_other = max(oth),
                               margin = own - max(oth), rank_own = sum(r > own) + 1, z_own = (own - mean(oth)) / sd(oth), stringsAsFactors = FALSE)) }
## ---- (c) pairwise nearest neighbour on probes chosen without the tested participant
nn <- NULL
for (p in P) { o <- which(pid != p); R <- Xa; for (v in unique(vis)) R[, vis == v] <- Xa[, vis == v] - rowMeans(Xa[, vis == v & pid != p, drop = FALSE])
  Ro <- R[, o]; g <- factor(pid[o]); n <- as.vector(table(g)); gm <- rowsum(t(Ro), g) / n; tot <- rowMeans(Ro); ssb <- colSums(n * (t(t(gm) - tot))^2); ssw <- rowSums(Ro^2) - colSums(n * gm^2)
  top <- order(-(ssb / 7) / (ssw / (length(o) - 8)))[1:300]; Z <- R[top, ] - rowMeans(R[top, ]); C <- cor(Z); diag(C) <- NA
  for (x in which(pid == p)) { own <- C[x, pid == p & seq_len(36) != x]; oth <- C[x, pid != p]
    nn <- rbind(nn, data.frame(gsm = meta$gsm[x], lopo_min_r_own = min(own), lopo_mean_r_own = mean(own), lopo_max_r_other = max(oth), lopo_nearest = meta$title[which.max(C[x, ])], stringsAsFactors = FALSE)) } }
w <- reshape(res[, c("K", "gsm", "r_own", "r_best_other", "best_other", "margin", "rank_own", "z_own")], idvar = "gsm", timevar = "K", direction = "wide")
out <- merge(merge(meta[, c("gsm", "title", "participant", "letter", "condition", "y_mean", "xist_like", "expr_sex")], w, by = "gsm"), nn, by = "gsm"); out <- out[match(meta$gsm, out$gsm), ]
out$sex_consistent <- ave(out$expr_sex, out$participant, FUN = function(z) length(unique(z))) == "1"
out$verdict <- ifelse(out$rank_own.100 == 1 & out$rank_own.300 == 1 & out$rank_own.1000 == 1 & out$lopo_min_r_own > out$lopo_max_r_other & out$sex_consistent, "own",
               ifelse(out$rank_own.100 == 1 & out$rank_own.300 == 1 & out$rank_own.1000 == 1 & out$sex_consistent, "own (LOO centroid clear; one pairwise r below best other)", "NOT CLEAR"))
num <- sapply(out, is.numeric); out[num] <- round(out[num], 3)
write.table(out, file.path(V, "gse70529_identity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
options(width = 250); print(out[, c("title", "expr_sex", "y_mean", "r_own.100", "r_best_other.100", "margin.100", "rank_own.100", "r_own.300", "r_best_other.300", "rank_own.300", "r_own.1000", "r_best_other.1000", "rank_own.1000", "lopo_min_r_own", "lopo_max_r_other", "lopo_nearest", "verdict")], row.names = FALSE)
cat("\nsummary: min margin K=100:", min(out$margin.100), " K=300:", min(out$margin.300), " K=1000:", min(out$margin.1000), "\n"); print(table(out$verdict))
