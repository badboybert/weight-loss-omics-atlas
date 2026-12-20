suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
rdx <- function(name) { d <- fread(text=readLines(gzfile(file.path(A, "verify_c13", paste0(name, ".expr.tsv.gz")))), sep="\t", header=TRUE)
  m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; stopifnot(nrow(m) > 10000, !anyDuplicated(rownames(m))); m }
route <- function(M, S, pairfile, label, universe=NULL) {
  P <- fread(file.path(A, "effects", pairfile), colClasses="character")
  stopifnot(all(P$pre %in% colnames(M)), all(P$post %in% colnames(M)), !anyDuplicated(P$participant),
            !anyDuplicated(c(P$pre, P$post)))
  # check the pair list against the sample sheet: same participant, pre=baseline
  sp <- S[match(P$pre, sample)]; so <- S[match(P$post, sample)]
  cat("\n==", label, ": pairs", nrow(P), "\n")
  cat("  participant agrees pre/post/sheet:", all(as.character(sp$participant)==P$participant & as.character(so$participant)==P$participant),
      " pre visits:", paste(names(table(sp$visit)), table(sp$visit)), " post visits:", paste(names(table(so$visit)), table(so$visit)),
      " arms(sheet, pre):", paste(names(table(sp$arm)), table(sp$arm)), "\n")
  D <- M[, P$post, drop=FALSE] - M[, P$pre, drop=FALSE]
  cat("  genes", nrow(D), " genes with NA", sum(!complete.cases(D)), "\n")
  n <- ncol(D); mn <- rowMeans(D); s <- apply(D, 1, sd); t <- mn/(s/sqrt(n)); p <- 2*pt(-abs(t), n-1)
  q <- p.adjust(p, "BH")
  cat(sprintf("  SD of change: median %.4f  Q1 %.4f  Q3 %.4f ; median |mean change| %.4f ; FDR<0.05 (all genes): %d of %d\n",
              median(s), quantile(s, .25), quantile(s, .75), median(abs(mn)), sum(q < 0.05, na.rm=TRUE), length(q)))
  if (!is.null(universe)) { u <- intersect(universe, rownames(D)); qu <- p.adjust(p[u], "BH")
    cat(sprintf("  universe: %d listed, %d on array; FDR<0.05 inside universe: %d of %d\n", length(universe), length(u), sum(qu < 0.05), length(u))) }
  invisible(list(P=P, p=p, mn=mn, s=s))
}
cat("######## GSE83452 liver\n")
M <- rdx("gse83452_liver"); S <- fread(file.path(A, "panels/gse83452_liver.samples.tsv"), colClasses="character")
cat("matrix", dim(M), " value range", range(M, na.rm=TRUE), "\n")
d <- route(M, S, "gse83452_liver__baseline_to_end_diet.pairs.tsv", "liver diet")
s <- route(M, S, "gse83452_liver__baseline_to_end_surgery.pairs.tsv", "liver surgery")
cat("participants in both routes:", length(intersect(d$P$participant, s$P$participant)), "\n")
cat("######## GSE77962 adipose\n")
M <- rdx("gse77962_adipose"); S <- fread(file.path(A, "panels/gse77962_adipose.samples.tsv"), colClasses="character")
cat("matrix", dim(M), " value range", range(M, na.rm=TRUE), "\n")
U <- fread(file.path(A, "p12_universe.txt"))$gene; cat("universe genes", length(U), " dup", sum(duplicated(U)), "\n")
l <- route(M, S, "gse77962_adipose__baseline_to_end_LCD.pairs.tsv", "Vink LCD", U)
v <- route(M, S, "gse77962_adipose__baseline_to_end_VLCD.pairs.tsv", "Vink VLCD", U)
cat("participants in both arms:", length(intersect(l$P$participant, v$P$participant)),
    " samples shared:", length(intersect(c(l$P$pre,l$P$post), c(v$P$pre,v$P$post))), "\n")
cat("sample-sheet: participants per arm:\n"); print(S[, .(n=uniqueN(participant)), by=arm])
cat("participants with >1 arm in sheet:", S[, uniqueN(arm), by=participant][V1>1, .N], "\n")
cat("sex of paired participants by arm:\n"); print(table(S[match(c(l$P$pre, v$P$pre), sample), .(arm, sex)]))
