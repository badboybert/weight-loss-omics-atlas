# Independent re-computation (K32). Args: scratch dir with csv copies of the panels; seed; n bootstrap
suppressMessages({library(data.table); library(matrixStats)})
a <- commandArgs(TRUE); S <- a[1]; seed <- as.integer(a[2]); NB <- as.integer(a[3])
rd <- function(f, ...) { x <- fread(text=readLines(f), ...); stopifnot(nrow(x) > 0); x }
U12 <- rd("p12_universe.txt")$gene
load_p <- function(p) {
  e <- rd(file.path(S, paste0(p, ".csv"))); g <- e$gene; e <- as.matrix(e[, -1]); rownames(e) <- g
  s <- rd(paste0("panels/", p, "_adipose.samples.tsv"), colClasses="character")
  stopifnot(setequal(s$sample, colnames(e))); list(e=e, s=s) }
dif <- function(P, v1, v2, who=NULL) {
  s <- P$s; x <- s[visit==v1]; y <- s[visit==v2]
  if (anyDuplicated(x$participant) || anyDuplicated(y$participant)) cat("DUPLICATE samples", v1, v2, "\n")
  w <- sort(intersect(x$participant, y$participant)); if (!is.null(who)) w <- intersect(w, who)
  D <- P$e[, y$sample[match(w, y$participant)]] - P$e[, x$sample[match(w, x$participant)]]; colnames(D) <- w; D }
tq <- function(D) { n <- ncol(D); m <- rowMeans(D); t <- m/(rowSds(D)/sqrt(n)); p <- 2*pt(-abs(t), n-1)
  p[is.na(p)] <- 1; list(m=m, p=p, q=p.adjust(p, "BH")) }
split1 <- function(E, L, uniq, cnt) {   # cnt = copies per unique person
  k <- length(uniq); h <- sample(k, k %/% 2); exp1 <- function(i) rep(uniq[i], cnt[i])
  ia <- exp1(h); ib <- exp1(setdiff(seq_len(k), h)); r <- tq(E[, ia]); sel <- which(r$q < 0.05)
  if (!length(sel)) return(c(NA, NA, 0)); sg <- sign(r$m[sel])
  x <- colSums(sg*E[sel, ib, drop=FALSE]); y <- colSums(sg*L[sel, ib, drop=FALSE])
  c(sum(y)/sum(x), mean(x)/(sd(x)/sqrt(length(x))), length(sel)) }
run <- function(P, v1, v2, v3, nm, boot) {
  s <- P$s; w <- Reduce(intersect, lapply(c(v1,v2,v3), function(v) s[visit==v]$participant))
  g <- U12; stopifnot(all(g %in% rownames(P$e)))
  E <- dif(P, v1, v2, w)[g,]; L <- dif(P, v1, v3, w)[g,]; stopifnot(identical(colnames(E), colnames(L))); n <- ncol(E)
  R <- replicate(200, split1(E, L, 1:n, rep(1, n)))
  cat(sprintf("%s n=%d seed=%d ratio_median=%.4f ratio range %.3f-%.3f z_median=%.2f z_min=%.2f nsel median %g min %g NA %d\n",
      nm, n, seed, median(R[1,],na.rm=T), min(R[1,],na.rm=T), max(R[1,],na.rm=T), median(R[2,],na.rm=T), min(R[2,],na.rm=T), median(R[3,]), min(R[3,]), sum(is.na(R[1,]))))
  if (boot) { b <- replicate(NB, { t <- table(sample(n, n, TRUE)); u <- as.integer(names(t)); cc <- as.integer(t)
      median(replicate(20, split1(E, L, u, cc)[1]), na.rm=TRUE) })
    est <- median(R[1,],na.rm=T); cat(sprintf("  boot draws=%d x20 splits SD=%.4f CI %.3f to %.3f; boot mean %.3f; pct %.3f %.3f NA %d\n", NB, sd(b,na.rm=T), est-1.96*sd(b,na.rm=T), est+1.96*sd(b,na.rm=T), mean(b,na.rm=T), quantile(b,.025,na.rm=T), quantile(b,.975,na.rm=T), sum(is.na(b)))) } }
# After the ledger: (1) bootstrap interval with k splits per draw; (2) BH inside the 83-gene set
set.seed(seed); P <- load_p("gse199063"); s <- P$s
w <- Reduce(intersect, lapply(c("baseline","year2","year5"), function(v) s[visit==v]$participant))
E <- dif(P,"baseline","year2",w)[U12,]; L <- dif(P,"baseline","year5",w)[U12,]; n <- ncol(E)
b <- replicate(NB, {t <- table(sample(n,n,TRUE)); u <- as.integer(names(t)); cc <- as.integer(t); r <- replicate(5, split1(E,L,u,cc)[1]); c(r[1], median(r))})
cat(sprintf("boot %d draws: 1 split per draw SD %.4f (half-width %.3f); median of 5 splits SD %.4f (half-width %.3f)\n", NB, sd(b[1,]), 1.96*sd(b[1,]), sd(b[2,]), 1.96*sd(b[2,])))
x <- rd("p17_enrichment.tsv"); gs <- strsplit(x[library=="Reactome" & direction=="down_after_diet" & term=="Neutrophil Degranulation"]$genes, ";")[[1]]
f <- function(Z,nm){r <- tq(Z[gs,]); cat(nm, "n", ncol(Z), "within-set FDR<.05 up", sum(r$q<.05&r$m>0), "down", sum(r$q<.05&r$m<0), "\n")}
D <- load_p("gse141221"); E1 <- dif(D,"baseline","end_wl"); f(E1[,!colnames(E1) %in% D$s[visit=="weight_stable"]$participant],"DiOGenes no later"); f(E1,"DiOGenes all")
f(dif(load_p("gse77962"),"baseline","end_wl"),"Vink all")
