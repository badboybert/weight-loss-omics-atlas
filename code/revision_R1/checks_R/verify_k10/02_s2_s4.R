suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
PQ <- file.path(A, "verify_k09rows/pq"); E <- list()
expr <- function(p){ if(is.null(E[[p]])){ x <- fread(file.path(PQ, paste0(p, ".expr.tsv")), header=TRUE); g <- x[[1]]; m <- as.matrix(x[,-1]); rownames(m) <- g; E[[p]] <<- m }; E[[p]] }
dif <- function(p, c){ pr <- fread(file.path(A, "effects", paste0(p, "__", c, ".pairs.tsv")), colClasses="character"); e <- expr(p); D <- e[, pr$post] - e[, pr$pre]; colnames(D) <- pr$participant; D }
rsd <- function(D){ n <- ncol(D); m <- rowMeans(D); sqrt(rowSums((D-m)^2)/(n-1)) }
st <- function(D){ n <- ncol(D); m <- rowMeans(D); s <- rsd(D); d <- ifelse(s>0, m/s, 0); p <- 2*pt(-abs(d)*sqrt(n), n-1); list(m=m, s=s, d=d, p=p, q=p.adjust(p,"BH"), n=n) }
sp <- function(x,y) cor(x,y,method="spearman")
U12 <- fread(file.path(A,"p12_universe.txt"))$gene
L <- function(p,c) dif(p,c)[U12,]
set.seed(1010)
cat("=== lipogenesis log2 (U12 BH)\n")
genes <- c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP")
tabs <- list(c("gse141221_adipose","baseline_to_end_all3"),c("gse141221_adipose","baseline_to_stable"),c("gse77962_adipose","baseline_to_end_all3"),c("gse77962_adipose","baseline_to_stable"),c("gse84046_adipose","baseline_to_end"),c("gse43471_adipose","baseline_to_end"),c("gse141221_adipose","baseline_to_end"),c("gse77962_adipose","baseline_to_end"),c("gse199063_adipose","baseline_to_end"),c("gse199063_adipose","baseline_to_year5"),c("gse141221_adipose","end_to_stable"),c("gse77962_adipose","end_to_stable"))
for(t in tabs){ D <- L(t[1],t[2]); s <- st(D); i <- match(genes, U12); se <- s$s[i]/sqrt(s$n); tc <- qt(.975, s$n-1)
  cat(sprintf("%-20s %-22s n=%d  ", t[1], t[2], s$n), paste(sprintf("%s %+.2f (%+.2f,%+.2f) q=%.2g", genes, s$m[i], s$m[i]-tc*se, s$m[i]+tc*se, s$q[i]), collapse="; "), "\n") }
cat("=== rebound counts and cross-cohort\n")
R1 <- L("gse141221_adipose","end_to_stable"); R2 <- L("gse77962_adipose","end_to_stable"); s1 <- st(R1); s2 <- st(R2)
cat("rebound FDR<.05 U12:", sum(s1$q<.05), sum(s2$q<.05), " rho", sp(s1$d,s2$d), "\n")
E1 <- L("gse141221_adipose","baseline_to_end_all3"); S1 <- L("gse141221_adipose","baseline_to_stable"); E2 <- L("gse77962_adipose","baseline_to_end_all3"); S2 <- L("gse77962_adipose","baseline_to_stable")
cat("full-sample FDR<.05 end/stable D:", sum(st(E1)$q<.05), sum(st(S1)$q<.05), " V:", sum(st(E2)$q<.05), sum(st(S2)$q<.05), "\n")
# p17
Af <- dif("gse141221_adipose","end_to_stable"); Bf <- dif("gse77962_adipose","end_to_stable"); U <- sort(intersect(rownames(Af),rownames(Bf))); a <- st(Af[U,]); b <- st(Bf[U,])
both <- a$q<.05 & b$q<.05; up <- U[both & a$d>0 & b$d>0]; dn <- U[both & a$d<0 & b$d<0]; cat("p17 universe", length(U), " up", length(up), " down", length(dn), " opposite", sum(both)-length(up)-length(dn), "\n")
gmt <- function(f){ Lx <- strsplit(readLines(f, encoding="UTF-8"), "\t"); setNames(lapply(Lx, function(x) unique(x[-(1:2)])), sapply(Lx, `[`, 1)) }
ora <- function(lib, U, inp){ lib <- lapply(lib, intersect, U); lib <- lib[sapply(lib,length)>=15 & sapply(lib,length)<=500]; k <- sapply(lib, function(s) length(intersect(s,inp))); p <- phyper(k-1, sapply(lib,length), length(U)-sapply(lib,length), length(inp), lower.tail=FALSE); data.table(term=names(lib), size=sapply(lib,length), k=k, p=p, fdr=p.adjust(p,"BH"))[order(p)] }
RE <- gmt(file.path(A,"gene_sets/Reactome_Pathways_2024.gmt")); GO <- gmt(file.path(A,"gene_sets/GO_Biological_Process_2025.gmt"))
cat("-- up after diet GO\n"); print(head(ora(GO,U,up),4)[,.(term,size,k,fdr=signif(fdr,2))]); cat("-- up Reactome\n"); print(head(ora(RE,U,up),3)[,.(term,size,k,fdr=signif(fdr,2))])
cat("-- down GO\n"); print(head(ora(GO,U,dn),4)[,.(term,size,k,fdr=signif(fdr,2))]); cat("-- down Reactome\n"); print(head(ora(RE,U,dn),4)[,.(term,size,k,fdr=signif(fdr,2))])
x <- ora(RE,U,dn); cat("myeloid/immune share of top-10 down Reactome terms:\n"); print(x[1:10,.(term,k,fdr=signif(fdr,2))])
# 104 DiOGenes participants without later visit
pe <- fread(file.path(A,"effects/gse141221_adipose__baseline_to_end.pairs.tsv"), colClasses="character"); p3 <- fread(file.path(A,"effects/gse141221_adipose__baseline_to_end_all3.pairs.tsv"), colClasses="character")
rest <- setdiff(pe$participant, p3$participant); cat("DiOGenes without later visit:", length(rest), " all3 subset of end:", all(p3$participant %in% pe$participant), "\n")
Dall <- dif("gse141221_adipose","baseline_to_end"); m <- rowMeans(Dall[, rest]); cat("opposition in 104: up-after-diet genes fell during diet", mean(m[up]<0), "; down-after-diet rose", mean(m[dn]>0), "\n")
# core at later visit and in undone component
core <- fread("core_k10.tsv"); U4 <- sort(Reduce(intersect, lapply(c("gse141221_adipose","gse77962_adipose","gse43471_adipose","gse84046_adipose"), function(p) rownames(expr(p)))))
for(p in c("gse141221_adipose","gse77962_adipose")){ D <- dif(p,"baseline_to_stable"); sh <- intersect(U4, rownames(D)); s <- st(D[sh,]); i <- match(core$gene, sh); cat(p, "core same sign later visit", sum(sign(s$d[i])==core$dir, na.rm=TRUE), "of", sum(!is.na(i)), " &q<.05", sum(sign(s$d[i])==core$dir & s$q[i]<.05, na.rm=TRUE), "\n") }
cat("core in undone: down-then-up", sum(core[dir==-1,gene] %in% up), " up-then-down", sum(core[dir==1,gene] %in% dn), " further", sum(core[dir==-1,gene] %in% dn)+sum(core[dir==1,gene] %in% up), "\n")
cat("=== correlations with bypass (U12)\n")
B2 <- L("gse199063_adipose","baseline_to_end"); B5 <- L("gse199063_adipose","baseline_to_year5"); d2 <- st(B2)$d; d5 <- st(B5)$d
for(nm in c("E1","S1","E2","S2")) cat(nm, "vs bypass 2y", round(sp(st(get(nm))$d, d2),3), " 5y", round(sp(st(get(nm))$d, d5),3), "\n")
for(p in c("gse84046_adipose","gse43471_adipose","gse141221_adipose","gse77962_adipose")) cat(p, "end vs bypass2y", round(sp(st(L(p,"baseline_to_end"))$d, d2),3), "\n")
A1 <- L("gse77962_adipose","baseline_to_end_LCD"); A2 <- L("gse77962_adipose","baseline_to_end_VLCD"); a1 <- st(A1); a2 <- st(A2)
cat("Vink arms: LCD vs VLCD rho", sp(a1$d,a2$d), " sig LCD", sum(a1$q<.05), " VLCD", sum(a2$q<.05), " LCDvsByp", sp(a1$d,d2), " VLCDvsByp", sp(a2$d,d2), "\n")
cat("  per-gene SD of change median LCD", median(a1$s), " VLCD", median(a2$s), " ; median |mean| LCD", median(abs(a1$m)), " VLCD", median(abs(a2$m)), "\n")
u <- union(U12[a1$q<.05], U12[a2$q<.05]); cat("  changed in either arm:", length(u), " both:", sum(a1$q<.05 & a2$q<.05), "\n")
# bootstrap for arm difference and for later-minus-end (300 draws)
B <- 300; dr <- numeric(B); for(i in 1:B){ db <- st(B2[, sample(ncol(B2), replace=TRUE)])$d; dr[i] <- sp(st(A1[, sample(24,replace=TRUE)])$d, db) - sp(st(A2[, sample(24,replace=TRUE)])$d, db) }
de <- sp(a1$d,d2)-sp(a2$d,d2); cat("  arm diff", de, " CI", de-1.96*sd(dr), de+1.96*sd(dr), "\n")
for(k in 1:2){ Ex <- list(E1,E2)[[k]]; Sx <- list(S1,S2)[[k]]; n <- ncol(Ex); for(i in 1:B){ a_ <- sample(n,replace=TRUE); db <- st(B2[, sample(ncol(B2), replace=TRUE)])$d; dr[i] <- sp(st(Sx[,a_])$d, db) - sp(st(Ex[,a_])$d, db) }; de <- sp(st(Sx)$d,d2)-sp(st(Ex)$d,d2); cat("  later-minus-end cohort",k, de, " CI", de-1.96*sd(dr), de+1.96*sd(dr), "\n") }
cat("=== GSE70529\n"); G <- dif("gse70529_adipose","baseline_to_end"); Ug <- intersect(U12, rownames(G)); cat("universe", length(Ug), " n", ncol(G), "\n")
dg <- st(G[Ug,])$d; b2 <- st(dif("gse199063_adipose","baseline_to_end")[Ug,])$d; cat("rho with bypass 2y", sp(dg,b2), "\n")
ref <- fread(file.path(A,"p16_reference.tsv")); cat("reference E_2y range", range(ref$E_2y), " S_2y range", range(ref$S_2y), " quantiles S", quantile(ref$S_2y,c(.025,.5,.975)), "\n")
cat("=== splits p7 (200 splits, own RNG)\n")
split7 <- function(Ex, Sx, S=200){ n <- ncol(Ex); out <- matrix(NA,S,3); for(i in 1:S){ pm <- sample(n); a <- pm[1:(n%/%2)]; b <- pm[(n%/%2+1):n]; sa <- st(Ex[,a]); di <- sa$q<.05; sg <- sign(sa$d[di]); mb <- rowMeans(Sx[,b]); eb <- rowMeans(Ex[,b]); out[i,] <- c(sum(sg*mb[di])/sum(sg*eb[di]), mean(sign(sa$d[di])==sign(st(Sx[,b])$d[di])), sum(di)) }; out }
for(k in 1:2){ o <- split7(list(E1,E2)[[k]], list(S1,S2)[[k]]); cat("cohort",k,"retained median", median(o[,1],na.rm=TRUE), " split 2.5-97.5", quantile(o[,1],c(.025,.975),na.rm=TRUE), " same-sign median", median(o[,2],na.rm=TRUE), " k median", median(o[,3]), "\n") }
cat("=== bypass 35 women\n")
p2 <- fread(file.path(A,"effects/gse199063_adipose__baseline_to_end.pairs.tsv"),colClasses="character"); p5 <- fread(file.path(A,"effects/gse199063_adipose__baseline_to_year5.pairs.tsv"),colClasses="character"); pl <- fread(file.path(A,"effects/gse199063_adipose__year2_to_year5.pairs.tsv"),colClasses="character")
ids <- p5$participant[p5$participant %in% p2$participant & p5$participant %in% pl$participant]; cat("three-visit women", length(ids), "\n")
D2 <- B2[,ids]; D5 <- B5[,ids]; DL <- L("gse199063_adipose","year2_to_year5")[,ids]
cat("FDR<.05 2y", sum(st(D2)$q<.05), " 5y", sum(st(D5)$q<.05), " 2y->5y", sum(st(DL)$q<.05), "\n")
S <- 200; o <- matrix(NA,S,5); n <- length(ids); for(i in 1:S){ pm <- sample(n); a <- pm[1:(n%/%2)]; b <- pm[(n%/%2+1):n]; sa <- st(D2[,a]); di <- sa$q<.05; sg <- sign(sa$d[di]); sb2 <- st(D2[,b]); sb5 <- st(D5[,b]); o[i,] <- c(sp(sa$d,sb2$d), sp(sa$d,sb5$d), mean(sign(sa$d[di])==sign(sb5$d[di])), sum(sg*sb5$m[di])/sum(sg*sb2$m[di]), sp(sa$d, st(DL[,b])$d)) }
cat("medians: rho2y2y, rho2y5y, same-sign 2y5y, retained, rho 2y vs late:", round(apply(o,2,median,na.rm=TRUE),3), "\n split percentile intervals:\n"); print(round(apply(o,2,quantile,c(.025,.975),na.rm=TRUE),3))
sm <- fread(file.path(A,"panels/gse199063_adipose.samples.tsv")); print(table(sm$visit)); if("sex" %in% names(sm)) print(table(sm$sex))
cat("=== liver\n")
Ld <- dif("gse83452_liver","baseline_to_end_diet"); Ls <- dif("gse83452_liver","baseline_to_end_surgery"); ld <- st(Ld); ls <- st(Ls)
cat("genes", nrow(Ld), " diet n", ncol(Ld), "sig", sum(ld$q<.05), " surgery n", ncol(Ls), "sig", sum(ls$q<.05), " rho", sp(ld$d,ls$d), "\n median SD of change diet", median(ld$s), " surgery", median(ls$s), "\n")
print(table(fread(file.path(A,"panels/gse83452_liver.samples.tsv"))[, .(visit, arm)]))
