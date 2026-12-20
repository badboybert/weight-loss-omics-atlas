# K10 independent re-derivation (R). Reads expression TSVs (converted from parquet by the K09rows checker, I/O only) + pairs files.
suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
PQ <- file.path(A, "verify_k09rows/pq")
E <- list()
expr <- function(p){ if(is.null(E[[p]])){ x <- fread(file.path(PQ, paste0(p, ".expr.tsv")), header=TRUE); g <- x[[1]]; m <- as.matrix(x[,-1]); rownames(m) <- g; E[[p]] <<- m }; E[[p]] }
dif <- function(p, c){ pr <- fread(file.path(A, "effects", paste0(p, "__", c, ".pairs.tsv")), colClasses="character"); stopifnot(nrow(pr)>0, !anyDuplicated(pr$participant)); e <- expr(p); stopifnot(all(pr$pre %in% colnames(e)), all(pr$post %in% colnames(e))); D <- e[, pr$post] - e[, pr$pre]; colnames(D) <- pr$participant; D }
st <- function(D){ n <- ncol(D); m <- rowMeans(D); s <- apply(D,1,sd); d <- ifelse(s>0, m/s, 0); p <- 2*pt(-abs(d)*sqrt(n), n-1); data.table(gene=rownames(D), m=m, s=s, d=d, p=p, q=p.adjust(p,"BH"), n=n) }
stU <- function(p,c,U){ D <- dif(p,c); st(D[intersect(U, rownames(D)), , drop=FALSE][U[U %in% rownames(D)],,drop=FALSE]) }
U12 <- fread(file.path(A,"p12_universe.txt"))$gene; cat("U12", length(U12), "\n")
DIET <- c("gse141221_adipose","gse77962_adipose","gse43471_adipose","gse84046_adipose")
for(p in c(DIET,"gse199063_adipose","gse83452_liver","gse70529_adipose")) cat(p, dim(expr(p)), "\n")
# check U12 = intersection of 5 adipose cohorts
U5 <- Reduce(intersect, lapply(c(DIET,"gse199063_adipose"), function(p) rownames(expr(p)))); cat("U5 intersect", length(U5), "setequal U12", setequal(U5,U12), "\n")
U4 <- sort(Reduce(intersect, lapply(DIET, function(p) rownames(expr(p))))); cat("U4", length(U4), "\n")
cat("== n pairs\n"); for(f in list.files(file.path(A,"effects"), pattern="pairs.tsv$")) cat(f, nrow(fread(file.path(A,"effects",f))), "\n")
# ---- S1 P12 pairs in U12
S <- lapply(setNames(DIET,DIET), function(p) stU(p,"baseline_to_end",U12)); S$byp <- stU("gse199063_adipose","baseline_to_end",U12)
cat("== sig per cohort U12\n"); print(sapply(S, function(x) sum(x$q<0.05)))
res <- rbindlist(lapply(names(S), function(a) rbindlist(lapply(setdiff(names(S),a), function(b){ x<-S[[a]]; y<-S[[b]]; di <- x$q<0.05; fa <- mean(x$d[di]>0); fb <- mean(y$d>0); data.table(a=a,b=b,rho=cor(x$d,y$d,method="spearman"),k=sum(di),same=mean(sign(x$d[di])==sign(y$d[di])),chance=fa*fb+(1-fa)*(1-fb)) }))))
print(res[, lapply(.SD, function(v) if(is.numeric(v)) round(v,3) else v)])
dd <- res[a!="byp" & b!="byp"]; cat("diet-diet same", range(dd$same), "chance", range(dd$chance), "rho", range(dd$rho), "\n")
# ---- U4 stats
S4 <- lapply(setNames(DIET,DIET), function(p) stU(p,"baseline_to_end",U4))
d4 <- sapply(S4, function(x) x$d); q4 <- sapply(S4, function(x) x$q); rownames(d4) <- U4
allsame <- mean(rowSums(d4>0)==4 | rowSums(d4<0)==4); cat("same sign all four", allsame, "\n")
sig <- q4<0.05; up <- rowSums(sig & d4>0); dn <- rowSums(sig & d4<0)
cat("changed in >=1", sum(up+dn>0), " opposite in two", sum(up>0 & dn>0), " sig per cohort", colSums(sig), "\n")
cu <- up>=3 & dn==0; cd <- dn>=3 & up==0; cat("core", sum(cu|cd), "up", sum(cu), "down", sum(cd), "all four", sum((cu&up==4)|(cd&dn==4)), " 3+ but opposite in 4th", sum((up>=3&dn>0)|(dn>=3&up>0)), "\n")
core <- data.table(gene=U4[cu|cd], dir=ifelse(cu[cu|cd],1,-1))
pc <- fread(file.path(A,"p13_core_genes.tsv")); cat("core set equal to p13 file", setequal(core$gene, pc$gene), "\n")
fwrite(core, "core_k10.tsv", sep="\t")
# ribosomal
rp <- core[dir==1 & grepl("^(RPL|RPS|RPLP|RPSA)", gene)]; cat("ribosomal-like symbols among risers:", nrow(rp), paste(sort(rp$gene), collapse=" "), "\n")
cat("MRP among core:", paste(core[grepl("^MRP[LS]", gene), paste(gene,dir)], collapse=" "), "\n")
cat("LEP core?", core[gene=="LEP", dir], " LEP d:", round(d4["LEP",],2), " q:", signif(q4[which(U4=="LEP"),],2), "\n")
for(g in c("SCD","FADS1","FADS2")) cat(g, "core dir", core[gene==g, dir], "\n")
# Reactome ORA
gmt <- function(f){ L <- strsplit(readLines(f, encoding="UTF-8"), "\t"); setNames(lapply(L, function(x) unique(x[-(1:2)])), sapply(L, `[`, 1)) }
ora <- function(lib, U, inp){ lib <- lapply(lib, intersect, U); lib <- lib[sapply(lib,length)>=15 & sapply(lib,length)<=500]; k <- sapply(lib, function(s) length(intersect(s,inp))); p <- phyper(k-1, sapply(lib,length), length(U)-sapply(lib,length), length(inp), lower.tail=FALSE); data.table(term=names(lib), size=sapply(lib,length), k=k, p=p, fdr=p.adjust(p,"BH"))[order(p)] }
RE <- gmt(file.path(A,"gene_sets/Reactome_Pathways_2024.gmt")); GO <- gmt(file.path(A,"gene_sets/GO_Biological_Process_2025.gmt"))
cat("Reactome terms", length(RE), "GO", length(GO), "\n")
od <- ora(RE, U4, core[dir==-1,gene]); cat("Reactome core down: terms tested", nrow(od), "\n"); print(head(od,3))
ou <- ora(RE, U4, core[dir==1,gene]); print(head(ou,2))
fa <- RE[["Fatty Acid Metabolism"]]; cat("FA term size full", length(fa), " core in FA:", nrow(core[gene %in% fa]), " fell", nrow(core[gene %in% fa & dir==-1]), " rose", paste(core[gene %in% fa & dir==1, gene], collapse=","), "\n")
fac <- core[gene %in% fa & dir==-1, gene]
# METSIM rebuilt
M <- fread(file.path(A,"metsim_bmi_reference.tsv")); M <- M[gene!="---" & !is.na(bmi_p)]; cat("METSIM rows", nrow(M), "dup genes", anyDuplicated(M$gene), "\n"); M <- M[!duplicated(gene)]; M[, q:=p.adjust(bmi_p,"BH")]; Ms <- M[q<0.05]; cat("METSIM FDR<.05", nrow(Ms), " share positive", mean(Ms$bmi_beta>0), "\n")
x <- merge(core, Ms, by="gene"); cat("core with METSIM", nrow(x), " opposite", sum(x$dir!=sign(x$bmi_beta)), round(mean(x$dir!=sign(x$bmi_beta)),4), "\n")
pA <- mean(x$dir>0); pB <- mean(Ms$bmi_beta>0); cat("chance", pA*(1-pB)+(1-pA)*pB, "\n")
xf <- x[gene %in% fac]; cat("FA fell with METSIM", nrow(xf), " opposite", sum(xf$dir!=sign(xf$bmi_beta)), " with", sum(xf$dir==sign(xf$bmi_beta)), "\n  opp:", paste(xf[dir!=sign(bmi_beta),gene],collapse=" "), "\n  with:", paste(xf[dir==sign(bmi_beta),gene],collapse=" "), "\n")
# case-insensitive check
Mu <- copy(M); Mu[, G:=toupper(gene)]; Mu <- Mu[order(bmi_p)][!duplicated(G)]; Mu[, q:=p.adjust(bmi_p,"BH")]; xu <- merge(core, Mu[q<0.05,.(gene=G,bmi_beta)], by="gene"); cat("case-insensitive: core with ref", nrow(xu), "opp", sum(xu$dir!=sign(xu$bmi_beta)), "\n")
by <- S$byp[q<0.05]; y <- merge(by[,.(gene,m)], Ms, by="gene"); cat("bypass changed U12", nrow(by), " with METSIM", nrow(y), " opposite", sum(sign(y$m)!=sign(y$bmi_beta)), round(mean(sign(y$m)!=sign(y$bmi_beta)),4), "\n")
for(g in c("ACLY","ACACA","FASN","ELOVL6","SCD","LEP")) cat(g, "METSIM beta", M[gene==g, signif(bmi_beta,3)], "q", M[gene==g, signif(q,2)], "\n")
# bypass vs core
B <- dif("gse199063_adipose","baseline_to_end"); sh <- intersect(U4, rownames(B)); sb <- st(B[sh,]); cb <- merge(core, sb, by="gene"); cat("core in bypass", nrow(cb), " same sign", sum(sign(cb$d)==cb$dir), " same&q<.05", sum(sign(cb$d)==cb$dir & cb$q<0.05), " opp&q<.05", sum(sign(cb$d)!=cb$dir & cb$q<0.05), "\n")
fb <- cb[gene %in% fac]; cat("FA fell measured in bypass", nrow(fb), " positive after bypass", sum(fb$d>0), ":", paste(sort(fb[d>0,gene]),collapse=" "), " of which q<.05", sum(fb$d>0 & fb$q<0.05), "\n")
# with BH in U12 instead
cb2 <- merge(core, S$byp, by="gene"); cat("(U12 universe) core in bypass", nrow(cb2), " same", sum(sign(cb2$d)==cb2$dir), " same sig", sum(sign(cb2$d)==cb2$dir & cb2$q<0.05), " opp sig", sum(sign(cb2$d)!=cb2$dir & cb2$q<0.05), "\n")
# liver vs core
L <- dif("gse83452_liver","baseline_to_end"); sh <- intersect(U4, rownames(L)); sl <- st(L[sh,]); cl <- merge(core, sl, by="gene"); cat("core in liver", nrow(cl), " same sign", sum(sign(cl$d)==cl$dir), " same sig", sum(sign(cl$d)==cl$dir & cl$q<0.05), " opp sig", sum(sign(cl$d)!=cl$dir & cl$q<0.05), "\n")
save(S, S4, core, U12, U4, fac, file="k10_s1.RData")
