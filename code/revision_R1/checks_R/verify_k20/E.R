suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"; A <- file.path(R1,"04_analysis")
chance <- function(fs){ T <- lapply(fs, function(f){ x <- fread(paste0("at_",f,".tsv"), na.strings=NULL, select=c("feature","d"), colClasses=list(character="feature")); x[, d:=as.numeric(d)]; x })
  sh <- Reduce(intersect, lapply(T, `[[`, "feature")); D <- sapply(T, function(x) x$d[match(sh,x$feature)]); D <- D[rowSums(!is.finite(D))==0,,drop=FALSE]
  p <- colMeans(D>0); z <- colMeans(D==0); obs <- mean(rowSums(D>0)==ncol(D) | rowSums(D<0)==ncol(D))
  cat(length(fs),"cohorts: features",nrow(D)," dup features:",sum(sapply(T,function(x) sum(duplicated(x$feature))))," p:",round(p,4)," zeros:",z," observed",round(obs,4)," chance prod(p)+prod(1-p):",round(prod(p)+prod(1-p),4)," with zeros removed:",round(prod(p)+prod(1-p-z),4),"\n"); invisible(D) }
chance(c("adipose_table__baseline_to_end","gse141221_adipose_table__baseline_to_end","gse43471_adipose_table__baseline_to_end","gse77962_adipose_diet_table__baseline_to_end"))
chance(c("directplus__baseline_to_post","central_emtab8956__baseline_to_post","drift2__baseline_to_post"))
# from the panel matrices (independent of the atlas parquets)
DIET <- c("gse84046_adipose","gse141221_adipose","gse43471_adipose","gse77962_adipose")
X <- lapply(DIET, function(p){ e <- fread(paste0("ex_",p,".tsv"), na.strings=NULL, colClasses=list(character=1)); g <- e[[1]]; E <- as.matrix(e[,-1]); pr <- fread(file.path(A,"effects",paste0(p,"__baseline_to_end.pairs.tsv")), colClasses="character")
  stopifnot(!anyDuplicated(pr$participant), !anyDuplicated(g)); D <- E[,pr$post]-E[,pr$pre]; rownames(D) <- g; D })
names(X) <- DIET; cat("n per cohort:",sapply(X,ncol),"\n")
U4 <- Reduce(intersect, lapply(X, rownames)); cat("U4",length(U4),"\n")
st <- lapply(X, function(D){ D <- D[U4,]; n <- ncol(D); m <- rowMeans(D); s <- apply(D,1,sd); d <- ifelse(s>0,m/s,0); p <- 2*pt(-abs(d)*sqrt(n),n-1); list(d=d,q=p.adjust(p,"BH")) })
d <- sapply(st,`[[`,"d"); q <- sapply(st,`[[`,"q"); fin <- rowSums(!is.finite(d))==0
p <- colMeans(d[fin,]>0); cat("panels: features",sum(fin)," p",round(p,4)," observed",round(mean(rowSums(d[fin,]>0)==4|rowSums(d[fin,]<0)==4),4)," chance",round(prod(p)+prod(1-p),4),"\n")
sig <- q<0.05
for(j in 1:4){ r <- setdiff(1:4,j); up <- rowSums(sig[,r] & d[,r]>0); dn <- rowSums(sig[,r] & d[,r]<0); s <- ifelse(up==3,1,ifelse(dn==3,-1,0)); k <- s!=0
  cat(DIET[j],": core of other three",sum(k)," same sign in left-out",round(mean(sign(d[k,j])==s[k]),4)," n",ncol(X[[j]]),"\n") }
core4 <- rowSums(sig & d>0)==4 | rowSums(sig & d<0)==4; cat("4-of-4 core in U4:",sum(core4),"\n")
# cis-eQTL list
t <- fread(file.path(R1,"../data/features/transcriptome_local.tsv")); cat("transcriptome_local rows",nrow(t)," unique genes",uniqueN(t$gene)," has_eqtl==1:",sum(t$has_eqtl==1)," unique:",uniqueN(t[has_eqtl==1,gene])," causal_any==1 among them:",t[has_eqtl==1,sum(causal_any==1)]," causal_nonEGFR>0:",t[has_eqtl==1,sum(causal_nonEGFR>0)]," causal_any overall:",sum(t$causal_any==1),"\n")
print(table(has_eqtl=t$has_eqtl, causal_any=t$causal_any, useNA="ifany")); print(t[causal_any==1,.(gene,causal_nonEGFR,eqtl_n_cs)])
st2 <- fread(file.path(R1,"08_release_staging/annotations/liver_cis_eqtl_genes.tsv")); cat("staged list rows",nrow(st2)," same genes:",setequal(st2$gene,t[has_eqtl==1,gene]),"\n")
