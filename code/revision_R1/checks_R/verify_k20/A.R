suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
e <- fread("expr.tsv", na.strings=NULL, colClasses=list(character=1)); g <- e[[1]]; E <- as.matrix(e[,-1])
pr <- fread(file.path(R1,"04_analysis/effects/gse197285_adipose__baseline_to_end.pairs.tsv"))
s <- fread(file.path(R1,"04_analysis/panels/gse197285_adipose.samples.tsv"))
cat("pairs",nrow(pr),"uniq part",uniqueN(pr$participant),"\n"); print(table(pr$arm))
print(table(s$arm, s$visit)); print(table(s$intervention,s$arm))
# check pairs vs samples
m1 <- s[match(pr$pre,sample)]; m2 <- s[match(pr$post,sample)]
cat("pre visit:",unique(m1$visit)," post visit:",unique(m2$visit)," same participant:",all(m1$participant==pr$participant & m2$participant==pr$participant)," states:",unique(c(m1$state,m2$state)),"\n")
print(table(m1$arm)); cat("control in table:", sum(grepl("control|habitual",m1$arm,ignore.case=TRUE)),"\n")
print(table(m1$sex)); print(table(unique(s[,.(participant,sex,arm)])[, .(arm,sex)]))
cat("n participants with >1 sex:", s[,uniqueN(sex),by=participant][V1>1,.N],"\n")
D <- E[,pr$post]-E[,pr$pre]; ok <- apply(is.finite(D),1,all); cat("genes total",nrow(D)," finite",sum(ok),"\n"); D<-D[ok,]; g<-g[ok]
n <- ncol(D); m <- rowMeans(D); sd <- apply(D,1,sd); se <- sd/sqrt(n); d <- m/sd; tt <- m/se; p <- 2*pt(-abs(tt),n-1); q <- p.adjust(p,"BH")
cat("n",n,"genes",length(g),"q<0.05",sum(q<0.05)," up",sum(q<0.05&m>0)," down",sum(q<0.05&m<0),"\n")
# spot-check t.test
for(i in c(1,777,20000)){ tt2<-t.test(D[i,]); stopifnot(abs(tt2$p.value-p[i])<1e-12)}
a <- fread("atlas.tsv", na.strings=NULL, colClasses=list(character=2)); stopifnot(nrow(a)==length(g), all(a$feature==g))
for(k in c("effect","se","p","q","d")) cat("parquet",k,"max abs diff",max(abs(a[[k]]-get(c(effect="m",se="se",p="p",q="q",d="d")[k]))),"\n")
cat("parquet n unique:",unique(a$n),"\n")
con <- gzfile(file.path(R1,"06_atlas/site/data/tables/schutte_adipose_rna__baseline_to_end.tsv.gz")); L <- readLines(con); close(con)
cat("served lines",length(L),"\n"); print(head(L,4))
sv <- fread(text=L, na.strings=NULL, colClasses="character"); print(names(sv)); cat("served rows",nrow(sv)," dup feat",sum(duplicated(sv[[1]])),"\n")
saveRDS(list(g=g,m=m,se=se,p=p,q=q,d=d,sv=sv),"A.rds")
