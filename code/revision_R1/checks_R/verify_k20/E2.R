suppressMessages(library(data.table))
A <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
P <- c("gse84046_adipose","gse141221_adipose","gse43471_adipose","gse77962_adipose","gse199063_adipose")
G <- lapply(P, function(p) fread(paste0("ex_",p,".tsv"), na.strings=NULL, select=1, colClasses="character")[[1]]); U5 <- Reduce(intersect,G); cat("U5",length(U5),"\n")
e <- fread("ex_gse141221_adipose.tsv", na.strings=NULL, colClasses=list(character=1)); g <- e[[1]]; E <- as.matrix(e[,-1]); rownames(E) <- g
for(ct in c("baseline_to_end","baseline_to_end_all3")){ f <- file.path(A,"effects",paste0("gse141221_adipose__",ct,".pairs.tsv")); if(!file.exists(f)) next
 pr <- fread(f, colClasses="character"); D <- E[U5,pr$post]-E[U5,pr$pre]; fin <- rowSums(!is.finite(D))==0; cat(ct," n",ncol(D)," finite genes",sum(fin)," share mean change >0:",round(mean(rowMeans(D[fin,])>0),4),"\n") }
t <- fread(file.path(A,"p12_v2.tsv")); x <- t[!is.na(same_sign_centred) & (discovery=="gse141221_adipose"|replication=="gse141221_adipose")]
cat("rows with DiOGenes & centred:",nrow(x)," same-sign shift range",round(range(x$same_sign_centred-x$same_sign),4)," max |rho shift|",round(max(abs(x$rho_centred-x$rho)),4),"\n"); print(x[,.(discovery,replication,same_sign,same_sign_centred,rho,rho_centred)])
cat("all rows with centred non-NA:",t[!is.na(same_sign_centred),.N]," total rows",nrow(t),"\n")
