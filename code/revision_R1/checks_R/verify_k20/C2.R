suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"; S <- file.path(R1,"06_atlas/site/data")
reg <- fread("registry_flat.tsv", na.strings=NULL, quote="", encoding="UTF-8")
cat("records",nrow(reg)," distinct id",uniqueN(reg$id)," distinct atlas_id",uniqueN(reg$atlas_id)," files exist:",all(file.exists(file.path(S,reg$file)))," files on disk:",length(list.files(file.path(S,"tables"))),"\n")
print(reg[,.N,by=layer])
tr <- reg[layer=="transcriptome"]; out <- list()
for(k in seq_len(nrow(tr))){ con <- gzfile(file.path(S,tr$file[k])); L <- readLines(con, encoding="UTF-8"); close(con)
  d <- fread(text=L, na.strings=NULL, quote="", colClasses="character", encoding="UTF-8")
  hit <- d[gene=="SCD" | feature=="SCD" | feature_id=="ENSG00000099194"]
  ali <- d[grepl("(^|\\|)(SCD1|SCDOS|FADS5|MSTP008)(\\||$)", paste(feature,aliases,sep="|"))]

  if(nrow(hit)) out[[k]] <- cbind(tr[k,.(id,name,tissue,family,comparison,set,regn=n)], hit[,.(feature,gene,effect,ci_lo,ci_hi,n,q)]) }
o <- rbindlist(out); o[, c("effect","q","n") := .(as.numeric(effect),as.numeric(q),as.integer(n))]
cat("SCD rows",nrow(o)," names",uniqueN(o$name)," atlas panels",uniqueN(sub("__.*","",o$id))," q<0.05",sum(o$q<0.05),"\n")
f <- fread(file.path(R1,"05_figures/data/fig7b.tsv"), encoding="UTF-8")
o[, fam2 := fifelse(comparison=="diet route","Diet or lifestyle",fifelse(comparison=="surgery route","Bariatric surgery",family))]
cat("order same & values equal: effect",all.equal(o$effect,f$effect)," q",all.equal(o$q,f$q)," n",all(o$n==f$n)," family",all(o$fam2==f$family)," comparison",all(o$comparison==f$comparison),"\n")
o[, fdrtxt := fifelse(q<0.001,"<0.001",fifelse(q>0.99,">0.99",formatC(signif(q,2),format="fg",digits=2,flag="#")))]
print(o[,.(name,comparison,family,fam2,set,n,regn,effect=round(effect,3),q=signif(q,3),fdrtxt,filled=q<0.05)], nrow=40, width=250)
