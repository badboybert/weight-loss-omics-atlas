suppressMessages(library(data.table)); x <- readRDS("A.rds"); sv <- x$sv
cat("feature order equal:",all(sv$feature==x$g)," set equal:",setequal(sv$feature,x$g),"\n")
i <- match(sv$feature,x$g)
sig <- function(v) max(nchar(gsub("^0+","",gsub("[-.]","",sub("e.*$","",v)))))
for(k in c("effect","se","p","q","d")){ ref <- x[[c(effect="m",se="se",p="p",q="q",d="d")[k]]][i]; v <- as.numeric(sv[[k]])
 cat(k,"max abs diff",max(abs(v-ref)),"max rel diff",max(abs(v-ref)/pmax(abs(ref),1e-300)),"max sig digits",sig(sv[[k]]),"equal to signif6:",all(v==signif(ref,6)),"\n")}
ci <- qt(.975,49); lo <- x$m[i]-ci*x$se[i]; hi <- x$m[i]+ci*x$se[i]
cat("ci t-based max diff",max(abs(as.numeric(sv$ci_lo)-lo),abs(as.numeric(sv$ci_hi)-hi))," z-based:",max(abs(as.numeric(sv$ci_lo)-(x$m[i]-1.96*x$se[i]))),"\n")
cat("served q<0.05:",sum(as.numeric(sv$q)<0.05)," mine:",sum(x$q<0.05)," disagreements:",sum((as.numeric(sv$q)<0.05)!=(x$q[i]<0.05)),"\n")
for(k in names(sv)[c(9,13:26)]) cat(k,":",paste(unique(sv[[k]]),collapse=" | "),"\n")
cat("empty feature_id:",sum(sv$feature_id==""),"gene!=feature:",sum(sv$gene!=sv$feature),"\n")
print(sv[feature=="SCD",.(feature,effect,se,n,p,q,d)])
