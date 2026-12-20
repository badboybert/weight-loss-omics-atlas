suppressMessages({library(data.table); library(jsonlite)})
R1 <- "<PROJECT>/signature-pivot/revision_R1"; S <- file.path(R1,"06_atlas/site/data")
j <- fromJSON(file.path(S,"registry.json"), simplifyVector=FALSE); cm <- j$comparisons
ids <- sapply(cm, `[[`, "atlas_id"); cat("meta.comparisons",j$meta$comparisons," records",length(cm)," | meta.panels",j$meta$panels," distinct atlas_id",length(unique(ids)),"\n")
tb <- table(ids); cat("atlas ids sharing a stem: "); u <- unique(ids); print(u[grepl("yousri|lindholm|bybandsleeve|lefebvre",u)])
show <- function(pat){ for(c in cm) if(grepl(pat,c$id)) { cat("\n--",c$id,"\n"); for(k in c("name","comparison","n","time_to_post","sampling_phase","source_note","design","intervention")) cat("  ",k,":",if(is.null(c[[k]])) "<absent>" else as.character(c[[k]]),"\n") } }
show("bybandsleeve_serum_metab|lefebvre|kerr_adipose_rna__year2|vink_adipose_rna__baseline_to_end|vink_adipose_rna__baseline_to_stable")
con <- gzfile(file.path(S,"tables/bybandsleeve_serum_metab__baseline_to_post.tsv.gz")); L <- readLines(con, encoding="UTF-8"); close(con)
d <- fread(text=L, na.strings=NULL, quote="", colClasses="character", encoding="UTF-8"); cat("\nBBS metab table rows",nrow(d)," n values:",paste0("'",unique(d$n),"'")," d values non-empty:",sum(d$d!="")," cols:",paste(names(d),collapse=","),"\n")
cat("lines in table containing 413:",sum(grepl("(^|[^0-9.])413([^0-9]|$)",L)),"\n"); print(head(grep("(^|[^0-9.])413([^0-9]|$)",L,value=TRUE),3))
