suppressWarnings(library(jsonlite)); R1 <- "<PROJECT>/signature-pivot/revision_R1/06_atlas/site/data"
fp <- fromJSON(file.path(R1,"features/proteome.json"))
keys <- unlist(lapply(list.files(file.path(R1,"idx/proteome"), full.names=TRUE), function(f) names(fromJSON(f, simplifyVector=FALSE))))
nm <- list(); for (f in list.files(file.path(R1,"names/proteome"), full.names=TRUE)) nm <- c(nm, fromJSON(f, simplifyVector=FALSE))
res <- vapply(toupper(fp), function(k) { ks <- unique(c(k, unlist(nm[[k]]))); any(ks %in% keys) }, logical(1))
cat("proteome features offered:", length(fp), " resolving to no index row:", sum(!res), " e.g.", head(fp[!res], 12), "\n")
