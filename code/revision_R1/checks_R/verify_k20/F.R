suppressMessages({library(data.table); library(jsonlite)})
R1 <- "<PROJECT>/signature-pivot/revision_R1"; A <- file.path(R1,"04_analysis"); K <- file.path(R1,"01_tables_out/2026-12-11_K20_reply-to-C27")
rd <- function(p) fread(p, sep="\t", na.strings=NULL, quote="", colClasses="character", encoding="UTF-8")
s <- rd(file.path(A,"search_series_status.tsv")); d <- rd(file.path(K,"ADDITIONAL_FILE_series_search_draft1.tsv")); h <- rd(file.path(A,"search_hits.tsv"))
cat("status rows",nrow(s),"cols",ncol(s)," draft rows",nrow(d),"cols",ncol(d),"\n"); print(rbind(names(s),names(d)))
cat("cells identical (same order):", all(as.matrix(s)==as.matrix(d)), " n diff:",sum(as.matrix(s)!=as.matrix(d)),"\n")
cat("dup accessions:",sum(duplicated(s$accession)),"; case/space dup:",sum(duplicated(toupper(trimws(s$accession)))),"\n")
print(s[,.N,by=repository]); print(s[,.N,by=status][order(-N)]); print(table(s$returned_by_search)); print(table(s$meets_primary_size_20))
cat("hits rows",nrow(h)," unique accession",uniqueN(h$accession),"\n"); print(h[,.(rows=.N,uniq=uniqueN(accession)),by=repository])
flag <- s$accession %in% h$accession
cat("flag agrees with hits:", all((s$returned_by_search=="yes")==flag), "\n"); print(s[(returned_by_search=="yes")!=flag, .(accession,repository,returned_by_search)])
# hits per repo consistent with series repo
m <- merge(s[,.(accession,repository)], unique(h[,.(accession,hrepo=repository)]), by="accession"); cat("repo mismatch:",m[repository!=hrepo,.N],"\n")
# raw search files: GEO unique records
ge <- fromJSON(file.path(A,"search_2026-12-11/geo_esearch.json")); cat("geo esearch count:",ge$esearchresult$count," ids:",length(ge$esearchresult$idlist),"\n")
aef <- list.files(file.path(A,"search_2026-12-11"), "^ae_", full.names=TRUE); prf <- list.files(file.path(A,"search_2026-12-11"), "^pride_", full.names=TRUE); cat("ae files",length(aef)," pride files",length(prf),"\n")
# 26 GEO series from draft 9, 10, 11
for(f in c("01_tables_out/2026-12-11_K17_reply-to-C24/ADDITIONAL_FILE_all_panels_draft9.tsv","02_drafts_in/2026-12-11_C25_reader-round-4/ADDITIONAL_FILE_all_panels_draft10.tsv","01_tables_out/2026-12-11_K20_reply-to-C27/ADDITIONAL_FILE_all_panels_draft11.tsv")){
 a <- rd(file.path(R1,f)); g <- sort(unique(unlist(regmatches(a$Accession, gregexpr("GSE[0-9]+", a$Accession)))))
 cat(basename(f),": rows",nrow(a)," GEO series",length(g)," returned",sum(g %in% h$accession),"\n")
 if(grepl("draft9",f)){ g9 <- g; cat(" returned:",g[g %in% h$accession],"\n not returned:",g[!g %in% h$accession],"\n"); print(a[grepl("GSE",Accession), .(Panel,`Analysis set`,Accession)], nrow=60)
   # also accessions in other columns?
   oth <- unique(unlist(lapply(a[, !"Accession"], function(x) unlist(regmatches(x, gregexpr("GSE[0-9]+", x)))))); cat(" GSE in other columns not in Accession col:", setdiff(oth,g), "\n") }
 else cat(" vs draft9 added:",setdiff(g,g9)," removed:",setdiff(g9,g),"\n") }
reg <- fread(file.path(R1,"03_ledger/REGISTRY.tsv")); rg <- unique(toupper(unlist(regmatches(reg$panel, gregexpr("(?i)gse[0-9]+", reg$panel, perl=TRUE))))); cat("GSE in REGISTRY panel names:",length(rg)," not in draft9:",setdiff(rg,g9)," draft9 not in registry names:",setdiff(g9,rg),"\n")
cat("series-table rows that are draft-9 series:", intersect(s$accession,g9),"\n")
