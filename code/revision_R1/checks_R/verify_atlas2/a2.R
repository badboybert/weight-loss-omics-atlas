suppressMessages({library(data.table); library(jsonlite)})
R1 <- "<PROJECT>/signature-pivot/revision_R1"
V <- file.path(R1, "04_analysis/verify_atlas2"); D <- file.path(R1, "06_atlas/site/data")
h <- readRDS(file.path(V, "hgnc.rds")); ap <- h$ap; TT <- h$TT; f <- readRDS(file.path(V, "a1_f.rds"))
shard <- function(k, w = 2) { x <- gsub("[^A-Z0-9]", "_", substr(k, 1, w)); paste0(x, strrep("_", w - nchar(x))) }
GT <- unique(TT[, .(U, hgnc_id)])   # every term of every approved gene (upper-case)
sym2id <- setNames(ap$hgnc_id, ap$symbol)
for (L in c("transcriptome", "proteome")) {
  cat("\n================", L, "\n")
  nf <- list.files(file.path(D, "names", L), full.names = TRUE)
  NM <- rbindlist(lapply(nf, function(p) { J <- fromJSON(p, simplifyVector = FALSE); data.table(file = basename(p), term = rep(names(J), lengths(J)), fk = unlist(J)) }))
  cat("files", length(nf), " terms", uniqueN(NM$term), " pairs", nrow(NM), "\n")
  cat("terms not in the file the page's rule gives:", NM[paste0(shard(term), ".json") != file, uniqueN(term)], " terms not upper-case:", NM[term != toupper(term), uniqueN(term)], " terms with leading/trailing space:", NM[term != trimws(term), uniqueN(term)], "\n")
  fl <- f[layer == L]; FK <- fl[, .(genes = list(unique(gene[gene != ""])), ng = uniqueN(gene[gene != ""]), anyun = any(gene == "")), by = U]
  cat("feature keys:", nrow(FK), " keys whose case variants map to different genes:", FK[ng > 1, .N], "\n")
  cat("names feature keys that are not measured features:", NM[!fk %in% FK$U, uniqueN(fk)], "\n")
  fg <- unique(fl[gene != "", .(fk = U, hgnc_id = sym2id[gene])])
  X <- merge(NM, fg, by = "fk", allow.cartesian = TRUE, all.x = TRUE)
  X[, carries := paste(term, hgnc_id) %in% paste(GT$U, GT$hgnc_id)]
  cat("term -> feature pairs where the feature's gene does NOT carry the term:", X[carries == FALSE, .N], "\n"); print(head(X[carries == FALSE], 10))
  # completeness
  E <- unique(merge(fg, GT, by = "hgnc_id", allow.cartesian = TRUE)[, .(term = U, fk)])
  cat("expected pairs:", nrow(E), " missing from names:", nrow(fsetdiff(E, unique(NM[, .(term, fk)]))), " extra in names:", nrow(fsetdiff(unique(NM[, .(term, fk)]), E)), "\n")
  # terms leading to >1 gene through names alone
  tg <- X[, .(ng = uniqueN(hgnc_id), genes = paste(sort(unique(ap[hgnc_id, symbol])), collapse = " + "), nfk = uniqueN(fk)), by = term]
  cat("terms whose names entry spans features of >=2 genes:", tg[ng > 1, .N], " (of", nrow(tg), ")\n")
  kinds <- TT[, .(kinds = paste(sort(unique(kind)), collapse = "+")), by = U]; tg <- merge(tg, kinds, by.x = "term", by.y = "U", all.x = TRUE)
  print(tg[ng > 1, .N, by = kinds][order(-N)]); set.seed(1); print(tg[ng > 1][order(-ng)][1:min(12, .N)])
  cat("of these, terms that are an APPROVED symbol of one gene and bring in another gene's features:", tg[ng > 1 & grepl("approved", kinds), .N], "\n"); print(head(tg[ng > 1 & grepl("approved", kinds)], 10))
  # the page: keys = [typed key] + names[key]; genes = table gene of each measured key (an unmapped measured key counts as itself)
  all_terms <- union(unique(NM$term), FK$U)
  PG <- rbind(NM[, .(term, fk)], data.table(term = FK$U, fk = FK$U))
  PG <- unique(PG); PG <- merge(PG, fl[, .(fk = U, g = fifelse(gene == "", paste0("<unmapped:", U, ">"), gene))], by = "fk", allow.cartesian = TRUE)
  pg <- PG[, .(ng = uniqueN(g), genes = paste(sort(unique(g)), collapse = " + "), nkeys = uniqueN(fk)), by = term]
  cat("PAGE: search terms returning rows of >=2 different genes/unmapped names:", pg[ng > 1, .N], " of", nrow(pg), "searchable terms\n")
  cat("  of which the typed term is itself a measured feature that is unmapped (ambiguous) and names adds another gene:", pg[ng > 1 & grepl("<unmapped", genes), .N], "\n"); print(head(pg[ng > 1 & grepl("<unmapped", genes)], 8))
  fwrite(pg[ng > 1], file.path(V, paste0("a2_two_gene_terms_", L, ".tsv")), sep = "\t")
  # approved symbol finds its own features
  own <- unique(fl[gene != "", .(gene, fk = U)]); own[, term := toupper(gene)]
  miss <- fsetdiff(own[, .(term, fk)], PG[, .(term, fk)]); cat("genes whose approved symbol does not return all features mapped to it:", uniqueN(miss$term), "\n"); print(head(miss))
  for (k in c("ensembl", "uniprot", "hgnc_id")) { o <- merge(unique(fl[gene != "", .(hgnc_id = sym2id[gene], fk = U)]), TT[kind == k, .(hgnc_id, term = U)], by = "hgnc_id", allow.cartesian = TRUE); cat(k, "terms expected", uniqueN(o$term), " not returning all own features:", uniqueN(fsetdiff(o[, .(term, fk)], PG[, .(term, fk)])$term), "\n") }
  # suggestions
  sg <- unlist(fromJSON(file.path(D, "features", paste0(L, ".json")))); cat("suggestions:", length(sg), " that return no row:", sum(!toupper(sg) %in% pg$term), " measured features absent from suggestions (any case):", sum(!FK$U %in% toupper(sg)), "\n")
  cat("\n-- specific terms (page result: measured keys -> table gene)\n")
  for (q in c("SCD", "FADS5", "ENSG00000099194", "HGNC:10571", "APOA1", "P02647", "MARCH1", "MARCHF1", "1-MAR", "SEPT2", "SEPTIN2", "2-SEP", "MLL", "KMT2A", "CD20", "MS4A1", "P53", "TP53", "APRIL", "AP-1", "CAP", "MGC", "NAP1", "P40")) {
    r <- PG[term == q]; cat(sprintf("%-16s keys=%d genes=%d : %s\n", q, uniqueN(r$fk), uniqueN(r$g), paste(unique(paste0(r$fk, "->", r$g)), collapse = "; "))) }
}
cat("\n================ within-comparison collisions: one gene from >1 measured feature in the same table\n")
tabs <- readRDS(file.path(V, "genetabs.rds")); tabs <- merge(tabs, f[, .(layer, feature, route)], by = c("layer", "feature"))
cc <- tabs[gene != "", .(nf = uniqueN(feature), nfU = uniqueN(toupper(feature)), fs = paste(unique(feature), collapse = ","), routes = paste(sort(unique(route)), collapse = "+")), by = .(layer, cid, gene)][nfU > 1]
print(cc[, .(pairs = .N, genes = uniqueN(gene)), by = .(layer, routes)]); print(cc[, .N, by = .(layer, cid)][order(-N)][1:12])
print(head(cc[layer == "transcriptome" & grepl("approved", routes) & grepl("prev", routes)], 12))
fwrite(cc, file.path(V, "a2_within_table_gene_collisions.tsv"), sep = "\t")
cat("ambiguous-but-mapped names (previous symbol of one gene, alias of another): where does the page send them?\n")
