suppressMessages({library(data.table); library(jsonlite)})
R1 <- "<PROJECT>/signature-pivot/revision_R1"
V <- file.path(R1, "04_analysis/verify_atlas2"); D <- file.path(R1, "06_atlas/site/data")
HG <- "<PROJECT>/data/annotation/hgnc_2026-12-11/hgnc_complete_set.txt"
nl <- length(readLines(HG, warn = FALSE))
hg <- fread(HG, sep = "\t", quote = "\"", colClasses = "character", na.strings = NULL, encoding = "UTF-8")
cat("HGNC lines", nl, "rows", nrow(hg), "status:\n"); print(table(hg$status))
stopifnot(nrow(hg) == nl - 1)
cat("fields containing a double quote after parsing:", sum(sapply(hg, function(x) sum(grepl('"', x, fixed = TRUE)))), "\n")
ap <- hg[status == "Approved"]
long <- function(col, kind) { s <- strsplit(ap[[col]], "|", fixed = TRUE); data.table(term = unlist(s), hgnc_id = rep(ap$hgnc_id, lengths(s)), kind = kind)[term != ""] }
TT <- rbind(data.table(term = ap$symbol, hgnc_id = ap$hgnc_id, kind = "approved"), long("prev_symbol", "prev"), long("alias_symbol", "alias"), long("uniprot_ids", "uniprot"),
            data.table(term = ap$ensembl_gene_id, hgnc_id = ap$hgnc_id, kind = "ensembl")[term != ""], data.table(term = ap$hgnc_id, hgnc_id = ap$hgnc_id, kind = "hgnc_id"))
TT[, U := toupper(term)]
setkey(ap, hgnc_id)
saveRDS(list(ap = ap, TT = TT, hg = hg), file.path(V, "hgnc.rds"))
reg <- fromJSON(file.path(D, "registry.json"))$comparisons
gl <- reg[reg$layer %in% c("transcriptome", "proteome"), ]
tabs <- rbindlist(lapply(seq_len(nrow(gl)), function(i) {
  x <- fread(file.path(V, "tab", sub("tables/", "", sub("\\.gz$", "", gl$file[i]))), sep = "\t", quote = "", na.strings = NULL, colClasses = "character", select = c("feature", "feature_id", "gene", "aliases"), encoding = "UTF-8")
  x[, `:=`(cid = gl$id[i], layer = gl$layer[i])]; x }))
cat("gene-layer rows", nrow(tabs), "\n")
saveRDS(tabs, file.path(V, "genetabs.rds"))
# same feature, same mapping in every table of a layer?
u <- unique(tabs[, .(layer, feature, feature_id, gene, aliases)])
cat("distinct (layer, feature):", nrow(unique(u[, .(layer, feature)])), " distinct mapping rows:", nrow(u), "\n")
# my mapping
sym_exact <- setNames(ap$hgnc_id, ap$symbol); sym_ci <- TT[kind == "approved", .(n = uniqueN(hgnc_id), id = hgnc_id[1]), by = U]
stopifnot(all(sym_ci$n == 1))
pa <- TT[kind %in% c("prev", "alias"), .(ids = list(unique(hgnc_id)), nprev = uniqueN(hgnc_id[kind == "prev"]), nalias = uniqueN(hgnc_id[kind == "alias"])), by = U]
pa[, ng := lengths(ids)]; setkey(pa, U); setkey(sym_ci, U)
uni <- TT[kind == "uniprot", .(ids = list(unique(hgnc_id))), by = U]; uni[, ng := lengths(ids)]; setkey(uni, U)
cat("UniProt accessions listed by HGNC for >1 approved gene:", sum(uni$ng > 1), "\n")
wd <- hg[status != "Approved"]
f <- unique(tabs[, .(layer, feature)])
f[, U := toupper(feature)]
f[, a_exact := sym_exact[feature]]
f[, a_ci := sym_ci[U, id]]
f[, pa_n := pa[U, ng]][is.na(pa_n), pa_n := 0L]
pa[, one := vapply(ids, function(x) if (length(x) == 1) x else NA_character_, "")]; f[, pa_one := pa[U, one]]
f[, nprev := pa[U, nprev]][, nalias := pa[U, nalias]]
f[, withdrawn := feature %in% wd$symbol | U %in% toupper(wd$symbol)]
acc_re <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$"
tok <- strsplit(f$U, "[;|,_ ]+")
f[, ntok := lengths(tok)]
f[, all_acc := vapply(tok, function(t) length(t) > 0 && all(grepl(acc_re, t)), TRUE)]
f[all_acc & (!is.na(a_ci) | pa_n > 0) & ntok == 1 & !U %in% uni$U, all_acc := FALSE]
isp <- f$layer == "proteome"; f[, uni_ids := lapply(seq_along(tok), function(j) if (isp[j]) unique(unlist(uni[tok[[j]], ids])) else NA_character_)]
f[, uni_ng := vapply(uni_ids, function(x) length(x[!is.na(x)]), 1L)]
f[, uni_alltok := vapply(tok, function(t) all(t %in% uni$U), TRUE)]
f[, uni_multi_acc := vapply(seq_along(tok), function(j) isp[j] && any(uni[tok[[j]], ng] > 1, na.rm = TRUE), TRUE)]
# strict expectation
f[, mine := fifelse(!is.na(a_exact), a_exact, fifelse(!is.na(a_ci), a_ci, fifelse(pa_n == 1, pa_one, NA_character_)))]
f[layer == "proteome" & all_acc, mine := fifelse(uni_alltok & uni_ng == 1, vapply(uni_ids, function(x) { x <- x[!is.na(x)]; if (length(x) == 1) x else NA_character_ }, ""), NA_character_)]
f[, route := fifelse(layer == "proteome" & all_acc, "uniprot", fifelse(!is.na(a_exact), "approved_exact", fifelse(!is.na(a_ci), "approved_case", fifelse(pa_n == 1, "prev_or_alias_unique", fifelse(pa_n > 1, "prev_or_alias_ambiguous", "none")))))]
f <- merge(f, u, by = c("layer", "feature"), all.x = TRUE)
f[, mine_sym := ap[mine, symbol]][, mine_ens := ap[mine, ensembl_gene_id]]
f[, mine_alias := vapply(mine, function(id) if (is.na(id)) "" else paste(c(strsplit(ap[id, prev_symbol], "|", fixed = TRUE)[[1]], strsplit(ap[id, alias_symbol], "|", fixed = TRUE)[[1]]), collapse = "|"), "")]
f[is.na(mine_sym), `:=`(mine_sym = "", mine_ens = "")]
f[, agree := gene == mine_sym]
cat("\n== distinct features by layer: mapped (table), unmapped (table), disagreements with my rule\n")
print(f[, .(features = .N, mapped = sum(gene != ""), unmapped = sum(gene == ""), disagree = sum(!agree), gene_no_ensembl = sum(gene != "" & feature_id == "")), by = layer])
cat("\n== route x agreement\n"); print(f[, .N, by = .(layer, route, agree)][order(layer, route)])
cat("\n== internal: where mapped, feature_id and aliases equal HGNC's for the table's gene\n")
g2 <- ap[, .(gene = symbol, e2 = ensembl_gene_id, a2 = vapply(seq_len(.N), function(i) paste(c(strsplit(prev_symbol[i], "|", fixed = TRUE)[[1]], strsplit(alias_symbol[i], "|", fixed = TRUE)[[1]]), collapse = "|"), ""))]
m <- merge(f[gene != ""], g2, by = "gene", all.x = TRUE)
cat("mapped gene not an approved symbol:", sum(is.na(m$e2)), " feature_id mismatch:", sum(m$feature_id != m$e2, na.rm = TRUE), " aliases mismatch:", sum(m$aliases != m$a2, na.rm = TRUE), "\n")
cat("aliases containing a tab/quote/newline:", sum(grepl("[\t\"\n]", f$aliases)), "\n")
dis <- f[agree == FALSE]
fwrite(dis[, .(layer, feature, table_gene = gene, my_gene = mine_sym, route, pa_n, nprev, nalias, withdrawn)], file.path(V, "a1_disagreements.tsv"), sep = "\t")
cat("\n== disagreements (first 60)\n"); print(dis[, .(layer, feature, table_gene = gene, my_gene = mine_sym, route, pa_n, nprev, nalias)][1:min(60, .N)], nrows = 60)
cat("\n== approved symbol (exact) mapped to another gene:", f[!is.na(a_exact) & route != "uniprot" & gene != feature, .N], "\n")
cat("== approved only case-insensitively (mouse-style etc.):", f[route == "approved_case", .N], "\n"); print(head(f[route == "approved_case", .(layer, feature, gene)], 15))
cat("\n== mapped though prev/alias term belongs to >1 gene (prev+alias union):\n"); x <- f[route == "prev_or_alias_ambiguous" & gene != ""]; cat(nrow(x), "\n"); print(head(x[, .(layer, feature, gene, nprev, nalias, pa_n)], 40))
cat("\n== withdrawn symbols among features:", f[withdrawn == TRUE, .N], " of which mapped:", f[withdrawn == TRUE & gene != "", .N], "\n"); print(head(f[withdrawn == TRUE, .(layer, feature, gene, route)], 30))
cat("\n== Excel-date-like features\n"); x <- f[grepl("^[0-9]{1,2}-(JAN|FEB|MAR|APR|MAY|JUN|JUL|AUG|SEP|OCT|NOV|DEC)$|^(JAN|FEB|MAR|APR|MAY|JUN|JUL|AUG|SEP|OCT|NOV|DEC)-[0-9]{1,2}$|^[0-9]{5}$|^[0-9.]+E[+-]?[0-9]+$", U)]; cat(nrow(x), "mapped", sum(x$gene != ""), "\n"); print(x[, .(layer, feature, gene)])
cat("\n== LOC / probe-like / lower-case / numeric features\n")
x <- f[grepl("^LOC[0-9]", U)]; cat("LOC:", nrow(x), "mapped", sum(x$gene != ""), "\n"); print(head(x[gene != "", .(feature, gene, route)], 20))
x <- f[grepl("^(ILMN_|A_[0-9]|[0-9]+_(AT|S_AT|X_AT|A_AT)|ENS[GT][0-9]|NM_|NR_|XM_|XR_|HS\\.|AC[0-9]{6}|AL[0-9]{6})", U)]; cat("probe/accession-like:", nrow(x), "mapped", sum(x$gene != ""), "\n"); print(head(x[, .(layer, feature, gene, route)], 20))
x <- f[layer == "transcriptome" & feature != U]; cat("transcriptome features with lower-case letters:", nrow(x), "mapped", sum(x$gene != ""), "\n"); print(x[gene != "", .N, by = route]); print(head(x[gene != "" & !grepl("orf", feature), .(feature, gene, route)], 30))
x <- f[grepl("^[0-9]+$", feature)]; cat("all-digit features:", nrow(x), "mapped", sum(x$gene != ""), "\n"); print(head(x[, .(layer, feature, gene)], 10))
cat("\n== proteome detail\n")
p <- f[layer == "proteome"]
print(p[, .N, by = .(all_acc, ntok_gt1 = ntok > 1, mapped = gene != "", agree)])
cat("multi-accession features:", p[all_acc & ntok > 1, .N], "\n"); print(head(p[all_acc & ntok > 1, .(feature, gene, my = mine_sym, uni_ng, uni_alltok)], 25))
cat("features with an accession HGNC lists for >1 gene:", p[uni_multi_acc == TRUE, .N], "\n"); print(head(p[uni_multi_acc == TRUE, .(feature, gene, my = mine_sym, uni_ng)], 25))
cat("accession-pattern features unmapped:", p[all_acc & gene == "", .N], " examples:\n"); print(head(p[all_acc & gene == "", .(feature, uni_ng, uni_alltok)], 20))
cat("non-accession proteome features:", p[all_acc == FALSE, .N], " mapped:", p[all_acc == FALSE & gene != "", .N], "\n"); print(p[all_acc == FALSE, .N, by = .(route, agree)]); print(head(p[all_acc == FALSE & gene == "", .(feature, route, pa_n)], 30))
cat("isoform-suffixed accessions:", p[grepl("-[0-9]+", feature) & all_acc, .N], "\n")
cat("\n== transcriptome unmapped by route\n"); print(f[layer == "transcriptome" & gene == "", .N, by = route]); print(head(f[layer == "transcriptome" & gene == "" & route == "none", .(feature)], 40)$feature)
cat("\n== one gene reached from >1 distinct feature within a layer (top)\n"); x <- f[gene != "", .(nf = uniqueN(U), fs = paste(head(unique(feature), 6), collapse = ",")), by = .(layer, gene)][nf > 1]; print(x[, .N, by = layer]); print(head(x[order(-nf)], 15))
saveRDS(f, file.path(V, "a1_f.rds"))
# per-row counts
cat("\n== rows: mapped / unmapped per layer\n"); print(tabs[, .(rows = .N, mapped = sum(gene != ""), unmapped = sum(gene == "")), by = layer])
cat("registry mapped_to_gene vs table count mismatches:", sum(tabs[, .(m = sum(gene != "")), by = cid][match(gl$id, cid), m] != gl$mapped_to_gene), "\n")
