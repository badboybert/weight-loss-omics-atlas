suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
rd <- function(p) fread(file.path(R1, p), sep = "\t", quote = "", colClasses = "character", na.strings = NULL, encoding = "UTF-8")
d <- rd("02_drafts_in/2026-12-10_C18_K11-applied-additional-file/ADDITIONAL_FILE_all_panels_draft1.tsv")
f <- rd("01_tables_out/2026-12-10_K12_reply-to-C18/ADDITIONAL_FILE_all_panels_fulltext.tsv")
r <- rd("03_ledger/REGISTRY.tsv"); m <- rd("03_ledger/MEMBERSHIP_44_panels.tsv"); e <- rd("03_ledger/COHORT_TABLE_evidence_long.tsv")
L <- melt(d[, row := .I], id.vars = c("row", "Panel"), variable.name = "col", value.name = "cell", variable.factor = FALSE)
L[, mk := regmatches(cell, regexpr("\\(([a-l](, ?[a-l])*)\\)\\s*$", cell)) [1], by = .(row, col)]
L[, mk := { z <- regmatches(cell, gregexpr("\\(([a-l](, ?[a-l])*)\\)", cell))[[1]]; paste(z, collapse = " ") }, by = .(row, col)]
mk <- L[nzchar(mk)]; cat("cells with markers:", nrow(mk), "\n"); letters_used <- sort(unique(unlist(strsplit(gsub("[^a-l]", "", paste(mk$mk, collapse = "")), "")))); cat("marker letters used:", letters_used, "\n")
tab <- mk[, .(letter = unlist(strsplit(gsub("[^a-l]", "", mk), ""))), by = .(row, Panel, col)]; print(dcast(tab, letter ~ ., fun.aggregate = length, value.var = "row"))
print(tab[letter %in% c("c", "g", "i", "j", "k", "l")][order(letter, row)])
cat("\nnon-ASCII bytes in draft: "); x <- readBin(file.path(R1, "02_drafts_in/2026-12-10_C18_K11-applied-additional-file/ADDITIONAL_FILE_all_panels_draft1.tsv"), "raw", 1e6); cat(sum(x > 127), " CR bytes:", sum(x == 13), " LF:", sum(x == 10), "\n")
cat("empty cells:", sum(L$cell == ""), " cells total:", nrow(L[col != "row"]), " leading/trailing space cells:", sum(grepl("^\\s|\\s$", L$cell)), " double spaces:", sum(grepl("  ", L$cell)), "\n")
# fulltext n_analyzed_current vs registry first n vs membership
f[, key := sub(" .*", "", panel)]; r[, key := sub(" .*", "", panel)]; m[, key := sub(" .*", "", panel)]
x <- merge(f[, .(key, n_full = n_analyzed_current, ncmp = n_by_comparison_in_atlas, ids_full = identity_screened)], r[, .(n_reg = n[1]), by = key], by = "key", all.x = TRUE); x <- merge(x, m[, .(key, n_mem = n_analysed)], by = "key")
cat("\nfulltext n_analyzed_current != registry first n:\n"); print(x[!is.na(n_reg) & n_full != n_reg]); cat("fulltext != membership:", sum(x$n_full != x$n_mem), "\n")
# evidence fields 'not checked'
nc <- e[verdict %in% c("not checked", "unsupported"), .(panel, field, verdict, v = substr(value_extracted, 1, 90))]; print(nc, nrows = 100)
# Rules failed per panel for reason check
print(m[, .(key, set, rules_failed, rules_not_determinable)])
