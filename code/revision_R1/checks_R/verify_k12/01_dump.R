suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
out <- file.path(R1, "04_analysis/verify_k12")
rd <- function(p) fread(file.path(R1, p), sep = "\t", quote = "", colClasses = "character", na.strings = NULL, encoding = "UTF-8")
e <- rd("03_ledger/COHORT_TABLE_evidence_long.tsv")
m <- rd("03_ledger/MEMBERSHIP_44_panels.tsv")
r <- rd("03_ledger/REGISTRY.tsv")
d <- rd("02_drafts_in/2026-12-10_C18_K11-applied-additional-file/ADDITIONAL_FILE_all_panels_draft1.tsv")
f <- rd("01_tables_out/2026-12-10_K12_reply-to-C18/ADDITIONAL_FILE_all_panels_fulltext.tsv")
stopifnot(nrow(e) > 900, nrow(m) == 44, nrow(d) == 44, ncol(d) == 23, nrow(f) == 44)
cat("evidence rows", nrow(e), "panels", uniqueN(e$panel), "\n")
cat("verdicts:\n"); print(table(e$verdict, corrected = e$corrected_value != ""))
cat("col nchar sums:\n"); print(sapply(e, function(x) sum(nchar(x))))
m[, key := sub(" .*", "", panel)]; r[, key := sub(" .*", "", panel)]
cat("membership keys not in evidence:", setdiff(m$key, e$panel), "\n")
cat("evidence panels not in membership:", setdiff(e$panel, m$key), "\n")
print(m[, .(panel, layer, tissue, n_analysed, n_source, set, rules_failed, rules_not_determinable, b_scope)])
fwrite(m[, .(key, panel, set, n_analysed, reason_and_attributes)], file.path(out, "membership_view.tsv"), sep = "\t")
print(table(m$set))
print(r[, .(panel, set, identity_screened, comparison, source, n, atlas_file)])
# dump evidence per panel
sink(file.path(out, "evidence_dump.txt"))
for (k in m$key) {
  g <- e[panel == k]
  cat("\n=================== ", k, " | group=", unique(g$group), " | set=", m[key == k, set], " | n=", m[key == k, n_analysed], "\n", sep = "")
  for (i in seq_len(nrow(g))) with(g[i], cat("* ", field, " [", verdict, "] scope={", scope, "}\n    V: ", value_extracted,
    if (nzchar(corrected_value)) paste0("\n    CORRECTED: ", corrected_value) else "", "\n    Q: ", substr(evidence_quote, 1, 700), "\n    HOW: ", substr(how_checked, 1, 300), "\n", sep = ""))
}
sink()
