# follow-up to 01: K=100 score (least affected by the sample-quality axis seen at K=300/1000); strays and cross-label matches
OUT <- "<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_step2"
x <- readRDS(file.path(OUT, "identity141221.rds")); u <- x$u; pp <- x$pp
cat("same-label r100 distribution:\n"); print(table(cut(pp$r100, c(-1, 0, .2, .4, .5, .6, .7, .8, 1))))
lo <- pp[pp$r100 < 0.5, c("individual", "a", "b", "r100", "r300", "r1000", "sex_a", "sex_b")]; print(lo, row.names = FALSE, digits = 2)
cat("participants failing r100 < 0.5:", sort(unique(lo$individual)), "\n")
cat("not in the analyst's nine:", setdiff(unique(lo$individual), x$analyst), "\n")
for (id in c("4-066-1", "6-099-2", "9-094-1", "9-097-2", "3-003-2", "3-008-2", "4-004-1", "4-004-2", "7-081-2", "4-061-1", "5-013-2", "7-040-1")) { cat("\n", id, ": samples", paste(u$col[u$individual == id], u$sexcall[u$individual == id], round(u$margin[u$individual == id], 1), collapse = " | "), "\n"); print(pp[pp$individual == id, c("a", "b", "r100", "r300")], row.names = FALSE, digits = 2) }
