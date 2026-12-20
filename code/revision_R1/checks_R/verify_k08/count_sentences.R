fs <- c(RESULTS="02_drafts_in/2026-12-10_C11_results-1-7-methods-v6/RESULTS_sections_1_7_draft4.md",
        METHODS_v6="02_drafts_in/2026-12-10_C11_results-1-7-methods-v6/METHODS_overview_datasets_v6.md",
        METHODS_stats="02_drafts_in/2026-12-10_C12_methods-stats-discussion/METHODS_statistical_analysis_draft1.md",
        DISCUSSION="02_drafts_in/2026-12-10_C12_methods-stats-discussion/DISCUSSION_CONCLUSIONS_draft1.md")
for (n in names(fs)) { L <- readLines(fs[n], encoding="UTF-8", warn=FALSE); L <- L[nzchar(trimws(L))]; h <- grepl("^#", L); b <- L[!h]
  bul <- grepl("^- ", b); txt <- paste(b[!bul], collapse=" ")
  txt <- gsub("(et al|Fig|vs|e\\.g|i\\.e)\\.", "\\1<dot>", txt); txt <- gsub("([0-9])\\.([0-9])", "\\1<dot>\\2", txt)
  s <- unlist(strsplit(txt, "(?<=[.?!\\]])\\s+(?=[A-Z\\[*])", perl=TRUE)); s <- s[nchar(s) > 3]
  cat(sprintf("%s: headings %d, paragraphs %d, list items %d, sentences %d, words %d\n", n, sum(h), sum(!h & !c(bul, rep(FALSE, 0))[seq_along(b)][match(L[!h], b)] %in% TRUE), sum(bul), length(s), length(strsplit(paste(b, collapse=" "), "\\s+")[[1]]))) }
