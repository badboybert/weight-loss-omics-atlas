# K11: sentence-level diff of C16 -> C17 packet files (read-only on drafts)
args <- commandArgs(trailingOnly = TRUE)
R1 <- args[1]
old <- file.path(R1, "02_drafts_in", "2026-12-10_C16_legends-table1-K09-applied")
new <- file.path(R1, "02_drafts_in", "2026-12-10_C17_K10-applied")
pairs <- list(
  c("RESULTS_sections_1_7_draft7.md", "RESULTS_sections_1_7_draft8.md"),
  c("METHODS_overview_datasets_v8.md", "METHODS_overview_datasets_v9.md"),
  c("METHODS_processing_statistics_draft4.md", "METHODS_processing_statistics_draft5.md"),
  c("DISCUSSION_CONCLUSIONS_draft4.md", "DISCUSSION_CONCLUSIONS_draft5.md"),
  c("BACKGROUND_draft2.md", "BACKGROUND_draft3.md"),
  c("FIGURE_LEGENDS_draft1.md", "FIGURE_LEGENDS_draft2.md"),
  c("TABLE1_draft1.md", "TABLE1_draft2.md"),
  c("AVAILABILITY_draft2.md", "AVAILABILITY_draft3.md"))
sents <- function(f, table = FALSE) {
  x <- readLines(f, encoding = "UTF-8", warn = FALSE)
  stopifnot(length(x) > 0)
  if (table) {            # table: split rows into cells, keep row label
    out <- character(0)
    for (l in x) {
      if (grepl("^\\|", l)) {
        cells <- trimws(strsplit(l, "|", fixed = TRUE)[[1]][-1])
        lab <- substr(cells[1], 1, 28)
        out <- c(out, paste0("[", lab, " | col", seq_along(cells), "] ", cells))
      } else out <- c(out, l)
    }
    return(out[nzchar(trimws(out))])
  }
  # paragraphs = lines (drafts may be hard-wrapped: join consecutive non-blank lines)
  para <- character(0); cur <- ""
  for (l in x) {
    if (!nzchar(trimws(l))) { if (nzchar(cur)) para <- c(para, cur); cur <- "" }
    else if (grepl("^(#|\\*\\*|\\|)", l)) { if (nzchar(cur)) para <- c(para, cur); para <- c(para, l); cur <- "" }
    else cur <- if (nzchar(cur)) paste(cur, trimws(l)) else trimws(l)
  }
  if (nzchar(cur)) para <- c(para, cur)
  s <- unlist(strsplit(para, "(?<=[.?!])\\s+(?=[A-Z(\\[])", perl = TRUE))
  trimws(s[nzchar(trimws(s))])
}
for (p in pairs) {
  tb <- grepl("^TABLE1", p[1])
  a <- sents(file.path(old, p[1]), tb); b <- sents(file.path(new, p[2]), tb)
  cat("\n==================== ", p[1], " -> ", p[2], "  (units old ", length(a), ", new ", length(b), ")\n", sep = "")
  rem <- setdiff(a, b); add <- setdiff(b, a)
  cat("--- REMOVED/CHANGED-FROM (", length(rem), ")\n", sep = ""); for (r in rem) cat("  - ", r, "\n", sep = "")
  cat("+++ ADDED/CHANGED-TO (", length(add), ")\n", sep = ""); for (r in add) cat("  + ", r, "\n", sep = "")
}
