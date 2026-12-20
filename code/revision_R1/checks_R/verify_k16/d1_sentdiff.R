# sentence-level diff of text file pairs (verify_k16; read-only on inputs)
args <- commandArgs(TRUE)
sp <- function(f){ x <- readLines(f, encoding="UTF-8", warn=FALSE); x <- x[nzchar(trimws(x))]
  u <- unlist(lapply(x, function(l) if (grepl("^\\|", l)) trimws(strsplit(l, "|", fixed=TRUE)[[1]]) else unlist(strsplit(l, "(?<=[.?!])\\s+(?=[A-Z\\[(*])", perl=TRUE))))
  u <- trimws(u); u[nzchar(u)] }
B <- "02_drafts_in/"
pairs <- list(
 c("2026-12-10_C21_K14-applied/FIGURE_LEGENDS_draft8.md","2026-12-11_C22_K15-applied/FIGURE_LEGENDS_draft9.md"),
 c("2026-12-10_C21_K14-applied/RESULTS_sections_1_7_draft12.md","2026-12-11_C22_K15-applied/RESULTS_sections_1_7_draft13.md"),
 c("2026-12-10_C18_K11-applied-additional-file/METHODS_processing_statistics_draft6.md","2026-12-11_C22_K15-applied/METHODS_processing_statistics_draft7.md"),
 c("2026-12-11_C22_K15-applied/FIGURE_LEGENDS_draft9.md","2026-12-11_C23_reader-round-3/FIGURE_LEGENDS_draft10.md"),
 c("2026-12-11_C22_K15-applied/RESULTS_sections_1_7_draft13.md","2026-12-11_C23_reader-round-3/RESULTS_sections_1_7_draft14.md"),
 c("2026-12-10_C20_K13-applied/METHODS_overview_datasets_v12.md","2026-12-11_C23_reader-round-3/METHODS_overview_datasets_v13.md"),
 c("2026-12-10_C19_K12-applied/ADDITIONAL_FILE_all_panels_legend_draft2.md","2026-12-11_C23_reader-round-3/ADDITIONAL_FILE_all_panels_legend_draft3.md"),
 c("2026-12-10_C18_K11-applied-additional-file/TABLE1_draft3.md","2026-12-11_C23_reader-round-3/TABLE1_draft4.md"),
 c("2026-12-10_C17_K10-applied/BACKGROUND_draft3.md","2026-12-11_C23_reader-round-3/BACKGROUND_draft4.md"))
for (p in pairs){ a <- sp(paste0(B,p[1])); b <- sp(paste0(B,p[2]))
  cat("\n=========", basename(p[1]), "->", basename(p[2]), "\n")
  for (s in setdiff(a,b)) cat("- ", s, "\n"); for (s in setdiff(b,a)) cat("+ ", s, "\n") }
