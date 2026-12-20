suppressMessages(library(pdftools))
d <- "."; fs <- list.files(d, pattern = "\\.pdf$"); fs <- fs[grepl("Vink|Kerr|Adipose tissue gene expression", fs)]
dir.create("revision_R1/04_analysis/verify_k09/pdftext", showWarnings = FALSE)
for (f in fs) { t <- pdf_text(file.path(d, f)); n <- nchar(paste(t, collapse = "")); cat(f, "| pages", length(t), "| chars", n, "| per page", round(n / length(t)), "\n")
  stopifnot(n / length(t) > 1500, n / length(t) < 12000)
  writeLines(t, file.path("revision_R1/04_analysis/verify_k09/pdftext", paste0(substr(gsub("[^A-Za-z0-9]+", "_", f), 1, 40), ".txt"))) }
