library(readxl)
d <- "<PROJECT>/data/metabolome/sunderland2026_supp/files"
for (f in list.files(d, pattern="xlsx$", full.names=TRUE)) { cat("==", basename(f), "\n"); for (s in excel_sheets(f)) { x <- suppressMessages(read_excel(f, sheet=s, col_names=FALSE, n_max=6)); cat("--", s, ncol(x), "\n"); print(as.data.frame(x[, 1:min(ncol(x),14)]), right=FALSE) } }
