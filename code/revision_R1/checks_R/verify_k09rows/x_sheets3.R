library(readxl); options(width = 300)
f <- "../../../data/metabolome/sunderland2026_supp/files/pmed.1005290.s002.xlsx"; x <- suppressMessages(read_excel(f, 1, col_names = FALSE, .name_repair = "minimal")); cat(as.character(x[[1]][1]), "\n"); print(as.data.frame(x[2:5, ]))
f <- "../../../data/metabolome/bbs_corbin_suppl.xlsx"; x <- suppressMessages(read_excel(f, "contents", col_names = FALSE, .name_repair = "minimal")); print(as.data.frame(x)); x <- suppressMessages(read_excel(f, "S4")); print(names(x)); print(as.data.frame(x[1:2, ]))
f <- "../../../data/metabolome/reversal_raw/bagheri_supplement.xlsx"; x <- suppressMessages(read_excel(f, "S3", col_names = FALSE, .name_repair = "minimal")); a <- as.character(x[[1]]); print(tail(a[!is.na(a)], 4)); print(as.data.frame(x[2:5, ]))
