library(readxl)
for (f in c("../../../data/metabolome/reversal_raw/bagheri_supplement.xlsx", list.files("../../../data/metabolome/sunderland2026_supp/files", "xlsx$", full.names=TRUE), "../../../data/metabolome/bbs_corbin_suppl.xlsx")) {
  cat("=====", basename(f), "\n")
  for (s in excel_sheets(f)) { x <- suppressMessages(read_excel(f, s, col_names=FALSE, .name_repair="minimal")); cat("--- sheet", s, " dim", dim(x), "| A1:", substr(as.character(x[[1]][1]),1,230), "\n")
    if (grepl("bagheri", f) && s %in% c("S5","S6")) { a <- as.character(x[[1]]); print(tail(a[!is.na(a)], 6)); print(as.data.frame(x[2:3,])) }
  }
}
