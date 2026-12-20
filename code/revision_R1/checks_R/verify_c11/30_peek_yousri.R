suppressMessages(library(readxl)); f <- "<PROJECT>/data/proteome/raw/yousri_tables_s003.xlsx"
print(excel_sheets(f)); x <- as.data.frame(read_excel(f, sheet = "Supplementary_Table1", col_names = FALSE, range = cell_limits(c(1, 1), c(NA, NA)), col_types = "text")); print(dim(x)); options(width = 300)
print(x[1:8, ]); print(tail(x, 4))
a <- as.data.frame(read_excel(f, sheet = "Annotation", col_names = FALSE, range = cell_limits(c(1, 1), c(NA, NA)), col_types = "text")); print(dim(a)); print(a[1:5, ])
