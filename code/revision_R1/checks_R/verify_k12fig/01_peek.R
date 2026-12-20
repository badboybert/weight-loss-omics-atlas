suppressMessages({library(readxl); library(data.table)})
f <- "<PROJECT>/data/proteome/raw/yousri_tables_s003.xlsx"
print(excel_sheets(f))
x <- as.data.table(read_excel(f, sheet = "Supplementary_Table1", col_names = FALSE, .name_repair = "minimal"))
print(dim(x)); for (i in 1:5) print(unlist(x[i, 1:min(22, ncol(x))]))
a <- as.data.table(read_excel(f, sheet = "Annotation", col_names = FALSE, .name_repair = "minimal")); print(dim(a)); print(a[1:4])
