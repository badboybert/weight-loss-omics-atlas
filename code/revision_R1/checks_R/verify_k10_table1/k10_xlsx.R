suppressMessages(library(readxl))
D <- "<PROJECT>/data"
f <- file.path(D, "proteome/step2025_supp.xlsx"); sh <- excel_sheets(f); print(sh)
s1 <- as.data.frame(read_excel(f, sheet = grep("S1_", sh, value=TRUE)[1], col_names = FALSE)); print(dim(s1)); options(width=250); print(s1[1:60,])
