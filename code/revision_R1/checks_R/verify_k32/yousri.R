library(readxl)
f <- "<PROJECT>/data/proteome/raw/yousri_tables_s003.xlsx"
for (s in c("Supplementary_Table8","Supplementary_Table9")) {
  m <- as.matrix(suppressMessages(read_excel(f, s, col_names=FALSE, col_types="text", .name_repair="minimal")))
  cat("\n##", s, "\n"); for (i in seq_len(nrow(m))) cat(i, ":", paste(m[i,], collapse=" | "), "\n") }
