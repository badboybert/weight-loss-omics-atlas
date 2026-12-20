tr <- "<PROJECT>/data"
a <- readLines(gzfile(file.path(tr,"transcriptome/raw/GSE83352_series_matrix.txt.gz")), n=200); x <- a[grepl("^!Sample_data_processing", a)]; for (l in x) cat(unique(strsplit(l,"\t")[[1]][-1])[1], "\n")
library(readxl)
p <- file.path(tr,"proteome/raw/yousri_tables_s003.xlsx"); print(excel_sheets(p))
y <- as.data.frame(read_excel(p, sheet="Supplementary_Table1", col_names=FALSE)); cat("dim", dim(y), "\n"); print(y[1:5, 1:min(20,ncol(y))])
