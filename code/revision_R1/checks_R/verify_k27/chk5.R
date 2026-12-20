suppressMessages(library(readxl))
p <- "<PROJECT>/data/proteome/raw/yousri_tables_s003.xlsx"
y <- suppressMessages(as.data.frame(read_excel(p, sheet="Supplementary_Table1", col_names=FALSE)))
d <- y[4:nrow(y),]; cat("rows", nrow(d), "distinct proteins col9", length(unique(d[[9]])), "NA", sum(is.na(d[[9]])), "\n")
num <- function(i) as.numeric(d[[i]])
n12 <- num(10); t12 <- num(11); p12 <- num(12); n2 <- num(13); t2 <- num(14); p2 <- num(15); nl <- num(16); tl <- num(17); pl <- num(18)
cat("NA counts", sum(is.na(p2)), sum(is.na(p12)), sum(is.na(pl)), " N range", range(c(n2,n12,nl)), "\n")
q2 <- p.adjust(p2,"BH"); q12 <- p.adjust(p12,"BH"); ql <- p.adjust(pl,"BH"); s <- q2 < 0.05
cat("fdr 2y", sum(s), " 12y", sum(q12<0.05), " same sign at 12y among 2y:", sum(s & sign(t2)==sign(t12)), "\n")
cat("late opposite (FDR):", sum(s & ql<0.05 & sign(tl)!=sign(t2)), " late same dir:", sum(s & ql<0.05 & sign(tl)==sign(t2)), " no late change:", sum(s & !(ql<0.05)), "\n")
cat("same sign and fdr at 12y", sum(s & sign(t2)==sign(t12) & q12<0.05), " spearman t2,t12", cor(t2,t12,method="spearman"), "\n")
