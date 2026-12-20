suppressMessages({library(readxl); library(data.table)})
f <- "../../data/proteome/raw/yousri_tables_s003.xlsx"
h <- suppressMessages(read_excel(f, sheet = "Supplementary_Table1", col_names = FALSE, n_max = 4)); print(t(as.data.frame(h)[1:4, 1:18]))
x <- as.data.frame(suppressMessages(read_excel(f, sheet = "Supplementary_Table1", col_names = FALSE, skip = 3)))[, 1:18]
x <- x[!is.na(x[[1]]) & !is.na(suppressWarnings(as.numeric(x[[11]]))), ]; cat("rows", nrow(x), "\n")
num <- function(j) suppressWarnings(as.numeric(x[[j]]))
t12 <- num(11); p12 <- num(12); t2 <- num(14); p2 <- num(15); tl <- num(17); pl <- num(18)
q2 <- p.adjust(p2, "BH"); ql <- p.adjust(pl, "BH"); q12 <- p.adjust(p12, "BH"); k <- q2 < .05
cat("changed 2y:", sum(k), "of", length(k), "| changed 12y:", sum(q12 < .05), "| of 2y-changed: same sign at 12y", sum(sign(t12[k]) == sign(t2[k])), "; late change FDR<.05 opposite to 2y change", sum(ql[k] < .05 & sign(tl[k]) != sign(t2[k])), "; late change continues", sum(ql[k] < .05 & sign(tl[k]) == sign(t2[k])), "; opposite sign & FDR<.05 at 12y", sum(q12[k] < .05 & sign(t12[k]) != sign(t2[k])), "\n")
cat("of the 'toward baseline' group, still same sign as 2y at 12y:", sum(ql[k] < .05 & sign(tl[k]) != sign(t2[k]) & sign(t12[k]) == sign(t2[k])), " crossed baseline (opposite sign at 12y):", sum(ql[k] < .05 & sign(tl[k]) != sign(t2[k]) & sign(t12[k]) != sign(t2[k])), " of which FDR<.05 on the other side:", sum(ql[k] < .05 & sign(tl[k]) != sign(t2[k]) & sign(t12[k]) != sign(t2[k]) & q12[k] < .05), "\n")
cat("N range per protein:", range(c(num(10), num(13), num(16)), na.rm = TRUE), "\n")
# identity screened / software versions / genetic support
r <- fread("03_ledger/REGISTRY.tsv"); u <- unique(r[, .(panel, set, identity_screened, source)]); print(table(u$set, u$identity_screened)); print(u[grepl("primary", set), .(panel, identity_screened, source)])
