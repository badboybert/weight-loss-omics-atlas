suppressMessages(library(data.table))
a <- fread("geo_gse48452.tsv", sep = "\t", colClasses = "character"); a[, id := sub("^liver, [^,]*, ", "", title)]; a[, oid := sub("\\.CEL$", "", other_id)]
bs <- a[`bariatric surgery` == "before surgery"]; af <- a[`bariatric surgery` == "after surgery"]
pr <- merge(bs[, .(id, oid, age)], af[, .(id2 = id, oid2 = oid)], by.x = "oid", by.y = "id2")[oid2 == id]
x <- as.numeric(pr$age); print(sort(x)); cat(sprintf("n %d mean %.5f SD %.5f; ages rounded to integer: SD %.5f\n", length(x), mean(x), sd(x), sd(round(x))))
