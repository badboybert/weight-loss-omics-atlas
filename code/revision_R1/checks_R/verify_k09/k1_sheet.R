x <- read.delim("03_ledger/NUMBERS.tsv", quote="", stringsAsFactors=FALSE, check.names=FALSE)
cat(dim(x), names(x), "\n"); print(table(x$status))
x$source <- NULL
for(i in seq_len(nrow(x))) cat(i, "|", x$key[i], "|", substr(x$value[i],1,330), "|", x$unit[i], "|", x$status[i], "\n")
