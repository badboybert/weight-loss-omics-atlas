x <- read.delim("03_ledger/COHORT_TABLE_evidence_long.tsv", quote="", stringsAsFactors=FALSE, check.names=FALSE)
print(table(x$field))
s <- x[grepl("accession|source|citation|pmid|access|deposit|reposit", x$field, ignore.case=TRUE), ]
for(i in seq_len(nrow(s))) cat(s$panel[i], "|", s$field[i], "|", substr(s$value_extracted[i],1,200), "|", substr(s$corrected_value[i],1,120), "\n")
