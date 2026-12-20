x <- read.delim("03_ledger/COHORT_TABLE_evidence_long.tsv", quote="", stringsAsFactors=FALSE, check.names=FALSE)
s <- x[x$panel %in% c("gse70529_adipose_dose_table","adipose_table","gse43471_adipose_table","gse141221_adipose_table","yousri_rygb_2yr","gse199063_adipose_table") & grepl("time|publication|intervention|weight|n_analysed|sampling", x$field), ]
for(i in seq_len(nrow(s))) cat(s$panel[i], "|", s$field[i], "|", substr(s$value_extracted[i],1,330), "| corr:", substr(s$corrected_value[i],1,200), "\n")
