library(data.table)
S <- readRDS("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_k13/S.rds"); b <- S$b; E <- S$E
print(b[1:5, .(Panel, `Intervention as analyzed`, `Post-intervention sample`, `Sampling phase`)])
r <- E[panel %in% c("adipose_table","gse43471_adipose_table") & grepl("phase|time", field)]
for (i in seq_len(nrow(r))) cat(sprintf("\n[%s | %s] %s\n  val: %s\n  corr: %s\n", r$panel[i], r$field[i], r$verdict[i], substr(r$value_extracted[i],1,400), substr(r$corrected_value[i],1,300)))
