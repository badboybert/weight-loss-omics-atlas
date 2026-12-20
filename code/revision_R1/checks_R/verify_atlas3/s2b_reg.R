library(jsonlite); library(data.table)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
reg <- fromJSON(file.path(R1,"06_atlas/site/data/registry.json")); str(reg$meta)
C <- as.data.table(reg$comparisons); cat(nrow(C), "comparisons;", uniqueN(C$atlas_id), "atlas ids; names", uniqueN(C$name), "\n")
print(C[, .N, by=atlas_id][N>1]); print(C[, uniqueN(license), by=atlas_id][V1!=1]); print(C[, .N, by=license]); print(C[,.N,by=layer]); print(table(C$built))
rg <- fread(file.path(R1,"03_ledger/REGISTRY.tsv")); C[, panel:=rg$panel]; C[, atlas_file:=rg$atlas_file]
m <- C[atlas_id %in% C[, .N, by=atlas_id][N>1]$atlas_id]
for (i in seq_len(nrow(m))) cat("\n", m$panel[i], "|", m$atlas_id[i], "|", m$comparison[i], "| n", m$n[i], "|", m$atlas_file[i], "\n   TIME:", m$time_to_post[i], "\n   PHASE:", m$sampling_phase[i], "\n")
af <- fread(file.path(R1,"01_tables_out/2026-12-11_K17_reply-to-C24/ADDITIONAL_FILE_all_panels_draft9.tsv"), sep="\t", quote="")
x <- af[`Atlas ID` %in% m$atlas_id, .(`Atlas ID`, `Post-intervention sample`, `Sampling phase`)]; for (i in seq_len(nrow(x))) cat("\nAF", x[[1]][i], "\n  ", x[[2]][i], "\n  ", x[[3]][i], "\n")
cat("\nall 41 ids in AF:", uniqueN(af$`Atlas ID`), nrow(af), "\n"); print(setdiff(af$`Atlas ID`, C$atlas_id))
