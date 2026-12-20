library(data.table)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
b <- fread(file.path(R1,"02_drafts_in/2026-12-10_C19_K12-applied/ADDITIONAL_FILE_all_panels_draft3.tsv"), sep="\t", header=TRUE, colClasses="character", quote="", na.strings=NULL, encoding="UTF-8")
for (p in c("Mueller","Connolly","Clarke","Kulkarni et al. 2020","Dreher","Benton","Barberio et al. 2021")) { r <- b[grepl(p, Panel, fixed=TRUE)]; for (i in seq_len(nrow(r))) { cat("\n=====", r$Panel[i], "\n"); for (j in names(r)) cat(sprintf("  %-30s %s\n", j, r[[j]][i])) } }
cat("\n\n===== k12_rows.json\n"); cat(readLines(file.path(R1,"04_analysis/k12_rows.json"), warn=FALSE), sep="\n")
N <- fread(file.path(R1,"03_ledger/NUMBERS.tsv"), sep="\t", header=TRUE, colClasses="character", quote="", na.strings=NULL, encoding="UTF-8")
cat("\n\n===== NUMBERS names\n"); print(names(N)); cat(nrow(N), "rows\n")
k <- N[Reduce(`|`, lapply(N, function(x) grepl("leipzig|landen|k12\\.", x, ignore.case=TRUE)))]
for (i in seq_len(nrow(k))) { cat("\n--\n"); for (j in names(k)) cat(sprintf("  %-18s %s\n", j, k[[j]][i])) }
E <- fread(file.path(R1,"03_ledger/COHORT_TABLE_evidence_long.tsv"), sep="\t", header=TRUE, colClasses="character", quote="", na.strings=NULL, encoding="UTF-8")
cat("\n\n===== EVIDENCE names\n"); print(names(E)); cat(nrow(E), "rows\n")
saveRDS(list(b=b,N=N,E=E), file.path(R1,"04_analysis/verify_k13/S.rds"))
