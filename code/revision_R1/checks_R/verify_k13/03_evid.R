library(data.table)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
S <- readRDS(file.path(R1,"04_analysis/verify_k13/S.rds")); E <- S$E
cat("\npanels:\n"); print(unique(E[, .(group, panel)]), nrow=200)
show <- function(pat, fpat=".") { r <- E[grepl(pat, paste(group,panel), ignore.case=TRUE) & grepl(fpat, field, ignore.case=TRUE)]
  for (i in seq_len(nrow(r))) cat(sprintf("\n[%s | %s | %s] scope=%s verdict=%s\n  value: %s\n  corrected: %s\n  where: %s\n  quote: %s\n  how: %s\n", r$group[i], r$panel[i], r$field[i], r$scope[i], r$verdict[i], substr(r$value_extracted[i],1,500), substr(r$corrected_value[i],1,500), substr(r$where[i],1,200), substr(r$evidence_quote[i],1,700), substr(r$how_checked[i],1,400))) }
cat("\n######## CONNOLLY\n"); show("connolly|nowak")
cat("\n######## CLARKE\n"); show("clarke|117070")
