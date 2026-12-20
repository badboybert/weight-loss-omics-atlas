library(data.table)
R1 <- "<PROJECT>/signature-pivot/revision_R1"
S <- readRDS(file.path(R1,"04_analysis/verify_k13/S.rds")); E <- S$E; b <- S$b
show <- function(pat, fpat=".") { r <- E[grepl(pat, paste(group,panel), ignore.case=TRUE) & grepl(fpat, field, ignore.case=TRUE)]
  for (i in seq_len(nrow(r))) cat(sprintf("\n[%s | %s] scope=%s verdict=%s\n  value: %s\n  corrected: %s\n  where: %s\n  quote: %s\n", r$panel[i], r$field[i], r$scope[i], r$verdict[i], substr(r$value_extracted[i],1,600), substr(r$corrected_value[i],1,600), substr(r$where[i],1,150), substr(r$evidence_quote[i],1,500))) }
cat("\n######## KULKARNI 2020\n"); show("gse157585", "time|interv|design|arms|attr|phase")
cat("\n######## DREHER\n"); show("gse224310", "time|interv|attr|phase")
cat("\n######## MUELLER\n"); show("leipzig", "time|design|arms|attr|glyc|interv|phase|n_anal")
cat("\n######## BENTON / BARBERIO 2021 attrition, phase\n"); show("benton_sat|gse161643", "attr|bmi|n_anal")
M <- fread(file.path(R1,"03_ledger/MEMBERSHIP_44_panels.tsv"), sep="\t", colClasses="character", quote="", na.strings=NULL)
cat("\n\n#### MEMBERSHIP names\n"); print(names(M))
print(M[grepl("benton|161643|leipzig|70529|117070|157585|224310|nowak", do.call(paste, M))])
cat("\n#### 'only rule failed' cells\n"); print(b[grepl("only rule", `Reason for set`), .(Panel, `Reason for set`, `Atlas ID`)])
cat("\n#### Attrition cells with 'not applicable'\n"); print(b[grepl("not applicable", Attrition, ignore.case=TRUE), .(Panel, `Analysis set`, Attrition)])
cat("\n#### Sampling phase table\n"); print(b[, .N, by=`Sampling phase`])
cat("\n#### cells containing 'not applicable' by column\n"); for (j in names(b)) { k <- grepl("not applicable", b[[j]], ignore.case=TRUE); if (any(k)) cat(j, ":", sum(k), "\n") }
cat("\n#### NR cells by column\n"); tot <- 0; for (j in names(b)) { k <- grepl("\\bNR\\b", b[[j]]); tot <- tot+sum(k); if (any(k)) cat(j, ":", sum(k), "\n") }; cat("total", tot, "\n")
cat("\n#### not confirmed / not extracted / other 'not ' phrases\n")
allc <- unlist(lapply(names(b), function(j) b[[j]])); ph <- regmatches(allc, gregexpr("(?i)not [a-z]+( \\([^)]*\\))?|none[^;]*|unclear|unknown|n/a|NA\\b", allc, perl=TRUE)); print(sort(table(tolower(unlist(ph))), decreasing=TRUE))
cat("\n#### markers used\n"); mk <- regmatches(allc, gregexpr("\\(([a-z])\\)", allc)); print(table(unlist(mk)))
for (m in c("(c)","(d)","(g)","(i)","(j)","(k)","(l)","(e)","(f)","(h)")) { hit <- which(sapply(names(b), function(j) any(grepl(m, b[[j]], fixed=TRUE)))); if (length(hit)) for (j in names(hit)) cat(m, "|", j, "|", paste(b$Panel[grepl(m, b[[j]], fixed=TRUE)], collapse="; "), "\n") }
cat("\n#### square brackets\n"); for (j in names(b)) { k <- grepl("[", b[[j]], fixed=TRUE); if (any(k)) cat(j, ":", paste(b$Panel[k], "=>", b[[j]][k], collapse=" || "), "\n") }
cat("\n#### empty cells\n"); for (j in names(b)) { k <- !nzchar(trimws(b[[j]])); if (any(k)) cat(j, sum(k), "\n") }
cat("\n#### Identity check values\n"); print(b[, .N, by=`Identity check`])
cat("\n#### set counts\n"); print(b[, .N, by=`Analysis set`])
cat("\n#### Atlas ID\n"); print(b[, .(Panel, `Atlas ID`)])
