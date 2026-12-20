suppressMessages(library(pdftools))
SP <- "<PROJECT>/signature-pivot"
fs <- list.files(SP, pattern="\\.pdf$", full.names=TRUE); fs <- fs[grepl("Vink|Kerr|Adipose tissue gene", fs)]
tags <- c("vinkIJO","kerr","vinkObesity"); stopifnot(length(fs)==3)
for (i in seq_along(fs)) { t <- pdf_text(fs[i]); nm <- ifelse(grepl("Kerr", fs[i]), "kerr", ifelse(grepl("Obesity - 2016", fs[i]), "vinkObesity", "vinkIJO"))
  cat(nm, ": pages", length(t), " chars", sum(nchar(t)), " chars/page", round(sum(nchar(t))/length(t)), "\n"); stopifnot(sum(nchar(t))/length(t) > 1500, sum(nchar(t))/length(t) < 12000)
  writeLines(unlist(lapply(seq_along(t), function(p) c(paste0("#### PAGE ", p), t[p]))), paste0("pdf_", nm, ".txt"), useBytes=TRUE) }
