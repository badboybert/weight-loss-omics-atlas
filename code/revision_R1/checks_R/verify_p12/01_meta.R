source("<PROJECT>/signature-pivot/revision_R1/04_analysis/verify_p12/00_common.R")
files <- c(GSE84046 = "GSE84046_series_matrix.txt.gz", GSE77962 = "raw/GSE77962_series_matrix.txt.gz",
           GSE43471 = "raw/GSE43471_series_matrix.txt.gz", GSE199063 = "raw/GSE199063_series_matrix.txt.gz",
           GSE141221 = "raw/GSE141221_series_matrix.txt.gz")
for (g in names(files)) {
  x <- read_sm(file.path(TX, files[[g]]))
  m <- x$meta
  write.table(m, file.path(OUT, paste0("meta_", g, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n=====", g, "samples:", nrow(m), " expr:", if (is.null(x$expr)) "none" else paste(dim(x$expr), collapse = "x"), "\n")
  print(utils::head(m[, setdiff(names(m), "description")], 4))
  for (cn in setdiff(names(m), c("gsm", "title", "source_name_ch1", "description"))) {
    t <- table(m[[cn]], useNA = "ifany")
    if (length(t) <= 12) { cat("--", cn, "\n"); print(t) } else cat("--", cn, ":", length(t), "distinct\n")
  }
  if (!is.null(x$expr)) {
    cat("value range:", range(x$expr, na.rm = TRUE), " NA rows:", sum(!complete.cases(x$expr)),
        " quantiles:", quantile(x$expr, c(.01, .5, .99), na.rm = TRUE), "\n")
    saveRDS(x, file.path(OUT, paste0("sm_", g, ".rds")))
  }
}
