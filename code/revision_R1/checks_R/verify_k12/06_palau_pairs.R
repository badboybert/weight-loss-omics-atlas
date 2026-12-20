suppressMessages(library(data.table))
D  <- "<PROJECT>/data"
p <- fread(file.path(D, "metabolome/reversal_raw/palau_S8_raw.csv"), colClasses = "character", check.names = FALSE)
x <- fread(file.path(D, "metabolome/reversal_raw/palau_reversal.tsv"), sep = "\t")
num <- function(v) suppressWarnings(as.numeric(v))
lo <- x[n_pairs < 27]; print(lo[, .(metabolite, n_pairs, effect)])
for (m in head(lo$metabolite, 4)) { cat("\n", m, "\n"); cols <- grep(paste0("^", gsub("([.()])", "\\\\\\1", m), "_T"), names(p), value = TRUE); cat(" cols:", cols, "\n")
  t0 <- p[[paste0(m, "_T0")]]; t5 <- p[[paste0(m, "_T5")]]; cat(" T0:", t0, "\n T5:", t5, "\n") }
cat("suffixes:", paste(names(table(sub(".*_(T[0-9]+)$", "\\1", grep("_T[0-9]+$", names(p), value = TRUE)))), collapse = " "), "\n")
# count with my rule restricted to participants having PESO or any T5
cnt <- sapply(x$metabolite, function(m) { a <- num(p[[paste0(m, "_T5")]]); b <- num(p[[paste0(m, "_T0")]]); c(raw = sum(!is.na(a) & !is.na(b)), pos = sum(!is.na(a) & !is.na(b) & a > 0 & b > 0)) })
cmp <- data.table(metabolite = x$metabolite, panel = x$n_pairs, raw = cnt["raw", ], pos = cnt["pos", ]); print(cmp[panel != raw])
