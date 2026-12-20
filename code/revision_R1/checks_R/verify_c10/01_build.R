# verify_c10 step 1: gene-level within-person change matrices (rule B = the analyst's rule re-implemented in R by the
# verify_c08 checker), re-confirmed here against the CURRENT pair lists; liver matrix built here from the raw parse.
A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"
TX  <- "<PROJECT>/data/transcriptome"
V <- file.path(A04, "verify_c10")
X <- readRDS(file.path(A04, "verify_c08", "contrasts_c08.rds")); DB <- X$D$B; PAIRS <- X$PAIRS; rm(X); gc()
map <- c("84046_end" = "gse84046_adipose__baseline_to_end", "77962_end" = "gse77962_adipose__baseline_to_end",
  "77962_end_all3" = "gse77962_adipose__baseline_to_end_all3", "77962_stable" = "gse77962_adipose__baseline_to_stable",
  "77962_rebound" = "gse77962_adipose__end_to_stable", "77962_end_LCD" = "gse77962_adipose__baseline_to_end_LCD",
  "77962_end_VLCD" = "gse77962_adipose__baseline_to_end_VLCD", "43471_end" = "gse43471_adipose__baseline_to_end",
  "199063_2y" = "gse199063_adipose__baseline_to_end", "199063_5y" = "gse199063_adipose__baseline_to_year5",
  "141221_end" = "gse141221_adipose__baseline_to_end", "141221_end_all3" = "gse141221_adipose__baseline_to_end_all3",
  "141221_stable" = "gse141221_adipose__baseline_to_stable", "141221_rebound" = "gse141221_adipose__end_to_stable")
stopifnot(all(names(map) %in% names(DB)))
chk <- NULL
for (k in names(map)) { f <- file.path(A04, "effects", paste0(map[k], ".pairs.tsv")); cl <- read.delim(f, colClasses = "character")
  mine <- PAIRS[[k]]; a <- paste(mine$participant, mine$pre, mine$post); b <- paste(cl$participant, cl$pre, cl$post)
  chk <- rbind(chk, data.frame(key = k, file = map[k], n_file = nrow(cl), n_obj = ncol(DB[[k]]), identical_ordered = identical(a, b),
     colnames_match = identical(colnames(DB[[k]]), cl$participant), pair_file_mtime = format(file.mtime(f)), stringsAsFactors = FALSE)) }
print(chk, row.names = FALSE); stopifnot(all(chk$identical_ordered), all(chk$colnames_match), chk$n_file == chk$n_obj)
cat("rds mtime", format(file.mtime(file.path(A04, "verify_c08", "contrasts_c08.rds"))), "\n")
## liver, rule B
x <- readRDS(file.path(A04, "verify_step2", "sm_GSE83452.rds")); m <- x$meta; stopifnot(nrow(x$expr) > 10000)
pl <- readRDS(file.path(A04, "verify_step2", "pairs_GSE83452.rds")); stopifnot(nrow(pl) == 60)
p2s <- unlist(jsonlite::fromJSON(file.path(TX, "raw/gpl16686_probe2sym_reporter.json"))); sym <- unname(p2s[rownames(x$expr)])
canon <- function(s) !is.na(s) & grepl("^[A-Z][A-Z0-9-]*$", s)
use <- c(pl$pre, pl$post); e <- x$expr[, use]; ok <- canon(sym) & stats::complete.cases(e); e <- e[ok, ]; s <- sym[ok]
o <- order(-rowMeans(e[, pl$pre])); e <- e[o, ]; s <- s[o]; kp <- !duplicated(s); e <- e[kp, ]; rownames(e) <- s[kp]; EL <- e[order(rownames(e)), ]
dp <- c("L39_53", "L59_89", "L64_117", "L40_57", "L58_113", "L165_213", "L46_60"); pe <- pl[!pl$participant %in% dp, ]
ex <- c("GSM2203306", "GSM2203314"); w <- match(ex, pe$post); stopifnot(!anyNA(w)); pe$post[w] <- rev(ex)
cl <- read.delim(file.path(A04, "effects", "gse83452_liver__baseline_to_end.pairs.tsv"), colClasses = "character")
a <- paste(pe$participant, pe$pre, pe$post); b <- paste(cl$participant, cl$pre, cl$post); cat("liver pairs mine", nrow(pe), "file", nrow(cl), "same set", setequal(a, b), " liver genes", nrow(EL), "\n"); stopifnot(setequal(a, b))
pe <- pe[match(cl$participant, pe$participant), ]; L <- EL[, pe$post] - EL[, pe$pre]; colnames(L) <- pe$participant
DB <- DB[names(map)]; DB[["83452_liver"]] <- L
saveRDS(DB, file.path(V, "DB_c10.rds"), compress = FALSE)
cat(paste(names(DB), vapply(DB, nrow, 1L), vapply(DB, ncol, 1L), collapse = "\n"), "\n")
