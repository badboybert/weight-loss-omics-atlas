# K11: cross-file consistency of changed numbers, Table 1 marker check, legend word count, stale-string sweep
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); R1 <- args[1]; A <- file.path(R1, "04_analysis")
new <- file.path(R1, "02_drafts_in", "2026-12-10_C17_K10-applied")
fs <- c("RESULTS_sections_1_7_draft8.md", "METHODS_overview_datasets_v9.md", "METHODS_processing_statistics_draft5.md", "DISCUSSION_CONCLUSIONS_draft5.md",
        "BACKGROUND_draft3.md", "FIGURE_LEGENDS_draft2.md", "TABLE1_draft2.md", "AVAILABILITY_draft3.md")
stopifnot(all(file.exists(file.path(new, fs)))); cat("files opened:", length(fs), "\n")
txt <- lapply(file.path(new, fs), function(f) { x <- readLines(f, encoding = "UTF-8", warn = FALSE); stopifnot(length(x) > 0); x }); names(txt) <- fs
cat("chars per file:", sapply(txt, function(x) sum(nchar(x))), "\n")
show <- function(pat, label = pat, ctx = 70) { cat("\n### ", label, "\n", sep = ""); n <- 0
  for (f in fs) { one <- paste(txt[[f]], collapse = " "); m <- gregexpr(pat, one, perl = TRUE)[[1]]
    if (m[1] > 0) for (i in seq_along(m)) { n <- n + 1; s <- max(1, m[i] - ctx); e <- min(nchar(one), m[i] + attr(m, "match.length")[i] + ctx); cat("  [", sub("_.*", "", f), "] ...", substr(one, s, e), "...\n", sep = "") } }
  if (n == 0) cat("  (no occurrence in any of the 8 files)\n"); invisible(n) }
# probe: reader must recover a string known to be in the files
stopifnot(show("METSIM", "PROBE METSIM") > 0)
show("\\b419\\b|\\b338\\b"); show("\\b417\\b|\\b337\\b", "STALE 417/337")
show("3,876|3,665|3876|3665"); show("3,630|3,835|3630|3835", "STALE 3,630/3,835")
show("coefficient [−-]?0\\.0\\d", "liver coefficient"); show("0\\.07 to 0\\.06|0\\.08 to 0\\.06", "liver CI")
show("0\\.69"); show("0\\.49|0\\.90\\b", "0.49 / 0.90"); show("0\\.47\\b"); show("0\\.35 to 0\\.59|0\\.35–0\\.59", "0.35-0.59 interval")
show("11,229|11229"); show("\\b96%|\\b88\\b|88–96", "96% / 88"); show("\\b204\\b|191"); show("\\b201\\b", "201")
show("\\b40 people|\\b24 of them|\\b24 people|\\b16\\b", "40 / 24 / 16"); show("8\\.0 and 8\\.9|8\\.1 and 8\\.9|[−-]8\\.5 kg", "Vink weights")
show("1\\.25"); show("0\\.30 and 0\\.35|0\\.35 and 0\\.30"); show("18 of 20"); show("11,475"); show("\\b413\\b|1398|369"); show("\\b167\\b|\\b96\\b(?!%)", "167 / 96")
show("recover", "STALE recover"); show("[Pp]lasma", "plasma (S8 class)", 50); show("[Ff]asting", "fasting"); show("variance", "variance (S13 class)")
show("Goudswaard 2021", "Goudswaard 2021 citations"); show("energy-restricted", "energy-restricted (S18 class)", 45); show("log2 effect", "STALE log2 effect"); show("ribosom"); show("\\[confirm\\]|\\[ \\]|\\[unit|\\[platform\\]|\\[URL\\]|DOI\\]", "placeholders", 40)
show("draft \\d", "draft heading"); show("three tables|three sources|Three sources", "three tables/sources"); show("2 to 8 weeks", "STALE 2-8 weeks"); show("lost weight by diet", "STALE M4"); show("diet program")
show("over 200 random splits", "M5 wording"); show("95% interval|95% intervals|confidence interval", "interval wording", 50)
cat("\n=== TABLE 1 marker audit\n"); t1 <- txt[["TABLE1_draft2.md"]]; rows <- t1[grepl("^\\|", t1)]; foot <- t1[grepl("^<sup>", t1)]
used <- unlist(regmatches(rows, gregexpr("<sup>[a-z,]+</sup>", rows))); used <- sort(unique(unlist(strsplit(gsub("</?sup>", "", used), ","))))
def <- sub("^<sup>([a-z])</sup>.*", "\\1", foot); cat("used:", used, "\ndefined:", def, "\nused not defined:", setdiff(used, def), "\ndefined not used:", setdiff(def, used), "\nduplicate definitions:", def[duplicated(def)], "\n")
for (r in rows[-(1:2)]) { cells <- trimws(strsplit(r, "|", fixed = TRUE)[[1]][-1]); if (length(cells) < 10 || all(!nzchar(cells[-1]))) next
  mk <- sapply(cells, function(c) paste(unlist(regmatches(c, gregexpr("<sup>[a-z,]+</sup>", c))), collapse = "")); cat(sprintf("%-22s", substr(cells[1], 1, 22)), paste(sprintf("%s", gsub("</?sup>", "", ifelse(nzchar(mk), mk, "-"))), collapse = " | "), "\n") }
cat("data rows:", sum(sapply(rows[-(1:2)], function(r) sum(nzchar(trimws(strsplit(r, "|", fixed = TRUE)[[1]][-1]))) > 1)), "\n")
i0 <- which(grepl("^Values are mean", t1)); leg <- gsub("<[^>]+>", " ", t1[i0:length(t1)]); wc <- function(x) length(unlist(strsplit(trimws(paste(x, collapse = " ")), "\\s+")))
cat("legend words (footer line to end):", wc(leg), " ; plus title:", wc(c(gsub("\\*", "", t1[1]), leg)), "\n")
cat("\n=== multiset check (sentences duplicated within a file, old or new)\n")
old <- file.path(R1, "02_drafts_in", "2026-12-10_C16_legends-table1-K09-applied")
for (f in list.files(c(old, new), pattern = "\\.md$", full.names = TRUE)) { if (grepl("NOTE|TO_CODE", f)) next; x <- readLines(f, encoding = "UTF-8", warn = FALSE); s <- trimws(unlist(strsplit(x[!grepl("^\\|", x)], "(?<=[.?!])\\s+", perl = TRUE))); s <- s[nchar(s) > 25]; d <- s[duplicated(s)]; if (length(d)) cat(basename(f), ": ", length(d), " duplicated: ", substr(d, 1, 80), "\n") }
cat("(end)\n")
cat("\n=== S6: sign of lipogenic genes at end of diet, FULL cohorts (K09rows TSV conversions)\n")
PQ <- file.path(A, "verify_k09rows/pq"); u <- readLines(file.path(A, "p12_universe.txt")); u <- u[nzchar(u)]
for (f in c("gse141221_adipose_table__baseline_to_end", "gse77962_adipose_diet_table__baseline_to_end", "gse43471_adipose_table__baseline_to_end")) { fp <- file.path(PQ, paste0(f, ".tsv")); if (!file.exists(fp)) { cat(f, "missing\n"); next }
  x <- fread(fp); x <- x[feature %in% u]; x[, qu := p.adjust(p, "BH")]; print(x[feature %in% c("ACLY", "ACACA", "FASN", "ELOVL6", "SCD"), .(panel = f, feature, n, effect = round(effect, 3), q_universe = signif(qu, 2))]) }
print(list.files(PQ, pattern = "84046"))
