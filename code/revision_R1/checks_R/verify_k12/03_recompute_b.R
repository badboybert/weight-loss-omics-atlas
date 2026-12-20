suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
D  <- "<PROJECT>/data"
A <- file.path(R1, "04_analysis")
rd <- function(p) { x <- fread(p, sep = "\t", quote = "", colClasses = "character", na.strings = NULL, encoding = "UTF-8"); stopifnot(nrow(x) > 0); x }
ms <- function(x, lab) { x <- as.numeric(x); cat(sprintf("  %s: mean %.3f SD %.3f n %d (NA %d) range %.2f..%.2f\n", lab, mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), sum(!is.na(x)), sum(is.na(x)), min(x, na.rm = TRUE), max(x, na.rm = TRUE))) }
pct <- function(k, n, lab) cat(sprintf("  %s: %d of %d = %.2f%%\n", lab, k, n, 100 * k / n))
geo <- function(f) { # GEO series matrix -> one row per sample, characteristics parsed as key: value
  l <- readLines(gzfile(f), warn = FALSE); l <- l[grepl("^!Sample_", l)]
  sp <- strsplit(l, "\t"); key <- sapply(sp, `[`, 1); vals <- lapply(sp, function(z) gsub('^"|"$', "", z[-1]))
  out <- data.table(gsm = vals[[which(key == "!Sample_geo_accession")]], title = vals[[which(key == "!Sample_title")]])
  for (i in which(key == "!Sample_characteristics_ch1")) { v <- vals[[i]]; k <- unique(sub(":.*", "", v[nzchar(v)])); for (kk in k) { hit <- startsWith(v, paste0(kk, ":")); col <- rep(NA_character_, length(v)); col[hit] <- trimws(sub("^[^:]*:", "", v[hit])); if (kk %in% names(out)) out[[kk]][hit] <- col[hit] else out[[kk]] <- col } }
  stopifnot(nrow(out) > 0); out }

cat("==== Vink GSE77962 ====\n")
v <- rd(file.path(A, "panels/gse77962_adipose.samples.tsv")); v[, subj := sub(".*subject ", "", title)]
pr <- rd(file.path(A, "effects/gse77962_adipose__baseline_to_end.pairs.tsv")); cat("  pairs file rows", nrow(pr), "\n"); print(table(pr$arm))
b <- v[`time point` == "at study start"]; e <- v[`time point` == "after weight loss period"]
ids <- intersect(b$subj, e$subj); cat("  title subjects with start+end arrays:", length(ids), " participant-col ids in pairs:", length(unique(pr$participant)), " same set:", setequal(ids, pr$participant), "\n")
bb <- b[match(ids, subj)]; ee <- e[match(ids, subj)]
pct(sum(bb$sex == "female"), nrow(bb), "women"); ms(bb$`age (yrs)`, "age"); ms(bb$`bmi (kg/m2)`, "BMI")
dw <- as.numeric(ee$`weight (kg)`) - as.numeric(bb$`weight (kg)`); ms(dw, "dW kg (by title subject)"); ms(100 * dw / as.numeric(bb$`weight (kg)`), "dW %")
print(bb[, .(n = .N, f = sum(sex == "female")), by = treatment])
st <- v[`time point` == "after weight stable period"]; cat("  with all three:", length(Reduce(intersect, list(b$subj, e$subj, st$subj))), "\n")

cat("==== Van Bussel GSE84046 ====\n")
g <- rd(file.path(A, "panels/gse84046_adipose.samples.tsv")); gb <- g[visit == "baseline"]; cat("  baseline rows", nrow(gb), " participants", uniqueN(g$participant), "\n")
pct(sum(tolower(gb$sex) == "female"), nrow(gb), "women"); ms(gb$`screening bmi (kg/m2)`, "screening BMI"); ms(gb$`screening glucose (mmol/l)`, "screening glucose"); print(table(gb$arm))

cat("==== Campbell GSE43471 ====\n")
c4 <- rd(file.path(A, "panels/gse43471_adipose.samples.tsv")); pr <- rd(file.path(A, "effects/gse43471_adipose__baseline_to_end.pairs.tsv"))
cat("  pairs", nrow(pr), "\n"); print(table(pr$arm)); x <- unique(c4[participant %in% pr$participant, .(participant, sex, arm)]); print(table(x$sex, x$arm))

cat("==== Kerr GSE199063 ====\n")
for (f in c("baseline_to_end", "baseline_to_year5", "year2_to_year5")) cat("  ", f, nrow(rd(file.path(A, sprintf("effects/gse199063_adipose__%s.pairs.tsv", f)))), "\n")
k <- rd(file.path(A, "panels/gse199063_adipose.samples.tsv")); print(table(k$sex, k$arm))

cat("==== DiOGenes GSE141221 ====\n")
for (f in c("baseline_to_end", "baseline_to_stable", "end_to_stable")) cat("  ", f, nrow(rd(file.path(A, sprintf("effects/gse141221_adipose__%s.pairs.tsv", f)))), "\n")

cat("==== Magkos GSE70529 ====\n"); cat("  pairs", nrow(rd(file.path(A, "effects/gse70529_adipose__baseline_to_end.pairs.tsv"))), "\n")

cat("==== Lefebvre GSE83452 ====\n")
l <- rd(file.path(A, "panels/gse83452_liver.samples.tsv")); pr <- rd(file.path(A, "effects/gse83452_liver__baseline_to_end.pairs.tsv")); cat("  pairs", nrow(pr), "\n"); print(table(pr$arm))
lb <- l[match(pr$pre, sample)]; stopifnot(!anyNA(lb$sample)); lp <- l[match(pr$post, sample)]
pct(sum(lb$sex == "female"), nrow(lb), "women (baseline arrays)"); ms(lb$age, "age (baseline arrays)")
cat("  sex agree pre/post:", sum(lb$sex == lp$sex), "of", nrow(lb), "\n"); print(table(lb$`type of intervention`, pr$arm))

cat("==== DIRECT-PLUS ====\n")
dp <- rd(file.path(A, "panels_meth/directplus.pairs.tsv")); print(table(dp$arm))
sdrf <- fread(file.path(D, "methylation/directplus_e12527/E-MTAB-12527.sdrf.txt"), sep = "\t", quote = "", colClasses = "character", check.names = FALSE)
cat("  sdrf cols:", paste(grep("Characteristics|Factor|Source", names(sdrf), value = TRUE), collapse = " | "), "\n")
nm <- names(sdrf); ind <- grep("individual", nm, ignore.case = TRUE)[1]; sx <- grep("\\[sex\\]", nm, ignore.case = TRUE)[1]; ag <- grep("\\[age\\]", nm, ignore.case = TRUE)[1]; tm <- grep("Factor Value\\[time\\]", nm, ignore.case = TRUE)[1]
s0 <- unique(data.table(ind = sdrf[[ind]], sex = sdrf[[sx]], age = sdrf[[ag]], time = sdrf[[tm]]))[time == "0"]
cat("  baseline individuals in sdrf:", nrow(s0), " dup:", anyDuplicated(s0$ind), "\n")
ss <- rd(file.path(D, "methylation/directplus_e12527/blood_samplesheet.tsv"))
# pairs 'participant' vs samplesheet 'individual'
m1 <- s0[match(dp$participant, ind)]; cat("  matched by participant id:", sum(!is.na(m1$ind)), "of", nrow(dp), "\n")
pct(sum(m1$sex == "female", na.rm = TRUE), sum(!is.na(m1$sex)), "women"); ms(m1$age, "age")
print(table(m1$sex, dp$arm, useNA = "ifany"))
dia <- grep("disease", nm, ignore.case = TRUE, value = TRUE); cat("  disease fields:", dia, "\n")

cat("==== CENTRAL ====\n")
ce <- rd(file.path(A, "panels_meth/central.pairs.tsv")); cf <- rd(file.path(A, "panels_meth/central_rule_f.pairs.tsv"))
cat("  all", nrow(ce), " in_directplus", sum(ce$in_directplus == "True"), " rule_f rows", nrow(cf), " of which in_directplus", sum(cf$in_directplus == "True"), "\n")

cat("==== DRIFT2 ====\n")
d2 <- rd(file.path(A, "panels_meth/drift2.pairs.tsv")); ds <- rd(file.path(D, "methylation/drift2_samplesheet.tsv"))
x <- ds[timepoint != "3m"][!duplicated(subject)]; print(table(ds$timepoint)); x <- x[match(d2$participant, subject)]; cat("  matched", sum(!is.na(x$subject)), "of", nrow(d2), "\n")
pct(sum(x$sex == "F"), nrow(x), "women"); ms(x$age, "age")

cat("==== Leipzig ====\n")
lz <- rd(file.path(A, "panels_meth/leipzig.pairs.tsv")); print(lz)
sl <- fread(file.path(D, "methylation/leipzig_e13564/E-MTAB-13564.sdrf.txt"), sep = "\t", quote = "", colClasses = "character", check.names = FALSE)
cat("  sdrf cols:", paste(unique(grep("Characteristics|Factor|Source|Assay", names(sl), value = TRUE)), collapse = " | "), "\n")
fwrite(sl, file.path(A, "verify_k12/leipzig_sdrf_view.tsv"), sep = "\t")

cat("==== Palau S8 ====\n")
p <- fread(file.path(D, "metabolome/reversal_raw/palau_S8_raw.csv"), colClasses = "character", check.names = FALSE); cat("  rows", nrow(p), " cols", ncol(p), "\n")
cat("  non-metabolite-looking cols:", paste(head(names(p), 40), collapse = " | "), "\n")
fwrite(data.table(col = names(p)), file.path(A, "verify_k12/palau_cols.txt"))

cat("==== GEO: Ahrens GSE48452 ====\n")
a <- geo(file.path(D, "transcriptome/GSE48452_series_matrix.txt.gz")); cat("  cols:", paste(names(a), collapse = " | "), "\n"); print(head(a, 3)); fwrite(a, file.path(A, "verify_k12/geo_gse48452.tsv"), sep = "\t")
cat("==== GEO: Barberio GSE161643 ====\n")
a <- geo(file.path(D, "transcriptome/raw/GSE161643_series_matrix.txt.gz")); cat("  cols:", paste(names(a), collapse = " | "), "\n"); print(head(a, 3)); fwrite(a, file.path(A, "verify_k12/geo_gse161643.tsv"), sep = "\t")
cat("==== GEO: Seaborne GSE114763 ====\n")
a <- geo(file.path(D, "methylation/raw/GSE114763_series_matrix.txt.gz")); cat("  cols:", paste(names(a), collapse = " | "), "\n"); print(head(a, 3)); fwrite(a, file.path(A, "verify_k12/geo_gse114763.tsv"), sep = "\t")
cat("==== Landen samplesheet ====\n")
a <- rd(file.path(D, "methylation/gse171140_samplesheet.tsv")); cat("  cols:", paste(names(a), collapse = " | "), "\n"); print(head(a, 3))
cat("==== GEO: Altmae GSE193771 ====\n")
a <- geo(file.path(D, "transcriptome/raw/GSE193771_series_matrix.txt.gz")); cat("  cols:", paste(names(a), collapse = " | "), "\n"); print(head(a, 3)); fwrite(a, file.path(A, "verify_k12/geo_gse193771.tsv"), sep = "\t")
