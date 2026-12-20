suppressMessages(library(data.table))
R1 <- "<PROJECT>/signature-pivot/revision_R1"
D  <- "<PROJECT>/data"
A <- file.path(R1, "04_analysis"); V <- file.path(A, "verify_k12")
rd <- function(p) { x <- fread(p, sep = "\t", quote = "", colClasses = "character", na.strings = NULL, encoding = "UTF-8"); stopifnot(nrow(x) > 0); x }
num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", x)))
ms <- function(x, lab) { x <- num(x); cat(sprintf("  %s: mean %.3f SD %.3f n %d (NA %d) range %.2f..%.2f\n", lab, mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), sum(!is.na(x)), sum(is.na(x)), min(x, na.rm = TRUE), max(x, na.rm = TRUE))) }
pct <- function(k, n, lab) cat(sprintf("  %s: %d of %d = %.2f%%\n", lab, k, n, 100 * k / n))
geo <- function(f) { l <- readLines(gzfile(f), warn = FALSE); l <- l[grepl("^!Sample_", l)]
  sp <- strsplit(l, "\t"); key <- sapply(sp, `[`, 1); vals <- lapply(sp, function(z) gsub('^"|"$', "", z[-1]))
  out <- data.table(gsm = vals[[which(key == "!Sample_geo_accession")]], title = vals[[which(key == "!Sample_title")]])
  for (i in which(key == "!Sample_characteristics_ch1")) { v <- vals[[i]]; k <- unique(sub(":.*", "", v[nzchar(v)])); for (kk in k) { hit <- startsWith(v, paste0(kk, ":")); col <- rep(NA_character_, length(v)); col[hit] <- trimws(sub("^[^:]*:", "", v[hit])); if (kk %in% names(out)) out[[kk]][hit] <- col[hit] else out[[kk]] <- col } }
  stopifnot(nrow(out) > 0); out }

cat("==== Palau: pairs per metabolite, zero counted as missing ====\n")
p <- fread(file.path(D, "metabolome/reversal_raw/palau_S8_raw.csv"), colClasses = "character", check.names = FALSE)
t5 <- grep("_T5$", names(p), value = TRUE); clin <- c("MEDDM","MEDCOL","MEDINF","MEDHTA","GLU","INS","HOMA","HBA1C","HBA1C.mmol.mol","PESO","bmi","CC","CINT","CAD","TAD","TAS","TG","COL","LDL","HDL","VLDL","PCR","LEP","ADIPO","GOT","GPT","GGT","URICO","CREAT","UREA","HIERRO","TRANSF","FERR")
met <- setdiff(sub("_T5$", "", t5), clin)
np <- function(zero_na) sapply(met, function(m) { a <- num(p[[paste0(m, "_T5")]]); b <- num(p[[paste0(m, "_T0")]]); if (zero_na) { a[a == 0] <- NA; b[b == 0] <- NA }; sum(!is.na(a) & !is.na(b)) })
for (z in c(FALSE, TRUE)) { n <- np(z); cat("  zero_as_NA =", z, ": metabolites", length(n), " with 27:", sum(n == 27), " others range:", if (any(n < 27)) range(n[n < 27]) else NA, "\n") }
f <- file.path(D, "metabolome"); cat("  files:", paste(grep("palau", list.files(f, recursive = TRUE), value = TRUE), collapse = " | "), "\n")
pf <- file.path(f, "palau_reversal.tsv"); if (file.exists(pf)) { x <- rd(pf); cat("  palau_reversal cols:", paste(names(x), collapse = ","), " rows", nrow(x), "\n"); nc <- grep("n_pair|^n$", names(x), value = TRUE)[1]; if (!is.na(nc)) print(table(num(x[[nc]]))) }

cat("==== Leipzig, the 16 analysed ====\n")
lz <- rd(file.path(A, "panels_meth/leipzig.pairs.tsv")); sl <- rd(file.path(V, "leipzig_sdrf_view.tsv")); sl[, s := sub("_(Grn|Red)$", "", `Assay Name`)]; sb <- sl[!duplicated(s)]
stopifnot(all(c(lz$pre, lz$post) %in% sb$s)); pre <- sb[match(lz$pre, s)]; post <- sb[match(lz$post, s)]
tab <- data.table(part = lz$participant, ind = pre$`Characteristics[individual]`, ind_post = post$`Characteristics[individual]`, cohort = pre$`Characteristics[cohort]`, sex = pre$`Characteristics[sex]`, age = num(pre$`Characteristics[age]`), age_post = num(post$`Characteristics[age]`), bmi = num(pre$`Characteristics[bmi]`), bmi_post = num(post$`Characteristics[bmi]`), w = num(pre$`Characteristics[weight]`), w_post = num(post$`Characteristics[weight]`), h = num(pre$`Characteristics[height]`), tissue = pre$`Characteristics[organism part]`)
print(tab)
pct(sum(tab$sex == "female"), nrow(tab), "women"); ms(tab$age, "age at earlier sample"); ms(tab$bmi, "BMI deposited, earlier sample"); ms(tab$w / (tab$h / 100)^2, "BMI = w/h^2"); ms(tab$w_post - tab$w, "dW kg"); ms(100 * (tab$w_post - tab$w) / tab$w, "dW %"); ms(tab$bmi_post - tab$bmi, "dBMI")
print(table(tab$cohort, tab$sex)); cat("  age_post >= age for all:", all(tab$age_post >= tab$age), "\n")
allb <- sb[`Characteristics[organism part]` %in% unique(tab$tissue)]; cat("  blood individuals in SDRF:", uniqueN(allb$`Characteristics[individual]`), "\n"); print(unique(allb[, .(ind = `Characteristics[individual]`, sex = `Characteristics[sex]`, cohort = `Characteristics[cohort]`)])[order(num(ind))])

cat("==== Ahrens GSE48452: reciprocal pairs ====\n")
a <- rd(file.path(V, "geo_gse48452.tsv")); a[, id := sub("^liver, [^,]*, ", "", title)]; a[, oid := sub("\\.CEL$", "", other_id)]
bs <- a[`bariatric surgery` == "before surgery"]; af <- a[`bariatric surgery` == "after surgery"]
pr <- merge(bs[, .(id, oid, Sex, age = num(age), bmi = num(bmi))], af[, .(id2 = id, oid2 = oid, Sex2 = Sex, bmi2 = num(bmi))], by.x = "oid", by.y = "id2"); pr <- pr[oid2 == id]
cat("  reciprocal pairs:", nrow(pr), "\n"); pct(sum(pr$Sex == "female"), nrow(pr), "women"); ms(pr$age, "age pre"); ms(pr$bmi, "BMI pre"); ms(pr$bmi2 - pr$bmi, "dBMI"); cat("  sex agree:", sum(pr$Sex == pr$Sex2), "\n")

cat("==== Seaborne GSE114763: the 8 with baseline and unloading ====\n")
s <- rd(file.path(V, "geo_gse114763.tsv")); s[, pid := as.integer(sub(".*_P(articipant_)?0*([0-9]+)_Rep.*", "\\2", title))]; s[, cond := sub(".*Muscle_(.*)_P(articipant_)?[0-9]+_Rep.*", "\\1", title)]
print(table(s$cond, s$pid)); ok <- intersect(s[cond == "Baseline", pid], s[cond == "7wk_Unloading", pid]); u <- s[cond == "Baseline" & pid %in% ok]; cat("  n", nrow(u), "\n"); print(table(u$gender)); ms(u$age, "age")
ms(num(sub(" *kg", "", u$weight)) / (num(sub(" *cm", "", u$height)) / 100)^2, "BMI computed")

cat("==== Landen GSE171140 ====\n")
g <- geo(file.path(D, "methylation/raw/GSE171140_series_matrix.txt.gz")); cat("  cols:", paste(names(g), collapse = " | "), " rows", nrow(g), "\n")
ss <- rd(file.path(D, "methylation/gse171140_samplesheet.tsv")); print(table(ss$cohort, ss$timepoint)); x <- merge(ss, g, by = "gsm", all.x = TRUE); cat("  merged", nrow(x), " missing geo", sum(is.na(x$title.y)), "\n")
fwrite(x, file.path(V, "landen_merged.tsv"), sep = "\t")
pre <- x[timepoint == "PRE"]; w4 <- x[timepoint == "4WP"]; pre[, k := paste(cohort, subject)]; w4[, k := paste(cohort, subject)]
pp <- pre[k %in% w4$k][!duplicated(k)]; cat("  (cohort, subject) pairs PRE+4WP:", nrow(pp), " distinct subject ids:", uniqueN(pp$subject), "\n")
sexcol <- grep("^sex$|gender", names(x), ignore.case = TRUE, value = TRUE)[1]; agecol <- grep("^age", names(x), ignore.case = TRUE, value = TRUE)[1]; cat("  sex col:", sexcol, " age col:", agecol, "\n")
if (!is.na(sexcol)) { print(table(pp[[sexcol]])); ms(pp[[agecol]], "age over all PRE-4WP pairs")
  drop3 <- pp[!(cohort != "legacy" & subject %in% c("GS22", "GS65", "GS9") & grepl("2", cohort))]; cat("  cohort labels:", paste(unique(pp$cohort), collapse = ","), "\n")
  first <- pp[order(subject, num(get(agecol)))][!duplicated(subject)]; cat("  distinct people (by subject id):", nrow(first), "\n"); print(table(first[[sexcol]])); ms(first[[agecol]], "age, first pair per person")
  pct(sum(grepl("^f", first[[sexcol]], ignore.case = TRUE)), nrow(first), "women by person") }

cat("==== Altmae GSE193771 ====\n")
al <- rd(file.path(V, "geo_gse193771.tsv")); al[, id := sub("^sample: ", "", title)]; ex <- al[group != "no exercise"]; print(table(ex$group, ex$`time point`)); ex[, child := sub("_[12]$", "", id)]
print(ex[order(id), .(id, Sex, group, tp = `time point`)])
