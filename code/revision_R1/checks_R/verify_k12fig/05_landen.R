suppressMessages(library(data.table)); options(width = 240)
ROOT <- "<PROJECT>"; G <- readRDS("landen_G.rds"); setnames(G, c("gsm", "title", "age", "sid", "sex", "tp", "tissue", "source", "desc"))
ss <- fread(file.path(ROOT, "data/methylation/gse171140_samplesheet.tsv")); G <- merge(G, ss[, .(gsm, cohort, subject, timepoint, rep)], by = "gsm"); G[, age := as.numeric(age)]
cat("title-derived subject vs sheet subject agree:", all(sub("^Muscle_[^_]+_([^_]+)_Rep.*$", "\\1", G$title) == G$subject), "\n")
print(G[, .(n = .N, with_sid = sum(!is.na(sid)), with_note = sum(nzchar(desc)), subj = uniqueN(subject)), by = cohort]); print(table(G$cohort, G$timepoint)); print(G[!is.na(sid)][1:4]); cat("sid == subject where present:", G[!is.na(sid), mean(sid == subject)], "\n")
print(G[rep == 2 | subject %in% G[rep == 2]$subject][order(subject, timepoint), .(gsm, title, cohort, subject, timepoint, rep)])
# subjects per cohort and overlap of labels across cohorts
sc <- unique(G[, .(cohort, subject)]); cat("subject labels in >1 cohort:", sc[, .N, by = subject][N > 1, .N], "\n"); print(sc[, .N, by = subject][N > 1][1:10]); print(dcast(sc[subject %in% sc[, .N, by = subject][N > 1]$subject], subject ~ cohort, fun.aggregate = length)[1:30])
# union-find over: same (subject label), and the 'Same individual as' notes
ids <- G$gsm; par <- setNames(ids, ids); find <- function(x) { while (par[[x]] != x) x <- par[[x]]; x }; uni <- function(a, b) { ra <- find(a); rb <- find(b); if (ra != rb) par[[ra]] <<- rb }
for (i in which(nzchar(G$desc))) { o <- regmatches(G$desc[i], gregexpr("GSM[0-9]+", G$desc[i]))[[1]]; for (x in o) if (x %in% ids) uni(G$gsm[i], x) else cat("note points outside series:", x, "\n") }
G[, person_notes := sapply(gsm, find)]
cat("note-linked groups:", uniqueN(G[nzchar(desc) | gsm %in% unlist(regmatches(G$desc, gregexpr("GSM[0-9]+", G$desc)))]$person_notes), "\n")
x <- G[person_notes %in% G[, .N, by = person_notes][N > 1]$person_notes][order(person_notes, cohort, timepoint), .(person_notes, gsm, cohort, subject, timepoint, sex, age = round(age, 2), tp)]; print(x, nrows = 80)
# rule A: label = person (labels shared across cohorts are the same person)
for (lb in unique(G$subject)) { g <- G[subject == lb]$gsm; if (length(g) > 1) for (k in g[-1]) uni(g[1], k) }; G[, personA := sapply(gsm, find)]
cat("distinct people, label+notes:", uniqueN(G$personA), " ; labels only:", uniqueN(G$subject), " ; do notes join different labels?:", G[, uniqueN(subject), by = personA][V1 > 1, .N], "\n"); print(G[personA %in% G[, uniqueN(subject), by = personA][V1 > 1]$personA, .(labels = paste(unique(subject), collapse = ","), cohorts = paste(unique(cohort), collapse = ","), sexes = paste(unique(sex), collapse = ","), ages = paste(round(range(age), 1), collapse = "-")), by = personA])
cat("sex consistent within person:", G[, uniqueN(sex), by = personA][, all(V1 == 1)], "\n")
# pairs PRE -> 4WP within cohort x subject (rep 1 preferred)
pp <- G[timepoint %in% c("PRE", "4WP")]; cnt <- dcast(pp, cohort + subject ~ timepoint, fun.aggregate = length, value.var = "gsm"); print(cnt[, .N, by = .(PRE, `4WP`)])
pairs <- cnt[PRE >= 1 & `4WP` >= 1]; cat("PRE-to-4WP pairs (cohort x subject with both):", nrow(pairs), " by cohort:", paste(names(table(pairs$cohort)), table(pairs$cohort)), "\n")
pre <- pp[timepoint == "PRE"][order(rep)][!duplicated(paste(cohort, subject))]; pairs <- merge(pairs, pre[, .(cohort, subject, gsm_pre = gsm, age, sex, personA)], by = c("cohort", "subject"))
cat("pairs:", nrow(pairs), " distinct people:", uniqueN(pairs$personA), " people with 2 pairs:", pairs[, .N, by = personA][N == 2, .N], " with 3+:", pairs[, .N, by = personA][N > 2, .N], "\n")
cat(sprintf("over pairs: women %d, age %.2f (SD %.2f)\n", sum(pairs$sex == "F"), mean(pairs$age), sd(pairs$age)))
per <- pairs[order(age)][!duplicated(personA)]; cat(sprintf("distinct people: n %d, women %d, age at first analysed baseline %.2f (SD %.2f), range %.1f-%.1f\n", nrow(per), sum(per$sex == "F"), mean(per$age), sd(per$age), min(per$age), max(per$age)))
cat("people in two pairs: cohorts:\n"); print(pairs[personA %in% pairs[, .N, by = personA][N == 2]$personA][order(personA, age), .(personA, cohort, subject, sex, age = round(age, 2))], nrows = 40)
# alternative: persons by label only (ignoring notes)
perL <- pairs[order(age)][!duplicated(subject)]; cat(sprintf("label-only identity: people %d, women %d, age %.2f (SD %.2f)\n", nrow(perL), sum(perL$sex == "F"), mean(perL$age), sd(perL$age)))
# compare with the analysed pair list if one exists in the project
fwrite(pairs, "landen_pairs_mine.tsv", sep = "\t")
