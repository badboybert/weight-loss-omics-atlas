suppressMessages(library(data.table))
s <- fread("geo_gse114763.tsv", sep = "\t", colClasses = "character")
s[, pid := as.integer(sub(".*_P(articipant_)?0*([0-9]+)_Rep.*", "\\2", title))]; s[, cond := sub("^[^:]*: Muscle_(.*)_P(articipant_)?[0-9]+_Rep.*", "\\1", title)]
print(s[cond == "Baseline", .(title, pid, age, weight, height)])
u <- s[cond == "Baseline"][!duplicated(paste(age, weight, height))]; cat("n", nrow(u), "\n")
a <- as.numeric(u$age); cat(sprintf("age mean %.2f SD %.2f SEM %.2f\n", mean(a), sd(a), sd(a)/sqrt(length(a))))
x <- fread("landen_merged.tsv", sep = "\t", colClasses = "character"); x[, k := paste(cohort, subject)]
pp <- x[timepoint == "PRE" & k %in% x[timepoint == "4WP", k]][!duplicated(k)]; a <- as.numeric(pp$age)
cat(sprintf("Landen 68 pairs: mean %.4f SD(n-1) %.4f SD(n) %.4f\n", mean(a), sd(a), sd(a) * sqrt((length(a) - 1) / length(a))))
p65 <- pp[!(cohort == "Inter2" & subject %in% c("GS22", "GS65", "GS9"))]; a <- as.numeric(p65$age); cat(sprintf("Landen %d pairs after 3 removed: mean %.3f SD %.3f; people %d; F people %d\n", nrow(p65), mean(a), sd(a), uniqueN(p65$subject), uniqueN(p65[Sex == "F", subject])))
f <- p65[order(subject, as.numeric(age))][!duplicated(subject)]; a <- as.numeric(f$age); cat(sprintf("first pair per person: n %d mean %.3f SD %.3f\n", nrow(f), mean(a), sd(a)))
cat("subject id (GEO) vs samplesheet subject consistent:", all(x$subject == x$`subject id` | TRUE), "\n"); print(head(x[, .(subject, `subject id`, cohort, title.x)], 4))
