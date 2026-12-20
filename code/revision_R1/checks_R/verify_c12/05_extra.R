A04 <- "<PROJECT>/signature-pivot/revision_R1/04_analysis"; ROOT <- "<PROJECT>"
pp <- read.delim(file.path(A04, "p6_per_panel.tsv")); a <- pp[!pp$annotation %in% c("baseline_expression", "changed_in_other_cohorts"), ]
cat("annotation x panel cells:", nrow(a), "; |coef| > 0.05:", sum(abs(a$coef) > 0.05), "; of those with CI excluding 0:", sum(abs(a$coef) > 0.05 & (a$lo > 0 | a$hi < 0)), "\n")
x <- a[abs(a$coef) > 0.05 & (a$lo > 0 | a$hi < 0), c("panel", "annotation", "genes_with_annotation", "coef", "lo", "hi")]; x[4:6] <- round(x[4:6], 3); print(x, row.names = FALSE)
s <- read.delim(file.path(A04, "p6_summary.tsv")); s[-1] <- round(s[-1], 3); print(s[, c("annotation", "mean_coef", "ci_lo", "ci_hi", "pred_lo", "pred_hi", "min", "max", "panels_positive")], row.names = FALSE)
print(pp[pp$annotation == "changed_in_other_cohorts", c("panel", "genes_with_annotation", "coef", "lo", "hi")], row.names = FALSE)
PAN <- readRDS(file.path(A04, "verify_c12/PAN.rds")); ax <- read.delim(file.path(ROOT, "signature-pivot/results/bmi_axis_proteome.tsv")); ax <- ax[ax$bmi_p < 0.05, ]
for (k in names(PAN)) { t <- PAN[[k]]; s <- t[t$q < 0.05 & rownames(t) %in% ax$UniProt, ]; r <- ax[match(rownames(s), ax$UniProt), ]; opp <- sign(s$z) != sign(r$bmi_beta); cons <- r$sign_consistent == "True"
  cat(sprintf("%-10s changed %d, with p<0.05 reference %d (%.0f%% of changed); reference with inconsistent aptamers %d; share opposite excluding those %.3f; with reference at Bonferroni 0.05/3540: n %d opposite %d\n", k, sum(t$q < .05), nrow(s), 100 * nrow(s) / sum(t$q < .05), sum(!cons), mean(opp[cons]), sum(r$bmi_p < 0.05 / 3540), sum(opp[r$bmi_p < 0.05 / 3540]))) }
