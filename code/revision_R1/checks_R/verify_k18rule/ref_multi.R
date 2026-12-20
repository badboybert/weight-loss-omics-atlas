source("verify.R", echo=FALSE)
ax0 <- rd(file.path(A, "..", "..", "results", "bmi_axis_proteome.tsv")); ax0 <- ax0[ax0$bmi_p < 0.05, ]
cat("\n== reference p<0.05 entries built from >1 aptamer (min p, median beta):", sum(ax0$n_aptamers > 1), "of", nrow(ax0), "; sign-inconsistent:", sum(ax0$n_aptamers > 1 & !as.logical(ax0$sign_consistent)), "\n")
for (k in names(PAN)) { t <- PAN[[k]]; s <- t[t$q < 0.05 & t$UniProt %in% ax0$UniProt, ]; r <- ax0[match(s$UniProt, ax0$UniProt), ]
  opp <- sign(s$z) != sign(r$bmi_beta); one <- r$n_aptamers == 1
  cat(sprintf("%-10s with_ref %d (multi-aptamer ref %d, sign-inconsistent %d); single-aptamer-ref only: %d/%d opposite = %.3f\n", k, nrow(s), sum(!one), sum(!one & !as.logical(r$sign_consistent)), sum(opp[one]), sum(one), mean(opp[one]))) }
