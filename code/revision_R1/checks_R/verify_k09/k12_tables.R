suppressMessages(library(data.table)); A <- "04_analysis/"
t <- fread(paste0(A, "p12_v2.tsv")); diet <- c("gse84046_adipose","gse141221_adipose","gse43471_adipose","gse77962_adipose")
d <- t[discovery %in% diet & replication %in% diet]; cat("pairs", nrow(d), " same_sign", round(range(d$same_sign), 3), " lowest lo", round(min(d$same_sign_lo), 3), " chance", round(range(d$chance), 3), " ceiling same", round(range(d$same_sign_ceiling), 3), " rho", round(range(d$rho), 3), " rho ceiling", round(range(d$rho_ceiling), 3), "\n")
print(d[, .(discovery, replication, n_disc, n_rep, k_disc_fdr05, same = round(same_sign, 3), lo = round(same_sign_lo, 3))][order(lo)][1:3])
s <- fread(paste0(A, "p14_summary.tsv")); print(s[statistic %in% c("k_fdr05", "same_direction"), .(n, statistic, median, lo, hi, draws_defined)])
print(fread(paste0(A, "p7_extra_within_ci.tsv"))[, .(panel, statistic, est = round(estimate, 3), lo = round(lo, 3), hi = round(hi, 3), draws_used)])
print(fread(paste0(A, "p7_diff.tsv"))[, .(cohort, bypass, round(rho_end, 3), round(rho_later, 3), round(delta, 3), round(delta_lo, 3), round(delta_hi, 3))])
print(fread(paste0(A, "p7_extra_rebound.tsv"))[, .(discovery, round(rho, 3), round(rho_lo, 3), round(rho_hi, 3))])
print(fread(paste0(A, "p12b_arms_vs_bypass.tsv"))); print(fread(paste0(A, "p8_summary.tsv"))[, .(statistic, round(estimate, 3), round(lo, 3), round(hi, 3))])
print(fread(paste0(A, "p2_liver.tsv"))[, .(set, comparison, round(rho, 3), round(rho_lo, 3), round(rho_hi, 3))])
p <- fread(paste0(A, "p6_per_panel.tsv")); print(p[annotation %in% c("changed_in_other_cohorts", "baseline_expression"), .(panel, annotation, round(coef, 3), round(lo, 3), round(hi, 3), genes_with_annotation)])
cat("annotation x panel |coef|>0.05 with CI excluding 0 (excl. baseline & reference):", nrow(p[!annotation %in% c("changed_in_other_cohorts", "baseline_expression") & abs(coef) > .05 & (lo > 0 | hi < 0)]), " max |coef|:", round(max(abs(p[!annotation %in% c("changed_in_other_cohorts", "baseline_expression")]$coef)), 3), "\n")
loc <- fread("../data/features/transcriptome_local.tsv"); cat("local cols:", names(loc), "\n")
cc <- grep("causal", names(loc), value = TRUE); if (length(cc)) for (pn in c("gse84046_adipose","gse141221_adipose","gse43471_adipose","gse77962_adipose","gse199063_adipose","gse83452_liver")) { g <- fread(paste0(A, "effects/", pn, "__baseline_to_end.tsv"))$gene; cat(pn, "genes", length(g), sapply(cc, function(k) sum(loc[gene %in% g][[k]] %in% c(1, TRUE, "True", "1"), na.rm = TRUE)), "\n") }
# sentence counts
cnt <- function(f) { x <- readLines(f, warn = FALSE, encoding = "UTF-8"); x <- x[nzchar(trimws(x))]; h <- sum(grepl("^#", x)); b <- x[!grepl("^#", x)]; li <- sum(grepl("^- ", b)); tx <- paste(b[!grepl("^- ", b)], collapse = " ")
  tx <- gsub("(et al|Fig|vs|e\\.g|i\\.e)\\.", "\\1", tx); n <- lengths(regmatches(tx, gregexpr("[.?!][\\])\"]*(\\s+(?=[A-Z\\[*])|$)", tx, perl = TRUE))); c(headings = h, list_items = li, sentences = n) }
D <- "02_drafts_in/"; fl <- c(paste0(D, "2026-12-10_C11_results-1-7-methods-v6/", c("RESULTS_sections_1_7_draft6.md", "METHODS_overview_datasets_v7.md")), paste0(D, "2026-12-10_C12_methods-stats-discussion/", c("METHODS_processing_statistics_draft3.md", "DISCUSSION_CONCLUSIONS_draft3.md")), paste0(D, "2026-12-10_C14_reply-to-K08/AVAILABILITY_draft1.md"))
for (f in fl) cat(basename(f), cnt(f), "\n")
